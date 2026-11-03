# application.R -- the analysis of the human activity overlap data (Section 6).
#
# Six models: the mixture and the hidden Markov model with a shared Omega on each of the graphs G_crime,
# G_youth and G_earn. Each model is fitted with 4 chains of 4,000 sweeps (the first 500 discarded), each chain
# running 4 tempered replicas (parallel tempering): replica k targets prior x likelihood^beta_k, beta_1 = 1.
# After every sweep, swaps of adjacent replicas are proposed (even pairs after even sweeps, odd pairs after odd
# sweeps) and accepted with probability min{1, exp((beta_k - beta_{k+1})(l_{k+1} - l_k))}, l the
# complete-data log-likelihood. During the burn-in the spacings of the ladder are adapted towards a swap
# acceptance rate of 0.25; afterwards the ladder is fixed. Only the replica with beta = 1 is recorded.
#
# Chains: 1 all the weeks in one component; 2 every week in its own component; 3, 4 random partitions
# (number of components uniform on {1, ..., 11}, weeks allocated uniformly). Every replica starts from a
# draw of Omega from its prior, M = 0 and the diagonals at their conditional means.

APP_GRAPHS <- c("crime", "youth", "earn")
APP_MODELS <- as.vector(outer(c("mixture", "hmm"), APP_GRAPHS, paste, sep = "_"))
APP_DEFAULTS <- list(chains = 4, temps = 4, sweeps = 4000, burn = 500, adapt = 500, t_ratio = 1.1,
                     n_sams = 5, n_eject = 10)

#' Inverse temperatures beta_1 = 1 > beta_2 > ... with log(beta_k / beta_{k+1}) = exp(s_k).
make_ladder <- function(s) exp(-c(0, cumsum(exp(s))))

start_partition <- function(chain, N) {
  if (chain == 1) return(list(c = rep(1, N), label = "one"))
  if (chain == 2) return(list(c = seq_len(N), label = "singletons"))
  K <- sample.int(N, 1)
  list(c = sample.int(K, N, replace = TRUE), label = sprintf("random (K = %d)", K))
}

#' 1'A1 for A = U diag(v) U' (sum of the elements of Omega or Upsilon from the eigen-decomposition of Omega).
sum_elements <- function(U, v) sum(colSums(U)^2 * v)

#' The summaries of the cold replica recorded after every sweep.
record_state <- function(st, Xobs) {
  sp <- spec_omega(st$Omega)
  th <- st$theta[st$c]                                   # the link of the component of every week
  list(c = st$c,
       a = vapply(th, function(t) t$a, 0), b = vapply(th, function(t) t$b, 0),
       m = vapply(th, function(t) t$m, 0L),
       share = vapply(th, structured_share, 0, lam = sp$values),
       sumUps = vapply(th, function(t) sum_elements(sp$vectors, t$a + t$b * sp$values^t$m), 0),
       sumOm = sum_elements(sp$vectors, sp$values), kappa = st$kappa,
       ll = observed_loglik(st, Xobs), cll = complete_loglik(st), trOm = sum(diag(st$Omega)), lam = sp$values)
}

#' Run (or resume) chain `chain` of `model` ("mixture_crime", ..., "hmm_earn") and keep a checkpoint in
#' out_dir/<model>/chain_<chain>.rds, written every `checkpoint_sec` seconds and at the end. A finished chain
#' is extended if mc$sweeps is larger than its length.
run_app_chain <- function(model, chain, out_dir, mc = APP_DEFAULTS, checkpoint_sec = 300) {
  parts <- strsplit(model, "_")[[1]]
  alloc <- parts[1]
  gname <- parts[2]
  d <- file.path(out_dir, model)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  fc <- file.path(d, sprintf("chain_%d.rds", chain))
  X <- load_sociomatrices()
  adj <- load_graphs()[[gname]]
  N <- dim(X)[3]
  if (file.exists(fc)) {
    ck <- readRDS(fc)
    if (length(ck$hist) >= mc$sweeps) return(invisible(fc))
    reps <- ck$replicas; hist <- ck$hist; info <- ck$info
    assign(".Random.seed", ck$seed, envir = globalenv())
  } else {
    set.seed(seed_of("application", model, chain))
    c0 <- start_partition(chain, N)
    cfg <- collapsed_config(dim(X)[1], alloc, n_eject_absorb = mc$n_eject, n_sams = mc$n_sams)
    reps <- lapply(seq_len(mc$temps), function(k) init_collapsed(adj, X, c0$c, cfg))
    info <- list(model = model, chain = chain, start = c0$label, seconds = 0,
                 ladder_s = rep(log(log(mc$t_ratio)), mc$temps - 1),
                 swap_try = numeric(mc$temps - 1), swap_acc = numeric(mc$temps - 1))
    hist <- list()
  }
  ls <- info$ladder_s
  betas <- make_ladder(ls)
  for (k in seq_along(reps)) reps[[k]]$beta <- betas[k]
  t_start <- proc.time()[["elapsed"]]
  t_ck <- t_start
  save_ck <- function() {
    info$seconds <<- info$seconds + proc.time()[["elapsed"]] - t_start
    t_start <<- proc.time()[["elapsed"]]
    info$ladder_s <<- ls
    info$betas <<- make_ladder(ls)
    save_atomic(list(replicas = reps, hist = hist, info = info, seed = get(".Random.seed", envir = globalenv())), fc)
  }
  temps <- length(reps)
  while (length(hist) < mc$sweeps) {
    it <- length(hist)
    for (st in reps) sweep_collapsed(st, X, it, mc$adapt)
    if (temps > 1) {
      ll <- vapply(reps, complete_loglik, 0)
      first <- it %% 2 + 1
      for (k in if (first <= temps - 1) seq(first, temps - 1, by = 2) else integer(0)) {
        lr <- (reps[[k]]$beta - reps[[k + 1]]$beta) * (ll[k + 1] - ll[k])
        ok <- isTRUE(log(runif(1)) < lr)
        info$swap_try[k] <- info$swap_try[k] + 1
        if (ok) {
          info$swap_acc[k] <- info$swap_acc[k] + 1
          tmp <- reps[[k]]; reps[[k]] <- reps[[k + 1]]; reps[[k + 1]] <- tmp
          b <- reps[[k]]$beta; reps[[k]]$beta <- reps[[k + 1]]$beta; reps[[k + 1]]$beta <- b
          l <- ll[k]; ll[k] <- ll[k + 1]; ll[k + 1] <- l
        }
        if (it < mc$adapt) ls[k] <- ls[k] + (0.6 / sqrt(1 + it / 10)) * ((if (ok) 1 else 0) - 0.25)
      }
      if (it < mc$adapt) {
        betas <- make_ladder(ls)
        for (k in seq_along(reps)) reps[[k]]$beta <- betas[k]
      }
    }
    hist[[it + 1]] <- record_state(reps[[1]], X)
    if (proc.time()[["elapsed"]] - t_ck > checkpoint_sec) {
      save_ck()
      t_ck <- proc.time()[["elapsed"]]
    }
  }
  save_ck()
  invisible(fc)
}

#' Run all the chains of the given models in parallel (one chain per core; mclapply forks, so on Windows
#' use cores = 1 or run the chains in separate R sessions).
run_application <- function(out_dir = "results_application", models = APP_MODELS, mc = APP_DEFAULTS,
                            cores = parallel::detectCores()) {
  tasks <- expand.grid(chain = seq_len(mc$chains), model = models, stringsAsFactors = FALSE)
  res <- parallel::mclapply(seq_len(nrow(tasks)), function(i) {
    tryCatch({ run_app_chain(tasks$model[i], tasks$chain[i], out_dir, mc); "done" },
             error = function(e) conditionMessage(e))
  }, mc.cores = cores, mc.preschedule = FALSE)
  data.frame(tasks, status = unlist(res))
}

# ---- summaries ---------------------------------------------------------------------------------------------
#' The post-burn-in history of every chain of a model (a list of lists of recorded sweeps).
load_app_chains <- function(out_dir, model, burn) {
  files <- list.files(file.path(out_dir, model), pattern = "^chain_[0-9]+\\.rds$", full.names = TRUE)
  out <- list()
  for (f in sort(files)) {
    ck <- readRDS(f)
    if (length(ck$hist) >= burn + 4) out[[length(out) + 1]] <- list(info = ck$info, hist = ck$hist[-seq_len(burn)],
                                                                 sweeps = length(ck$hist))
  }
  out
}

#' Posterior summaries of a model (Section 6, Table 7 and Figure 3).
summarize_app_model <- function(out_dir, model, burn = APP_DEFAULTS$burn) {
  chains <- load_app_chains(out_dir, model, burn)
  if (length(chains) == 0) return(NULL)
  n <- min(vapply(chains, function(ch) length(ch$hist), 0))
  H <- lapply(chains, function(ch) ch$hist[seq_len(n)])
  field <- function(h, nm) t(vapply(h, function(x) as.numeric(x[[nm]]), numeric(length(h[[1]][[nm]]))))
  C <- lapply(H, field, "c")                                       # n x N partitions, per chain
  co_chain <- lapply(C, cocluster)
  allC <- do.call(rbind, C)
  K <- t(vapply(C, function(cc) apply(cc, 1, max), numeric(n)))     # chains x draws
  ll <- t(vapply(H, function(h) vapply(h, function(x) x$ll, 0), numeric(n)))
  trO <- t(vapply(H, function(h) vapply(h, function(x) x$trOm, 0), numeric(n)))
  pool <- unlist(H, recursive = FALSE)
  Mw <- t(vapply(pool, function(x) as.numeric(x$m), numeric(length(pool[[1]]$m))))
  Sh <- t(vapply(pool, function(x) x$share, numeric(length(pool[[1]]$share))))
  Aw <- t(vapply(pool, function(x) x$a, numeric(length(pool[[1]]$a))))
  Bw <- t(vapply(pool, function(x) x$b, numeric(length(pool[[1]]$b))))
  diffs <- 0
  if (length(co_chain) > 1) for (i in 1:(length(co_chain) - 1)) for (j in (i + 1):length(co_chain))
    diffs <- max(diffs, abs(co_chain[[i]] - co_chain[[j]]))
  res <- list(model = model, n_chains = length(H), draws_per_chain = n, burn = burn,
              sweeps = vapply(chains, function(ch) ch$sweeps, 0),
              starts = vapply(chains, function(ch) ch$info$start, ""),
              hours = vapply(chains, function(ch) ch$info$seconds / 3600, 0),
              betas = lapply(chains, function(ch) ch$info$betas),
              swap_rate = lapply(chains, function(ch) ch$info$swap_acc / pmax(ch$info$swap_try, 1)),
              P_K = table(K) / length(K),
              rhat = if (length(H) > 1) c(K = split_rhat(K), loglik = split_rhat(ll), trOmega = split_rhat(trO)) else NULL,
              max_cocluster_diff = diffs, cocluster = cocluster(allC), partitions = allC,
              weeks = data.frame(week = seq_len(ncol(Mw)), P_m1 = colMeans(Mw == 1), E_m = colMeans(Mw),
                                 E_a = colMeans(Aw), E_b = colMeans(Bw), E_share = colMeans(Sh)),
              lam_post_mean = colMeans(t(vapply(pool, function(x) x$lam, numeric(length(pool[[1]]$lam))))))
  if (startsWith(model, "hmm")) {
    kap <- vapply(pool, function(x) x$kappa, 0)
    res$P_kappa <- vapply(KAPPAS, function(k) mean(kap == k), 0)
    res$P_kappa_ge5 <- mean(kap >= 5)
  }
  res
}

#' Summaries of the six models (a named list), printed.
summarize_application <- function(out_dir = "results_application", burn = APP_DEFAULTS$burn) {
  out <- list()
  for (model in APP_MODELS) {
    r <- summarize_app_model(out_dir, model, burn)
    if (is.null(r)) { cat(model, ": no chain with more than", burn, "sweeps\n"); next }
    out[[model]] <- r
    cat(sprintf("\n=== %s: %d chains (%s), %d draws per chain after %d burn-in; %.1f h per chain\n", model,
                r$n_chains, paste(r$starts, collapse = ", "), r$draws_per_chain, burn, mean(r$hours)))
    cat("  P(K+):", paste(sprintf("%s: %.3f", names(r$P_K), r$P_K), collapse = ", "), "\n")
    if (!is.null(r$rhat))
      cat(sprintf("  split R-hat: K+ %.3f, log-likelihood %.3f, tr(Omega) %.3f; max co-clustering difference %.2f\n",
                  r$rhat["K"], r$rhat["loglik"], r$rhat["trOmega"], r$max_cocluster_diff))
    cat("  swap acceptance rates:", paste(sapply(r$swap_rate, function(s) paste(round(s, 2), collapse = "/")), collapse = "; "),
        "; beta_4:", paste(sapply(r$betas, function(b) round(tail(b, 1), 2)), collapse = ", "), "\n")
    if (!is.null(r$P_kappa)) cat("  P(kappa):", paste(sprintf("%g: %.2f", KAPPAS, r$P_kappa), collapse = ", "), "\n")
    print(round(r$weeks, 2), row.names = FALSE)
  }
  for (alloc in c("mixture", "hmm")) {
    ms <- intersect(paste(alloc, APP_GRAPHS, sep = "_"), names(out))
    if (length(ms) > 1) for (i in 1:(length(ms) - 1)) for (j in (i + 1):length(ms)) {
      A <- out[[ms[i]]]$cocluster; B <- out[[ms[j]]]$cocluster
      cat(sprintf("%s vs %s: mean |difference of co-clustering| %.2f\n", ms[i], ms[j], mean(abs(A - B)[upper.tri(A)])))
    }
  }
  invisible(out)
}

#' The two posterior modes under G_crime (Section 6): for every chain, the fraction of draws with weeks 3 and 5
#' in the same component (mode A) and the number of switches between the modes.
crime_modes <- function(out_dir = "results_application", burn = APP_DEFAULTS$burn) {
  rows <- list()
  for (model in c("mixture_crime", "hmm_crime")) {
    for (ch in load_app_chains(out_dir, model, burn)) {
      cc <- t(vapply(ch$hist, function(x) as.numeric(x$c), numeric(length(ch$hist[[1]]$c))))
      A <- cc[, 3] == cc[, 5]
      rows[[length(rows) + 1]] <- data.frame(model = model, chain = ch$info$chain, start = ch$info$start,
                                             draws = length(A), P_modeA = mean(A), switches = sum(abs(diff(A))))
    }
  }
  do.call(rbind, rows)
}

#' LaTeX tabular of Table 7 (summaries of the six fits).
table_application <- function(res) {
  L <- c("\\begin{tabular}{llcccc}", "\\toprule",
         "Graph & Model & $\\Pr(K_+\\ |\\ \\mathcal{D})$ & $\\Pr(m_{c_w} = 1\\ |\\ \\mathcal{D})$ & Structured share & $\\Pr(\\kappa \\geq 5\\ |\\ \\mathcal{D})$\\\\",
         "\\midrule")
  for (gi in seq_along(APP_GRAPHS)) {
    g <- APP_GRAPHS[gi]
    for (alloc in c("mixture", "hmm")) {
      r <- res[[paste(alloc, g, sep = "_")]]
      name <- if (alloc == "mixture") sprintf("$G_{\\text{%s}}$", g) else ""
      lab <- if (alloc == "mixture") "mixture" else "HMM"
      if (is.null(r)) { L <- c(L, sprintf("%s & %s & -- & -- & -- & --\\\\", name, lab)); next }
      pk <- sort(r$P_K, decreasing = TRUE)
      pk <- paste(sprintf("%s: %.2f", names(pk)[pk >= 0.05], pk[pk >= 0.05]), collapse = ", ")
      kap <- if (!is.null(r$P_kappa_ge5)) sprintf("%.2f", r$P_kappa_ge5) else "--"
      L <- c(L, sprintf("%s & %s & %s & %.2f--%.2f & %.2f--%.2f & %s\\\\", name, lab, pk, min(r$weeks$P_m1),
                        max(r$weeks$P_m1), min(r$weeks$E_share), max(r$weeks$E_share), kap))
    }
    if (gi < length(APP_GRAPHS)) L <- c(L, "\\addlinespace")
  }
  paste(c(L, "\\bottomrule", "\\end{tabular}"), collapse = "\n")
}
