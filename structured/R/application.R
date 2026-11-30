# application.R -- the analysis of the human activity overlap data (Section 6 of the manuscript).
#
# Six models: the mixture and the hidden Markov model with a shared Omega on each of the graphs G_crime,
# G_youth and G_earn (Section 6.1), fitted with the samplers of Sections S4.2 and S5 of the Supplementary
# Material. Each model is fitted with 4 chains of 5,500 sweeps, of which the first 500 are discarded, each
# chain running 4 tempered replicas (parallel tempering): replica k targets prior x likelihood^beta_k, beta_1 = 1.
# After every sweep, swaps of adjacent replicas are proposed (even pairs after even sweeps, odd pairs after odd
# sweeps) and accepted with probability min{1, exp((beta_k - beta_{k+1})(l_{k+1} - l_k))}, l the
# complete-data log-likelihood. During the burn-in (the first `adapt` = 500 sweeps) the spacings of the ladder
# and the proposal scales are adapted, the ladder towards a swap acceptance rate of 0.25; afterwards they are
# fixed. Only the replica with beta = 1 is recorded.
#
# Chains: 1 all the weeks in one component; 2 every week in its own component; 3, 4 random partitions
# (number of components uniform on {1, ..., 11}, weeks allocated uniformly). Every replica starts from a
# draw of Omega from its prior, M = 0 and the diagonals at their conditional means. After the burn-in, the
# draw of Omega is recorded at every sweep for the tests of Section 6.2 (ci_tests.R).
#
# analyze_application() produces, from the finished chains: the numbers of Sections 6.1 and 6.2 (convergence
# statistics, effective sample sizes, posterior summaries, point estimates of the partitions), Table 6,
# Figures 2 and 3, the two modes under G_crime, Table 7 and the numbers around it, Table S2 and the check of
# the condition of Proposition 4.2.

APP_GRAPHS <- c("crime", "youth", "earn")
APP_MODELS <- as.vector(outer(c("mixture", "hmm"), APP_GRAPHS, paste, sep = "_"))
APP_DEFAULTS <- list(chains = 4, temps = 4, sweeps = 5500, burn = 500, adapt = 500, t_ratio = 1.1,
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

#' The summaries of the cold replica recorded after every sweep; with keep_omega, also the draw of Omega
#' (its upper triangle, diagonal included), used by the tests of Section 6.2.
record_state <- function(st, Xobs, keep_omega = FALSE) {
  sp <- spec_omega(st$Omega)
  th <- st$theta[st$c]                                   # the link of the component of every week
  list(c = st$c,
       a = vapply(th, function(t) t$a, 0), b = vapply(th, function(t) t$b, 0),
       m = vapply(th, function(t) t$m, 0L),
       share = vapply(th, structured_share, 0, lam = sp$values),
       sumUps = vapply(th, function(t) sum_elements(sp$vectors, t$a + t$b * sp$values^t$m), 0),
       sumOm = sum_elements(sp$vectors, sp$values), kappa = st$kappa,
       ll = observed_loglik(st, Xobs), cll = complete_loglik(st), trOm = sum(diag(st$Omega)), lam = sp$values,
       Om = if (keep_omega) st$Omega[upper.tri(st$Omega, diag = TRUE)] else NULL)
}

#' Run (or resume) chain `chain` of `model` ("mixture_crime", ..., "hmm_earn") and keep a checkpoint in
#' out_dir/<model>/chain_<chain>.rds, written every `checkpoint_sec` seconds and at the end. A finished chain
#' is extended if mc$sweeps is larger than its length. The checkpoint also keeps the counters of the exact link
#' draw and of the mode search for m(S) since the start of the chain (info$link_stats, info$mode_stats; see
#' sampler_stats() and application_progress()).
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
  sampler_stats(reset = TRUE)                     # counters of the exact link draw and of the mode search for m(S)
  base_stats <- NULL                              # the counters of the earlier runs of a resumed chain
  if (file.exists(fc)) {
    ck <- readRDS(fc)
    if (length(ck$hist) >= mc$sweeps) return(invisible(fc))
    reps <- ck$replicas; hist <- ck$hist; info <- ck$info
    if (!is.null(info$link_stats)) base_stats <- list(link_stats = info$link_stats, mode_stats = info$mode_stats)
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
    cnt <- add_sampler_stats(base_stats, sampler_stats())
    info$link_draw <<- "rejection"
    info$link_stats <<- cnt$link_stats
    info$mode_stats <<- cnt$mode_stats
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
    hist[[it + 1]] <- record_state(reps[[1]], X, keep_omega = it >= mc$burn)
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
    if (length(ck$hist) >= burn + 4) out[[length(out) + 1]] <- list(info = ck$info,
                                                                 hist = ck$hist[seq_along(ck$hist) > burn],
                                                                 sweeps = length(ck$hist))
  }
  out
}

#' Posterior summaries of a model (Sections 6.1 and 6.2, Table 6 and Figure 3).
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
  co_all <- cocluster(allC)
  ess_sum <- function(M) sum(apply(M, 1, ess_geyer), na.rm = TRUE)      # effective sample size summed over chains
  N <- ncol(allC)
  ess_co <- unlist(lapply(combn(N, 2, simplify = FALSE), function(pr) {  # co-clustering indicators 1{c_w = c_w'}
    ind <- vapply(C, function(cc) as.numeric(cc[, pr[1]] == cc[, pr[2]]), numeric(n))   # draws x chains
    if (mean(ind) > 0 && mean(ind) < 1) sum(apply(ind, 2, ess_geyer), na.rm = TRUE) else NULL
  }))
  Sh_chain <- lapply(H, field, "share")                                # n x N structured shares, per chain
  ess_sh <- vapply(seq_len(N), function(w) sum(vapply(Sh_chain, function(S) ess_geyer(S[, w]), 0), na.rm = TRUE), 0)
  allC_full <- do.call(rbind, lapply(chains, function(ch) field(ch$hist, "c")))   # all the draws, as in Figure 3
  res <- list(model = model, n_chains = length(H), draws_per_chain = n, burn = burn,
              sweeps = vapply(chains, function(ch) ch$sweeps, 0),
              starts = vapply(chains, function(ch) ch$info$start, ""),
              hours = vapply(chains, function(ch) ch$info$seconds / 3600, 0),
              betas = lapply(chains, function(ch) ch$info$betas),
              swap_rate = lapply(chains, function(ch) ch$info$swap_acc / pmax(ch$info$swap_try, 1)),
              P_K = table(K) / length(K),
              rhat = if (length(H) > 1) c(K = split_rhat(K), loglik = split_rhat(ll), trOmega = split_rhat(trO)) else NULL,
              ess = c(K = ess_sum(K), loglik = ess_sum(ll), trOmega = ess_sum(trO),
                      cocluster_min = if (length(ess_co)) min(ess_co) else NA,
                      cocluster_median = if (length(ess_co)) median(ess_co) else NA,
                      share_min = min(ess_sh), share_median = median(ess_sh)),
              max_cocluster_diff = diffs, cocluster = co_all, partitions = allC,
              estimate = canon(binder_estimate(allC_full)),
              weeks = data.frame(week = seq_len(ncol(Mw)), P_m1 = colMeans(Mw == 1), P_m_ge3 = colMeans(Mw >= 3),
                                 E_m = colMeans(Mw), E_a = colMeans(Aw), E_b = colMeans(Bw), E_share = colMeans(Sh)),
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
    cat(sprintf(paste0("  effective sample sizes summed over the chains (%d draws): K+ %.0f, log-likelihood %.0f, ",
                       "tr(Omega) %.0f; co-clustering indicators min %.0f, median %.0f; structured shares min %.0f, median %.0f\n"),
                r$n_chains * r$draws_per_chain, r$ess["K"], r$ess["loglik"], r$ess["trOmega"], r$ess["cocluster_min"],
                r$ess["cocluster_median"], r$ess["share_min"], r$ess["share_median"]))
    blocks <- split(seq_along(r$estimate), r$estimate)
    cat("  point estimate of the partition:", paste(vapply(blocks, function(b) paste0("{", paste(b, collapse = ", "), "}"), ""),
                                                   collapse = ", "), "\n")
    cat(sprintf("  P(m = 1) over the weeks %.2f-%.2f; P(m >= 3) averaged over the weeks %.3f\n", min(r$weeks$P_m1),
                max(r$weeks$P_m1), mean(r$weeks$P_m_ge3)))
    if (ncol(r$partitions) >= 5)
      cat(sprintf("  P(weeks 3 and 5 in the same component) %.2f\n", mean(r$partitions[, 3] == r$partitions[, 5])))
    cat("  swap acceptance rates:", paste(sapply(r$swap_rate, function(s) paste(round(s, 2), collapse = "/")), collapse = "; "),
        "; beta_4:", paste(sapply(r$betas, function(b) round(tail(b, 1), 2)), collapse = ", "), "\n")
    if (!is.null(r$P_kappa)) cat("  P(kappa):", paste(sprintf("%g: %.2f", KAPPAS, r$P_kappa), collapse = ", "), "\n")
    print(round(r$weeks, 2), row.names = FALSE)
  }
  for (g in APP_GRAPHS) {
    ms <- paste(c("mixture", "hmm"), g, sep = "_")
    if (all(ms %in% names(out)))
      cat(sprintf("G_%s: the mixture and the HMM give %s point estimate of the partition\n", g,
                  if (identical(out[[ms[1]]]$estimate, out[[ms[2]]]$estimate)) "the same" else "different"))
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

#' LaTeX tabular of Table 6 (summaries of the six fitted models): posterior of K+ (values with probability at
#' least 0.05), range over the weeks of the posterior probability of order 1, and, for the HMM, posterior
#' probability of a sticky transition prior.
table_application <- function(res) {
  L <- c("\\begin{tabular}{llccc}", "\\toprule",
         "Graph & Model & $\\Pr(K_+\\ |\\ \\mathcal{D})$ & $\\Pr(m_{c_w} = 1\\ |\\ \\mathcal{D})$ & $\\Pr(\\kappa \\geq 5\\ |\\ \\mathcal{D})$\\\\",
         "\\midrule")
  for (gi in seq_along(APP_GRAPHS)) {
    g <- APP_GRAPHS[gi]
    for (alloc in c("mixture", "hmm")) {
      r <- res[[paste(alloc, g, sep = "_")]]
      name <- if (alloc == "mixture") sprintf("$G_{\\text{%s}}$", g) else ""
      lab <- if (alloc == "mixture") "mixture" else "HMM"
      if (is.null(r)) { L <- c(L, sprintf("%s & %s & -- & -- & --\\\\", name, lab)); next }
      pk <- sort(r$P_K, decreasing = TRUE)
      pk <- paste(sprintf("%s: %.2f", names(pk)[pk >= 0.05], pk[pk >= 0.05]), collapse = ", ")
      kap <- if (!is.null(r$P_kappa_ge5)) sprintf("%.2f", r$P_kappa_ge5) else "--"
      L <- c(L, sprintf("%s & %s & %s & %.2f--%.2f & %s\\\\", name, lab, pk, min(r$weeks$P_m1),
                        max(r$weeks$P_m1), kap))
    }
    if (gi < length(APP_GRAPHS)) L <- c(L, "\\addlinespace")
  }
  paste(c(L, "\\bottomrule", "\\end{tabular}"), collapse = "\n")
}

# ---- progress and health of the chains --------------------------------------------------------------------
#' Progress and health of the chains of Section 6, while they run or after, from their checkpoints (the R
#' version of analysis/check_application_progress.py): for every chain, the sweeps done, the hours so far, the
#' seconds per sweep and the hours left at that rate, the acceptance rate and the bound exceedances of the exact
#' draw of the links, the share of the orders whose mode search for m(S) needed the fallback search, the swap
#' acceptance rates of the adjacent pairs of tempered replicas and the number of components of the cold replica
#' over the last 200 sweeps; then the same counters over all the chains (Section S4.2), and flags for chains with
#' more than 10 bound exceedances and for pairs of replicas that almost never swap.
application_progress <- function(out_dir = "results_application", sweeps = APP_DEFAULTS$sweeps) {
  rows <- list()
  runs <- list()
  flags <- character(0)
  for (model in APP_MODELS) {
    files <- sort(list.files(file.path(out_dir, model), pattern = "^chain_[0-9]+\\.rds$", full.names = TRUE))
    for (f in files) {
      ck <- tryCatch(readRDS(f), error = function(e) NULL)
      if (is.null(ck)) { cat(f, ": not readable now (a checkpoint being written?); try again\n"); next }
      info <- ck$info
      n <- length(ck$hist)
      chain <- as.integer(sub("^chain_([0-9]+)\\.rds$", "\\1", basename(f)))
      sec <- if (is.null(info$seconds)) 0 else info$seconds
      sps <- if (n > 0) sec / n else NA_real_
      ls <- info$link_stats
      ms <- info$mode_stats
      sw <- info$swap_acc / pmax(info$swap_try, 1)
      K <- if (n > 0) vapply(utils::tail(ck$hist, 200), function(h) max(h$c), 0) else 0
      rows[[length(rows) + 1]] <- data.frame(
        model = model, chain = chain, sweeps = n, hours = round(sec / 3600, 1), s_per_sweep = round(sps, 1),
        hours_left = round(max(sweeps - n, 0) * sps / 3600, 1),
        link_acc = if (is.null(ls)) NA_real_ else round(ls$accepted / max(ls$proposals, 1), 3),
        exceed = if (is.null(ls)) NA_real_ else ls$exceed,
        mode_fallback_pct = if (is.null(ms)) NA_real_ else round(100 * ms$fallback / max(ms$orders, 1), 3),
        swap_acc = paste(sprintf("%.2f", sw), collapse = " "),
        K_last_200 = sprintf("%d-%d (%.1f)", as.integer(min(K)), as.integer(max(K)), mean(K)),
        stringsAsFactors = FALSE)
      runs[[length(runs) + 1]] <- info
      if (!is.null(ls) && ls$exceed > 10)
        flags <- c(flags, sprintf("%s chain %d: %.0f bound exceedances in the link draw (largest excess %.3g)",
                                  model, chain, ls$exceed, ls$max_excess))
      if (n > 100 && length(sw) > 0 && min(sw) < 0.02)
        flags <- c(flags, sprintf("%s chain %d: a pair of tempered replicas almost never swaps (%.3f)", model, chain,
                                  min(sw)))
    }
  }
  if (length(rows) == 0) stop("no checkpoints in ", out_dir)
  tab <- do.call(rbind, rows)
  print(tab, row.names = FALSE)
  left <- max(tab$hours_left, na.rm = TRUE)
  if (is.finite(left)) cat(sprintf("\nlongest remaining chain: about %.0f hours (%.1f days) at the current rates\n",
                                   left, left / 24))
  cat("all chains: ", format_sampler_stats(runs), "\n", sep = "")
  cat(if (length(flags) > 0) paste("FLAG:", flags, collapse = "\n") else "no flags", "\n")
  invisible(tab)
}

# ---- everything from the finished chains -------------------------------------------------------------------
#' The results of Section 6 and of Section S6 of the Supplementary Material from the chains in out_dir:
#' the health of the chains (application_progress()), the summaries of Sections 6.1 and 6.2 (printed), Table 6
#' (tables/table6.tex), the two modes under G_crime, Figures 2 and 3, Table 7 and the numbers around it (tables/table7.tex, tables/ci_tests_summary.txt),
#' Table S2 (tables/tableS2.tex, tables/ci_observed_summary.txt) and the check of the condition of
#' Proposition 4.2 (tables/offdiag_condition.txt). The intermediate results of the tests are saved in
#' out_dir/tables and reused.
analyze_application <- function(out_dir = "results_application", burn = APP_DEFAULTS$burn, cores = 1,
                                thin_tests = 2, thin_observed = 6, eps = CI_EPS) {
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  ok <- vapply(APP_MODELS, function(m) length(load_app_chains(out_dir, m, burn)) > 0, TRUE)
  if (!all(ok)) stop("no chain with more than burn + 4 = ", burn + 4, " sweeps for ", paste(APP_MODELS[!ok], collapse = ", "),
                     "; run the chains longer, or pass a smaller burn-in")
  cat("Progress and health of the chains (exact link draw, mode search for m(S), tempering; Section S4.2)\n")
  application_progress(out_dir)
  res <- summarize_application(out_dir, burn = burn)
  tab <- table_application(res)
  cat("\n% Table 6\n", tab, "\n")
  writeLines(tab, file.path(out_dir, "tables", "table6.tex"))
  cat("\nThe two modes under G_crime (weeks 3 and 5 in the same component or not):\n")
  print(crime_modes(out_dir, burn = burn))
  figure_convergence(out_dir, file.path(out_dir, "fig_convergence_application.pdf"), burn = burn)
  figure_cocluster(out_dir, file.path(out_dir, "fig_cocluster_fixed.pdf"), burn = burn)
  cat("\nTable 7 and Section 6.2\n")
  ci_tests(out_dir, burn = burn, thin = thin_tests, eps = eps, cores = cores)
  cat("\nTable S2 (Section S6 of the Supplementary Material)\n")
  ci_observed_tests(out_dir, burn = burn, thin = thin_observed, eps = eps, cores = cores)
  cat("\nThe condition of Proposition 4.2 (Section 4.2)\n")
  offdiag_identification_check(out_dir, burn = burn)
  invisible(res)
}
