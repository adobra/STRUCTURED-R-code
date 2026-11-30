# simulations.R -- the simulation study of Section 5 of the manuscript.
#
# Tables 1-3 (single component, Sections 5.2-5.4, run_tables123): 20 settings (truth3_*, size3_*, graph3_*) with the true
#   parameters of inst/extdata/settings_tables123.R; 50 replications per setting; in every replication the
#   N matrices are drawn from SN(M, Omega, Upsilon), their diagonals deleted, and every method is fitted to
#   the same data with 2,000 burn-in sweeps and 4,000 kept sweeps. Reported: the relative error of the
#   posterior mean of P (Eq. (17)) and P(m = m0 | D) for STRUCTURED-RO.
# Tables 4-5 (mixture and hidden Markov model, Sections 5.5-5.6, run_mixhmm): p = 10, four components with links
#   (0.5, 0.25, 1), (2, 1, 2), (0, 0.25, 4), (0.5, 4, 7) sharing Omega and M; 20 replications per setting;
#   chains of 2,000 sweeps (the second half used), from three starting points for the mixture (one component,
#   every observation in its own component, the true partition) and two for the HMM; summary45() prints the
#   numbers quoted in the text of Sections 5.5 and 5.6.
#
# Every task writes its own result file (RDS) and is skipped if the file exists, so a run can be stopped
# and restarted. The tasks run in parallel with parallel::mclapply.

# ---- Tables 1-3 -----------------------------------------------------------------------------------------------
simulate_setting <- function(s, rep) {
  set.seed(seed_of("data", s$id, rep))
  X <- simulate_sn(s$Omega, s$Ups, s$N, M = s$M)
  for (w in seq_len(s$N)) diag(X[, , w]) <- 0           # the diagonal is not observed
  X
}

#' One task of Tables 1-3: setting s, method, replication rep. Returns (and saves) the summaries.
run_single_task <- function(s, method, rep, out_dir, mcmc = list(n_burn = 2000, n_save = 4000, thin = 4)) {
  f <- file.path(out_dir, s$study, s$id, method, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(readRDS(f))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  X <- simulate_setting(s, rep)
  set.seed(seed_of("mcmc", s$id, method, rep))
  fit <- run_single(method, X, s$adj, s$adj_ups, m_fixed = if (method == "FIXED") s$m_true else NULL,
                    n_burn = mcmc$n_burn, n_save = mcmc$n_save, thin = mcmc$thin)
  ix <- vecp_index(s$p)
  Pt <- poff_from_q(q_matrix(s$Omega, s$Ups), ix)
  res <- list(setting = s$id, study = s$study, method = method, rep = rep, seconds = fit$seconds,
              rel_Poff = sqrt(sum((fit$Poff - Pt)^2)) / sqrt(sum(Pt^2)))
  if (method %in% c("RO", "FIXED")) {
    res$P_m_true <- if (is.na(s$m_true)) NA else mean(fit$traces$m == s$m_true)
    res$m_post <- table(fit$traces$m) / length(fit$traces$m)
    res$a_mean <- mean(fit$traces$a)
    res$b_mean <- mean(fit$traces$b)
  }
  save_atomic(res, f)
  res
}

#' Run Tables 1-3: all the settings of `studies` (truth3, size3, graph3) and their methods, `reps` replications.
run_tables123 <- function(out_dir = "results_tables123", studies = c("truth3", "size3", "graph3"), reps = 50,
                          cores = parallel::detectCores(), mcmc = list(n_burn = 2000, n_save = 4000, thin = 4)) {
  sets <- Filter(function(s) s$study %in% studies, load_settings_tables123())
  tasks <- list()
  for (s in sets) for (m in s$methods) for (r in seq_len(reps) - 1) tasks[[length(tasks) + 1]] <- list(s = s, m = m, r = r)
  cost <- vapply(tasks, function(t) t$s$p^3 * (t$s$N + 10), 0)       # largest tasks first
  tasks <- tasks[order(-cost)]
  status <- parallel::mclapply(tasks, function(t) {
    tryCatch({ run_single_task(t$s, t$m, t$r, out_dir, mcmc); "done" }, error = function(e) conditionMessage(e))
  }, mc.cores = cores, mc.preschedule = FALSE)
  table(unlist(status))
}

load_single_results <- function(out_dir, study, setting, method) {
  files <- list.files(file.path(out_dir, study, setting, method), pattern = "\\.rds$", full.names = TRUE)
  lapply(files, readRDS)
}

METHOD_LABELS <- c(RO = "\\texttt{STRUCTURED-RO}", FIXED = "\\texttt{FIXED} (oracle)", FP = "\\texttt{STRUCTURED-FP}",
                   SNIND = "\\texttt{SN-IND}", MVGGM = "\\texttt{MVGGM}")
METHODS_COMPARED <- c("RO", "FP", "SNIND", "MVGGM")

cell_err <- function(rs, best = NULL) {
  v <- vapply(rs, function(r) r$rel_Poff, 0)
  v <- v[is.finite(v)]
  if (length(v) == 0) return("--")
  s <- mean_se(v)
  if (!is.null(best) && abs(mean(v) - best) < 1e-12) paste0("\\textbf{", s, "}") else s
}
mean_err <- function(rs) {
  v <- vapply(rs, function(r) r$rel_Poff, 0)
  v <- v[is.finite(v)]
  if (length(v)) mean(v) else NA
}
cell_pm <- function(rs) {
  v <- unlist(lapply(rs, function(r) r$P_m_true))
  v <- v[!is.na(v)]
  if (length(v)) sprintf("%.2f", mean(v)) else "--"
}

#' LaTeX tabulars of Tables 1, 2 and 3 from the results in out_dir.
tables123 <- function(out_dir = "results_tables123") {
  truths <- c("U=O" = "$\\bfOmega$", "U=O2" = "$\\bfOmega^2$", "U=O3" = "$\\bfOmega^3$",
              "U=0.5O+0.5O2" = "$\\tfrac12\\bfOmega+\\tfrac12\\bfOmega^2$", "U-unlinked" = "unlinked $\\bfUpsilon$")
  meths <- c("RO", "FIXED", "FP", "SNIND", "MVGGM")
  d <- list()
  for (t in names(truths)) for (m in meths) d[[paste(t, m)]] <- load_single_results(out_dir, "truth3", paste0("truth3_", t), m)
  L <- c("\\begin{tabular}{lccccc}", "\\toprule", " & \\multicolumn{5}{c}{Data-generating $\\bfUpsilon$}\\\\",
         "\\cmidrule{2-6}", paste0("Model & ", paste(truths, collapse = " & "), "\\\\"), "\\midrule")
  for (m in meths) {
    row <- METHOD_LABELS[[m]]
    for (t in names(truths)) {
      best <- min(vapply(METHODS_COMPARED, function(mm) mean_err(d[[paste(t, mm)]]), 0), na.rm = TRUE)
      row <- c(row, if (length(d[[paste(t, m)]]) || m != "FIXED") cell_err(d[[paste(t, m)]], if (m == "FIXED") NULL else best) else "--")
    }
    L <- c(L, paste0(paste(row, collapse = " & "), "\\\\"))
  }
  pm <- vapply(seq_along(truths), function(i) if (i <= 3) cell_pm(d[[paste(names(truths)[i], "RO")]]) else "--", "")
  L <- c(L, "\\midrule", paste0("$\\Pr(m = m_0\\ |\\ \\mathcal{D})$, \\texttt{STRUCTURED-RO} & ", paste(pm, collapse = " & "), "\\\\"),
         "\\bottomrule", "\\end{tabular}")
  t1 <- paste(L, collapse = "\n")

  L <- c("\\begin{tabular}{rrccccc}", "\\toprule",
         paste0("$p$ & $N$ & ", paste(METHOD_LABELS[METHODS_COMPARED], collapse = " & "), " & $\\Pr(m=2\\ |\\ \\mathcal{D})$\\\\"), "\\midrule")
  for (p in c(4, 6, 8, 10)) {
    for (N in c(10, 20, 50)) {
      dd <- lapply(METHODS_COMPARED, function(m) load_single_results(out_dir, "size3", sprintf("size3_p%d_N%d", p, N), m))
      names(dd) <- METHODS_COMPARED
      best <- min(vapply(dd, mean_err, 0), na.rm = TRUE)
      L <- c(L, paste0(if (N == 10) p else "", " & ", N, " & ", paste(vapply(dd, cell_err, "", best = best), collapse = " & "),
                       " & ", cell_pm(dd$RO), "\\\\"))
    }
    if (p != 10) L <- c(L, "\\addlinespace")
  }
  t2 <- paste(c(L, "\\bottomrule", "\\end{tabular}"), collapse = "\n")

  graphs <- list(c("size3", "size3_p8_N20", "cycle"), c("graph3", "graph3_band", "band"),
                 c("graph3", "graph3_random", "random"), c("graph3", "graph3_hub", "hub"))
  L <- c("\\begin{tabular}{lccccc}", "\\toprule",
         paste0("Graph & ", paste(METHOD_LABELS[METHODS_COMPARED], collapse = " & "), " & $\\Pr(m=2\\ |\\ \\mathcal{D})$\\\\"), "\\midrule")
  for (g in graphs) {
    dd <- lapply(METHODS_COMPARED, function(m) load_single_results(out_dir, g[1], g[2], m))
    names(dd) <- METHODS_COMPARED
    best <- min(vapply(dd, mean_err, 0), na.rm = TRUE)
    L <- c(L, paste0(g[3], " & ", paste(vapply(dd, cell_err, "", best = best), collapse = " & "), " & ", cell_pm(dd$RO), "\\\\"))
  }
  t3 <- paste(c(L, "\\bottomrule", "\\end{tabular}"), collapse = "\n")
  list(table1 = t1, table2 = t2, table3 = t3)
}

# ---- Tables 4-5 -----------------------------------------------------------------------------------------------
MIXHMM_SETTINGS <- list(
  mixture_n5 = list(kind = "mixture", n_c = 5, starts = c("one", "singletons", "truth")),
  mixture_n10 = list(kind = "mixture", n_c = 10, starts = c("one", "singletons", "truth")),
  mixture_n20 = list(kind = "mixture", n_c = 20, starts = c("one", "singletons", "truth")),
  hmm_N20 = list(kind = "hmm", N = 20, starts = c("one", "singletons")),
  hmm_N40 = list(kind = "hmm", N = 40, starts = c("one", "singletons")))

#' A state sequence that stays in the same state with probability `stay` and otherwise moves to one of the
#' other K - 1 states uniformly; every state visited at least min_count times.
sticky_sequence <- function(N, stay, K = 4, min_count = 3) {
  repeat {
    s <- sample.int(K, 1)
    for (w in seq_len(N - 1)) {
      prev <- s[length(s)]
      s <- c(s, if (runif(1) < stay) prev else sample(setdiff(seq_len(K), prev), 1))
    }
    if (all(tabulate(s, K) >= min_count)) return(s)
  }
}

simulate_mixhmm <- function(sid, rep, design = load_design_mixhmm()) {
  s <- MIXHMM_SETTINGS[[sid]]
  set.seed(seed_of("mixhmm-data", sid, rep))
  truth <- if (s$kind == "mixture") rep(1:4, each = s$n_c) else sticky_sequence(s$N, design$stay)
  p <- design$p
  X <- array(0, c(p, p, length(truth)))
  for (w in seq_along(truth)) {
    lk <- design$links[[truth[w]]]
    X[, , w] <- simulate_sn(design$Omega, lk[["a"]] * diag(p) + lk[["b"]] * mat_power(design$Omega, lk[["m"]]), 1,
                            M = design$M)[, , 1]
    diag(X[, , w]) <- 0
  }
  list(X = X, truth = truth)
}

#' One chain of the mixture or HMM experiments; returns (and saves) the summaries over the second half.
run_mixhmm_task <- function(sid, rep, start, out_dir, sweeps = 2000, adapt = 500) {
  f <- file.path(out_dir, sid, sprintf("rep_%03d_%s.rds", rep, start))
  if (file.exists(f)) return(readRDS(f))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  design <- load_design_mixhmm()
  s <- MIXHMM_SETTINGS[[sid]]
  dat <- simulate_mixhmm(sid, rep, design)
  truth <- dat$truth
  N <- length(truth)
  set.seed(seed_of("mixhmm-chain", sid, rep, start))
  c0 <- switch(start, one = rep(1, N), singletons = seq_len(N), truth = truth)
  cfg <- collapsed_config(design$p, s$kind)
  t0 <- proc.time()[["elapsed"]]
  sampler_stats(reset = TRUE)                     # counters of the exact link draw and of the mode search for m(S)
  st <- init_collapsed(design$adj, dat$X, c0, cfg)
  hist <- vector("list", sweeps)
  for (it in 0:(sweeps - 1)) {
    sweep_collapsed(st, dat$X, it, adapt)
    th <- st$theta[st$c]
    hist[[it + 1]] <- list(K = max(st$c), ari = adjusted_rand(truth, st$c), c = st$c,
                           m = vapply(th, function(t) t$m, 0L), a = vapply(th, function(t) t$a, 0),
                           b = vapply(th, function(t) t$b, 0), kappa = st$kappa,
                           lam = eigen_sym(st$Omega)$values)
  }
  seconds <- proc.time()[["elapsed"]] - t0
  ss <- sampler_stats()
  tail <- hist[(sweeps %/% 2 + 1):sweeps]
  Ks <- vapply(tail, function(h) h$K, 0)
  cc <- t(vapply(tail, function(h) as.numeric(h$c), numeric(N)))
  Mw <- t(vapply(tail, function(h) as.numeric(h$m), numeric(N)))
  Aw <- t(vapply(tail, function(h) h$a, numeric(N)))
  Bw <- t(vapply(tail, function(h) h$b, numeric(N)))
  comps <- lapply(1:4, function(k) {
    lk <- design$links[[k]]
    idx <- truth == k
    list(link = lk, P_m_true = mean(Mw[, idx] == lk[["m"]]), mean_a = mean(Aw[, idx]), mean_b = mean(Bw[, idx]))
  })
  res <- list(setting = sid, rep = rep, start = start, kind = s$kind, N = N, seconds = seconds,
              sec_per_sweep = seconds / sweeps, link_draw = "rejection", link_stats = ss$link_stats,
              mode_stats = ss$mode_stats,
              P_K = table(Ks) / length(Ks), P_K4 = mean(Ks == 4), ari = mean(vapply(tail, function(h) h$ari, 0)),
              cocluster = cocluster(cc), components = comps,
              lam_post_mean = colMeans(t(vapply(tail, function(h) h$lam, numeric(design$p)))),
              first_sweep_K4 = which(vapply(hist, function(h) h$K, 0) == 4)[1] - 1)   # 0-based, as in Python
  if (s$kind == "hmm") {
    kap <- vapply(tail, function(h) h$kappa, 0)
    res$P_kappa_ge5 <- mean(kap >= 5)
  }
  save_atomic(res, f)
  res
}

#' Run Tables 4-5: `reps` replications of every setting and starting point.
run_mixhmm <- function(out_dir = "results_mixhmm", settings = names(MIXHMM_SETTINGS), reps = 20,
                       cores = parallel::detectCores(), sweeps = 2000, adapt = 500) {
  tasks <- list()
  for (sid in settings) for (r in seq_len(reps) - 1) for (st in MIXHMM_SETTINGS[[sid]]$starts)
    tasks[[length(tasks) + 1]] <- list(sid = sid, r = r, start = st)
  size <- vapply(tasks, function(t) { s <- MIXHMM_SETTINGS[[t$sid]]; if (is.null(s$N)) 4 * s$n_c else s$N }, 0)
  tasks <- tasks[order(-size)]
  status <- parallel::mclapply(tasks, function(t) {
    tryCatch({ run_mixhmm_task(t$sid, t$r, t$start, out_dir, sweeps, adapt); "done" },
             error = function(e) conditionMessage(e))
  }, mc.cores = cores, mc.preschedule = FALSE)
  table(unlist(status))
}

#' The results of a setting, one entry per replication: the summaries of its chains (one per starting point)
#' averaged, so that the standard errors are over independent replications.
mixhmm_by_rep <- function(out_dir, sid) {
  files <- list.files(file.path(out_dir, sid), pattern = "^rep_.*\\.rds$", full.names = TRUE)
  rs <- lapply(files, readRDS)
  reps <- vapply(rs, function(r) r$rep, 0)
  lapply(split(rs, reps), function(g) {
    out <- list(P_K4 = mean(vapply(g, function(r) r$P_K4, 0)), ari = mean(vapply(g, function(r) r$ari, 0)),
                P_m_true = vapply(1:4, function(k) mean(vapply(g, function(r) r$components[[k]]$P_m_true, 0)), 0))
    if (!is.null(g[[1]]$P_kappa_ge5)) out$P_kappa_ge5 <- mean(vapply(g, function(r) r$P_kappa_ge5, 0))
    out
  })
}

#' LaTeX tabulars of Tables 4 and 5.
tables45 <- function(out_dir = "results_mixhmm") {
  links <- c("$(0.5, 0.25, 1)$", "$(2, 1, 2)$", "$(0, 0.25, 4)$", "$(0.5, 4, 7)$")
  L <- c("\\begin{tabular}{rcccccc}", "\\toprule",
         " & & & \\multicolumn{4}{c}{$\\Pr(m_{c_w} = m_{l,0}\\ |\\ \\mathcal{D})$ for the observations of true component $l$}\\\\",
         "\\cmidrule{4-7}", paste0("$n_c$ & $\\Pr(K_+ = 4\\ |\\ \\mathcal{D})$ & ARI & ", paste(links, collapse = " & "), "\\\\"), "\\midrule")
  for (nc in c(5, 10, 20)) {
    rs <- mixhmm_by_rep(out_dir, sprintf("mixture_n%d", nc))
    pm <- vapply(1:4, function(k) mean_se(vapply(rs, function(r) r$P_m_true[k], 0), 2), "")
    L <- c(L, paste0(nc, " & ", mean_se(vapply(rs, function(r) r$P_K4, 0), 2), " & ",
                     mean_se(vapply(rs, function(r) r$ari, 0), 2), " & ", paste(pm, collapse = " & "), "\\\\"))
  }
  t4 <- paste(c(L, "\\bottomrule", "\\end{tabular}"), collapse = "\n")
  L <- c("\\begin{tabular}{rccc}", "\\toprule",
         "$N$ & $\\Pr(K_+ = 4\\ |\\ \\mathcal{D})$ & ARI & $\\Pr(\\kappa \\geq 5\\ |\\ \\mathcal{D})$\\\\", "\\midrule")
  for (N in c(20, 40)) {
    rs <- mixhmm_by_rep(out_dir, sprintf("hmm_N%d", N))
    L <- c(L, paste0(N, " & ", mean_se(vapply(rs, function(r) r$P_K4, 0), 2), " & ",
                     mean_se(vapply(rs, function(r) r$ari, 0), 2), " & ",
                     mean_se(vapply(rs, function(r) r$P_kappa_ge5, 0), 2), "\\\\"))
  }
  t5 <- paste(c(L, "\\bottomrule", "\\end{tabular}"), collapse = "\n")
  list(table4 = t4, table5 = t5)
}

#' The numbers quoted in the text of Sections 5.5 and 5.6, by setting: the mean ARI and the lowest ARI of a
#' single chain, the posterior mass of K+ on 4 and on 5 components, the largest number of sweeps a chain needed
#' to reach four components, the number of replications in which the co-clustering matrices of the chains from
#' different starting points differ by more than 0.2 (mixture) or 0.1 (HMM), the posterior probability of the
#' true order and the posterior means of (a, b) by true component, and P(kappa >= 5 | D) for the HMM; and, by
#' setting and over all the settings, the cost per sweep, the acceptance rate and the bound exceedances of the
#' exact draw of the links, and the share of the orders whose mode search for m(S) needed the fallback search
#' (Section S4.2 of the Supplementary Material).
summary45 <- function(out_dir = "results_mixhmm") {
  all_runs <- list()
  for (sid in names(MIXHMM_SETTINGS)) {
    files <- list.files(file.path(out_dir, sid), pattern = "^rep_.*\\.rds$", full.names = TRUE)
    if (length(files) == 0) next
    rs <- lapply(files, readRDS)
    s <- MIXHMM_SETTINGS[[sid]]
    ari <- vapply(rs, function(r) r$ari, 0)
    pk <- function(r, k) { v <- r$P_K[as.character(k)]; if (is.na(v)) 0 else as.numeric(v) }
    first <- vapply(rs, function(r) as.numeric(r$first_sweep_K4), 0)
    reps <- vapply(rs, function(r) r$rep, 0)
    thr <- if (s$kind == "mixture") 0.2 else 0.1
    diffs <- vapply(split(rs, reps), function(g) {
      if (length(g) < 2) return(NA_real_)
      d <- 0
      for (i in 1:(length(g) - 1)) for (j in (i + 1):length(g)) d <- max(d, abs(g[[i]]$cocluster - g[[j]]$cocluster))
      d
    }, 0)
    all_runs <- c(all_runs, rs)
    sps <- vapply(rs, function(r) if (is.null(r$sec_per_sweep)) NA_real_ else r$sec_per_sweep, 0)
    cat(sprintf("\n%s: %d chains, %d replications%s\n", sid, length(rs), length(unique(reps)),
                if (all(is.na(sps))) "" else
                  sprintf(", %.2f s per sweep (median over the chains)", median(sps, na.rm = TRUE))))
    cat("  ", format_sampler_stats(rs), "\n", sep = "")
    cat(sprintf("  ARI: mean %.3f, lowest of a single chain %.3f; P(K+ = 4) %.3f, P(K+ = 5) %.3f (means over the chains)\n",
                mean(ari), min(ari), mean(vapply(rs, pk, 0, k = 4)), mean(vapply(rs, pk, 0, k = 5))))
    cat(sprintf("  first sweep with four components: median %g, largest %g (%d chains never reached four)\n",
                median(first, na.rm = TRUE), max(first, na.rm = TRUE), sum(is.na(first))))
    cat(sprintf("  replications whose co-clustering matrices differ by more than %.1f between starting points: %d of %d\n",
                thr, sum(diffs > thr, na.rm = TRUE), sum(!is.na(diffs))))
    for (k in 1:4) {
      lk <- rs[[1]]$components[[k]]$link
      cat(sprintf("  true link (%g, %g, %g): P(m = m0) %.3f, posterior means of (a, b) (%.2f, %.2f)\n", lk[["a"]], lk[["b"]],
                  lk[["m"]], mean(vapply(rs, function(r) r$components[[k]]$P_m_true, 0)),
                  mean(vapply(rs, function(r) r$components[[k]]$mean_a, 0)),
                  mean(vapply(rs, function(r) r$components[[k]]$mean_b, 0))))
    }
    if (s$kind == "hmm") cat(sprintf("  P(kappa >= 5 | D) %.3f\n", mean(vapply(rs, function(r) r$P_kappa_ge5, 0))))
  }
  if (length(all_runs) > 0) cat("\nall settings: ", format_sampler_stats(all_runs), "\n", sep = "")
  invisible(NULL)
}
