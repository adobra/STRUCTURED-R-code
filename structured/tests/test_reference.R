# Tests of the package against reference values computed with the Python implementation of the paper
# (inst/testdata/reference_values.R, written by dev/make_reference_values.py), a check that the DLR sampler
# reproduces a Wishart law, checks of the functions of the tests of conditional independence (exact G-Wishart
# draws, partial correlations from Q and from the Schur complement P, the condition of Proposition 4.2), and
# short runs of every sampler. Run with R CMD check, or with
#   Rscript structured/tests/test_reference.R      (after installing the package)
library(structured)
source(system.file("testdata", "reference_values.R", package = "structured"))
ns <- asNamespace("structured")
f <- function(name) get(name, envir = ns)          # also the functions that are not exported

n_fail <- 0
check <- function(label, x, y, tol = 1e-8) {
  err <- max(abs(as.numeric(x) - as.numeric(y)) / pmax(1, abs(as.numeric(y))))
  ok <- length(x) == length(y) && is.finite(err) && err < tol
  cat(sprintf("  %s %-45s max relative difference %.2e\n", if (ok) "ok  " else "FAIL", label, err))
  if (!ok) n_fail <<- n_fail + 1
}

cat("deterministic functions against the Python implementation\n")
p <- nrow(ref$Omega)
ix <- f("vecp_index")(p)
check("q_matrix", f("q_matrix")(ref$Omega, ref$Ups), ref$Q)
check("poff_from_q", f("poff_from_q")(f("q_matrix")(ref$Omega, ref$Ups), ix), ref$Poff)
check("logdetQ_spectral", f("logdetQ_spectral")(ref$lam, ref$eta), ref$logdetQ)
e <- f("eigen_sym")(ref$Omega)
check("eigenvalues of Omega", e$values, ref$lam)
W <- f("rotated_sq")(ref$Xs, e$vectors)
check("spectral log-likelihood", f("spectral_ll")(e$values, W, 5, 0.7 + 1.3 * e$values^2), ref$ro_ll)
check("C spectral log-likelihood", .Call(ns$C_spectral_loglik, ref$Omega,
      list(f("spectral_group")(ref$Xs, c(0.7, 0, 1.3)))), ref$ro_ll)
check("chol_complete", f("chol_complete")(ref$Phi_in, ref$adj), ref$Phi_completed)
check("logdetQ_pair (SN-IND)", f("logdetQ_pair")(f("fixed_factor")(ref$Ups), ref$Omega), ref$logdetQ_pair)
check("alpha_from_theta", f("alpha_from_theta")(ref$theta), ref$alpha)
check("fp_log_jac", f("fp_log_jac")(ref$theta), ref$fp_log_jac)
gh <- f("gauss_hermite")(13)
check("Gauss-Hermite nodes", gh$x, ref$gh_x)
check("Gauss-Hermite weights", gh$w, ref$gh_w)
check("adjusted Rand index", f("adjusted_rand")(ref$ari_a, ref$ari_b), ref$ari)

cm <- new.env()
cm$type <- "RO"; cm$n <- 5; cm$lam <- e$values; cm$W <- W; cm$a <- 0.7; cm$b <- 1.3; cm$m <- 2L; cm$lam_b <- 1
for (m in c(1, 3)) {
  g <- f("ro_laplace")(cm, m, 0.8)
  check(sprintf("Laplace approximation, m' = %d", m), c(g$mu, g$s), ref[[sprintf("laplace_m%d", m)]], tol = 1e-5)
}

cfg <- f("collapsed_config")(p)
for (k in seq_along(ref$marginal_cases)) {
  cs <- ref$marginal_cases[[k]]
  st <- new.env()
  st$cfg <- cfg; st$X <- cs$X; st$M <- cs$M; st$beta <- cs$beta
  v <- f("log_marginal")(st, f("spec_omega")(ref$Omega), seq_len(dim(cs$X)[3]))$logm
  check(sprintf("log m(S), n = %d, beta = %g", dim(cs$X)[3], cs$beta), v, cs$logm, tol = 1e-7)
}
check("log p(c), mixture", vapply(ref$partitions, f("log_prior_mixture"), 0), ref$log_prior_mixture)
check("log p(c | kappa = 0), HMM", vapply(ref$partitions, f("log_prior_hmm"), 0, kappa = 0), ref$log_prior_hmm_k0)
check("log p(c | kappa = 5), HMM", vapply(ref$partitions, f("log_prior_hmm"), 0, kappa = 5), ref$log_prior_hmm_k5)

st <- new.env()
st$cfg <- cfg; st$Omega <- ref$Omega; st$M <- ref$state$M; st$X <- ref$state$X; st$c <- ref$state$c
st$theta <- ref$state$theta; st$beta <- 1
check("complete-data log-likelihood", f("complete_loglik")(st), ref$complete_loglik)
check("observed-data log-likelihood", f("observed_loglik")(st, ref$state$Xobs), ref$observed_loglik)

cat("the DLR sweep targets the G-Wishart prior (complete graph: Wishart(delta + p - 1, I), E(K) = 5 I)\n")
set.seed(1)
adj3 <- matrix(1, 3, 3) - diag(3)
Phi <- diag(3)
log_sd <- rep(log(0.5), 6)
Ks <- matrix(0, 3, 3)
n_it <- 4000
for (it in 1:n_it) {
  s <- f("dlr_sweep")(Phi, adj3, f("lik_none")(), 1, 0, 1, 3, diag(3), log_sd, fix11 = FALSE,
                     adapt = it <= 500, adapt_rate = 0.5 / sqrt(it))
  Phi <- s$Phi; log_sd <- s$log_sd
  if (it > 500) Ks <- Ks + s$Omega
}
Ks <- Ks / (n_it - 500)
check("E(k_ii)", mean(diag(Ks)), 5, tol = 0.15)
check("E(k_ij)", mean(Ks[upper.tri(Ks)]) + 1, 1, tol = 0.15)

cat("tests of conditional independence and the condition of Proposition 4.2 (ci_tests.R)\n")
set.seed(3)
check_true <- function(label, ok) {
  cat(sprintf("  %s %s\n", if (isTRUE(ok)) "ok  " else "FAIL", label))
  if (!isTRUE(ok)) n_fail <<- n_fail + 1
}
path3 <- f("imat")(matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3, 3))
o3 <- f("elimination_order")(path3)
Ks <- matrix(0, 3, 3)
for (it in 1:8000) Ks <- Ks + f("rgwishart_akm")(path3[o3, o3], 3)[order(o3), order(o3)]
Ks <- Ks / 8000
check("exact G-Wishart draws, path: E(k_11), E(k_33)", diag(Ks)[c(1, 3)], c(4, 4), tol = 0.05)
check("exact G-Wishart draws, path: E(k_22)", Ks[2, 2], 5, tol = 0.05)
check_true("the three graphs of Section 2.2 are chordal",
           tryCatch(all(vapply(f("load_graphs")(), function(A) length(f("elimination_order")(A)) == nrow(A), TRUE)),
                    error = function(e) FALSE))
# a path 1-2-3-4 and an edge 5-6
adj6 <- matrix(0, 6, 6)
adj6[cbind(c(1, 2, 3, 5), c(2, 3, 4, 6))] <- 1
adj6 <- f("imat")(adj6 + t(adj6))
Om6 <- f("draw_omega_chordal")(adj6, f("elimination_order")(adj6))
check("exact prior draws of Omega: zeros of the non-edges", max(abs(Om6[adj6 == 0 & row(Om6) != col(Om6)])), 0, tol = 1e-12)
check("exact prior draws of Omega: omega_11 = 1", Om6[1, 1], 1, tol = 1e-12)
check("sym_from_upper", f("sym_from_upper")(Om6[upper.tri(Om6, diag = TRUE)], 6), Om6, tol = 1e-15)
e6 <- f("eigen_sym")(Om6)
Ups6 <- f("ups_from_link")(e6, 0.4, 1.3, 2)
Q6 <- f("q_matrix")(Om6, Ups6)
ix6 <- f("vecp_index")(6)
ov6 <- f("overlap_index")(6)
check("overlaps in the order of vecp", c(ov6$I, ov6$J), c(ix6$I[ix6$opos], ix6$J[ix6$opos]), tol = 1e-12)
Qoo <- Q6[ix6$opos, ix6$opos]
rho_q <- abs(Qoo[cbind(ov6$u, ov6$v)]) / sqrt(diag(Qoo)[ov6$u] * diag(Qoo)[ov6$v])
check("|rho| from the elements of Q (Proposition 3.4(a))",
      f("abs_rho_q")(Om6, Ups6, f("q_index")(ov6, seq_along(ov6$u))), rho_q)
ty6 <- f("pair_types")(f("graph_distances")(adj6), ov6)
check("rho = 0 when m* > m (Corollary 4.1, m = 2)", max(rho_q[ty6$mstar > 2]), 0, tol = 1e-10)
check_true("rho != 0 when m* <= m (Corollary 4.1, m = 2)", min(rho_q[ty6$mstar <= 2]) > 1e-8)
P6 <- f("poff_from_q")(Q6, ix6)
rho_p <- abs(P6[cbind(ov6$u, ov6$v)]) / sqrt(diag(P6)[ov6$u] * diag(P6)[ov6$v])
check("|rho_obs| from the Schur complement (Eq. (11))", f("abs_rho_obs")(Om6, Ups6, 2, f("obs_index")(adj6)), rho_p)
D6 <- ty6$mstar >= 1e6
check("rho_obs = 0 for m* = Inf across components", max(rho_p[D6 & !ty6$same]), 0, tol = 1e-10)
# fixed, well-conditioned matrices for the condition of Proposition 4.2 (eigenvalues of H far from the tolerance)
mk <- function(d, edges, w) { O <- diag(d); O[edges] <- w; O[edges[, 2:1, drop = FALSE]] <- w; O }
O6 <- mk(c(1, 1.3, 1.7, 2.2, 1.1, 1.9), cbind(c(1, 2, 3, 5), c(2, 3, 4, 6)), c(0.3, -0.25, 0.4, 0.35))
r6 <- f("offdiag_condition")(O6)
check_true(sprintf("Proposition 4.2: a two-vertex component removes one pair from E* (|E*| = %d of %d), condition holds",
                   r6$nE, r6$n_pairs), r6$nE == r6$n_pairs - 1 && r6$ok)
O5 <- mk(c(1, 1.4, 1.8, 1.2, 2.1), cbind(1:4, 2:5), c(0.35, -0.3, 0.45, 0.25))
r5 <- f("offdiag_condition")(O5)
check_true(sprintf("Proposition 4.2: connected graph, |E*| = %d of %d, condition holds", r5$nE, r5$n_pairs),
           r5$nE == r5$n_pairs && r5$ok)
set.seed(4)
x <- as.numeric(arima.sim(list(ar = 0.9), n = 1e5))
check("effective sample size of an AR(1) chain, phi = 0.9", f("ess_geyer")(x), 1e5 * 0.1 / 1.9, tol = 0.25)

cat("short runs of the samplers\n")
set.seed(2)
s <- f("load_settings_tables123")()[["size3_p4_N10"]]
X <- f("simulate_setting")(s, 0)
for (m in c("RO", "FIXED", "FP", "SNIND", "MVGGM")) {
  fit <- f("run_single")(m, X, s$adj, s$adj_ups, m_fixed = s$m_true, n_burn = 20, n_save = 20, thin = 2)
  ok <- all(is.finite(fit$Poff))
  cat(sprintf("  %s run_single(%s)\n", if (ok) "ok  " else "FAIL", m))
  if (!ok) n_fail <- n_fail + 1
}
for (alloc in c("mixture", "hmm")) {
  dat <- f("simulate_mixhmm")(if (alloc == "mixture") "mixture_n5" else "hmm_N20", 0)
  des <- f("load_design_mixhmm")()
  sampler_stats(reset = TRUE)
  st <- f("init_collapsed")(des$adj, dat$X, seq_along(dat$truth), f("collapsed_config")(des$p, alloc, n_sams = 2))
  for (it in 0:4) f("sweep_collapsed")(st, dat$X, it, 3)
  ok <- is.finite(f("complete_loglik")(st)) && is.finite(f("observed_loglik")(st, dat$X))
  cat(sprintf("  %s sweep_collapsed(%s): K+ = %d\n", if (ok) "ok  " else "FAIL", alloc, max(st$c)))
  if (!ok) n_fail <- n_fail + 1
  # the counters of the exact link draw and of the mode search for m(S) (src/marginal.c, sampler_stats())
  ss <- sampler_stats(reset = TRUE)
  ls <- ss$link_stats
  check_true(sprintf("counters of the link draw (%s): %.0f proposals, %.0f accepted, %.0f exceedances; %.0f orders searched",
                     alloc, ls$proposals, ls$accepted, ls$exceed, ss$mode_stats$orders),
             ls$accepted >= 1 && ls$proposals >= ls$accepted && ls$exceed == 0 && ss$mode_stats$orders >= 1 &&
               ss$mode_stats$fallback <= ss$mode_stats$orders)
  check_true("the counters are zero after a reset", all(unlist(sampler_stats()) == 0))
}

if (n_fail > 0) stop(n_fail, " check(s) failed") else cat("\nall checks passed\n")
