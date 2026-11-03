# Tests of the package against reference values computed with the Python implementation of the paper
# (inst/testdata/reference_values.R, written by dev/make_reference_values.py), a check that the DLR sampler
# reproduces a Wishart law, and short runs of every sampler. Run with R CMD check, or with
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
  st <- f("init_collapsed")(des$adj, dat$X, seq_along(dat$truth), f("collapsed_config")(des$p, alloc, n_sams = 2))
  for (it in 0:4) f("sweep_collapsed")(st, dat$X, it, 3)
  ok <- is.finite(f("complete_loglik")(st)) && is.finite(f("observed_loglik")(st, dat$X))
  cat(sprintf("  %s sweep_collapsed(%s): K+ = %d\n", if (ok) "ok  " else "FAIL", alloc, max(st$c)))
  if (!ok) n_fail <- n_fail + 1
}

if (n_fail > 0) stop(n_fail, " check(s) failed") else cat("\nall checks passed\n")
