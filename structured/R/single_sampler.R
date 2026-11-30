# single_sampler.R -- the sampler of a single-component model with an unobserved diagonal (Tables 1-3).
#
# One sweep (Section 4 and Section S4.1 of the Supplementary Material):
#   1. the parameters of the component given the mean M and the completed matrices X_w (comp_update);
#   2. the mean: vecp(M) | . ~ N(V Q sum_w vecp(X_w), V), V = (I / tau2 + N Q)^{-1} (Eq. (16));
#   3. the diagonals: d_w | o_w ~ N(m_D - Q_DD^{-1} Q_DO (o_w - m_O), Q_DD^{-1}) (Eq. (18)).

#' vecp(M) from its Gaussian full conditional given the completed matrices X (p x p x n), the precision
#' matrix Q of the component(s) and the prior vecp(M) ~ N(0, tau2 I), at inverse temperature beta.
draw_mean <- function(X, Q, tau2, beta, ix) {
  n <- dim(X)[3]
  q <- nrow(Q)
  prec <- beta * n * Q
  diag(prec) <- diag(prec) + 1 / tau2
  rhs <- if (n > 0) beta * Q %*% rowSums(vecp(X, ix)) else numeric(q)
  Rc <- chol(prec)
  v <- backsolve(Rc, forwardsolve(t(Rc), rhs) + rnorm(q))
  unvecp(v, ix)
}

#' Fit a single-component model to the matrices Xobs (p x p x N; the diagonals are treated as missing).
#'
#' type: "RO", "FIXED", "FP", "SNIND" or "MVGGM"; adj, adj_ups: graphs of Omega and (SNIND, MVGGM) Upsilon;
#' m_fixed: the order of FIXED. n_burn burn-in sweeps (proposal scales adapted), then n_save sweeps; the
#' precision matrix P of the off-diagonal entries (Eq. (17)) is averaged over every thin-th sweep, and the
#' traces of (a, b, m) are kept for every sweep.
run_single <- function(type, Xobs, adj, adj_ups = adj, m_fixed = NULL, n_burn = 2000, n_save = 4000, thin = 4,
                       tau2 = 10) {
  t0 <- proc.time()[["elapsed"]]
  p <- dim(Xobs)[1]
  ix <- vecp_index(p)
  cm <- new_component(type, adj, adj_ups, m_fixed)
  M <- matrix(0, p, p)
  Q <- q_matrix(cm$Omega, comp_ups(cm))
  X <- set_diag(Xobs, cond_mean_diag(Xobs, M, diag_info(Q, ix), ix))
  P_sum <- 0
  n_kept <- 0
  tr <- list(m = integer(n_save), a = numeric(n_save), b = numeric(n_save))
  for (it in 0:(n_burn + n_save - 1)) {
    comp_set_data(cm, X - as.vector(M))
    comp_update(cm, beta = 1, adapt = it < n_burn, it = it)
    Q <- q_matrix(cm$Omega, comp_ups(cm))
    M <- draw_mean(X, Q, tau2, 1, ix)
    info <- diag_info(Q, ix)
    X <- set_diag(X, draw_diag(cond_mean_diag(Xobs, M, info, ix), info))
    if (it >= n_burn) {
      k <- it - n_burn + 1
      if (type %in% c("RO", "FIXED")) { tr$m[k] <- cm$m; tr$a[k] <- cm$a; tr$b[k] <- cm$b }
      if ((it - n_burn) %% thin == 0) {
        P_sum <- P_sum + poff_from_q(Q, ix)
        n_kept <- n_kept + 1
      }
    }
  }
  list(Poff = P_sum / n_kept, traces = tr, seconds = proc.time()[["elapsed"]] - t0)
}
