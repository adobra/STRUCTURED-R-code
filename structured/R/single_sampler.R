# single_sampler.R -- the sampler of a single-component model with an unobserved diagonal (Tables 1-3).
#
# One sweep (Section 4 and Section S4.1 of the Supplementary Material):
#   1. the parameters of the component given the mean M and the completed matrices X_w (comp_update);
#   2. the mean: the off-diagonal part mu_O of vecp(M), with the diagonal of M fixed at zero,
#      mu_O | . ~ N(V (Q sum_w vecp(X_w))_O, V), V = (I / tau2 + N Q_OO)^{-1} (Eq. (13));
#   3. the diagonals: d_w | o_w ~ N(-Q_DD^{-1} Q_DO (o_w - mu_O), Q_DD^{-1}) (Eq. (14)).

#' The off-diagonal part mu_O of vecp(M) from its Gaussian full conditional given the completed matrices X
#' (p x p x n), the precision matrix Q of the component and the prior mu_O ~ N(0, tau2 I), at inverse
#' temperature beta (Eq. (13) of the main article). The diagonal of M is fixed at zero: it does not enter the
#' likelihood of the observed off-diagonal elements, and its posterior would equal its prior (Section 4.4).
draw_mean <- function(X, Q, tau2, beta, ix) {
  n <- dim(X)[3]
  o <- ix$opos
  q <- length(o)
  prec <- beta * n * Q[o, o]
  diag(prec) <- diag(prec) + 1 / tau2
  rhs <- if (n > 0) (beta * Q %*% rowSums(vecp(X, ix)))[o] else numeric(q)
  Rc <- chol(prec)
  v <- numeric(length(ix$I))
  v[o] <- backsolve(Rc, forwardsolve(t(Rc), rhs) + rnorm(q))
  unvecp(v, ix)
}

#' Fit a single-component model to the matrices Xobs (p x p x N; the diagonals are treated as missing).
#'
#' type: "RO", "FIXED", "FP", "SNIND" or "MVGGM"; adj, adj_ups: graphs of Omega and (SNIND, MVGGM) Upsilon;
#' m_fixed: the order of FIXED. n_burn burn-in sweeps (proposal scales adapted), then n_save sweeps; the
#' precision matrix P of the off-diagonal elements (Eq. (11)) is averaged over every thin-th sweep, and the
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
