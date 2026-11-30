# gwishart.R -- G-Wishart matrices in the Cholesky parameterization Omega = Phi'Phi
# (Roverato, 2002; Atay-Kayis and Massam, 2005; Dobra, Lenkoski and Rodriguez, 2011).
#
# Wis_G(delta, D) has density proportional to |K|^{(delta - 2)/2} exp(-tr(K D)/2) on the cone P_G of
# positive definite matrices with k_ij = 0 for the non-edges (i, j) of G. Phi is upper triangular with a
# positive diagonal. Its free elements, phi_ii and phi_ij for the edges i < j, determine the others through
# the completion; the samplers update the free elements one at a time (C routine C_dlr_sweep).

#' An integer adjacency matrix (as expected by the C routines).
imat <- function(A) {
  A <- (A != 0) * 1L
  storage.mode(A) <- "integer"
  diag(A) <- 0L
  A
}

#' The free elements of Phi, in the order used by the sweeps: (1,1), (1,j) for the edges j > 1, (2,2), ...
#' A two-column matrix of (row, column).
free_elements <- function(adj) {
  p <- nrow(adj)
  out <- NULL
  for (i in seq_len(p)) for (j in i:p) if (i == j || adj[i, j] != 0) out <- rbind(out, c(i, j))
  out
}

#' Number of free elements |nu(G)| = p + |E|.
n_free <- function(adj) nrow(adj) + sum(adj[upper.tri(adj)] != 0)

#' Recompute the non-free elements of the rows start, ..., p of Phi (C routine).
chol_complete <- function(Phi, adj, start = 1L) .Call(C_chol_complete, dmat(Phi), imat(adj), as.integer(start))

#' The Cholesky factor Phi (upper triangular, Omega = Phi'Phi) of Omega.
phi_from_omega <- function(Omega) chol(0.5 * (Omega + t(Omega)))

# ---- likelihoods passed to the sweep ---------------------------------------------------------------
#' No likelihood: the sweep then targets the G-Wishart prior.
lik_none <- function() list(type = "none")

#' One group of matrices sharing Upsilon = sum_k coef[k] Omega^(k-1) (residuals R = X_w - M, p x p x n).
spectral_group <- function(R, coef) {
  n <- if (is.null(R) || length(R) == 0) 0L else as.integer(dim(R)[3])
  list(R = if (n > 0) as.double(R) else numeric(0), n = n, coef = as.double(coef))
}

#' The spectral likelihood of several groups of matrices sharing Omega (STRUCTURED-RO, -FP, the mixture).
lik_spectral <- function(groups) list(type = "spectral", groups = groups)

#' SN-IND: ll(A) = cst + n/2 log det Q(B, A) - <A, S>/2, with B fixed (Linv = inverse Cholesky factor of B).
lik_sngen <- function(Linv, ld_fixed, S, n, cst)
  list(type = "sngen", Linv = dmat(Linv), ld_fixed = ld_fixed, S = dmat(S), n = n, cst = cst)

#' MVGGM: ll(A) = cst + n p/2 log det A - <A, S>/2.
lik_mn <- function(S, n, cst) list(type = "mn", S = dmat(S), n = n, cst = cst)

#' One sweep of the Metropolis-Hastings algorithm of Dobra, Lenkoski and Rodriguez (2011, Section 2.2) over
#' the free elements of Phi, for the likelihood `lik` at inverse temperature beta and the prior
#' Wis_G(delta, z D) (restricted to omega_11 = 1 if fix11). log_sd: log proposal standard deviations, one
#' per free element, adapted towards an acceptance rate of 0.3 if adapt. Returns
#' list(Phi, Omega, ll, n_acc, log_sd).
dlr_sweep <- function(Phi, adj, lik, beta, ll, z, delta, D, log_sd, fix11, adapt = FALSE, adapt_rate = 0) {
  .Call(C_dlr_sweep, dmat(Phi), imat(adj), lik, as.double(beta), as.double(ll), as.double(z),
        as.double(delta), dmat(D), as.double(log_sd), as.logical(fix11), as.logical(adapt), as.double(adapt_rate))
}

# ---- prior draws ---------------------------------------------------------------------------------------
#' Wishart(df, scale) by the Bartlett decomposition: density proportional to
#' |K|^{(df - p - 1)/2} exp(-tr(scale^{-1} K)/2).
rwishart1 <- function(df, scale) {
  p <- nrow(scale)
  L <- t(chol(scale))
  A <- matrix(0, p, p)
  diag(A) <- sqrt(rchisq(p, df - 0:(p - 1)))
  A[lower.tri(A)] <- rnorm(p * (p - 1) / 2)
  LA <- L %*% A
  LA %*% t(LA)
}

#' Starting point for rgwishart(): a Wishart draw followed by the covariance completion of Lenkoski (2013).
#' It lies in P_G but does not have the G-Wishart law exactly, so it is followed by DLR sweeps.
rgwishart_start <- function(adj, delta, D, tol = 1e-10, maxit = 2000) {
  p <- nrow(adj)
  K <- rwishart1(delta + p - 1, solve(D))
  if (all(adj[upper.tri(adj)] != 0)) return(0.5 * (K + t(K)))
  Sigma <- solve(K)
  W <- Sigma
  nbrs <- lapply(seq_len(p), function(j) which(adj[j, ] != 0))
  for (it in seq_len(maxit)) {
    W_old <- W
    for (j in seq_len(p)) {
      others <- setdiff(seq_len(p), j)
      beta <- numeric(p)
      N <- nbrs[[j]]
      if (length(N) > 0) beta[N] <- solve(W[N, N, drop = FALSE], Sigma[N, j])
      col <- W[others, others, drop = FALSE] %*% beta[others]
      W[others, j] <- col
      W[j, others] <- col
    }
    if (max(abs(W - W_old)) < tol) break
  }
  Kinv <- solve(W)
  K <- Kinv
  K[adj == 0] <- 0
  diag(K) <- diag(Kinv)
  0.5 * (K + t(K))
}

#' A draw from Wis_G(delta, D): the completion-based starting point followed by n_sweeps DLR sweeps that
#' target the prior (used to initialize the chains).
rgwishart <- function(adj, delta, D, n_sweeps = 100) {
  p <- nrow(adj)
  if (all(adj[upper.tri(adj)] != 0)) return(rwishart1(delta + p - 1, solve(D)))
  K <- rgwishart_start(adj, delta, D)
  if (n_sweeps <= 0) return(K)
  Phi <- chol_complete(phi_from_omega(K), adj)
  log_sd <- rep(log(0.5), n_free(adj))
  for (it in seq_len(n_sweeps)) {
    s <- dlr_sweep(Phi, adj, lik_none(), 1, 0, 1, delta, D, log_sd, fix11 = FALSE, adapt = TRUE,
                   adapt_rate = 0.5 / sqrt(it))
    Phi <- s$Phi
    log_sd <- s$log_sd
  }
  K <- crossprod(Phi)
  0.5 * (K + t(K))
}

#' Omega in S_G = {omega_11 = 1} and the auxiliary variable z from a prior draw K ~ Wis_G(delta, D):
#' z = k_11, Omega = K / k_11 (parameter expansion, Section 4.2).
init_omega_constrained <- function(adj, delta, D) {
  K <- rgwishart(adj, delta, D)
  Phi <- phi_from_omega(K / K[1, 1])
  Phi[1, 1] <- 1
  Phi <- chol_complete(Phi, adj)
  list(z = K[1, 1], Phi = Phi, Omega = crossprod(Phi))
}
