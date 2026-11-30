# sn.R -- the symmetric matrix-variate normal law SN(M, Omega, Upsilon) (Definition 3.2) and the
# quantities derived from it that the samplers use.
#
# vecp(X) lists x_ij, i <= j, row by row: (1,1), (1,2), ..., (1,p), (2,2), ... ; Q = D'(Omega x Upsilon)D
# is the precision matrix of vecp(X) (Proposition 3.1(a)). When the diagonal of X is not observed, the
# observed entries o (the off-diagonal part of vecp(X)) are Gaussian with precision matrix
# P = Q_OO - Q_OD Q_DD^{-1} Q_DO (Eq. (17)), and the diagonal d given o is Gaussian with mean
# mu_D - Q_DD^{-1} Q_DO (o - mu_O) and precision matrix Q_DD (Eq. (18)).

#' Positions of vecp(X) in a p x p matrix: row and column of every coordinate, its linear index in the
#' matrix, and the positions of the diagonal (dpos) and off-diagonal (opos) coordinates.
vecp_index <- function(p) {
  I <- rep(seq_len(p), times = p:1)
  J <- unlist(lapply(seq_len(p), function(i) i:p))
  list(p = p, I = I, J = J, lin = I + (J - 1) * p, dpos = which(I == J), opos = which(I != J))
}

#' vecp(X) of a p x p matrix, or of every matrix of a p x p x n array (one column per matrix).
vecp <- function(X, ix = vecp_index(dim(X)[1])) {
  if (length(dim(X)) == 2) return(X[ix$lin])
  if (dim(X)[3] == 0) return(matrix(0, length(ix$lin), 0))
  apply(X, 3, function(x) x[ix$lin])
}

#' The symmetric matrix with vecp equal to v.
unvecp <- function(v, ix) {
  M <- matrix(0, ix$p, ix$p)
  M[ix$lin] <- v
  M[cbind(ix$J, ix$I)] <- v
  M
}

#' A numeric matrix with storage mode double (as expected by the C routines; keeps the dimensions).
dmat <- function(A) {
  storage.mode(A) <- "double"
  A
}

#' Q = D'(Omega x Upsilon)D (C routine).
q_matrix <- function(Omega, Ups) .Call(C_q_matrix, dmat(Omega), dmat(Ups))

#' log det Q when Omega and Upsilon share their eigenvectors (Proposition 3.2(a)):
#' sum_{i <= j} log(lam_i eta_j + lam_j eta_i) - p log 2; -Inf if a factor is not positive.
logdetQ_spectral <- function(lam, eta) {
  S <- outer(lam, eta)
  v <- (S + t(S))[upper.tri(S, diag = TRUE)]
  if (any(v <= 0)) -Inf else sum(log(v)) - length(lam) * log(2)
}

#' W = sum_w (U' R_w U) o (U' R_w U) for the residual matrices R (p x p x n array) (C routine).
rotated_sq <- function(R, U) {
  n <- if (length(dim(R)) == 3) dim(R)[3] else 1L
  .Call(C_rotated_sq, as.double(R), dmat(U), as.integer(n))
}

#' Log-likelihood of n matrices with Omega = U diag(lam) U' and Upsilon = U diag(eta) U', from
#' W = rotated_sq(residuals, U) (Eqs. (12)-(13)).
spectral_ll <- function(lam, W, n, eta) {
  if (n == 0) return(0)
  ld <- logdetQ_spectral(lam, eta)
  if (ld == -Inf) return(-Inf)
  p <- length(lam)
  -0.5 * n * p * (p + 1) / 2 * log(2 * pi) + 0.5 * n * ld - 0.5 * sum(lam * (W %*% eta))
}

#' Precision matrix of the off-diagonal entries (Eq. (17)).
poff_from_q <- function(Q, ix) {
  Qoo <- Q[ix$opos, ix$opos]
  Qod <- Q[ix$opos, ix$dpos, drop = FALSE]
  Qoo - Qod %*% solve(Q[ix$dpos, ix$dpos], t(Qod))
}

#' The blocks of Q needed to impute the diagonals: Q_DD, Q_DO and the upper Cholesky factor R of Q_DD
#' (Q_DD = R'R), with log det Q_DD.
diag_info <- function(Q, ix) {
  QDD <- Q[ix$dpos, ix$dpos]
  R <- chol(QDD)
  list(QDD = QDD, QDO = Q[ix$dpos, ix$opos, drop = FALSE], R = R, ld = 2 * sum(log(diag(R))))
}

#' Conditional means E(d_w | o_w) of the diagonals of the matrices X (p x p x n) given the mean M
#' (Eq. (18)); a p x n matrix.
cond_mean_diag <- function(X, M, info, ix) {
  Roff <- vecp(X, ix)[ix$opos, , drop = FALSE] - M[ix$lin][ix$opos]
  sol <- backsolve(info$R, forwardsolve(t(info$R), info$QDO %*% Roff))   # Q_DD^{-1} Q_DO (o - mu_O)
  diag(M) - sol
}

#' Draw the diagonals from Eq. (18) at inverse temperature beta: d ~ N(conditional mean, (beta Q_DD)^{-1}).
draw_diag <- function(dhat, info, beta = 1) {
  p <- nrow(info$R)
  Z <- matrix(rnorm(length(dhat)), p)
  matrix(dhat, p) + backsolve(info$R, Z) / sqrt(beta)
}

#' Replace the diagonals of the matrices X (p x p x n) by the columns of D (p x n).
set_diag <- function(X, D) {
  p <- dim(X)[1]
  for (w in seq_len(dim(X)[3])) X[cbind(1:p, 1:p, w)] <- D[, w]
  X
}

#' n draws from SN(M, Omega, Upsilon): vecp(X) ~ N(vecp(M), Q^{-1}); a p x p x n array.
simulate_sn <- function(Omega, Ups, n, M = NULL) {
  p <- nrow(Omega)
  ix <- vecp_index(p)
  R <- chol(q_matrix(Omega, Ups))                      # Q = R'R
  V <- backsolve(R, matrix(rnorm(length(ix$I) * n), ncol = n))
  X <- array(0, c(p, p, n))
  for (w in seq_len(n)) {
    X[, , w] <- unvecp(V[, w], ix)
    if (!is.null(M)) X[, , w] <- X[, , w] + M
  }
  X
}

#' Log-likelihood of the observed (off-diagonal) entries of the matrices X (p x p x n) with the
#' diagonals integrated out, for Omega, Upsilon and the mean M. It uses log det P = log det Q - log det Q_DD
#' and o'P o = x0'Q x0 - g' Q_DD^{-1} g, with x0 = (o, 0) and g = Q_DO o, which avoids forming P.
#' ldQ: log det Q if already known (e.g. from logdetQ_spectral()).
observed_ll <- function(X, M, Omega, Ups, ix, ldQ = NULL) {
  n <- dim(X)[3]
  if (n == 0) return(0)
  Q <- q_matrix(Omega, Ups)
  info <- diag_info(Q, ix)
  if (is.null(ldQ)) ldQ <- 2 * sum(log(diag(chol(Q))))
  o <- vecp(X, ix)[ix$opos, , drop = FALSE] - M[ix$lin][ix$opos]
  quad0 <- colSums(o * (Q[ix$opos, ix$opos] %*% o))
  h <- forwardsolve(t(info$R), info$QDO %*% o)          # R'^{-1} g, so that g'Q_DD^{-1}g = |h|^2
  quad <- quad0 - colSums(h^2)
  sum(0.5 * (ldQ - info$ld) - 0.5 * length(ix$opos) * log(2 * pi) - 0.5 * quad)
}
