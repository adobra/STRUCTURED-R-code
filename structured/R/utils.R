# utils.R -- small helpers used throughout the package.

#' A reproducible integer seed from a list of labels, e.g. seed_of("data", "truth3_U=O", 7).
#' (A polynomial hash of the characters; the Python code used crc32 instead, so the random numbers differ.)
seed_of <- function(...) {
  s <- paste(..., sep = "|")
  h <- 0
  for (ch in utf8ToInt(s)) h <- (h * 131 + ch) %% 2147483647
  as.integer(h)
}

#' log(sum(exp(x))) computed stably; -Inf for an empty or all -Inf vector.
logsumexp <- function(x) {
  m <- suppressWarnings(max(x))
  if (!is.finite(m)) return(-Inf)
  m + log(sum(exp(x - m)))
}

#' Draw one index from the (unnormalized) log weights lw.
sample_log_weights <- function(lw) {
  w <- exp(lw - max(lw))
  sample.int(length(w), 1L, prob = w)
}

#' Labels in order of first appearance, 1, 2, ... (the canonical form of a partition).
canon <- function(c) match(c, unique(c))

#' Adjusted Rand index between two partitions.
adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  ch2 <- function(x) sum(x * (x - 1) / 2)
  sab <- ch2(tab)
  sa <- ch2(rowSums(tab))
  sb <- ch2(colSums(tab))
  n <- length(a)
  e <- sa * sb / (n * (n - 1) / 2)
  mx <- 0.5 * (sa + sb)
  if (mx == e) 1 else (sab - e) / (mx - e)
}

#' Co-clustering matrix of a set of sampled partitions (one partition per row of C).
cocluster <- function(C) {
  C <- as.matrix(C)
  N <- ncol(C)
  P <- matrix(0, N, N)
  for (s in seq_len(nrow(C))) P <- P + outer(C[s, ], C[s, ], "==")
  P / nrow(C)
}

#' Point estimate of a partition: the sampled partition that minimizes Binder's loss with respect to
#' the co-clustering matrix P of the sampled partitions C (one per row).
binder_estimate <- function(C, P = cocluster(C)) {
  C <- as.matrix(C)
  U <- unique(C)
  U <- U[do.call(order, as.data.frame(U)), , drop = FALSE]     # ties go to the smallest partition, as numpy.unique
  loss <- apply(U, 1, function(u) sum(abs(outer(u, u, "==") - P)))
  U[which.min(loss), ]
}

#' Split R-hat (Gelman et al., 2013) for a matrix of draws with one chain per row; 1 if all draws are equal.
split_rhat <- function(x) {
  x <- as.matrix(x)
  n <- ncol(x) %/% 2
  s <- rbind(x[, seq_len(n), drop = FALSE], x[, n + seq_len(n), drop = FALSE])
  W <- mean(apply(s, 1, var))
  if (W == 0) return(if (diff(range(s)) == 0) 1 else Inf)
  B <- n * var(rowMeans(s))
  sqrt(((n - 1) / n * W + B / n) / W)
}

#' Effective sample size of a scalar chain with the initial positive sequence estimator of Geyer (1992) of the
#' integrated autocorrelation time (autocorrelations by the FFT); NA for a constant chain.
ess_geyer <- function(x) {
  x <- as.numeric(x)
  n <- length(x)
  if (n < 4 || var(x) == 0) return(NA_real_)
  x <- x - mean(x)
  f <- fft(c(x, numeric(n)))
  r <- Re(fft(f * Conj(f), inverse = TRUE))[seq_len(n)]
  rho <- r / r[1]
  s <- 0
  k <- 1
  while (k + 1 <= n) {
    g <- rho[k] + rho[k + 1]
    if (g <= 0) break
    s <- s + g
    k <- k + 2
  }
  n / max(-1 + 2 * s, 1e-12)
}

#' Mean and Monte Carlo standard error, formatted as "0.123 (0.004)".
mean_se <- function(v, digits = 3) {
  v <- v[is.finite(v)]
  if (length(v) == 0) return("--")
  se <- if (length(v) > 1) sd(v) / sqrt(length(v)) else NA
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean(v), se)
}

#' Eigen-decomposition of a symmetric matrix with the eigenvalues in ascending order
#' (R's eigen() returns them in descending order).
eigen_sym <- function(A) {
  e <- eigen(A, symmetric = TRUE)
  p <- length(e$values)
  list(values = rev(e$values), vectors = e$vectors[, p:1, drop = FALSE])
}

#' Matrix power A^m of a symmetric positive definite matrix.
mat_power <- function(A, m) {
  e <- eigen_sym(A)
  e$vectors %*% (e$values^m * t(e$vectors))
}

#' Gauss-Hermite nodes and weights for the standard normal density (probabilists' Hermite polynomials),
#' by the Golub-Welsch algorithm; the weights sum to one.
gauss_hermite <- function(n) {
  J <- matrix(0, n, n)
  if (n > 1) for (k in 1:(n - 1)) J[k, k + 1] <- J[k + 1, k] <- sqrt(k)
  e <- eigen_sym(J)
  list(x = e$values, w = e$vectors[1, ]^2)
}

#' Save an object to `path` atomically (write a temporary file, then rename).
save_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(obj, tmp)
  file.rename(tmp, path)
}
