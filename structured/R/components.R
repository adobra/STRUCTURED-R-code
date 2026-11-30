# components.R -- the single-component models compared in the simulations of Section 5 (Tables 1-3).
#
#   RO     STRUCTURED-RO, Upsilon = a I + b Omega^m, Omega in S_G with the parameter-expanded G-Wishart
#          prior (z Omega ~ Wis_G(3, I), omega_11 = 1), a, b ~ Exp(1), p(m) proportional to 0.5^m on
#          {1, ..., p - 1} (Section 4.2);
#   FIXED  STRUCTURED-RO with m fixed at its true value (an oracle);
#   FP     STRUCTURED-FP, Upsilon = sum_{k=0}^{p-1} alpha_k Omega^k with ||alpha|| = 1 (Section S3),
#          Omega ~ Wis_G(3, I) not normalized;
#   SNIND  the SN likelihood with Omega in S_G and Upsilon in P_{G_Upsilon} a priori independent;
#   MVGGM  the matrix-normal likelihood of Dobra, Lenkoski and Rodriguez (2011), same priors as SNIND.
#
# A component is an environment holding its parameters, the residuals R = X_w - M of the observations
# (a p x p x n array, with the diagonals imputed), the untempered log-likelihood ll and the tuning state.
# comp_update() performs one sweep of the moves of Section S4.1 of the Supplementary Material.

adapt_rate <- function(it) 0.5 / sqrt(it + 1)       # it = 0, 1, ... (sweep index)

#' A new component of type "RO", "FIXED", "FP", "SNIND" or "MVGGM" on the graph adj (and adj_ups for the
#' graph of Upsilon of SNIND and MVGGM), initialized from the prior of Omega.
new_component <- function(type, adj, adj_ups = adj, m_fixed = NULL, delta = 3) {
  cm <- new.env()
  p <- nrow(adj)
  cm$type <- type
  cm$adj <- imat(adj)
  cm$p <- p
  cm$q <- p * (p + 1) / 2
  cm$delta <- delta
  cm$D <- diag(p)
  cm$nfree <- n_free(adj)
  cm$R <- array(0, c(p, p, 0))
  cm$n <- 0
  cm$acc <- 0
  if (type %in% c("RO", "FIXED")) {
    cm$Kmax <- p - 1
    cm$rho <- 0.5
    cm$lam_a <- 1
    cm$lam_b <- 1
    cm$m_fixed <- if (type == "FIXED") as.integer(m_fixed) else NULL
    o <- init_omega_constrained(adj, delta, cm$D)
    cm$z <- o$z; cm$Phi <- o$Phi; cm$Omega <- o$Omega
    cm$a <- 0.5
    cm$b <- 1
    cm$m <- if (is.null(cm$m_fixed)) 1L else cm$m_fixed
    cm$tune <- list(log_sd = rep(log(0.05), cm$nfree), log_sa = log(0.1), log_sb = log(0.1), log_sc = log(0.05))
  } else if (type == "FP") {
    K <- rgwishart(adj, delta, cm$D)
    cm$Phi <- chol_complete(phi_from_omega(K / K[1, 1]), adj)
    cm$Omega <- crossprod(cm$Phi)
    cm$z <- 1
    cm$theta <- c(pi / 2, rep(0.1, p - 2))          # alpha close to (0, 1, 0.1, 0.01, ...) / norm
    cm$alpha <- alpha_from_theta(cm$theta)
    cm$tune <- list(log_sd = rep(log(0.05), cm$nfree), log_st = rep(log(0.05), p - 1), log_sc = log(0.05))
  } else if (type %in% c("SNIND", "MVGGM")) {
    cm$adj_u <- imat(adj_ups)
    cm$nfree_u <- n_free(adj_ups)
    o <- init_omega_constrained(adj, delta, cm$D)
    cm$z <- o$z; cm$Phi <- o$Phi; cm$Omega <- o$Omega
    cm$Phi_u <- chol_complete(phi_from_omega(rgwishart(adj_ups, delta, cm$D)), adj_ups)
    cm$Ups <- crossprod(cm$Phi_u)
    cm$tune <- list(log_sd = rep(log(0.05), cm$nfree), log_sd_u = rep(log(0.05), cm$nfree_u), log_sc = log(0.05))
  } else stop("unknown component type ", type)
  comp_set_data(cm, cm$R)
  cm
}

#' Upsilon of a component.
comp_ups <- function(cm) {
  if (cm$type %in% c("SNIND", "MVGGM")) return(cm$Ups)
  eta <- comp_eta(cm, cm$lam)
  cm$U %*% (eta * t(cm$U))
}

#' Eigenvalues eta of Upsilon = f(Omega) for STRUCTURED-RO and -FP, given the eigenvalues lam of Omega.
comp_eta <- function(cm, lam, a = cm$a, b = cm$b, m = cm$m, alpha = cm$alpha) {
  if (cm$type == "FP") return(polyval(alpha, lam))
  a + b * lam^m
}

#' sum_k alpha[k] lam^(k-1)
polyval <- function(alpha, lam) {
  v <- 0
  for (k in rev(seq_along(alpha))) v <- v * lam + alpha[k]
  v
}

#' Set the residuals R (p x p x n) of the observations of the component and refresh ll.
comp_set_data <- function(cm, R) {
  cm$R <- R
  cm$n <- dim(R)[3]
  if (cm$type %in% c("SNIND", "MVGGM")) {
    cm$ll <- two_matrix_ll(cm, cm$Omega, cm$Ups)
  } else {
    sp <- spec_of(cm, cm$Omega)
    cm$lam <- sp$lam; cm$U <- sp$U; cm$W <- sp$W
    cm$ll <- if (cm$type == "FP") fp_ll(cm, sp$lam, sp$W, cm$alpha) else ro_ll(cm, sp$lam, sp$W, cm$a, cm$b, cm$m)
  }
  invisible(cm)
}

#' One sweep of the moves of the component at inverse temperature beta.
comp_update <- function(cm, beta, adapt, it) {
  switch(cm$type, RO = ro_update(cm, beta, adapt, it), FIXED = ro_update(cm, beta, adapt, it),
         FP = fp_update(cm, beta, adapt, it), SNIND = sn_update(cm, beta, adapt, it),
         MVGGM = mv_update(cm, beta, adapt, it))
  invisible(cm)
}

#' Eigen-decomposition of Omega and W = sum_w (U'R_w U) o (U'R_w U); NULL if Omega is not positive definite.
spec_of <- function(cm, Omega) {
  e <- eigen_sym(Omega)
  if (e$values[1] <= 0) return(NULL)
  W <- if (cm$n > 0) rotated_sq(cm$R, e$vectors) else matrix(0, cm$p, cm$p)
  list(lam = e$values, U = e$vectors, W = W)
}

z_gibbs <- function(cm) {
  shape <- cm$p * (cm$delta - 2) / 2 + cm$nfree
  rgamma(1, shape = shape, rate = 0.5 * sum(cm$Omega * cm$D))
}

#' Metropolis-Hastings acceptance probability min{1, exp(log_r)}; 0 if log_r is NaN.
acc_prob <- function(log_r) if (is.na(log_r)) 0 else min(1, exp(log_r))

mh_accept <- function(log_r) {                         # acceptance probability and decision
  pa <- acc_prob(log_r)
  list(p = pa, ok = runif(1) < pa)
}

# ---- STRUCTURED-RO and FIXED ---------------------------------------------------------------------------
ro_ll <- function(cm, lam, W, a, b, m) spectral_ll(lam, W, cm$n, a + b * lam^m)

ro_log_prior_ab <- function(x, lam) if (x <= 0) -Inf else log(lam) - lam * x

ro_coef <- function(a, b, m) c(a, rep(0, m - 1), b)    # Upsilon = a I + b Omega^m as a polynomial

#' Mode and scale of t = log b under beta ll(m, e^t) + log p(e^t) + t (Laplace approximation, Section S4.1).
ro_laplace <- function(cm, m, beta) {
  f <- function(t) {
    b <- exp(t)
    v <- ro_ll(cm, cm$lam, cm$W, cm$a, b, m)
    if (is.finite(v)) beta * v + ro_log_prior_ab(b, cm$lam_b) + t else -Inf
  }
  t <- log(cm$b) + (cm$m - m) * mean(log(cm$lam))
  h <- 1e-3
  for (i in 1:30) {
    f0 <- f(t); fp <- f(t + h); fm <- f(t - h)
    g1 <- (fp - fm) / (2 * h)
    g2 <- (fp - 2 * f0 + fm) / h^2
    if (!is.finite(g1) || !is.finite(g2)) break
    step <- if (g2 < 0) -g1 / g2 else sign(g1) * 0.5
    step <- max(-1, min(1, step))
    t <- t + step
    if (abs(step) < 1e-6) break
  }
  f0 <- f(t); fp <- f(t + h); fm <- f(t - h)
  g2 <- (fp - 2 * f0 + fm) / h^2
  list(mu = t, s = if (is.finite(g2) && g2 < 0) 1.2 / sqrt(-g2) else 0.5)
}

ro_update <- function(cm, beta, adapt, it) {
  rate <- adapt_rate(it)
  # Omega: DLR sweep in S_G given (a, b, m)
  lik <- lik_spectral(list(spectral_group(cm$R, ro_coef(cm$a, cm$b, cm$m))))
  s <- dlr_sweep(cm$Phi, cm$adj, lik, beta, cm$ll, cm$z, cm$delta, cm$D, cm$tune$log_sd, fix11 = TRUE,
                 adapt = adapt, adapt_rate = rate)
  cm$Phi <- s$Phi; cm$Omega <- s$Omega; cm$tune$log_sd <- s$log_sd
  sp <- spec_of(cm, cm$Omega)
  cm$lam <- sp$lam; cm$U <- sp$U; cm$W <- sp$W
  cm$ll <- s$ll
  # z: Gibbs
  cm$z <- z_gibbs(cm)
  # a: reflected random walk
  a_new <- abs(cm$a + exp(cm$tune$log_sa) * rnorm(1))
  ll_new <- ro_ll(cm, cm$lam, cm$W, a_new, cm$b, cm$m)
  lr <- if (is.finite(ll_new) && a_new > 0)
    beta * (ll_new - cm$ll) + ro_log_prior_ab(a_new, cm$lam_a) - ro_log_prior_ab(cm$a, cm$lam_a) else -Inf
  ac <- mh_accept(lr)
  if (ac$ok) { cm$a <- a_new; cm$ll <- ll_new }
  if (adapt) cm$tune$log_sa <- cm$tune$log_sa + rate * (ac$p - 0.3)
  # b: random walk on log b
  b_new <- cm$b * exp(exp(cm$tune$log_sb) * rnorm(1))
  ll_new <- ro_ll(cm, cm$lam, cm$W, cm$a, b_new, cm$m)
  lr <- if (is.finite(ll_new)) beta * (ll_new - cm$ll) + ro_log_prior_ab(b_new, cm$lam_b) -
    ro_log_prior_ab(cm$b, cm$lam_b) + log(b_new / cm$b) else -Inf
  ac <- mh_accept(lr)
  if (ac$ok) { cm$b <- b_new; cm$ll <- ll_new }
  if (adapt) cm$tune$log_sb <- cm$tune$log_sb + rate * (ac$p - 0.3)
  # (m, b): joint Metropolis-Hastings move (Eq. (S.6)), m' = m +- 1, b' from the Laplace approximation
  if (is.null(cm$m_fixed)) {
    m_new <- cm$m + if (runif(1) < 0.5) 1L else -1L
    if (m_new >= 1 && m_new <= cm$Kmax) {
      g_new <- ro_laplace(cm, m_new, beta)
      b_new <- exp(g_new$mu + g_new$s * rnorm(1))
      ll_new <- ro_ll(cm, cm$lam, cm$W, cm$a, b_new, m_new)
      if (is.finite(ll_new) && b_new > 0) {
        g_old <- ro_laplace(cm, cm$m, beta)
        log_g <- function(b, g) -0.5 * ((log(b) - g$mu) / g$s)^2 - log(g$s) - log(b)
        lr <- beta * (ll_new - cm$ll) + (m_new - cm$m) * log(cm$rho) +
          ro_log_prior_ab(b_new, cm$lam_b) - ro_log_prior_ab(cm$b, cm$lam_b) +
          log_g(cm$b, g_old) - log_g(b_new, g_new)
        if (isTRUE(log(runif(1)) < lr)) { cm$m <- m_new; cm$b <- b_new; cm$ll <- ll_new }
      }
    }
  }
  ro_scale_move(cm, beta, adapt, rate)
}

#' Joint rescaling (Omega, a, b) -> (S_c Omega S_c, a / c, b / c^{m+1}), S_c = diag(1, c^{1/2}, ..., c^{1/2}).
ro_scale_move <- function(cm, beta, adapt, rate) {
  logc <- exp(cm$tune$log_sc) * rnorm(1)
  cs <- exp(logc)
  sc <- c(1, rep(sqrt(cs), cm$p - 1))
  Phi_new <- sweep(cm$Phi, 2, sc, "*")                  # Omega' = S_c Omega S_c  <=>  Phi' = Phi S_c
  Om_new <- crossprod(Phi_new)
  a_new <- cm$a / cs
  b_new <- cm$b / cs^(cm$m + 1)
  sp <- spec_of(cm, Om_new)
  ll_new <- if (is.null(sp)) -Inf else ro_ll(cm, sp$lam, sp$W, a_new, b_new, cm$m)
  deg1 <- sum(cm$adj[1, ])
  nE <- sum(cm$adj[upper.tri(cm$adj)])
  log_jac <- logc * ((cm$p - 1) + (nE - deg1) + 0.5 * deg1 - 1 - (cm$m + 1))
  pacc <- 0
  if (is.finite(ll_new)) {
    ld_old <- 2 * sum(log(diag(cm$Phi)))
    ld_new <- 2 * sum(log(diag(Phi_new)))
    lr <- beta * (ll_new - cm$ll) + 0.5 * (cm$delta - 2) * (ld_new - ld_old) -
      0.5 * cm$z * (sum(Om_new * cm$D) - sum(cm$Omega * cm$D)) +
      ro_log_prior_ab(a_new, cm$lam_a) - ro_log_prior_ab(cm$a, cm$lam_a) +
      ro_log_prior_ab(b_new, cm$lam_b) - ro_log_prior_ab(cm$b, cm$lam_b) + log_jac
    pacc <- acc_prob(lr)
  }
  if (pacc > 0 && runif(1) < pacc) {
    cm$Phi <- Phi_new; cm$Omega <- Om_new; cm$a <- a_new; cm$b <- b_new; cm$ll <- ll_new
    cm$lam <- sp$lam; cm$U <- sp$U; cm$W <- sp$W
  }
  if (adapt) cm$tune$log_sc <- cm$tune$log_sc + rate * (pacc - 0.3)
}

# ---- STRUCTURED-FP (Section S3) ----------------------------------------------------------------------
#' Spherical coordinates: alpha_k = cos(theta_k) prod_{i<k} sin(theta_i), alpha_p = prod sin(theta_i).
alpha_from_theta <- function(theta) {
  p <- length(theta) + 1
  alpha <- numeric(p)
  s <- 1
  for (k in seq_len(p - 1)) {
    alpha[k] <- cos(theta[k]) * s
    s <- s * sin(theta[k])
  }
  alpha[p] <- s
  alpha
}

fp_ll <- function(cm, lam, W, alpha) {
  eta <- polyval(alpha, lam)
  if (any(eta <= 0)) return(-Inf)
  spectral_ll(lam, W, cm$n, eta)
}

#' log of the surface element prod_{k=1}^{p-2} sin(theta_k)^{p-1-k}; -Inf outside the domain.
fp_log_jac <- function(theta) {
  p <- length(theta) + 1
  if (p < 3) return(0)
  s <- sin(theta[1:(p - 2)])
  if (any(s <= 0)) return(-Inf)
  sum((p - 1 - seq_len(p - 2)) * log(s))
}

fp_update <- function(cm, beta, adapt, it) {
  rate <- adapt_rate(it)
  p <- cm$p
  lik <- lik_spectral(list(spectral_group(cm$R, cm$alpha)))
  s <- dlr_sweep(cm$Phi, cm$adj, lik, beta, cm$ll, 1, cm$delta, cm$D, cm$tune$log_sd, fix11 = FALSE,
                 adapt = adapt, adapt_rate = rate)
  cm$Phi <- s$Phi; cm$Omega <- s$Omega; cm$tune$log_sd <- s$log_sd
  sp <- spec_of(cm, cm$Omega)
  cm$lam <- sp$lam; cm$U <- sp$U; cm$W <- sp$W
  cm$ll <- s$ll
  # angles: symmetric random walk, reflected on [0, pi] (wrapped on [0, 2 pi) for the last angle)
  lj <- fp_log_jac(cm$theta)
  for (k in seq_len(p - 1)) {
    th <- cm$theta
    x <- (th[k] + exp(cm$tune$log_st[k]) * rnorm(1)) %% (2 * pi)
    if (k < p - 1 && x > pi) x <- 2 * pi - x
    th[k] <- x
    lj_new <- fp_log_jac(th)
    al <- alpha_from_theta(th)
    ll_new <- fp_ll(cm, cm$lam, cm$W, al)
    pacc <- if (!is.finite(ll_new) || !is.finite(lj_new)) 0 else acc_prob(beta * (ll_new - cm$ll) + lj_new - lj)
    if (pacc > 0 && runif(1) < pacc) { cm$theta <- th; cm$alpha <- al; cm$ll <- ll_new; lj <- lj_new }
    if (adapt) cm$tune$log_st[k] <- cm$tune$log_st[k] + rate * (pacc - 0.3)
  }
  # scale move Omega -> c Omega (alpha fixed); Jacobian c^{|nu(G)|}
  logc <- exp(cm$tune$log_sc) * rnorm(1)
  cs <- exp(logc)
  Om_new <- cs * cm$Omega
  sp <- spec_of(cm, Om_new)
  ll_new <- if (is.null(sp)) -Inf else fp_ll(cm, sp$lam, sp$W, cm$alpha)
  pacc <- 0
  if (is.finite(ll_new)) {
    lr <- beta * (ll_new - cm$ll) + 0.5 * (cm$delta - 2) * p * logc - 0.5 * (cs - 1) * sum(cm$Omega * cm$D) +
      cm$nfree * logc
    pacc <- acc_prob(lr)
  }
  if (pacc > 0 && runif(1) < pacc) {
    cm$Omega <- Om_new; cm$Phi <- sqrt(cs) * cm$Phi; cm$ll <- ll_new
    cm$lam <- sp$lam; cm$U <- sp$U; cm$W <- sp$W
  }
  if (adapt) cm$tune$log_sc <- cm$tune$log_sc + rate * (pacc - 0.3)
}

# ---- SN-IND and MVGGM: two precision matrices ------------------------------------------------------------
#' sum_w R_w A R_w (symmetrized).
sym_quad <- function(R, A) {
  S <- matrix(0, nrow(A), ncol(A))
  for (w in seq_len(dim(R)[3])) S <- S + R[, , w] %*% A %*% R[, , w]
  0.5 * (S + t(S))
}

#' Inverse lower Cholesky factor Linv (A^{-1} = Linv'Linv) and log det A.
fixed_factor <- function(A) {
  Rc <- chol(A)
  list(Linv = t(backsolve(Rc, diag(nrow(A)))), ld = 2 * sum(log(diag(Rc))))
}

#' log det Q(A, B) from the eigenvalues g of Linv B Linv' (Proposition 3.2(b)), A = (Linv'Linv)^{-1}.
logdetQ_pair <- function(ff, B) {
  p <- nrow(B)
  C <- ff$Linv %*% B %*% t(ff$Linv)
  g <- eigen(0.5 * (C + t(C)), symmetric = TRUE, only.values = TRUE)$values
  if (min(g) <= 0) return(-Inf)
  G <- outer(g, g, "+")
  (p + 1) * ff$ld + sum(log(g)) + sum(log(G[upper.tri(G)]))
}

#' Log-likelihood of SN-IND or MVGGM at (Omega, Upsilon).
two_matrix_ll <- function(cm, Om, Up) {
  if (cm$n == 0) return(0)
  p <- cm$p
  S <- sym_quad(cm$R, Up)
  if (cm$type == "SNIND") {
    ld <- logdetQ_pair(fixed_factor(Om), Up)
    if (!is.finite(ld)) return(-Inf)
    -0.5 * cm$n * cm$q * log(2 * pi) + 0.5 * cm$n * ld - 0.5 * sum(Om * S)
  } else {
    ldO <- determinant(Om)$modulus
    ldU <- determinant(Up)$modulus
    as.numeric(-0.5 * cm$n * p^2 * log(2 * pi) + 0.5 * cm$n * p * (ldO + ldU) - 0.5 * sum(Om * S))
  }
}

two_log_prior <- function(cm, Om, Up) {
  k <- 0.5 * (cm$delta - 2)
  as.numeric(k * (determinant(Om)$modulus + determinant(Up)$modulus) - 0.5 * cm$z * sum(Om * cm$D) -
               0.5 * sum(Up * cm$D))
}

sn_update <- function(cm, beta, adapt, it) {
  rate <- adapt_rate(it)
  n <- cm$n
  cst <- -0.5 * n * cm$q * log(2 * pi)
  # Omega given Upsilon
  ff <- fixed_factor(cm$Ups)
  s <- dlr_sweep(cm$Phi, cm$adj, lik_sngen(ff$Linv, ff$ld, sym_quad(cm$R, cm$Ups), n, cst), beta, cm$ll,
                 cm$z, cm$delta, cm$D, cm$tune$log_sd, fix11 = TRUE, adapt = adapt, adapt_rate = rate)
  cm$Phi <- s$Phi; cm$Omega <- s$Omega; cm$ll <- s$ll; cm$tune$log_sd <- s$log_sd
  cm$z <- z_gibbs(cm)
  # Upsilon given Omega
  ff <- fixed_factor(cm$Omega)
  s <- dlr_sweep(cm$Phi_u, cm$adj_u, lik_sngen(ff$Linv, ff$ld, sym_quad(cm$R, cm$Omega), n, cst), beta, cm$ll,
                 1, cm$delta, cm$D, cm$tune$log_sd_u, fix11 = FALSE, adapt = adapt, adapt_rate = rate)
  cm$Phi_u <- s$Phi; cm$Ups <- s$Omega; cm$ll <- s$ll; cm$tune$log_sd_u <- s$log_sd
  two_scale_move(cm, beta, adapt, rate)
}

mv_update <- function(cm, beta, adapt, it) {
  rate <- adapt_rate(it)
  n <- cm$n
  p <- cm$p
  # Omega given Upsilon
  cst <- -0.5 * n * p^2 * log(2 * pi) + 0.5 * n * p * as.numeric(determinant(cm$Ups)$modulus)
  s <- dlr_sweep(cm$Phi, cm$adj, lik_mn(sym_quad(cm$R, cm$Ups), n, cst), beta, cm$ll, cm$z, cm$delta, cm$D,
                 cm$tune$log_sd, fix11 = TRUE, adapt = adapt, adapt_rate = rate)
  cm$Phi <- s$Phi; cm$Omega <- s$Omega; cm$tune$log_sd <- s$log_sd
  cm$z <- z_gibbs(cm)
  # Upsilon given Omega
  cm$ll <- two_matrix_ll(cm, cm$Omega, cm$Ups)
  cst <- -0.5 * n * p^2 * log(2 * pi) + 0.5 * n * p * as.numeric(determinant(cm$Omega)$modulus)
  s <- dlr_sweep(cm$Phi_u, cm$adj_u, lik_mn(sym_quad(cm$R, cm$Omega), n, cst), beta, cm$ll, 1, cm$delta, cm$D,
                 cm$tune$log_sd_u, fix11 = FALSE, adapt = adapt, adapt_rate = rate)
  cm$Phi_u <- s$Phi; cm$Ups <- s$Omega; cm$ll <- s$ll; cm$tune$log_sd_u <- s$log_sd
  two_scale_move(cm, beta, adapt, rate)
}

#' Joint rescaling (Omega, Upsilon) -> (S_c Omega S_c, Upsilon / c), S_c = diag(1, c^{1/2}, ..., c^{1/2}).
two_scale_move <- function(cm, beta, adapt, rate) {
  logc <- exp(cm$tune$log_sc) * rnorm(1)
  cs <- exp(logc)
  sc <- c(1, rep(sqrt(cs), cm$p - 1))
  Om_new <- cm$Omega * outer(sc, sc)
  Up_new <- cm$Ups / cs
  deg1 <- sum(cm$adj[1, ])
  nE <- sum(cm$adj[upper.tri(cm$adj)])
  log_jac <- logc * ((cm$p - 1) + (nE - deg1) + 0.5 * deg1 - cm$nfree_u)
  ll_new <- two_matrix_ll(cm, Om_new, Up_new)
  pacc <- 0
  if (is.finite(ll_new)) {
    lr <- beta * (ll_new - cm$ll) + two_log_prior(cm, Om_new, Up_new) - two_log_prior(cm, cm$Omega, cm$Ups) + log_jac
    pacc <- acc_prob(lr)
  }
  if (pacc > 0 && runif(1) < pacc) {
    Phi <- phi_from_omega(Om_new)
    Phi[1, 1] <- 1
    cm$Phi <- chol_complete(Phi, cm$adj)
    cm$Phi_u <- chol_complete(phi_from_omega(Up_new), cm$adj_u)
    cm$Omega <- crossprod(cm$Phi)
    cm$Ups <- crossprod(cm$Phi_u)
    cm$ll <- two_matrix_ll(cm, cm$Omega, cm$Ups)
  }
  if (adapt) cm$tune$log_sc <- cm$tune$log_sc + rate * (pacc - 0.3)
}
