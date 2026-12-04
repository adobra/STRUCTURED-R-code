# collapsed.R -- the sampler of the mixture model and of the hidden Markov model (Sections 4.3-4.6 of the
# manuscript; Sections S4.2 and S5 of the Supplementary Material).
#
# Model. N symmetric p x p matrices X_w with unobserved diagonals share the graph G, the precision matrix
# Omega (z Omega ~ Wis_G(3, I), omega_11 = 1) and the mean M (vecp(M) ~ N(0, tau2 I)). Given its
# component c_w = l, X_w ~ SN(M, Omega, Upsilon_l) with Upsilon_l = a_l I + b_l Omega^{m_l}, a_l, b_l ~ Exp(1)
# and p(m_l) proportional to rho^{m_l} on {1, ..., p - 1}. The links (a_l, b_l, m_l) are integrated out
# numerically (C routine C_cluster_logmarg, Eq. (15)), the weights or transition probabilities analytically:
#   mixture  mixture of finite mixtures (Eq. (10)), K ~ Poisson(1) | K >= 1, weights ~ Dir(1, ..., 1);
#   hmm      Eq. (17), K ~ Poisson(1) | K >= 1, rows of the transition matrix ~ Dir(1 + kappa 1{k = l}),
#            kappa uniform on {0, 1, 2, 5, 10}.
#
# The state of a chain is an environment `st` with the partition c (labels 1, ..., K+ in order of first
# appearance), Omega (and its Cholesky factor Phi), z, M, the completed matrices X, the links theta
# (a list indexed by the labels), kappa, the inverse temperature beta and the tuning parameters.
#
# One sweep (function sweep_collapsed), with the step numbers of Sections S4.2 and S5:
#   Step 1. single-week Gibbs updates of the allocations, links integrated out;
#   Step 2. eject and absorb moves (Nobile and Fearnside, 2007);
#   Step 3. sequentially-allocated merge-split moves (Dahl and Newcomb, 2022) if n_sams > 0;
#   Step 9. kappa (HMM only; Section S5), performed after the moves of the partition;
#   Step 4. moves on Omega with the links integrated out (spread, scale, joint random walk);
#   Step 5. the links given the partition, drawn exactly by rejection sampling (C routine);
#   Step 6. Omega and z given the links (DLR sweep) and three joint rescalings of (Omega, a_l, b_l);
#   Step 7. the shared mean M (Eq. (12));  Step 8. the diagonals (Eq. (14)).
# Steps 1-4 integrate the links out and Step 5 draws them from their conditional distribution, so the sweep is
# a partially collapsed Gibbs sampler (van Dyk and Park, 2008).

KAPPAS <- c(0, 1, 2, 5, 10)
K_EXTRA <- 60                                   # truncation of the sums over K >= K+ in the partition priors

#' Settings of the sampler.
collapsed_config <- function(p, alloc = c("mixture", "hmm"), rho = 0.5, tau2 = 10, alpha = 1, delta = 3,
                             n_gh = 13, prune = 60, omega_moves = c(spread = 4, scale = 4, rw = 4),
                             n_eject_absorb = 10, n_sams = 0) {
  alloc <- match.arg(alloc)
  ms <- seq_len(p - 1)
  gh <- gauss_hermite(n_gh)
  list(p = p, alloc = alloc, rho = rho, tau2 = tau2, alpha = alpha, delta = delta, prune = prune,
       ms = ms, logpm = ms * log(rho) - log(sum(rho^ms)), gh = gh, omega_moves = omega_moves,
       n_eject_absorb = n_eject_absorb, n_sams = n_sams, ix = vecp_index(p))
}

# ---- partition priors ----------------------------------------------------------------------------------
log_pK <- function(K) -1 - lgamma(K + 1) - log(1 - exp(-1))     # Poisson(1) conditioned on K >= 1

#' log p(c) for the mixture of finite mixtures (Eq. (14)).
log_prior_mixture <- function(c, alpha = 1) {
  n_l <- tabulate(canon(c))
  N <- length(c)
  Kp <- length(n_l)
  s <- sum(lgamma(n_l + alpha) - lgamma(alpha))
  K <- Kp:(Kp + K_EXTRA)
  logsumexp(log_pK(K) + lgamma(K + 1) - lgamma(K - Kp + 1) + lgamma(K * alpha) - lgamma(N + K * alpha) + s)
}

#' log p(c | kappa) for the hidden Markov model (Eq. (17)).
log_prior_hmm <- function(c, kappa, alpha = 1) {
  c <- canon(c)
  Kp <- max(c)
  N <- length(c)
  Tr <- matrix(0, Kp, Kp)
  for (w in seq_len(N - 1)) Tr[c[w], c[w + 1]] <- Tr[c[w], c[w + 1]] + 1
  A0 <- alpha + kappa * diag(Kp)
  nz <- Tr > 0
  cell <- sum(lgamma(Tr[nz] + A0[nz]) - lgamma(A0[nz]))
  nl <- rowSums(Tr)
  nl <- nl[nl > 0]
  K <- Kp:(Kp + K_EXTRA)
  lp <- vapply(K, function(k) -log(k) + cell + sum(lgamma(k * alpha + kappa) - lgamma(nl + k * alpha + kappa)), 0)
  logsumexp(log_pK(K) + lgamma(K + 1) - lgamma(K - Kp + 1) + lp)
}

log_prior_partition <- function(st, c) {
  if (st$cfg$alloc == "hmm") log_prior_hmm(c, st$kappa, st$cfg$alpha) else log_prior_mixture(c, st$cfg$alpha)
}

# ---- the marginal likelihood m(S) ------------------------------------------------------------------------
#' Eigen-decomposition of Omega used by m(S).
spec_omega <- function(Omega) eigen_sym(Omega)

#' log m(S) of Eq. (15) for the weeks idx at the eigen-decomposition sp of Omega; with want_draw, also a draw
#' of the link (a, b, m) of the component.
log_marginal <- function(st, sp, idx, want_draw = FALSE) {
  cfg <- st$cfg
  R <- st$X[, , idx, drop = FALSE] - as.vector(st$M)
  W <- rotated_sq(R, sp$vectors)
  .Call(C_cluster_logmarg, sp$values, W, as.double(length(idx)), as.double(st$beta), cfg$logpm,
        as.double(cfg$prune), cfg$gh$x, cfg$gh$w, as.logical(want_draw))
}

#' The counters of the exact draw of the links and of the mode search for m(S) in src/marginal.c, since the last
#' reset (the counters LINK_STATS and MODE_STATS of the Python code): link_stats gives the proposals, the accepted
#' draws, the bound exceedances (a proposal above its bound: the bound is raised and the draw restarted, which makes
#' that draw approximate) and the largest excess over a bound; mode_stats gives the orders whose mode was searched
#' and those for which the Newton iterations did not end at a mode and the fallback search was used (Section S4.2,
#' "Computing m(S)"). With reset = TRUE the counters are set to zero after they are read. They are counters of the
#' R process: a task resets them when it starts and reads them when it saves its results.
sampler_stats <- function(reset = FALSE) {
  v <- .Call(C_sampler_stats, as.logical(reset))
  list(link_stats = list(proposals = v[["proposals"]], accepted = v[["accepted"]], exceed = v[["exceed"]],
                         max_excess = v[["max_excess"]]),
       mode_stats = list(orders = v[["orders"]], fallback = v[["fallback"]]))
}

#' The counters of two runs together (a chain resumed from its checkpoint): sums, and the larger of the two largest
#' excesses. a may be NULL.
add_sampler_stats <- function(a, b) {
  if (is.null(a) || is.null(a$link_stats)) return(b)
  la <- a$link_stats; lb <- b$link_stats
  list(link_stats = list(proposals = la$proposals + lb$proposals, accepted = la$accepted + lb$accepted,
                         exceed = la$exceed + lb$exceed, max_excess = max(la$max_excess, lb$max_excess)),
       mode_stats = list(orders = a$mode_stats$orders + b$mode_stats$orders,
                         fallback = a$mode_stats$fallback + b$mode_stats$fallback))
}

#' One line on the counters of a list of runs (each with link_stats and mode_stats), as printed by summary45() and
#' application_progress(): acceptance rate and bound exceedances of the link draw, share of the fallback mode search.
format_sampler_stats <- function(runs) {
  ls <- Filter(Negate(is.null), lapply(runs, function(r) r$link_stats))
  ms <- Filter(Negate(is.null), lapply(runs, function(r) r$mode_stats))
  if (length(ls) == 0) return("no counters of the link draw in these results (run before they were recorded)")
  tot <- function(x, k) sum(vapply(x, function(z) as.numeric(z[[k]]), 0))
  out <- sprintf("link draw: %.0f draws, acceptance %.3f, bound exceedances %.0f (largest excess %.3g)",
                 tot(ls, "accepted"), tot(ls, "accepted") / max(tot(ls, "proposals"), 1), tot(ls, "exceed"),
                 max(vapply(ls, function(z) as.numeric(z$max_excess), 0)))
  if (length(ms) > 0)
    out <- paste0(out, sprintf("; mode search for m(S): fallback for %.0f of %.0f orders (%.3f%%)", tot(ms, "fallback"),
                               tot(ms, "orders"), 100 * tot(ms, "fallback") / max(tot(ms, "orders"), 1)))
  out
}

#' A function idx -> log m(S) that caches the values while Omega, M and the completed matrices are unchanged.
make_marg <- function(st) {
  sp <- spec_omega(st$Omega)
  cache <- new.env(hash = TRUE)
  function(idx) {
    key <- paste(sort(idx), collapse = ",")
    v <- cache[[key]]
    if (is.null(v)) {
      v <- log_marginal(st, sp, idx)$logm
      assign(key, v, envir = cache)
    }
    v
  }
}

# ---- initial state -----------------------------------------------------------------------------------------
#' Omega from its prior, M = 0, and the diagonals at their conditional means under (a, b, m) = (0.5, 1, 1).
init_collapsed <- function(adj, Xobs, c0, cfg) {
  p <- cfg$p
  st <- new.env()
  st$cfg <- cfg
  st$adj <- imat(adj)
  st$nfree <- n_free(adj)
  st$free <- free_elements(adj)
  o <- init_omega_constrained(adj, cfg$delta, diag(p))
  st$z <- o$z; st$Phi <- o$Phi; st$Omega <- o$Omega
  st$c <- canon(c0)
  st$M <- matrix(0, p, p)
  st$kappa <- 2
  st$beta <- 1
  st$log_sd <- rep(log(0.05), st$nfree)
  st$cm_tune <- c(spread = log(0.05), scale = log(0.05), rw = log(0.02))
  st$acc <- list(omega = numeric(6), eject_absorb = numeric(4), sams = numeric(4))
  st$adapting <- TRUE
  Q <- q_matrix(st$Omega, 0.5 * diag(p) + st$Omega)
  st$X <- set_diag(Xobs, cond_mean_diag(Xobs, st$M, diag_info(Q, cfg$ix), cfg$ix))
  draw_links(st)
  st
}

# ---- Steps 1, 2, 3 and 9: the partition and kappa ---------------------------------------------------------
#' Step 1: single-week Gibbs updates of the allocations, the links integrated out.
gibbs_labels <- function(st, marg) {
  N <- length(st$c)
  st$c <- canon(st$c)
  for (t in sample.int(N)) {
    labs <- sort(unique(st$c[-t]))
    cand <- c(labs, if (length(labs)) max(labs) + 1 else 1)
    lw <- numeric(length(cand))
    parts <- vector("list", length(cand))
    for (r in seq_along(cand)) {
      cnew <- st$c
      cnew[t] <- cand[r]
      members <- which(cnew == cand[r])
      others <- setdiff(members, t)
      lw[r] <- marg(members) - (if (length(others)) marg(others) else 0) + log_prior_partition(st, cnew)
      parts[[r]] <- cnew
    }
    st$c <- canon(parts[[sample_log_weights(lw)]])
  }
}

#' Step 2: eject and absorb moves (Nobile and Fearnside, 2007), with the links integrated out.
eject_absorb <- function(st, marg, n_moves = 10, AE = 1) {
  lbeta <- function(x, y) lgamma(x) + lgamma(y) - lgamma(x + y)
  p_eject <- function(K) if (K == 1) 1 else 0.5
  for (i in seq_len(n_moves)) {
    st$c <- canon(st$c)
    K <- max(st$c)
    lp_cur <- log_prior_partition(st, st$c)
    if (runif(1) < p_eject(K)) {                          # eject: split component j into A and B
      j <- sample.int(K, 1)
      idx <- which(st$c == j)
      if (length(idx) < 2) next
      out <- runif(length(idx)) < rbeta(1, AE, AE)
      if (all(out) || !any(out)) next
      A <- idx[!out]; B <- idx[out]
      cnew <- st$c
      cnew[B] <- K + 1
      st$acc$eject_absorb[1] <- st$acc$eject_absorb[1] + 1
      lr <- marg(A) + marg(B) - marg(idx) + log_prior_partition(st, cnew) - lp_cur +
        log(1 - p_eject(K + 1)) + log(2 / ((K + 1) * K)) - log(p_eject(K)) + log(K) - log(2) -
        lbeta(AE + length(A), AE + length(B)) + lbeta(AE, AE)
      if (isTRUE(log(runif(1)) < lr)) {
        st$c <- canon(cnew)
        st$acc$eject_absorb[2] <- st$acc$eject_absorb[2] + 1
      }
    } else {                                              # absorb: merge components j and k
      jk <- sample.int(K, 2)
      A <- which(st$c == jk[1]); B <- which(st$c == jk[2])
      cnew <- st$c
      cnew[B] <- jk[1]
      st$acc$eject_absorb[3] <- st$acc$eject_absorb[3] + 1
      lr <- marg(c(A, B)) - marg(A) - marg(B) + log_prior_partition(st, cnew) - lp_cur +
        log(p_eject(K - 1)) - log(K - 1) + log(2) + lbeta(AE + length(A), AE + length(B)) - lbeta(AE, AE) -
        log(1 - p_eject(K)) - log(2 / (K * (K - 1)))
      if (isTRUE(log(runif(1)) < lr)) {
        st$c <- canon(cnew)
        st$acc$eject_absorb[4] <- st$acc$eject_absorb[4] + 1
      }
    }
  }
}

#' Step 3: sequentially-allocated merge-split moves (Dahl and Newcomb, 2022). Two weeks i != j are chosen. If they are in
#' the same component S, a split is proposed: i and j start two new components and the other weeks of S, in
#' random order, join that of i or of j with probabilities proportional to m(S_i + k)/m(S_i) and
#' m(S_j + k)/m(S_j). Otherwise the merge of their components is proposed. The acceptance ratio uses the
#' probability of the sequential allocation, so the move is reversible for any partition prior.
sams_split_merge <- function(st, marg, n_moves = 5) {
  N <- length(st$c)
  for (r in seq_len(n_moves)) {
    st$c <- canon(st$c)
    ij <- sample.int(N, 2)
    i <- ij[1]; j <- ij[2]
    same <- st$c[i] == st$c[j]
    if (same) {
      S <- which(st$c == st$c[i])
      others <- setdiff(S, c(i, j))
    } else {
      Si <- which(st$c == st$c[i]); Sj <- which(st$c == st$c[j])
      others <- setdiff(c(Si, Sj), c(i, j))
    }
    others <- others[sample.int(length(others))]          # random order (sample.int(0) is empty)
    A <- i; B <- j
    log_q <- 0
    for (k in others) {
      la <- marg(c(A, k)) - marg(A)
      lb <- marg(c(B, k)) - marg(B)
      mx <- max(la, lb)
      pa <- exp(la - mx) / (exp(la - mx) + exp(lb - mx))
      to_a <- if (same) runif(1) < pa else st$c[k] == st$c[i]
      pa <- min(max(pa, 1e-300), 1 - 1e-16)
      log_q <- log_q + if (to_a) log(pa) else log(1 - pa)
      if (to_a) A <- c(A, k) else B <- c(B, k)
    }
    lp_cur <- log_prior_partition(st, st$c)
    cnew <- st$c
    if (same) {
      cnew[B] <- max(st$c) + 1
      lr <- marg(A) + marg(B) - marg(S) + log_prior_partition(st, cnew) - lp_cur - log_q
      st$acc$sams[1] <- st$acc$sams[1] + 1
    } else {
      cnew[cnew == st$c[j]] <- st$c[i]
      lr <- marg(c(A, B)) - marg(Si) - marg(Sj) + log_prior_partition(st, cnew) - lp_cur + log_q
      st$acc$sams[3] <- st$acc$sams[3] + 1
    }
    if (isTRUE(log(runif(1)) < lr)) {
      st$c <- canon(cnew)
      k <- if (same) 2 else 4
      st$acc$sams[k] <- st$acc$sams[k] + 1
    }
  }
}

#' Step 9 (Section S5): kappa from its discrete full conditional (HMM).
update_kappa <- function(st) {
  lk <- vapply(KAPPAS, function(k) log_prior_hmm(st$c, k, st$cfg$alpha), 0)
  st$kappa <- KAPPAS[sample_log_weights(lk)]
}

# ---- Step 4: Omega with the links integrated out ---------------------------------------------------------
#' Spread, scale and joint random-walk moves of Omega with the links integrated out (Step 4 of Section S4.2).
collapsed_omega_moves <- function(st, marg) {
  cfg <- st$cfg
  p <- cfg$p
  labs <- sort(unique(st$c))
  log_post <- function(Om) {
    sp <- spec_omega(Om)
    if (sp$values[1] <= 0) return(-Inf)
    lm <- sum(vapply(labs, function(l) log_marginal(st, sp, which(st$c == l))$logm, 0))
    lm + 0.5 * (cfg$delta - 2) * sum(log(sp$values)) - 0.5 * st$z * sum(diag(Om))
  }
  cur <- sum(vapply(labs, function(l) marg(which(st$c == l)), 0)) +
    0.5 * (cfg$delta - 2) * as.numeric(determinant(st$Omega)$modulus) - 0.5 * st$z * sum(diag(st$Omega))
  nE <- sum(st$adj[upper.tri(st$adj)])
  deg1 <- sum(st$adj[1, ])
  offd <- st$free[st$free[, 1] != st$free[, 2], , drop = FALSE]
  for (kind in c("spread", "scale", "rw")) {
    kk <- match(kind, c("spread", "scale", "rw"))
    for (r in seq_len(cfg$omega_moves[[kind]])) {
      s <- exp(st$cm_tune[[kind]])
      if (kind == "spread") {                             # Omega' = diag(Omega) + g (Omega - diag(Omega))
        lg <- s * rnorm(1)
        Dg <- diag(diag(st$Omega))
        Om_new <- Dg + exp(lg) * (st$Omega - Dg)
        log_jac <- lg * nE
      } else if (kind == "scale") {                       # Omega' = S_g Omega S_g, S_g = diag(1, g^{1/2}, ...)
        lg <- s * rnorm(1)
        sc <- c(1, rep(exp(0.5 * lg), p - 1))
        Om_new <- st$Omega * outer(sc, sc)
        log_jac <- lg * ((p - 1) + (nE - deg1) + 0.5 * deg1)
      } else {                                            # random walk on the free off-diagonal phi_ij
        Phi <- st$Phi
        Phi[offd] <- Phi[offd] + s * rnorm(nrow(offd))
        Phi <- chol_complete(Phi, st$adj)
        Om_new <- crossprod(Phi)
        log_jac <- 0
      }
      new <- log_post(Om_new)
      st$acc$omega[2 * kk - 1] <- st$acc$omega[2 * kk - 1] + 1
      ok <- is.finite(new) && isTRUE(log(runif(1)) < new - cur + log_jac)
      if (ok) {
        Om_new <- 0.5 * (Om_new + t(Om_new))
        Phi <- phi_from_omega(Om_new)
        Phi[1, 1] <- 1
        st$Phi <- chol_complete(Phi, st$adj)
        st$Omega <- crossprod(st$Phi)
        cur <- new
        st$acc$omega[2 * kk] <- st$acc$omega[2 * kk] + 1
      }
      if (st$adapting) st$cm_tune[[kind]] <- st$cm_tune[[kind]] + 0.05 * ((if (ok) 1 else 0) - 0.3)
    }
  }
}

# ---- Step 5: the links given the partition ------------------------------------------------------------------
draw_links <- function(st) {
  sp <- spec_omega(st$Omega)
  labs <- sort(unique(st$c))
  st$theta <- lapply(labs, function(l) {
    lk <- log_marginal(st, sp, which(st$c == l), want_draw = TRUE)$link
    list(a = lk[1], b = lk[2], m = as.integer(lk[3]))
  })
}

# ---- Step 6: Omega and z given the links; rescaling ------------------------------------------------------------
#' The groups of completed matrices of the components, for the spectral likelihood (C routines).
link_groups <- function(st, theta = st$theta) {
  lapply(seq_along(theta), function(l) {
    th <- theta[[l]]
    spectral_group(st$X[, , st$c == l, drop = FALSE] - as.vector(st$M), ro_coef(th$a, th$b, th$m))
  })
}

#' Log-likelihood of the completed matrices given all the parameters (also used for the tempering swaps).
complete_loglik <- function(st, Omega = st$Omega, theta = st$theta)
  .Call(C_spectral_loglik, dmat(Omega), link_groups(st, theta))

omega_step <- function(st, it) {
  cfg <- st$cfg
  p <- cfg$p
  ll0 <- complete_loglik(st)
  s <- dlr_sweep(st$Phi, st$adj, lik_spectral(link_groups(st)), st$beta, ll0, st$z, cfg$delta, diag(p),
                 st$log_sd, fix11 = TRUE, adapt = st$adapting, adapt_rate = 0.5 / sqrt(it + 1))
  st$Phi <- s$Phi; st$Omega <- s$Omega; st$log_sd <- s$log_sd
  shape <- p * (cfg$delta - 2) / 2 + st$nfree
  st$z <- rgamma(1, shape = shape, rate = 0.5 * sum(diag(st$Omega)))
}

#' (Omega, a_l, b_l) -> (S_c Omega S_c, a_l / c, b_l / c^{m_l + 1}) for all the components at once.
scale_move <- function(st, log_s = log(0.05)) {
  cfg <- st$cfg
  p <- cfg$p
  logc <- exp(log_s) * rnorm(1)
  cs <- exp(logc)
  sc <- c(1, rep(sqrt(cs), p - 1))
  Phi_new <- sweep(st$Phi, 2, sc, "*")
  Om_new <- crossprod(Phi_new)
  th_new <- lapply(st$theta, function(th) list(a = th$a / cs, b = th$b / cs^(th$m + 1), m = th$m))
  ll_new <- complete_loglik(st, Om_new, th_new)
  if (!is.finite(ll_new)) return(FALSE)
  ll_old <- complete_loglik(st)
  nE <- sum(st$adj[upper.tri(st$adj)])
  deg1 <- sum(st$adj[1, ])
  ms <- vapply(st$theta, function(th) th$m, 0)
  log_jac <- logc * ((p - 1) + (nE - deg1) + 0.5 * deg1 - sum(ms + 2))
  ld_old <- 2 * sum(log(diag(st$Phi)))
  ld_new <- 2 * sum(log(diag(Phi_new)))
  lp_ab <- sum(mapply(function(o, n) -(n$a - o$a) - (n$b - o$b), st$theta, th_new))
  lr <- st$beta * (ll_new - ll_old) + 0.5 * (cfg$delta - 2) * (ld_new - ld_old) -
    0.5 * st$z * (sum(diag(Om_new)) - sum(diag(st$Omega))) + lp_ab + log_jac
  if (isTRUE(log(runif(1)) < lr)) {
    st$Phi <- Phi_new; st$Omega <- Om_new; st$theta <- th_new
    return(TRUE)
  }
  FALSE
}

# ---- Steps 7 and 8: the mean and the diagonals -------------------------------------------------------------
link_q <- function(st, th) q_matrix(st$Omega, th$a * diag(st$cfg$p) + th$b * mat_power(st$Omega, th$m))

#' Gibbs update of the off-diagonal part mu_O of vecp(M) given the completed matrices (Step 7 of Section S4.2;
#' Eq. (12) of the main article). The diagonal mu_D of M is fixed at zero: the observed off-diagonal elements
#' have marginal mean mu_O, so mu_D does not enter the observed-data likelihood, and with the independent
#' N(0, tau2 I) prior its posterior would equal its prior (Section 4.4 of the main article). Fixing it leaves the
#' posterior of every other quantity unchanged. The full conditional of mu_O has precision
#' tau2^{-1} I + sum_l n_l Q_{l,OO} and right-hand side sum_l (Q_l sum_{w in l} x_w)_O, with x_w the completed vecp(X_w).
draw_shared_mean <- function(st) {
  cfg <- st$cfg
  ix <- cfg$ix
  o <- ix$opos
  q <- length(o)
  prec <- diag(q) / cfg$tau2
  rhs <- numeric(q)
  for (l in seq_along(st$theta)) {
    Q <- link_q(st, st$theta[[l]])
    idx <- which(st$c == l)
    prec <- prec + st$beta * length(idx) * Q[o, o]
    rhs <- rhs + st$beta * as.vector(Q %*% rowSums(vecp(st$X[, , idx, drop = FALSE], ix)))[o]
  }
  Rc <- chol(prec)
  v <- numeric(length(ix$I))
  v[o] <- backsolve(Rc, forwardsolve(t(Rc), rhs) + rnorm(q))
  st$M <- unvecp(v, ix)
}

diag_step <- function(st, Xobs) {
  ix <- st$cfg$ix
  for (l in seq_along(st$theta)) {
    idx <- which(st$c == l)
    info <- diag_info(link_q(st, st$theta[[l]]), ix)
    dhat <- cond_mean_diag(Xobs[, , idx, drop = FALSE], st$M, info, ix)
    st$X[, , idx] <- set_diag(st$X[, , idx, drop = FALSE], draw_diag(dhat, info, st$beta))
  }
}

# ---- one sweep ----------------------------------------------------------------------------------------------
#' One sweep of the sampler at the inverse temperature st$beta; it = 0, 1, ...; the proposal scales are
#' adapted while it < n_adapt.
sweep_collapsed <- function(st, Xobs, it, n_adapt) {
  st$adapting <- it < n_adapt
  marg <- make_marg(st)            # m(S) cached while Omega, M and the completed matrices are unchanged
  gibbs_labels(st, marg)
  eject_absorb(st, marg, n_moves = st$cfg$n_eject_absorb)
  if (st$cfg$n_sams > 0) sams_split_merge(st, marg, n_moves = st$cfg$n_sams)
  if (st$cfg$alloc == "hmm") update_kappa(st)
  collapsed_omega_moves(st, marg)
  draw_links(st)
  omega_step(st, it)
  for (r in 1:3) scale_move(st)
  draw_shared_mean(st)
  diag_step(st, Xobs)
  invisible(st)
}

#' Log-likelihood of the observed off-diagonal entries given the current links (diagonals integrated out).
observed_loglik <- function(st, Xobs) {
  ix <- st$cfg$ix
  sp <- spec_omega(st$Omega)
  tot <- 0
  for (l in seq_along(st$theta)) {
    th <- st$theta[[l]]
    eta <- th$a + th$b * sp$values^th$m
    Ups <- sp$vectors %*% (eta * t(sp$vectors))
    tot <- tot + observed_ll(Xobs[, , st$c == l, drop = FALSE], st$M, st$Omega, Ups, ix,
                             ldQ = logdetQ_spectral(sp$values, eta))
  }
  tot
}

#' The structured share of a component, mean over the eigenvalues lam of Omega of b lam^m / (a + b lam^m).
structured_share <- function(th, lam) mean(th$b * lam^th$m / (th$a + th$b * lam^th$m))
