# ci_tests.R -- the Bayesian tests of conditional independence between overlaps (Section 4.1 of the manuscript;
# Section 6.2 and Table 7; Section S6 and Table S2 of the Supplementary Material), and the check of the
# condition of Proposition 4.2 (Section 4.2).
#
# For a week w in component l, the partial correlation of the overlaps x_ij and x_gh given all the other
# elements of the completed sociomatrix is rho = -Q_l[(ij),(gh)] / sqrt(Q_l[(ij),(ij)] Q_l[(gh),(gh)]), with
# Q_l = D'(Omega x Upsilon_l)D and Q_l[(ij),(gh)] = Omega_ig Upsilon_jh + Omega_ih Upsilon_jg + Omega_jg Upsilon_ih
# + Omega_jh Upsilon_ig (Proposition 3.4(a)). It is zero for every value of the parameters unless the order m_l
# is at least m*({i,j}, {g,h}) of Eq. (4) (Corollary 4.1). For the structurally dependent pairs we test
# H0: |rho| <= eps against H1: |rho| > eps (eps = 0.1). The Bayes factor is the ratio of the posterior odds,
# estimated from the posterior draws (when no draw falls in H0, one of the R draws is counted in H0, so that the
# odds are R - 1, a conservative value), to the prior odds, estimated from exact draws from the prior for each
# order m and combined with the weights Pr(m).
#
# Exact prior draws: the three graphs are chordal. In a perfect elimination order, the Cholesky factor Phi of
# K ~ Wis_G(3, I) (K = Phi'Phi) has no completed elements, and its free elements are independent:
# phi_ii^2 ~ chi^2(3 + v_i), v_i the number of neighbours of i that come later in the order, and phi_ij ~ N(0, 1)
# on the edges (Atay-Kayis and Massam, 2005). Omega = K / k_11 (Section 4.2).
#
# Given only the other observed overlaps, the precision matrix of the overlaps of a week in component l is
# P_l = Q_l,OO - Q_l,OD Q_l,DD^{-1} Q_l,DO (Eq. (11)), and the same test applied to
# rho_obs = -P_l[a,b] / sqrt(P_l[a,a] P_l[b,b]) gives Table S2. P_l keeps structural zeros: Q_l,DD = Omega o
# Upsilon_l is block diagonal over the connected components of G, and an overlap between individuals of two
# components has a zero row in Q_l,OD, so P_l[a,b] = 0 for every order when m* = Inf and the four individuals
# of a and b are not all in one component; such pairs are not tested.
#
# Conventions: the overlaps x_ij, i < j, are numbered row by row (the order of the off-diagonal coordinates of
# vecp(X)), and the pairs of distinct overlaps (u, v), u < v, row by row (the order of numpy.triu_indices in the
# Python code, so that the results can be compared pair by pair).

CI_EPS <- 0.1
INF_DIST <- 1e6

#' The overlaps (I, J), I < J, and the pairs of distinct overlaps (u, v), u < v.
overlap_index <- function(p) {
  I <- rep(seq_len(p - 1), times = (p - 1):1)
  J <- unlist(lapply(seq_len(p - 1), function(i) (i + 1):p))
  n <- length(I)
  u <- rep(seq_len(n - 1), times = (n - 1):1)
  v <- unlist(lapply(seq_len(n - 1), function(k) (k + 1):n))
  list(p = p, n = n, I = I, J = J, u = u, v = v)
}

#' Graph distances (INF_DIST between vertices of different connected components), by breadth-first search.
graph_distances <- function(adj) {
  p <- nrow(adj)
  d <- matrix(INF_DIST, p, p)
  nb <- lapply(seq_len(p), function(i) which(adj[i, ] != 0))
  for (s in seq_len(p)) {
    d[s, s] <- 0
    frontier <- s
    while (length(frontier) > 0) {
      nxt <- integer(0)
      for (x in frontier) for (y in nb[[x]]) {
        if (d[s, y] == INF_DIST) {
          d[s, y] <- d[s, x] + 1
          nxt <- c(nxt, y)
        }
      }
      frontier <- nxt
    }
  }
  d
}

#' For the pairs of overlaps sel: m* of Eq. (4) (INF_DIST if infinite), whether the two overlaps share an
#' individual, and whether their four individuals belong to one connected component of the graph.
pair_types <- function(dG, ov, sel = seq_along(ov$u)) {
  a <- ov$I[ov$u[sel]]; b <- ov$J[ov$u[sel]]; g <- ov$I[ov$v[sel]]; h <- ov$J[ov$v[sel]]
  mu <- function(d1, d2) ifelse(pmin(d1, d2) <= 1, pmax(d1, d2), INF_DIST)
  mstar <- pmin(mu(dG[cbind(a, g)], dG[cbind(b, h)]), mu(dG[cbind(a, h)], dG[cbind(b, g)]))
  shared <- (a == g) | (a == h) | (b == g) | (b == h)
  same <- dG[cbind(a, b)] < INF_DIST & dG[cbind(a, g)] < INF_DIST & dG[cbind(a, h)] < INF_DIST
  list(mstar = mstar, shared = shared, same = same)
}

#' Type of a pair of overlaps: "A" (m* = 1, shared individual), "B" (m* = 1, four distinct individuals),
#' "C" (2 <= m* < Inf) or "D" (m* = Inf).
type_of <- function(ty) {
  ifelse(ty$mstar <= 1, ifelse(ty$shared, "A", "B"), ifelse(ty$mstar < INF_DIST, "C", "D"))
}

#' Linear indices (in a p x p matrix) needed to evaluate the elements of Q for the pairs sel and the diagonal
#' elements of Q for all the overlaps.
q_index <- function(ov, sel) {
  p <- ov$p
  L <- function(r, c) r + (c - 1L) * p
  a <- ov$I[ov$u[sel]]; b <- ov$J[ov$u[sel]]; g <- ov$I[ov$v[sel]]; h <- ov$J[ov$v[sel]]
  list(ag = L(a, g), bh = L(b, h), ah = L(a, h), bg = L(b, g),
       ii = L(ov$I, ov$I), jj = L(ov$J, ov$J), ij = L(ov$I, ov$J), ji = L(ov$J, ov$I),
       u = ov$u[sel], v = ov$v[sel])
}

#' Diagonal elements Q[(ij),(ij)] of Q for all the overlaps.
q_diag <- function(Om, Ups, qi)
  Om[qi$ii] * Ups[qi$jj] + Om[qi$ij] * Ups[qi$ji] + Om[qi$ji] * Ups[qi$ij] + Om[qi$jj] * Ups[qi$ii]

#' Elements Q[(ij),(gh)] for the pairs of q_index().
q_pairs <- function(Om, Ups, qi)
  Om[qi$ag] * Ups[qi$bh] + Om[qi$ah] * Ups[qi$bg] + Om[qi$bg] * Ups[qi$ah] + Om[qi$bh] * Ups[qi$ag]

#' |rho| for the pairs of q_index() (partial correlations given all the other elements, diagonal included).
abs_rho_q <- function(Om, Ups, qi) {
  d <- q_diag(Om, Ups, qi)
  abs(q_pairs(Om, Ups, qi)) / sqrt(d[qi$u] * d[qi$v])
}

#' Upsilon = a I + b Omega^m from the eigen-decomposition e of Omega.
ups_from_link <- function(e, a, b, m) e$vectors %*% ((a + b * e$values^m) * t(e$vectors))

#' The symmetric matrix with upper triangle (diagonal included, column by column) v.
sym_from_upper <- function(v, p) {
  M <- matrix(0, p, p)
  M[upper.tri(M, diag = TRUE)] <- v
  M + t(M) - diag(diag(M))
}

# ---- draws ------------------------------------------------------------------------------------------------
#' The post-burn-in draws of a model that carry Omega (recorded by run_app_chain after the burn-in), every
#' thin-th one: Omega (one row per draw, upper triangle), and the allocations and links of the weeks.
app_draws <- function(out_dir, model, burn, thin = 1) {
  Om <- list(); A <- list(); B <- list(); Mm <- list(); Cc <- list()
  for (ch in load_app_chains(out_dir, model, burn)) {
    h <- ch$hist
    keep <- which(!vapply(h, function(x) is.null(x$Om), TRUE))
    if (length(keep) == 0) next
    keep <- keep[seq(1, length(keep), by = thin)]
    Om[[length(Om) + 1]] <- t(vapply(h[keep], function(x) x$Om, numeric(length(h[[keep[1]]]$Om))))
    N <- length(h[[keep[1]]]$c)
    A[[length(A) + 1]] <- t(vapply(h[keep], function(x) as.numeric(x$a), numeric(N)))
    B[[length(B) + 1]] <- t(vapply(h[keep], function(x) as.numeric(x$b), numeric(N)))
    Mm[[length(Mm) + 1]] <- t(vapply(h[keep], function(x) as.numeric(x$m), numeric(N)))
    Cc[[length(Cc) + 1]] <- t(vapply(h[keep], function(x) as.numeric(x$c), numeric(N)))
  }
  if (length(Om) == 0) stop("no draws of Omega for ", model, " (they are recorded after the burn-in)")
  list(Om = do.call(rbind, Om), a = do.call(rbind, A), b = do.call(rbind, B), m = do.call(rbind, Mm),
       c = do.call(rbind, Cc))
}

#' Split the indices 1, ..., n into k contiguous chunks.
chunks_of <- function(n, k) {
  k <- max(1, min(k, n))
  split(seq_len(n), cut(seq_len(n), k, labels = FALSE))
}

# ---- posterior odds (Table 7) --------------------------------------------------------------------------------
#' Posterior counts of |rho| > eps for every week of a model and every pair of overlaps that is structurally
#' dependent in some week (for at least one sampled order of that week). Saved in
#' out_dir/tables/ci_post_<model>.rds and reused if present (delete the file to recompute).
ci_posterior <- function(out_dir, model, burn, thin = 2, eps = CI_EPS, cores = 1) {
  f <- file.path(out_dir, "tables", sprintf("ci_post_%s_eps%g_thin%d_burn%d.rds", model, eps, thin, burn))
  dr <- app_draws(out_dir, model, burn, thin)
  if (file.exists(f)) {                              # reused only if computed from the same draws
    out <- readRDS(f)
    if (identical(out$R, nrow(dr$a)) && identical(out$c, dr$c) && identical(out$Om_sum, sum(dr$Om))) return(out)
  }
  g <- strsplit(model, "_")[[1]][2]
  adj <- load_graphs()[[g]]
  p <- nrow(adj)
  ov <- overlap_index(p)
  ty <- pair_types(graph_distances(adj), ov)
  R <- nrow(dr$a); N <- ncol(dr$a)
  m_week <- apply(dr$m, 2, max)                      # tested pairs of week w: m* <= largest sampled order of w
  sel <- which(ty$mstar <= max(m_week))
  qi <- q_index(ov, sel)
  parts <- parallel::mclapply(chunks_of(R, cores), function(rows) {
    n_above <- matrix(0L, N, length(sel))
    s_abs <- matrix(0, N, length(sel))
    for (r in rows) {
      Om <- sym_from_upper(dr$Om[r, ], p)
      e <- eigen_sym(Om)
      cache <- list()
      for (w in seq_len(N)) {
        key <- paste(dr$a[r, w], dr$b[r, w], dr$m[r, w])
        if (is.null(cache[[key]]))
          cache[[key]] <- abs_rho_q(Om, ups_from_link(e, dr$a[r, w], dr$b[r, w], dr$m[r, w]), qi)
        rho <- cache[[key]]
        n_above[w, ] <- n_above[w, ] + (rho > eps)
        s_abs[w, ] <- s_abs[w, ] + rho
      }
    }
    list(n_above = n_above, s_abs = s_abs)
  }, mc.cores = cores)
  n_above <- Reduce(`+`, lapply(parts, `[[`, "n_above"))
  s_abs <- Reduce(`+`, lapply(parts, `[[`, "s_abs"))
  out <- list(model = model, graph = g, R = R, N = N, eps = eps, sel = sel, m_week = m_week,
              n_above = n_above, mean_abs = s_abs / R, c = dr$c, Om_sum = sum(dr$Om))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  save_atomic(out, f)
  out
}

# ---- prior odds ------------------------------------------------------------------------------------------------
#' Maximum cardinality search visit order (Tarjan and Yannakakis, 1984).
mcs_order <- function(adj) {
  p <- nrow(adj)
  w <- integer(p); seen <- logical(p); ord <- integer(p)
  for (t in seq_len(p)) {
    cand <- which(!seen)
    v <- cand[which.max(w[cand])]
    ord[t] <- v
    seen[v] <- TRUE
    nb <- which(adj[v, ] != 0 & !seen)
    w[nb] <- w[nb] + 1L
  }
  ord
}

#' TRUE if, in the vertex order of adjp, the later neighbours of every vertex are pairwise adjacent (then the
#' Cholesky factor of a matrix in P_G has no completed elements).
is_perfect_elimination <- function(adjp) {
  p <- nrow(adjp)
  for (k in seq_len(p)) {
    later <- which(adjp[k, ] != 0 & seq_len(p) > k)
    if (length(later) > 1) {
      sub <- adjp[later, later, drop = FALSE]
      if (any(sub[upper.tri(sub)] == 0)) return(FALSE)
    }
  }
  TRUE
}

#' A perfect elimination order of a chordal graph (the reverse of the maximum cardinality search order).
elimination_order <- function(adj) {
  o <- mcs_order(adj)
  for (ord in list(rev(o), o)) if (is_perfect_elimination(adj[ord, ord, drop = FALSE])) return(ord)
  stop("the graph is not chordal")
}

#' Exact draw K ~ Wis_G(delta, I) for a graph whose vertex order is a perfect elimination order.
rgwishart_akm <- function(adjp, delta = 3) {
  p <- nrow(adjp)
  Phi <- matrix(0, p, p)
  for (i in seq_len(p)) {
    later <- if (i < p) i + which(adjp[i, (i + 1):p] != 0) else integer(0)
    Phi[i, i] <- sqrt(rchisq(1, delta + length(later)))
    if (length(later) > 0) Phi[i, later] <- rnorm(length(later))
  }
  crossprod(Phi)
}

#' Exact prior draw of Omega = K / k_11, K ~ Wis_G(delta, I), for a chordal graph (ord from elimination_order).
draw_omega_chordal <- function(adj, ord, delta = 3) {
  p <- nrow(adj)
  K <- matrix(0, p, p)
  K[ord, ord] <- rgwishart_akm(adj[ord, ord, drop = FALSE], delta)
  K / K[1, 1]
}

#' Prior probabilities pi1 = P(|rho| > eps) of the pairs sel (with m* = mstar) under the prior of Section 4.4:
#' separate exact draws of (Omega, a, b) for every order m = 1, ..., m_max (draws[m], the last value for the
#' larger orders), combined with the weights Pr(m) proportional to rho_m^m on {1, ..., p - 1}; the term of
#' m_max is used for the orders above m_max. Each conditional probability is estimated by
#' (count + 0.5) / (draws + 1). Returns pi1, its Monte Carlo standard error, and the bounds obtained with 0 and 1
#' for the orders above m_max.
ci_prior_probs <- function(adj, sel, mstar, eps = CI_EPS, draws = c(6000, 4000, 2000, 1000), m_max = 12,
                           rho_m = 0.5, delta = 3, cores = 1, label = "") {
  p <- nrow(adj)
  ov <- overlap_index(p)
  qi <- q_index(ov, sel)
  ord <- elimination_order(adj)
  tasks <- list()
  for (m in seq_len(m_max)) {
    Tm <- draws[min(m, length(draws))]
    starts <- seq(0, Tm - 1, by = 1000)
    for (s0 in starts) tasks[[length(tasks) + 1]] <- list(m = m, part = s0 %/% 1000, n = min(1000, Tm - s0))
  }
  res <- parallel::mclapply(tasks, function(tk) {
    set.seed(seed_of("ci-prior", label, tk$m, tk$part))
    act <- which(mstar <= tk$m)
    qa <- qi
    for (nm in c("ag", "bh", "ah", "bg", "u", "v")) qa[[nm]] <- qi[[nm]][act]
    cnt <- integer(length(act))
    for (t in seq_len(tk$n)) {
      Om <- draw_omega_chordal(adj, ord, delta)
      e <- eigen_sym(Om)
      Ups <- ups_from_link(e, rexp(1), rexp(1), tk$m)
      cnt <- cnt + (abs_rho_q(Om, Ups, qa) > eps)
    }
    list(m = tk$m, act = act, cnt = cnt, n = tk$n)
  }, mc.cores = cores, mc.preschedule = FALSE)
  phat <- matrix(0, m_max, length(sel))
  v <- matrix(0, m_max, length(sel))
  for (m in seq_len(m_max)) {
    rs <- Filter(function(r) r$m == m, res)
    act <- rs[[1]]$act
    cnt <- Reduce(`+`, lapply(rs, `[[`, "cnt"))
    Tm <- sum(vapply(rs, `[[`, 0, "n"))
    ph <- (cnt + 0.5) / (Tm + 1)
    phat[m, act] <- ph
    v[m, act] <- ph * (1 - ph) / Tm
  }
  pm <- rho_m^(seq_len(p - 1))
  pm <- pm / sum(pm)
  tail <- if (m_max < p - 1) sum(pm[(m_max + 1):(p - 1)]) else 0
  core <- as.vector(pm[seq_len(m_max)] %*% phat)
  list(sel = sel, mstar = mstar, pi1 = core + tail * phat[m_max, ], pi1_lo = core, pi1_hi = core + tail,
       se = sqrt(as.vector(pm[seq_len(m_max)]^2 %*% v)), draws = draws, m_max = m_max)
}

#' Prior probabilities for the pairs tested under graph g (both models), saved in
#' out_dir/tables/ci_prior_<g>.rds and reused if it covers these pairs with the same numbers of draws.
ci_prior <- function(out_dir, g, posts, eps = CI_EPS, draws = c(6000, 4000, 2000, 1000), m_max = 12, cores = 1) {
  f <- file.path(out_dir, "tables", sprintf("ci_prior_%s_eps%g.rds", g, eps))
  m_cap <- max(vapply(posts, function(z) max(z$m_week), 0))
  if (file.exists(f)) {
    pr <- readRDS(f)
    need <- sort(unique(unlist(lapply(posts, `[[`, "sel"))))
    if (identical(as.numeric(pr$draws), as.numeric(draws)) && pr$m_max >= max(m_max, m_cap) && all(need %in% pr$sel))
      return(pr)
  }
  adj <- load_graphs()[[g]]
  ov <- overlap_index(nrow(adj))
  ty <- pair_types(graph_distances(adj), ov)
  sel <- which(ty$mstar <= m_cap)
  pr <- ci_prior_probs(adj, sel, ty$mstar[sel], eps, draws, max(m_max, m_cap), cores = cores, label = g)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  save_atomic(pr, f)
  pr
}

# ---- Bayes factors, Table 7 and the numbers of Section 6.2 ------------------------------------------------
#' Bayes factors of week w of a model: list(pairs (indices into all the pairs of overlaps), B, type, post_odds,
#' prior_odds, mean_abs (posterior mean of |rho|), all_h1 (no posterior draw in H0)).
week_bayes_factors <- function(post, prior, ty_all, w) {
  k <- which(ty_all$mstar[post$sel] <= post$m_week[w])
  pairs <- post$sel[k]
  n1 <- post$n_above[w, k]
  R <- post$R
  post_odds <- ifelse(n1 == R, R - 1, n1 / pmax(R - n1, 1))
  pi1 <- prior$pi1[match(pairs, prior$sel)]
  prior_odds <- pi1 / (1 - pi1)
  ty <- list(mstar = ty_all$mstar[pairs], shared = ty_all$shared[pairs], same = ty_all$same[pairs])
  list(pairs = pairs, B = post_odds / prior_odds, type = type_of(ty), post_odds = post_odds,
       prior_odds = prior_odds, pi1 = pi1, mean_abs = post$mean_abs[w, k], all_h1 = n1 == R)
}

#' Number of pairs of each type and fractions with B >= 3.2 and B >= 100.
type_fractions <- function(B, type) {
  out <- list()
  for (t in c("A", "B", "C")) {
    s <- type == t
    out[[t]] <- c(n = sum(s), f32 = if (any(s)) mean(B[s] >= 3.2) else NA, f100 = if (any(s)) mean(B[s] >= 100) else NA)
  }
  out
}

#' The tests of Section 6.2 for the six models: posterior counts (ci_posterior), prior probabilities (ci_prior),
#' Bayes factors, Table 7 (by component of the point estimate of the partition of the mixture, as in the
#' manuscript, with the rows "all weeks"), written to out_dir/tables/table7.tex, and the numbers quoted in
#' Section 6.2, printed and written to out_dir/tables/ci_tests_summary.txt. Returns the Bayes factors.
ci_tests <- function(out_dir = "results_application", burn = APP_DEFAULTS$burn, thin = 2, eps = CI_EPS,
                     cores = 1, prior_draws = c(6000, 4000, 2000, 1000), m_max = 12) {
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  lines <- sprintf("Tests of conditional independence: eps = %g, every %d-th post-burn-in draw (burn-in %d sweeps)",
                   eps, thin, burn)
  say <- function(...) { s <- sprintf(...); cat(s, "\n"); lines <<- c(lines, s) }
  BF <- list()
  tex <- c("\\begin{tabular}{llrrrrrrrrr}", "\\toprule",
           " & & \\multicolumn{3}{c}{Type A} & \\multicolumn{3}{c}{Type B} & \\multicolumn{3}{c}{Type C}\\\\",
           "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
           "Graph & Weeks & $n$ & $\\geq 3.2$ & $\\geq 100$ & $n$ & $\\geq 3.2$ & $\\geq 100$ & $n$ & $\\geq 3.2$ & $\\geq 100$\\\\",
           "\\midrule")
  cell <- function(fr) {
    out <- character(0)
    for (t in c("A", "B", "C")) {
      x <- fr[[t]]
      out <- c(out, formatC(x[["n"]], format = "d", big.mark = ","),
               if (x[["n"]] == 0) c("--", "--") else sprintf("%.2f", c(x[["f32"]], x[["f100"]])))
    }
    paste(out, collapse = " & ")
  }
  graphs <- c("earn", "youth", "crime")
  for (gi in seq_along(graphs)) {
    g <- graphs[gi]
    adj <- load_graphs()[[g]]
    ov <- overlap_index(nrow(adj))
    ty_all <- pair_types(graph_distances(adj), ov)
    models <- paste(c("mixture", "hmm"), g, sep = "_")
    posts <- lapply(models, function(m) ci_posterior(out_dir, m, burn, thin, eps, cores))
    names(posts) <- models
    prior <- ci_prior(out_dir, g, posts, eps, prior_draws, m_max, cores)
    for (model in models) {
      post <- posts[[model]]
      BF[[model]] <- lapply(seq_len(post$N), function(w) week_bayes_factors(post, prior, ty_all, w))
    }
    say("\nG_%s: %d and %d posterior draws (mixture, HMM); prior: %s draws for m = 1, 2, ... (m_max = %d)",
        g, posts[[1]]$R, posts[[2]]$R, paste(prior$draws, collapse = ", "), prior$m_max)
    # prior odds by type (medians over the tested pairs of the mixture) and their Monte Carlo error
    bw <- BF[[models[1]]]
    allp <- unique(unlist(lapply(bw, `[[`, "pairs")))
    tyx <- type_of(list(mstar = ty_all$mstar[allp], shared = ty_all$shared[allp], same = ty_all$same[allp]))
    pi1 <- prior$pi1[match(allp, prior$sel)]
    rse <- prior$se[match(allp, prior$sel)] / pi1
    for (t in c("A", "B", "C")) if (any(tyx == t))
      say("  type %s: %d pairs, prior odds median %.3f [%.4f, %.2f], median relative MC s.e. of P(H1) %.3f",
          t, sum(tyx == t), median(pi1[tyx == t] / (1 - pi1[tyx == t])), min(pi1[tyx == t] / (1 - pi1[tyx == t])),
          max(pi1[tyx == t] / (1 - pi1[tyx == t])), median(rse[tyx == t]))
    # Table 7: components of the point estimate of the partition of the mixture, ordered by their first week
    est <- canon(binder_estimate(do.call(rbind, lapply(app_traces(out_dir, models[1], burn), function(z) z$c))))
    comps <- split(seq_along(est), est)
    comps <- comps[order(vapply(comps, min, 0))]
    rows <- character(0)
    say("  Table 7 rows (n, fraction >= 3.2, fraction >= 100 for types A, B, C), mixture:")
    for (k in seq_along(comps)) {
      ws <- comps[[k]]
      frs <- lapply(ws, function(w) type_fractions(bw[[w]]$B, bw[[w]]$type))
      dif <- 0
      for (fr in frs) for (t in c("A", "B", "C")) for (j in c("f32", "f100")) {
        x <- fr[[t]][[j]]; y <- frs[[1]][[t]][[j]]
        if (is.finite(x) && is.finite(y)) dif <- max(dif, abs(x - y))
      }
      lab <- paste(ws, collapse = ", ")
      rows <- c(rows, sprintf("%s & %s & %s\\\\", if (k == 1) sprintf("$G_{\\text{%s}}$", g) else "", lab, cell(frs[[1]])))
      say("    weeks %-12s %s   (largest difference from the other weeks of the component %.3f)", lab,
          gsub(" & ", "  ", cell(frs[[1]]), fixed = TRUE), dif)
    }
    # "all weeks": pairs tested in every week, with B >= 3.2 (>= 100) in every week
    common <- Reduce(intersect, lapply(bw, `[[`, "pairs"))
    Bmin <- do.call(pmin, lapply(bw, function(x) x$B[match(common, x$pairs)]))
    tyc <- type_of(list(mstar = ty_all$mstar[common], shared = ty_all$shared[common], same = ty_all$same[common]))
    fr_all <- type_fractions(Bmin, tyc)
    rows <- c(rows, sprintf(" & all weeks & %s\\\\", cell(fr_all)))
    say("    all weeks    %s", gsub(" & ", "  ", cell(fr_all), fixed = TRUE))
    tex <- c(tex, rows, if (gi < length(graphs)) "\\addlinespace")
    # nesting of the supported sets, supported pairs per week, every week's fractions
    for (model in models) {
      sets <- lapply(BF[[model]], function(x) x$pairs[x$B >= 3.2])
      cont <- 1
      for (w1 in seq_along(sets)) for (w2 in seq_along(sets)) if (w1 < w2) {
        s <- min(length(sets[[w1]]), length(sets[[w2]]))
        if (s > 0) cont <- min(cont, length(intersect(sets[[w1]], sets[[w2]])) / s)
      }
      say("  %s: supported pairs (B >= 3.2) per week %s; minimum containment of the smaller set %.3f", model,
          paste(lengths(sets), collapse = " "), cont)
    }
    for (w in seq_along(bw)) {
      fr <- type_fractions(bw[[w]]$B, bw[[w]]$type)
      comp_w <- Filter(function(cc) w %in% cc, comps)[[1]]
      say("    mixture week %2d (component of weeks %s): %s", w, paste(comp_w, collapse = ","),
          gsub(" & ", "  ", cell(fr), fixed = TRUE))
    }
    # mixture versus HMM
    agree <- agree_cat <- numeric(0)
    for (w in seq_along(bw)) {
      xm <- BF[[models[1]]][[w]]; xh <- BF[[models[2]]][[w]]
      cm <- intersect(xm$pairs, xh$pairs)
      Bm <- xm$B[match(cm, xm$pairs)]; Bh <- xh$B[match(cm, xh$pairs)]
      agree <- c(agree, mean((Bm >= 3.2) == (Bh >= 3.2)))
      cut4 <- function(x) findInterval(x, c(1, 3.2, 10, 100))
      agree_cat <- c(agree_cat, mean(cut4(Bm) == cut4(Bh)))
    }
    say("  mixture vs HMM: same supported status %.3f-%.3f, same Kass-Raftery category %.3f-%.3f of the pairs",
        min(agree), max(agree), min(agree_cat), max(agree_cat))
    # the strongest cases (week 1, mixture)
    x <- bw[[1]]
    o <- order(-x$mean_abs)[seq_len(min(5, length(x$pairs)))]
    for (k in o) {
      u <- ov$u[x$pairs[k]]; v <- ov$v[x$pairs[k]]
      ind <- c(ov$I[u], ov$J[u], ov$I[v], ov$J[v])
      others <- setdiff(ind, ind[duplicated(ind)])
      adj_others <- if (length(others) == 2) adj[others[1], others[2]] != 0 else NA
      say("    week 1: x_%d,%d and x_%d,%d: type %s, posterior mean |rho| %.3f, B = %.1f%s%s", ov$I[u], ov$J[u],
          ov$I[v], ov$J[v], x$type[k], x$mean_abs[k], x$B[k], if (x$all_h1[k]) " (no draw in H0)" else "",
          if (isTRUE(adj_others)) ", the two other individuals are adjacent" else "")
    }
  }
  tex <- c(tex, "\\bottomrule", "\\end{tabular}")
  writeLines(tex, file.path(out_dir, "tables", "table7.tex"))
  writeLines(lines, file.path(out_dir, "tables", "ci_tests_summary.txt"))
  invisible(BF)
}

# ---- tests given the observed overlaps only (Section S6, Table S2) ------------------------------------------
#' |rho_obs| for all the pairs of overlaps under (Omega, Upsilon_l) of order m (oi from obs_index()).
abs_rho_obs <- function(Om, Ups, m, oi) {
  qi <- oi$qi
  qd <- q_diag(Om, Ups, qi)
  I <- oi$ov$I; J <- oi$ov$J
  Qod <- Om[I, , drop = FALSE] * Ups[J, , drop = FALSE] + Om[J, , drop = FALSE] * Ups[I, , drop = FALSE]
  Cm <- Qod %*% backsolve(chol(Om * Ups), diag(nrow(Om)))   # Q_OD R^{-1} with Q_DD = R'R
  Pm <- -tcrossprod(Cm)
  diag(Pm) <- diag(Pm) + qd
  Pu <- Pm[oi$uv]
  s <- oi$by_m(m)                                         # pairs with structurally non-zero Q (m* <= m)
  qs <- list(ag = qi$ag[s], bh = qi$bh[s], ah = qi$ah[s], bg = qi$bg[s])
  Pu[s] <- Pu[s] + q_pairs(Om, Ups, qs)
  dg <- diag(Pm)
  abs(Pu) / sqrt(dg[oi$ov$u] * dg[oi$ov$v])
}

#' Indices used by abs_rho_obs() for the graph adj.
obs_index <- function(adj) {
  p <- nrow(adj)
  ov <- overlap_index(p)
  ty <- pair_types(graph_distances(adj), ov)
  cache <- new.env()
  by_m <- function(m) {
    key <- as.character(m)
    if (is.null(cache[[key]])) assign(key, which(ty$mstar <= m), envir = cache)
    cache[[key]]
  }
  list(ov = ov, ty = ty, qi = q_index(ov, seq_along(ov$u)), uv = ov$u + (ov$v - 1) * ov$n, by_m = by_m)
}

#' Table S2: the tests applied to rho_obs, under the mixture model for each graph, with the posterior odds from
#' every thin-th post-burn-in draw and the prior odds from prior_draws exact prior draws per graph (the order
#' drawn from Pr(m)). Types A, B, C as in Table 7 (C: all the pairs with 2 <= m* < Inf) and "other pairs"
#' (m* = Inf with the four individuals in one connected component; for the other pairs with m* = Inf, rho_obs = 0
#' for every order). Writes out_dir/tables/tableS2.tex and ci_observed_summary.txt.
ci_observed_tests <- function(out_dir = "results_application", burn = APP_DEFAULTS$burn, thin = 6,
                              eps = CI_EPS, prior_draws = 3000, rho_m = 0.5, delta = 3, cores = 1) {
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  lines <- sprintf("Tests given the observed overlaps: eps = %g, every %d-th post-burn-in draw, %d prior draws per graph",
                   eps, thin, prior_draws)
  say <- function(...) { s <- sprintf(...); cat(s, "\n"); lines <<- c(lines, s) }
  tex <- c("\\begin{tabular}{lrrrrrrrrrrrr}", "\\toprule",
           " & \\multicolumn{3}{c}{Type A} & \\multicolumn{3}{c}{Type B} & \\multicolumn{3}{c}{Type C} & \\multicolumn{3}{c}{Other pairs}\\\\",
           "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(lr){11-13}",
           "Graph & $n$ & $\\geq 3.2$ & $\\geq 100$ & $n$ & $\\geq 3.2$ & $\\geq 100$ & $n$ & $\\geq 3.2$ & $\\geq 100$ & $n$ & $\\geq 3.2$ & $\\geq 100$\\\\",
           "\\midrule")
  rng_fmt <- function(lo, hi) if (sprintf("%.2f", lo) == sprintf("%.2f", hi)) sprintf("%.2f", lo) else sprintf("%.2f--%.2f", lo, hi)
  for (g in c("crime", "youth", "earn")) {
    f <- file.path(out_dir, "tables", sprintf("ci_observed_%s_eps%g_thin%d_burn%d.rds", g, eps, thin, burn))
    dr <- app_draws(out_dir, paste0("mixture_", g), burn, thin)
    z <- if (file.exists(f)) readRDS(f) else NULL
    if (is.null(z) || !identical(z$R, nrow(dr$a)) || !identical(z$c, dr$c) || !identical(z$T, prior_draws) ||
        !identical(z$Om_sum, sum(dr$Om))) {        # reused only if computed from the same draws
      adj <- load_graphs()[[g]]
      p <- nrow(adj)
      oi <- obs_index(adj)
      npairs <- length(oi$ov$u)
      R <- nrow(dr$a); N <- ncol(dr$a)
      post <- Reduce(`+`, parallel::mclapply(chunks_of(R, cores), function(rows) {
        cnt <- matrix(0L, N, npairs)
        for (r in rows) {
          Om <- sym_from_upper(dr$Om[r, ], p)
          e <- eigen_sym(Om)
          cache <- list()
          for (w in seq_len(N)) {
            key <- paste(dr$a[r, w], dr$b[r, w], dr$m[r, w])
            if (is.null(cache[[key]]))
              cache[[key]] <- abs_rho_obs(Om, ups_from_link(e, dr$a[r, w], dr$b[r, w], dr$m[r, w]), dr$m[r, w], oi) > eps
            cnt[w, ] <- cnt[w, ] + cache[[key]]
          }
        }
        cnt
      }, mc.cores = cores))
      ord <- elimination_order(adj)
      pm <- rho_m^(seq_len(p - 1)); pm <- pm / sum(pm)
      blocks <- split(seq_len(prior_draws), ceiling(seq_len(prior_draws) / 100))   # 100 draws, one seed each
      prior <- Reduce(`+`, parallel::mclapply(blocks, function(ids) {
        set.seed(seed_of("ci-observed-prior", g, ids[1]))
        cnt <- integer(npairs)
        for (t in ids) {
          Om <- draw_omega_chordal(adj, ord, delta)
          e <- eigen_sym(Om)
          m <- sample.int(p - 1, 1, prob = pm)
          cnt <- cnt + (abs_rho_obs(Om, ups_from_link(e, rexp(1), rexp(1), m), m, oi) > eps)
        }
        cnt
      }, mc.cores = cores, mc.preschedule = FALSE))
      z <- list(post = post, prior = prior, R = R, T = prior_draws, N = N, ty = oi$ty, c = dr$c, Om_sum = sum(dr$Om))
      save_atomic(z, f)
    }
    pi1 <- (z$prior + 0.5) / (z$T + 1)
    post_odds <- ifelse(z$post == z$R, z$R - 1, z$post / pmax(z$R - z$post, 1))   # N x pairs
    B <- sweep(post_odds, 2, pi1 / (1 - pi1), "/")
    ty <- z$ty
    types <- list(A = ty$shared & ty$mstar == 1, B = !ty$shared & ty$mstar == 1,
                  C = ty$mstar >= 2 & ty$mstar < INF_DIST, D = ty$mstar >= INF_DIST & ty$same)
    cells <- character(0)
    txt <- sprintf("mixture_%s: %d posterior draws;", g, z$R)
    for (t in names(types)) {
      s <- types[[t]]
      f32 <- rowMeans(B[, s, drop = FALSE] >= 3.2)
      f100 <- rowMeans(B[, s, drop = FALSE] >= 100)
      cells <- c(cells, formatC(sum(s), format = "d", big.mark = ","), rng_fmt(min(f32), max(f32)), rng_fmt(min(f100), max(f100)))
      txt <- paste0(txt, sprintf(" type %s: n = %d, B >= 3.2 %.3f-%.3f, B >= 100 %.3f-%.3f;", t, sum(s), min(f32),
                                 max(f32), min(f100), max(f100)))
    }
    say("%s", txt)
    D <- types$D
    say("  m* = Inf: %d pairs, of which %d with the four individuals in one component; among these, %d with |rho_obs| > %g in some prior draw, largest B %.2f",
        sum(ty$mstar >= INF_DIST), sum(D), sum(z$prior[D] > 0), eps, if (any(D)) max(B[, D]) else NA)
    tex <- c(tex, paste0(sprintf("$G_{\\text{%s}}$ & ", g), paste(cells, collapse = " & "), "\\\\"))
  }
  tex <- c(tex, "\\bottomrule", "\\end{tabular}")
  writeLines(tex, file.path(out_dir, "tables", "tableS2.tex"))
  writeLines(lines, file.path(out_dir, "tables", "ci_observed_summary.txt"))
  invisible(tex)
}

# ---- the condition of Proposition 4.2 ----------------------------------------------------------------------
#' The condition of Proposition 4.2 for Omega: E* is read off the null space of H, H[(kl),(k'l')] =
#' (v_kl' v_k'l')^2 (eigenvalues below tol times the largest are treated as zero), and every connected component
#' of the graph ({1, ..., p}, E*) must contain a cycle of odd length (not be bipartite).
offdiag_condition <- function(Om, tol = 1e-10) {
  p <- nrow(Om)
  U <- eigen_sym(Om)$vectors
  ov <- overlap_index(p)
  I <- ov$I; J <- ov$J
  kl <- rbind(cbind(seq_len(p), seq_len(p)), cbind(rep(seq_len(p - 1), times = (p - 1):1),
                                                   unlist(lapply(seq_len(p - 1), function(k) (k + 1):p))))
  V <- matrix(0, length(I), nrow(kl))
  for (col in seq_len(nrow(kl))) {
    k <- kl[col, 1]; l <- kl[col, 2]
    V[, col] <- if (k == l) U[I, k] * U[J, k] else U[I, k] * U[J, l] + U[I, l] * U[J, k]
  }
  G <- crossprod(V)
  H <- G * G
  eh <- eigen(H, symmetric = TRUE)
  rel <- eh$values / max(eh$values)
  null <- rel < tol
  ker <- eh$vectors[, null, drop = FALSE]
  off <- (p + 1):nrow(kl)
  inE <- if (ncol(ker) == 0) rep(TRUE, length(off)) else apply(abs(ker[off, , drop = FALSE]), 1, max) < 1e-8
  E <- kl[off[inE], , drop = FALSE]
  nb <- lapply(seq_len(p), function(i) c(E[E[, 1] == i, 2], E[E[, 2] == i, 1]))
  color <- rep(-1L, p)
  ok <- TRUE; ncomp <- 0L
  for (s in seq_len(p)) {
    if (color[s] >= 0) next
    ncomp <- ncomp + 1L
    color[s] <- 0L
    stack <- s; bip <- TRUE
    while (length(stack) > 0) {
      x <- stack[length(stack)]; stack <- stack[-length(stack)]
      for (y in nb[[x]]) {
        if (color[y] < 0) { color[y] <- 1L - color[x]; stack <- c(stack, y) } else if (color[y] == color[x]) bip <- FALSE
      }
    }
    if (bip) ok <- FALSE
  }
  list(ok = ok, null_dim = sum(null), nE = nrow(E), n_pairs = length(off), ncomp = ncomp,
       largest_null = if (any(null)) max(rel[null]) else 0, smallest_nonnull = min(rel[!null]))
}

#' The check of Section 4.2: the condition of Proposition 4.2 at the posterior mean of Omega and at `draws`
#' posterior draws, for the six models. Writes out_dir/tables/offdiag_condition.txt.
offdiag_identification_check <- function(out_dir = "results_application", burn = APP_DEFAULTS$burn, draws = 20) {
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  lines <- character(0)
  for (model in APP_MODELS) {
    dr <- tryCatch(app_draws(out_dir, model, burn, 1), error = function(e) NULL)
    if (is.null(dr)) next
    p <- nrow(load_graphs()[[strsplit(model, "_")[[1]][2]]])
    set.seed(seed_of("offdiag-check", model))
    rows <- sample.int(nrow(dr$Om), min(draws, nrow(dr$Om)))
    r0 <- offdiag_condition(sym_from_upper(colMeans(dr$Om), p))
    rs <- lapply(rows, function(r) offdiag_condition(sym_from_upper(dr$Om[r, ], p)))
    s <- sprintf(paste0("%s: posterior mean of Omega: condition holds %s (null space of H %d, |E*| = %d of %d, %d component(s));",
                        " %d posterior draws: condition holds in %d, |E*| %d-%d; null eigenvalues <= %.1e, others >= %.1e times the largest"),
                 model, r0$ok, r0$null_dim, r0$nE, r0$n_pairs, r0$ncomp, length(rs), sum(vapply(rs, `[[`, TRUE, "ok")),
                 min(vapply(rs, `[[`, 0L, "nE")), max(vapply(rs, `[[`, 0L, "nE")),
                 max(c(r0$largest_null, vapply(rs, `[[`, 0, "largest_null"))),
                 min(c(r0$smallest_nonnull, vapply(rs, `[[`, 0, "smallest_nonnull"))))
    cat(s, "\n")
    lines <- c(lines, s)
  }
  writeLines(lines, file.path(out_dir, "tables", "offdiag_condition.txt"))
  invisible(lines)
}
