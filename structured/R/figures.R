# figures.R -- Figures 2 and 3 of the manuscript (Section 6; base R graphics, gray scale).

#' The traces of the post-burn-in draws of every chain of a model (for the convergence plots).
app_traces <- function(out_dir, model, burn) {
  lapply(load_app_chains(out_dir, model, burn), function(ch) {
    h <- ch$hist
    list(c = t(vapply(h, function(x) as.numeric(x$c), numeric(length(h[[1]]$c)))),
         K = vapply(h, function(x) max(x$c), 0))
  })
}

#' Figure 2: cumulative means of the adjusted Rand index between the sampled partition and the point estimate
#' of the partition (top) and of the number of occupied components K+ (bottom), against the number of sweeps
#' after the burn-in (logarithmic scale), one gray line per chain; dashed: posterior means pooled over chains.
figure_convergence <- function(out_dir = "results_application", file = "fig_convergence_application.pdf",
                               burn = APP_DEFAULTS$burn) {
  tr <- lapply(APP_MODELS, function(m) app_traces(out_dir, m, burn))
  names(tr) <- APP_MODELS
  tr <- tr[lengths(tr) > 0]                              # models without chains are skipped
  if (length(tr) == 0) { warning("no chain with more than burn + 4 sweeps"); return(invisible(NULL)) }
  models <- names(tr)
  series <- lapply(tr, function(chains) {
    est <- binder_estimate(do.call(rbind, lapply(chains, function(z) z$c)))
    list(ARI = lapply(chains, function(z) apply(z$c, 1, adjusted_rand, b = est)), K = lapply(chains, function(z) z$K))
  })
  ylim <- list(ARI = range(unlist(lapply(series, function(s) lapply(s$ARI, function(v) cumsum(v) / seq_along(v)))), na.rm = TRUE),
               K = range(unlist(lapply(series, function(s) lapply(s$K, function(v) cumsum(v) / seq_along(v)))), na.rm = TRUE))
  pdf(file, width = 7.2, height = 2.9, family = "serif", pointsize = 8)
  on.exit(dev.off(), add = TRUE)
  op <- par(mfrow = c(2, 6), mar = c(3.2, 1.2, 1.6, 0.3), oma = c(0, 3, 0, 0), mgp = c(1.8, 0.5, 0), tcl = -0.25)
  title_of <- function(m) {
    pr <- strsplit(m, "_")[[1]]
    bquote(.(if (pr[1] == "mixture") "Mixture" else "HMM") * ", " * G[.(pr[2])])
  }
  for (row in c("ARI", "K")) for (m in models) {
    v <- series[[m]][[row]]
    n <- max(lengths(v))
    plot(NA, xlim = c(1, n), ylim = ylim[[row]], log = "x", axes = FALSE, xlab = "", ylab = "",
         main = if (row == "ARI") title_of(m) else "", font.main = 1)
    axis(1, at = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000"))
    if (m == models[1]) axis(2, las = 1) else axis(2, labels = FALSE)
    grays <- gray(seq(0, 0.6, length.out = max(length(v), 2)))
    for (k in seq_along(v)) lines(seq_along(v[[k]]), cumsum(v[[k]]) / seq_along(v[[k]]), col = grays[k], lwd = 0.8)
    abline(h = mean(unlist(v)), lty = 2, lwd = 0.6)
    if (row == "K") mtext("Sweep after burn-in\n(log scale)", side = 1, line = 2.3, cex = 0.8)
  }
  mtext(c(expression(K["+"]), "ARI with point estimate"), side = 2, outer = TRUE, at = c(0.25, 0.75), line = 1.5, cex = 0.8)
  par(op)
  invisible(file)
}

#' Order of the weeks for the co-clustering figure: components of the point estimate with two or more weeks
#' first (largest first); every single week is placed after the already placed component with which it has the
#' largest mean co-clustering probability (at the end if that is below 0.05).
order_blocks <- function(est, P) {
  blocks <- split(seq_along(est), est)
  sizes <- lengths(blocks)
  multi <- blocks[sizes > 1]
  multi <- multi[order(-lengths(multi), vapply(multi, function(b) as.numeric(b[1]), 0))]
  pending <- blocks[sizes == 1]
  pending <- pending[order(unlist(pending))]
  out <- unname(multi)
  while (length(pending)) {
    best <- NULL
    for (si in seq_along(pending)) for (k in seq_along(out)) {
      v <- mean(P[pending[[si]], out[[k]]])
      if (is.null(best) || v > best$v) best <- list(v = v, si = si, k = k)
    }
    s <- pending[[if (is.null(best)) 1 else best$si]]
    pending[[if (is.null(best)) 1 else best$si]] <- NULL
    if (!is.null(best) && best$v >= 0.05) out <- append(out, list(s), after = best$k) else out <- c(out, list(s))
  }
  out
}

#' Figure 3: posterior co-clustering probabilities of the weeks under each graph, mixture above the diagonal
#' and HMM below, the weeks ordered by the point estimate of the partition of the mixture, whose components are
#' outlined; probabilities of at least 0.10 are printed.
figure_cocluster <- function(out_dir = "results_application", file = "fig_cocluster_fixed.pdf",
                             burn = APP_DEFAULTS$burn) {
  partitions <- function(model)                          # all the post-burn-in draws of all the chains
    do.call(rbind, lapply(app_traces(out_dir, model, burn), function(z) z$c))
  pdf(file, width = 7.2, height = 2.75, family = "serif", pointsize = 8)
  on.exit(dev.off(), add = TRUE)
  op <- par(mfrow = c(1, 3), mar = c(0.5, 2, 3.2, 0.5))
  for (g in APP_GRAPHS) {
    Cm <- partitions(paste0("mixture_", g))
    Pm <- cocluster(Cm)
    Ph <- cocluster(partitions(paste0("hmm_", g)))
    blocks <- order_blocks(binder_estimate(Cm, Pm), Pm)
    ord <- unlist(blocks)
    n <- length(ord)
    plot(NA, xlim = c(0.5, n + 0.5), ylim = c(n + 0.5, 0.5), axes = FALSE, xlab = "", ylab = "", asp = 1)
    for (a in seq_len(n)) for (b in seq_len(n)) {
      if (a == b) { text(b, a, "-", col = gray(0.4), cex = 0.8); next }
      v <- if (b > a) Pm[ord[a], ord[b]] else Ph[ord[a], ord[b]]
      rect(b - 0.5, a - 0.5, b + 0.5, a + 0.5, col = gray(1 - min(v / 1.25, 1)), border = NA)
      if (v >= 0.1) text(b, a, if (v < 0.995) sub("^0", "", sprintf("%.2f", v)) else "1", cex = 0.62,
                         col = if (v >= 0.6) "white" else "black")
    }
    start <- 0
    for (bl in blocks) {
      k <- length(bl)
      rect(start + 0.5, start + 0.5, start + k + 0.5, start + k + 0.5, lwd = 1)
      start <- start + k
    }
    axis(3, at = seq_len(n), labels = ord, tick = FALSE, line = -0.8, cex.axis = 0.85)
    axis(2, at = seq_len(n), labels = ord, tick = FALSE, line = -0.8, las = 1, cex.axis = 0.85)
    title(main = bquote(G[.(g)]), line = 2, font.main = 1)
  }
  par(op)
  invisible(file)
}
