#' Calibration of the bandwidth
#'
#' Heuristic rule: the trajectories \eqn{(\mathcal{V}^\star(h),\mathcal{L}^\star(h))} of the training sets, with the reference line
#' \eqn{x+y=1} and the fold-wise selections \eqn{\hat h^{(q)}}. Proper rule: the cross-validated Brier score of
#' each training set in excess of its minimum (\eqn{\times10^{-3}}), with the fold-wise selections and their
#' median \eqn{\hat h} (dashed).
#' @inheritParams ccv_eda
#' @param title Panel title; \code{NULL} for the default.
#' @param xlim For the proper rule, the range of \eqn{h} shown (the criterion is steep at small \eqn{h}).
#' @return A ggplot object.
#' @export
ccv_bandwidth <- function(fit, rule = NULL, title = NULL, xlim = NULL) {
  rule <- .rule(fit, rule); bw <- fit$bandwidth[[rule]]
  if (is.null(bw)) stop("The fit has no bandwidth stage for rule '", rule, "' (fixed bandwidth).")
  cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
  labs_q <- sprintf("%.3f", bw$h_folds); Q <- length(bw$h_folds)
  if (is.null(title)) title <- bquote(bold("(a) Bandwidth,")~bold(hat(h))~bold("="~.(sprintf("%.3f", bw$h))))
  leg <- theme(legend.background = element_blank(), legend.key.size = unit(0.28, "cm"), legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))
  if (bw$rule == "rho") {
    tr <- do.call(rbind, lapply(seq_len(Q), function(q) { m <- bw$curves[[q]]$admissible
      data.frame(q = factor(q), R = m$Rs, L = m$Ls, sel = m$h == bw$h_folds[q]) }))
    return(ggplot(tr, aes(.data$R, .data$L, colour = .data$q)) + geom_abline(intercept = 1, slope = -1, linetype = 2, colour = "grey50") +
      geom_path(linewidth = 0.5) + geom_point(data = tr[tr$sel, ], size = 2) +
      scale_colour_manual(values = rep(cols, 3), labels = labs_q, name = expression(hat(h)^"(q)")) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + labs(x = expression(V^"*"*(h)), y = expression(L^"*"*(h)), title = title) +
      .TH() + leg + theme(legend.position = c(0.78, 0.72)))
  }
  tr <- do.call(rbind, lapply(seq_len(Q), function(q) { m <- bw$curves[[q]]
    data.frame(q = factor(q), h = m$h, E = 1e3 * (m$brier - min(m$brier)), sel = m$h == bw$h_folds[q]) }))
  if (is.null(xlim)) xlim <- c(stats::quantile(tr$h, 0.1), max(tr$h))
  yl <- c(0, max(tr$E[tr$h >= xlim[1]]) * 1.05)
  ggplot(tr, aes(.data$h, .data$E, colour = .data$q)) + geom_vline(xintercept = bw$h, linetype = 2, colour = "grey50") +
    geom_line(linewidth = 0.5) + geom_point(data = tr[tr$sel, ], size = 2) +
    scale_colour_manual(values = rep(cols, 3), labels = labs_q, name = expression(hat(h)^"(q)")) +
    coord_cartesian(xlim = xlim, ylim = yl) + labs(x = "h", y = expression("excess Brier score" ~ (10^{-3})), title = title) +
    .TH() + leg + theme(legend.position = c(0.76, 0.66))
}

#' Selection of the resolution
#'
#' The three panels of the confidence set and the dispersion, top to bottom: the test statistic \eqn{T_k}
#' (square-root scale; the best resolution, whose \eqn{T_k} is negative, is shown at zero); the
#' \eqn{p}-values \eqn{\hat p_k}, with the level \eqn{\alpha} dashed; and the between-fold dispersion relative
#' to its minimum. In simulations (a fit with a truth), the held-out true risk \eqn{\bar R(k)} relative to its
#' minimum is added to the last panel (log scale), with a star at the oracle resolution. Resolutions outside
#' the confidence set are shaded; the solid line marks \eqn{k_{sel}} and the dashed line \eqn{k_{ps}}.
#' @inheritParams ccv_bandwidth
#' @return A patchwork object.
#' @export
ccv_selection <- function(fit, rule = NULL, title = "(b) Selection of k") {
  rule <- .rule(fit, rule); s <- ccmix::ccm_selection(fit, rule)
  Ks <- s$Ks; gr <- data.frame(K = Ks[!s$inA]); L <- s$LS; n <- nrow(L)
  Tk <- if (length(Ks) > 1) vapply(seq_along(Ks), function(j) max(vapply(setdiff(seq_along(Ks), j), function(m) {
    d <- L[, j] - L[, m]; sqrt(n) * mean(d) / stats::sd(d) }, 1)), 1) else 0
  vl <- list(geom_vline(xintercept = s$k_sel, colour = .COL$sel, linewidth = 0.6),
             if (s$k_ps != s$k_sel) geom_vline(xintercept = s$k_ps, colour = .COL$ps, linetype = 2, linewidth = 0.6))
  xs <- scale_x_continuous(breaks = function(l) unique(round(pretty(l, n = 6))), expand = c(0.02, 0))
  nox <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  sh <- function(lo, hi = Inf) geom_rect(data = gr, aes(xmin = .data$K - 0.5, xmax = .data$K + 0.5, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey85")
  p1 <- ggplot(data.frame(K = Ks, T = pmax(Tk, 0)), aes(.data$K, .data$T)) + sh(0) + vl + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    geom_line(colour = .COL$cv, linewidth = 0.45) + geom_point(colour = .COL$cv, size = 1.2) +
    scale_y_sqrt(breaks = function(l) unique(c(0, pretty(c(0, l[2]), n = 2)))) + xs +
    labs(y = expression(T[k]), title = title) + .TH() + nox
  p2 <- ggplot(data.frame(K = Ks, p = s$p, inA = s$inA), aes(.data$K, .data$p)) + sh(-Inf) + vl +
    geom_hline(yintercept = s$alpha, linetype = 2, colour = "grey45", linewidth = 0.3) + geom_line(colour = .COL$cv, linewidth = 0.45) +
    geom_point(aes(shape = .data$inA), colour = .COL$cv, size = 1.3, stroke = 0.6) + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), guide = "none") +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + xs + labs(y = "p-value") + .TH() + nox
  dd <- data.frame(K = Ks, y = s$disp / min(s$disp), q = "between-fold dispersion")
  if (!is.null(s$Rbar)) dd <- rbind(dd, data.frame(K = Ks, y = s$Rbar / min(s$Rbar), q = "held-out true risk"))
  lo <- min(dd$y) / 1.3; hi <- max(dd$y) * 1.6
  p3 <- ggplot(dd, aes(.data$K, .data$y, colour = .data$q)) + sh(lo, hi) + vl + geom_line(linewidth = 0.45) + geom_point(size = 1) +
    scale_y_log10() + xs + scale_colour_manual(values = c(`between-fold dispersion` = .COL$disp, `held-out true risk` = .COL$risk), name = NULL) +
    labs(x = "k", y = "relative (log)") + .TH() +
    theme(legend.position = if (is.null(s$Rbar)) "none" else "bottom", legend.text = element_text(size = 6.5), legend.margin = margin(0, 0, 0, 0))
  if (!is.null(s$k_oracle)) p3 <- p3 + annotate("point", x = s$k_oracle, y = max(dd$y) * 1.25, shape = 8, size = 1.8, colour = .COL$oracle)
  p1 / p2 / p3 + plot_layout(heights = c(1, 0.8, if (is.null(s$Rbar)) 0.9 else 1.4))
}

#' Calibration of the radius
#'
#' The leave-one-out conditional pseudo-likelihood \eqn{\mathrm{LCPL}_k(\tau)} of the final estimator over the
#' radius grid (log scale), its maximizer \eqn{\hat\tau}, its value for the global mixture (\eqn{\tau=\infty},
#' dotted) and the independence reference (zero).
#' @inheritParams ccv_bandwidth
#' @param which \code{"sel"} (\eqn{k_{sel}}) or \code{"ps"} (\eqn{k_{ps}}).
#' @return A ggplot object.
#' @export
ccv_radius <- function(fit, rule = NULL, which = c("sel", "ps"), title = NULL) {
  v <- .view(fit, rule, match.arg(which)); m <- v$model
  fin <- is.finite(m$tau_grid); dt <- data.frame(tau = m$tau_grid[fin], l = m$lcpl[fin]); lInf <- m$lcpl[!fin]
  if (is.null(title)) title <- bquote(bold("(c) Radius at k ="~.(m$k)*":")~bold(hat(tau))~bold("="~.(format(signif(m$tau, 2)))))
  xm <- sqrt(min(dt$tau) * max(dt$tau))
  g <- ggplot(dt, aes(.data$tau, .data$l)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = 0.3) +
    geom_line(linewidth = 0.6) + geom_point(data = dt[dt$tau == m$tau, ], colour = .COL$sel, size = 2) + scale_x_log10() +
    annotate("text", x = xm, y = 0, label = "independence", vjust = -0.6, size = 2.4) +
    labs(x = expression(tau ~ "(log scale)"), y = "LCPL", title = title) + .TH()
  if (length(lInf) && is.finite(lInf)) g <- g + geom_hline(yintercept = lInf, linetype = 3, colour = "grey20") +
    annotate("text", x = xm, y = lInf, label = "tau == infinity ~ '(global weights)'", parse = TRUE, vjust = 1.5, size = 2.4)
  g
}

#' Calibration and selection in one figure
#'
#' The bandwidth (\code{\link{ccv_bandwidth}}), the selection of the resolution (\code{\link{ccv_selection}})
#' and the radius at \eqn{k_{sel}} (\code{\link{ccv_radius}}) side by side, in the layout of the exoplanet figure
#' of the article. Without a bandwidth stage (fixed bandwidth), the first panel is omitted.
#' @inheritParams ccv_bandwidth
#' @return A patchwork object.
#' @export
ccv_calibration <- function(fit, rule = NULL) {
  rule <- .rule(fit, rule)
  if (is.null(fit$bandwidth[[rule]])) {
    m <- ccmix::ccm_model(fit, rule)
    return((ccv_selection(fit, rule, title = "(a) Selection of k") |
            ccv_radius(fit, rule, title = bquote(bold("(b) Radius at k ="~.(m$k)*":")~bold(hat(tau))~bold("="~.(format(signif(m$tau, 2))))))) +
           plot_layout(widths = c(1, 1)))
  }
  pb <- ccv_selection(fit, rule); pc <- ccv_radius(fit, rule)
  (ccv_bandwidth(fit, rule) | pb | pc) + plot_layout(widths = c(1, 1, 1))
}
