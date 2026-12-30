## Figures of the fitted model: conditional Spearman's rho, mixture weights and cluster membership.

## Stacked weights along a one-dimensional variable x (sorted grid), coloured by the components' rho_S,
## with labels C1..C_top placed where each band is thickest.
.stack_panel <- function(xs, Ls, rs, lab, xlab, title) {
  o <- order(-rs); cum <- t(apply(Ls[, o, drop = FALSE], 1, cumsum)); if (length(o) == 1) cum <- matrix(cum, ncol = 1)
  dw <- do.call(rbind, lapply(seq_along(o), function(j) data.frame(x = xs, w = Ls[, o[j]], r = rs[o[j]], id = factor(o[j], levels = rev(o)))))
  tl <- do.call(rbind, lapply(seq_along(o), function(j) { w <- Ls[, o[j]]; hi <- which(w >= 0.5 * max(w))
    i <- hi[which.min(abs(xs[hi] - sum(xs[hi] * w[hi]) / sum(w[hi])))]
    data.frame(x = xs[i], y = cum[i, j] - w[i] / 2, lab = lab[o[j]]) }))
  tl <- tl[tl$lab != "", ]; xr <- range(xs)
  g <- ggplot(dw, aes(.data$x, .data$w, fill = .data$r, group = .data$id)) + geom_area(colour = "white", linewidth = 0.1) + .fill_rho()
  if (nrow(tl)) g <- g + if (requireNamespace("ggrepel", quietly = TRUE))
    ggrepel::geom_label_repel(data = tl, aes(.data$x, .data$y, label = .data$lab), inherit.aes = FALSE, size = 2.1, colour = "grey5",
      fill = scales::alpha("white", 0.85), label.size = 0.1, label.padding = unit(0.06, "lines"), xlim = xr + c(0.02, -0.02) * diff(xr),
      ylim = c(0.04, 0.96), min.segment.length = 0.05, segment.size = 0.25, box.padding = 0.12, point.padding = 0, force = 2, max.overlaps = Inf, seed = 1) else
    geom_label(data = tl, aes(.data$x, .data$y, label = .data$lab), inherit.aes = FALSE, size = 2.1, label.size = 0.1, label.padding = unit(0.06, "lines"))
  g + scale_y_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) + coord_cartesian(xlim = xr, ylim = c(0, 1)) +
    labs(x = xlab, y = "weight", title = title) + .TH()
}
## Cluster membership: one strip per labelled component and one for the rest, each tick an observation at its
## value of x; strips tinted with the component's rho_S.
.rug_panel <- function(x, cl, rs, lab, xlim) {
  shown <- which(lab != ""); shown <- shown[order(rs[shown])]; rows <- c(lab[shown], if (length(shown) < length(lab)) "rest")
  row_of <- ifelse(lab[cl] != "", lab[cl], "rest"); yy <- match(row_of, rev(rows))
  bg <- data.frame(y = seq_along(rows), fill = rev(c(.col_of_rho(rs[shown]), if (length(shown) < length(lab)) "white")))
  ggplot() + geom_rect(data = bg, aes(xmin = -Inf, xmax = Inf, ymin = .data$y - 0.45, ymax = .data$y + 0.45, fill = .data$fill), colour = "grey80", linewidth = 0.1) +
    scale_fill_identity() + geom_segment(data = data.frame(x = x, y = yy), aes(x = .data$x, xend = .data$x, y = .data$y - 0.36, yend = .data$y + 0.36),
      colour = "grey5", alpha = 0.35, linewidth = 0.15) +
    scale_y_continuous(breaks = seq_along(rows), labels = rev(rows), expand = c(0, 0.1)) + scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = xlim) + labs(x = NULL, y = NULL) + .TH() +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = 6), panel.border = element_blank())
}
## Epanechnikov kernel average of the rows of M along x, at the points xs.
.kavg <- function(xs, x, M, bw) { K <- outer(xs, x, function(a, b) pmax(1 - ((a - b) / bw)^2, 0)); K <- K / pmax(rowSums(K), 1e-12); K %*% M }

#' The fitted model
#'
#' \eqn{p=1}: (a) the fitted conditional Spearman's rho \eqn{\hat\rho_S(v)=\sum_\ell\lambda_\ell(v)\rho_S(\hat C_\ell)}
#' (black) with the reference \eqn{\tilde\rho_S} (grey), the partial-copula value \eqn{\hat\rho_S^P} (dotted),
#' the observed conditioning values (ticks) and, in simulations, the truth (dashed); (b) the mixture weights
#' stacked in decreasing order of \eqn{\rho_S} from bottom to top and coloured by it, with the \code{top} largest
#' components labelled \code{C1}, ... by increasing rho; (c) the conditioning values of the observations in each
#' labelled cluster and in the rest.
#'
#' \eqn{p=2}: surfaces over \eqn{(v_1,v_2)} of the reference, the fit and, in simulations, the truth. With an
#' \code{index} (a function of a two-column matrix, e.g. \code{function(V) V[, 1] * V[, 2]}), a second row shows
#' the fitted rho and the stacked weights along the index, kernel-averaged with an Epanechnikov kernel of
#' bandwidth \code{bw}. The weights of every component are shown by \code{\link{ccv_weight_surfaces}}.
#'
#' The weights are those stored by the pipeline at new conditioning values when available; otherwise they are
#' computed on a grid (\eqn{p=1}) or at the observed conditioning values (\eqn{p=2}).
#' @inheritParams ccv_radius
#' @inheritParams ccv_eda
#' @param top Number of labelled components.
#' @param V Optional evaluation points of the weights.
#' @param index For \eqn{p=2}: optional index, a function of a two-column matrix of conditioning values.
#' @param index_label Axis label of the index.
#' @param bw Bandwidth of the Epanechnikov kernel average along the index.
#' @param cores Cores used when the weights must be computed.
#' @return A patchwork object.
#' @export
ccv_model <- function(fit, rule = NULL, which = c("sel", "ps"), truth = NULL, top = 5L, V = NULL,
                      index = NULL, index_label = "index", bw = 0.05, min_neff = 25, ng = 90, cores = 1L) {
  v <- .view(fit, rule, match.arg(which), truth); m <- v$model; d <- v$data
  W <- .weights(v, V, cores); Vm <- W$V; L <- W$L; rs <- .comp_rho(m); lab <- .labels(m, top); rh <- drop(L %*% rs)
  rP <- cor(rank(d$w1), rank(d$w2))
  ttl <- sprintf("%s: k = %d, h = %.3f, tau = %s", .rule_name(v$rule), m$k, m$h, format(signif(m$tau, 2)))
  if (v$p == 1) {
    o <- order(Vm[, 1]); xs <- Vm[o, 1]; Ls <- L[o, , drop = FALSE]
    vg <- seq(0.005, 0.995, by = 0.005)
    lines <- rbind(data.frame(x = vg, r = ccmix::ccm_rho_reference(d, m$h, vg, min_neff)$rho, q = "reference"),
                   data.frame(x = xs, r = rh[o], q = "fit"))
    if (!is.null(v$truth$rho)) lines <- rbind(lines, data.frame(x = vg, r = v$truth$rho(matrix(vg)), q = "truth"))
    lines$q <- factor(lines$q, c("fit", "reference", "truth"))
    pa <- ggplot(lines, aes(.data$x, .data$r, colour = .data$q, linetype = .data$q, linewidth = .data$q)) +
      geom_hline(yintercept = rP, colour = .COL$ref, linetype = 3) +
      geom_segment(data = data.frame(x = d$v1), aes(x = .data$x, xend = .data$x, y = -1.19, yend = -1.07), inherit.aes = FALSE, colour = "grey20", alpha = 0.12, linewidth = 0.15) +
      geom_line(na.rm = TRUE) +
      scale_colour_manual(values = c(truth = .COL$truth, reference = .COL$ref, fit = .COL$fit), name = NULL, drop = TRUE) +
      scale_linetype_manual(values = c(truth = 2, reference = 1, fit = 1), name = NULL, drop = TRUE) +
      scale_linewidth_manual(values = c(truth = 0.6, reference = 0.9, fit = 0.55), name = NULL, drop = TRUE) +
      scale_y_continuous(limits = c(-1.19, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) + scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
      labs(x = "v", y = expression(rho[S]), title = "(a) Conditional Spearman's rho", subtitle = ttl) + .TH() +
      theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.key.width = unit(0.6, "cm"), plot.subtitle = element_text(size = 6.5))
    pb <- .stack_panel(xs, Ls, rs, lab, NULL, "(b) Mixture weights") + theme(legend.position = "none")
    pc <- .rug_panel(d$v1, m$lab, rs, lab, range(xs)) + labs(x = "v", title = "(c) Clusters") +
      theme(axis.text.x = element_text(size = 6.5), plot.title = element_text(size = 8.5, face = "bold"))
    return(wrap_plots(A = pa, B = pb, C = pc, design = "AB\nAC") + plot_layout(heights = c(1, 0.55)))
  }
  if (v$p != 2) stop("ccv_model draws p = 1 or p = 2.")
  g <- seq(0.005, 0.995, length.out = ng); G <- as.matrix(expand.grid(g, g)); obs <- data.frame(v1 = d$v1, v2 = d$v2)
  surf <- function(df, title, pts = FALSE) {
    s <- ggplot(df, aes(.data$v1, .data$v2)) + geom_raster(aes(fill = .data$z)) + .fill_rho() +
      geom_contour(aes(z = .data$z), breaks = seq(-0.8, 0.8, by = 0.2), colour = "white", linewidth = 0.25, na.rm = TRUE)
    if (pts) s <- s + geom_point(data = obs, aes(.data$v1, .data$v2), inherit.aes = FALSE, size = 0.1, alpha = 0.3, colour = "grey5")
    .square(s) + labs(title = title) + .TH()
  }
  ps <- list(surf(data.frame(v1 = G[, 1], v2 = G[, 2], z = ccmix::ccm_rho_reference(d, m$h, G, min_neff)$rho),
                  bquote(bold("(a) Reference")~bold(tilde(rho))[bold(S)]), pts = TRUE),
             surf(.interp(Vm[, 1], Vm[, 2], rh, ng), bquote(bold("(b) Fitted")~bold(hat(rho))[bold(S)])))
  if (!is.null(v$truth$rho)) ps <- c(ps, list(surf(data.frame(v1 = G[, 1], v2 = G[, 2], z = v$truth$rho(G)), "(c) True conditional rho")))
  top_row <- wrap_plots(ps, nrow = 1) + plot_layout(guides = "collect") + plot_annotation(subtitle = ttl, theme = theme(plot.subtitle = element_text(size = 7)))
  if (is.null(index)) return(top_row)
  s <- index(Vm); xs <- seq(stats::quantile(s, 0.005), stats::quantile(s, 0.995), length.out = 241)
  Ls <- .kavg(xs, s, L, bw); lines <- data.frame(x = xs, r = drop(.kavg(xs, s, matrix(rh), bw)), q = "fit")
  if (!is.null(v$truth$rho)) lines <- rbind(lines, data.frame(x = xs, r = drop(.kavg(xs, s, matrix(v$truth$rho(Vm)), bw)), q = "truth"))
  pl <- ggplot(lines, aes(.data$x, .data$r, colour = .data$q, linetype = .data$q)) + geom_hline(yintercept = rP, colour = .COL$ref, linetype = 3) +
    geom_line(linewidth = 0.6) + scale_colour_manual(values = c(truth = .COL$truth, fit = .COL$fit), name = NULL) +
    scale_linetype_manual(values = c(truth = 2, fit = 1), name = NULL) + scale_y_continuous(limits = c(-1, 1)) +
    labs(x = index_label, y = expression(rho[S]), title = "(d) Rho along the index") + .TH() +
    theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.background = element_blank())
  pw <- .stack_panel(xs, Ls, rs, lab, index_label, "(e) Weights along the index") + theme(legend.position = "none")
  top_row / (pl | pw) + plot_layout(heights = c(1, 0.8))
}

#' Weight surfaces of every component (p = 2)
#'
#' One panel per component, ordered by Spearman's rho: its weight \eqn{\lambda_\ell(v)} over \eqn{(v_1,v_2)},
#' interpolated from the evaluation points, on a common square-root colour scale (so that small components
#' remain visible while the weights of all panels stay comparable) with contours at 0.05, 0.25, 0.50 and 0.75.
#' The strips give the label, family, Spearman's rho and cluster size; the points are the observed
#' conditioning values. With \code{index} and \code{level}, the level curve \eqn{\{index(v)=level\}} is drawn
#' dashed, e.g. \code{index = function(V) V[, 1] * V[, 2], level = 0.5} for the independence curve of FR2.
#' @inheritParams ccv_model
#' @param level Level of the index drawn as a dashed curve.
#' @param ncol Number of columns of panels.
#' @param points Draw the observed conditioning values.
#' @return A ggplot object.
#' @export
ccv_weight_surfaces <- function(fit, rule = NULL, which = c("sel", "ps"), top = 5L, V = NULL, index = NULL, level = NULL,
                                ncol = 6L, points = TRUE, ng = 90, cores = 1L) {
  v <- .view(fit, rule, match.arg(which)); m <- v$model; if (v$p != 2) stop("ccv_weight_surfaces is for p = 2.")
  W <- .weights(v, V, cores); Vm <- W$V; L <- W$L; rs <- .comp_rho(m); lab <- .labels(m, top); fm <- .fits_table(m)
  strip <- sprintf("%s%s%s, rho %.2f\nn = %d", lab, ifelse(lab == "", "", "  "), paste0(fm$family, fm$rotation), rs, m$sizes)
  S <- do.call(rbind, lapply(order(rs), function(l) cbind(.interp(Vm[, 1], Vm[, 2], L[, l], ng), comp = strip[l])))
  S$comp <- factor(S$comp, strip[order(rs)])
  g <- ggplot(S, aes(.data$v1, .data$v2)) + geom_raster(aes(fill = .data$z)) + facet_wrap(~comp, ncol = ncol) +
    scale_fill_gradient(low = "white", high = .COL$weight, limits = c(0, 1), trans = "sqrt", breaks = c(0.01, 0.1, 0.25, 0.5, 1),
                        name = "weight", na.value = "white") +
    geom_contour(aes(z = .data$z), breaks = c(0.05, 0.25, 0.5, 0.75), colour = "grey40", linewidth = 0.2, na.rm = TRUE)
  if (points) g <- g + geom_point(data = data.frame(v1 = v$data$v1, v2 = v$data$v2), aes(.data$v1, .data$v2), inherit.aes = FALSE, size = 0.05, alpha = 0.15)
  g <- g + .level_curve(index, level)
  .square(g) + .TH() + theme(strip.text = element_text(size = 6.5, lineheight = 0.9), axis.text = element_text(size = 5.5),
                             legend.key.height = unit(0.5, "cm"), legend.key.width = unit(0.25, "cm"))
}

#' Local risk of the fitted estimator (simulations)
#'
#' \eqn{R(v)=\int\{\hat C(w\mid v)-C(w\mid v)\}^2dw} at the new conditioning values stored by the pipeline
#' (\eqn{\times10^{-4}}): along \eqn{v} for \eqn{p=1}, as an interpolated surface for \eqn{p=2}. The title gives
#' its mean, the risk \eqn{\mathcal R(\hat C)}, and that of the partial copula.
#' @inheritParams ccv_model
#' @inheritParams ccv_weight_surfaces
#' @return A ggplot object.
#' @export
ccv_local_risk <- function(fit, rule = NULL, which = c("sel", "ps"), truth = NULL, index = NULL, level = NULL, ng = 90) {
  v <- .view(fit, rule, match.arg(which), truth); m <- v$model
  if (is.null(m$Vnew)) stop("The fit has no new conditioning values (run ccm_pipeline with Vnew).")
  r <- m$risk_new
  if (is.null(r)) { if (is.null(v$truth)) stop("A truth is needed."); r <- ccmix::ccm_risk(m, m$Vnew, v$truth, lambda = m$lambda_new) }
  Vm <- as.matrix(m$Vnew); R <- 1e4 * r
  sub <- sprintf("mean %.3f", mean(R))
  if (!is.null(v$truth)) sub <- sprintf("%s; partial copula %.3f (x 1e-4)", sub, 1e4 * ccmix::ccm_partial_risk(Vm, v$truth))
  if (v$p == 1) { o <- order(Vm[, 1])
    return(ggplot(data.frame(v = Vm[o, 1], R = R[o]), aes(.data$v, .data$R)) + geom_line(linewidth = 0.5) +
      labs(x = "v", y = expression("local risk" ~ (10^{-4})), title = "Local risk of the estimator", subtitle = sub) + .TH()) }
  g <- ggplot(.interp(Vm[, 1], Vm[, 2], R, ng), aes(.data$v1, .data$v2)) + geom_raster(aes(fill = .data$z)) +
    scale_fill_viridis_c(name = expression(10^{-4}), na.value = "white", trans = "sqrt") +
    geom_contour(aes(z = .data$z), colour = "white", linewidth = 0.2, bins = 8, na.rm = TRUE) + .level_curve(index, level)
  .square(g) + labs(title = "Local risk of the estimator", subtitle = sub) + .TH()
}
