## Graphical tools (ggplot2). All functions return ggplot/patchwork objects; save them with ggplot2::ggsave().

.need <- function(pk) for (x in pk) if (!requireNamespace(x, quietly = TRUE)) stop("Package '", x, "' is needed for this plot: install.packages('", x, "')")
.th <- function(base = 9) ggplot2::theme_bw(base) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = base + 0.5, face = "bold"))
.fill_rho <- function(name = "rho_S") ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", limits = c(-1, 1), name = name, na.value = "white")
.col_rho <- function(name = "rho_S") ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", limits = c(-1, 1), name = name)
## Linear interpolation of scattered values on [0,1]^2 to a regular grid (NA outside the convex hull).
.interp_grid <- function(x, y, z, ng = 120) { .need("interp"); g <- seq(0.005, 0.995, length.out = ng)
  o <- interp::interp(x, y, z, xo = g, yo = g, linear = TRUE, duplicate = "mean")
  data.frame(v1 = rep(o$x, times = length(o$y)), v2 = rep(o$y, each = length(o$x)), z = as.vector(o$z)) }
.surface <- function(df, title, sub = NULL, pts = NULL) {
  g <- ggplot2::ggplot(df, ggplot2::aes(.data$v1, .data$v2)) + ggplot2::geom_raster(ggplot2::aes(fill = .data$z)) + .fill_rho() +
    ggplot2::geom_contour(ggplot2::aes(z = .data$z), breaks = seq(-1, 1, by = 0.2), colour = "grey30", linewidth = 0.2, na.rm = TRUE)
  if (!is.null(pts)) g <- g + ggplot2::geom_point(data = pts, ggplot2::aes(.data$v1, .data$v2), inherit.aes = FALSE, size = 0.15, alpha = 0.35)
  g + ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + ggplot2::labs(x = expression(v[1]), y = expression(v[2]), title = title, subtitle = sub) + .th(8)
}
.Vdf <- function(V) { V <- as.matrix(V); d <- as.data.frame(V); names(d) <- paste0("v", seq_len(ncol(V))); d }

#' Initial diagnostic plot of a working pseudo-sample
#'
#' The CPIT pairs \eqn{(W_1,W_2)} (an estimate of the partial copula) and the nonparametric reference
#' \eqn{\tilde\rho_S(v)} at bandwidth \code{h}: a curve when p = 1 (with the partial-copula concordance as a
#' dashed line), a surface when p = 2. With a \code{truth}, the true \eqn{\rho_S(v)} is added.
#' @param data A \code{ccm_data} object.
#' @param h Bandwidth of the reference (typically the selected one).
#' @param truth Optional \code{ccm_truth} with a \code{rho} function.
#' @param min_neff Minimum effective size of the reference.
#' @return A patchwork object.
#' @export
ccm_plot_data <- function(data, h, truth = NULL, min_neff = 25) {
  .need(c("ggplot2", "patchwork")); data <- .as_internal(data); p <- .p_of(data)
  pa <- ggplot2::ggplot(as.data.frame(data), ggplot2::aes(.data$w1, .data$w2)) + ggplot2::geom_point(size = 0.6, alpha = 0.6) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + ggplot2::labs(x = expression(W[1]), y = expression(W[2]), title = "(a) CPIT pairs") + .th()
  if (p == 1) {
    vg <- seq(0.005, 0.995, by = 0.005); r <- ccm_rho_reference(data, h, vg, min_neff)
    pb <- ggplot2::ggplot(r, ggplot2::aes(.data$v1, .data$rho)) + ggplot2::geom_hline(yintercept = stats::cor(rank(data$w1), rank(data$w2)), linetype = 2, colour = "grey50") +
      ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE)
    if (!is.null(truth$rho)) pb <- pb + ggplot2::geom_line(data = data.frame(v1 = vg, t = truth$rho(matrix(vg))), ggplot2::aes(.data$v1, .data$t), colour = "#d95f02", linetype = 2, linewidth = 0.7)
    pb <- pb + ggplot2::scale_y_continuous(limits = c(-1, 1)) + ggplot2::labs(x = "v", y = expression(rho[S](v)), title = sprintf("(b) Reference rho, h = %.3f", h),
      subtitle = if (!is.null(truth$rho)) "black = reference, dashed orange = truth, dashed grey = partial copula" else "dashed grey = partial copula") + .th()
    return(pa + pb)
  }
  g <- seq(0.005, 0.995, length.out = 80); G <- as.matrix(expand.grid(g, g)); r <- ccm_rho_reference(data, h, G, min_neff)
  pts <- .Vdf(.Vmat(data))
  pb <- .surface(data.frame(v1 = G[, 1], v2 = G[, 2], z = r$rho), sprintf("(b) Reference rho, h = %.3f", h), "white = effective size below threshold", pts)
  if (is.null(truth$rho)) return(pa + pb)
  pc <- .surface(data.frame(v1 = G[, 1], v2 = G[, 2], z = truth$rho(G)), "(c) True rho", NULL, pts)
  pa + pb + pc
}

#' Bandwidth-rule diagnostics
#'
#' For the heuristic rule: the trade-off trajectories \eqn{(\mathcal{V}^\star(h),\mathcal{L}^\star(h))} of every training set, with the
#' reference line \eqn{x+y=1} and the selected points. For the proper rule: the cross-validated Brier curves of
#' every training set (relative to their minima, \eqn{\times10^{4}}), with their minimizers. The title gives
#' the median.
#' @param x A \code{ccm_bandwidth} or a \code{ccm_fit} (one panel per rule).
#' @return A ggplot or patchwork object.
#' @export
ccm_plot_bandwidth <- function(x) {
  .need(c("ggplot2", "patchwork"))
  if (inherits(x, "ccm_fit")) { pl <- lapply(x$bandwidth, ccm_plot_bandwidth); return(patchwork::wrap_plots(pl, nrow = 1)) }
  cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
  if (x$rule == "rho") {
    tr <- do.call(rbind, lapply(seq_along(x$curves), function(q) { m <- x$curves[[q]]$admissible
      data.frame(fold = sprintf("training set %d (%.3f)", q, x$h_folds[q]), h = m$h, R = m$Rs, L = m$Ls, sel = m$h == x$h_folds[q]) }))
    ggplot2::ggplot(tr, ggplot2::aes(.data$R, .data$L, colour = .data$fold)) + ggplot2::geom_abline(intercept = 1, slope = -1, linetype = 2, colour = "grey50") +
      ggplot2::geom_path(linewidth = 0.5) + ggplot2::geom_point(data = tr[tr$sel, ], size = 2.2) + ggplot2::scale_colour_manual(values = rep(cols, 3), name = NULL) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + ggplot2::labs(x = expression(V^"*"*(h)), y = expression(L^"*"*(h)), title = sprintf("Heuristic rule: median h = %.3f", x$h)) +
      .th() + ggplot2::theme(legend.position = c(0.7, 0.8), legend.background = ggplot2::element_blank(), legend.key.size = ggplot2::unit(0.3, "cm"), legend.text = ggplot2::element_text(size = 6.5))
  } else {
    tr <- do.call(rbind, lapply(seq_along(x$curves), function(q) { m <- x$curves[[q]]
      data.frame(fold = sprintf("training set %d (%.3f)", q, x$h_folds[q]), h = m$h, b = 1e4 * (m$brier - min(m$brier)), sel = m$h == x$h_folds[q]) }))
    ggplot2::ggplot(tr, ggplot2::aes(.data$h, .data$b, colour = .data$fold)) + ggplot2::geom_line(linewidth = 0.5) + ggplot2::geom_point(data = tr[tr$sel, ], size = 2.2) +
      ggplot2::geom_vline(xintercept = x$h, colour = "#c0392b", linewidth = 0.7) + ggplot2::scale_colour_manual(values = rep(cols, 3), name = NULL) + ggplot2::scale_y_sqrt() +
      ggplot2::labs(x = "h", y = expression("Brier score minus its minimum (" * 10^-4 * ", sqrt scale)"), title = sprintf("Proper rule: median h = %.3f", x$h)) +
      .th() + ggplot2::theme(legend.position = c(0.7, 0.75), legend.background = ggplot2::element_blank(), legend.key.size = ggplot2::unit(0.3, "cm"), legend.text = ggplot2::element_text(size = 6.5))
  }
}

#' Resolution-selection diagnostics
#'
#' (a) confidence-set p-values of the held-out log score; (b) between-fold dispersion relative to its minimum
#' (log scale), with the resolutions outside \eqn{\hat A} shaded, \eqn{k_{sel}} (solid) and \eqn{k_{ps}} (dashed);
#' (c) excess held-out log score over the best resolution (\eqn{\pm}1 paired SE); (d) with a model, its
#' \eqn{\mathrm{LCPL}(\tau)} curve and \eqn{\hat\tau}; (e) in simulations, \eqn{\bar R(k)} relative to the oracle.
#' @param sel A \code{ccm_selection}.
#' @param model Optional final \code{ccm_model} (adds the LCPL panel).
#' @param compare_brier If \code{TRUE}, adds the p-values of the confidence set computed with the held-out
#'   Brier score instead of the log score (grey; reference only, the method uses the log score) and a strip with
#'   the excess held-out Brier score.
#' @param seed Seed of the multiplier bootstrap for the Brier comparison.
#' @return A patchwork object.
#' @export
ccm_plot_selection <- function(sel, model = NULL, compare_brier = FALSE, seed = 1L) {
  .need(c("ggplot2", "patchwork"))
  Ks <- sel$Ks; gr <- data.frame(k = Ks[!sel$inA])
  vl <- list(ggplot2::geom_vline(xintercept = sel$k_sel, colour = "#c0392b", linewidth = 0.8),
             ggplot2::geom_vline(xintercept = sel$k_ps, colour = "#8e44ad", linetype = 2, linewidth = 0.8))
  shade <- function(lo) ggplot2::geom_rect(data = gr, ggplot2::aes(xmin = .data$k - 0.5, xmax = .data$k + 0.5, ymin = lo, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
  brk <- function(l) unique(round(pretty(l)))
  pa <- ggplot2::ggplot(data.frame(k = Ks, p = sel$p, inA = sel$inA), ggplot2::aes(.data$k, .data$p)) + ggplot2::geom_hline(yintercept = sel$alpha, linetype = 2, colour = "grey50") + vl +
    ggplot2::geom_line(colour = "#27ae60") + ggplot2::geom_point(ggplot2::aes(shape = .data$inA), colour = "#27ae60", size = 2.2, stroke = 1) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), guide = "none") + ggplot2::scale_y_continuous(limits = c(0, 1)) + ggplot2::scale_x_continuous(breaks = brk) +
    ggplot2::labs(x = "k", y = "p-value", title = "(a) Log-score confidence set") + .th()
  if (compare_brier && length(Ks) > 1) {
    pB <- ccm_cvc(sel$BS, sel$fold, B = 5000L, seed = seed)
    pa <- pa + ggplot2::geom_line(data = data.frame(k = Ks, p = pB), ggplot2::aes(.data$k, .data$p), colour = "grey55") +
      ggplot2::geom_point(data = data.frame(k = Ks, p = pB, inA = pB > sel$alpha), ggplot2::aes(.data$k, .data$p, shape = .data$inA), colour = "grey55", size = 1.8) +
      ggplot2::labs(subtitle = sprintf("green = log score {%s}; grey = Brier score {%s}", paste(Ks[sel$inA], collapse = ","), paste(Ks[pB > sel$alpha], collapse = ",")))
  }
  dd <- data.frame(k = Ks, y = sel$disp / min(sel$disp), q = "between-fold dispersion")
  if (!is.null(sel$Rbar)) dd <- rbind(dd, data.frame(k = Ks, y = sel$Rbar / min(sel$Rbar), q = "held-out true risk"))
  pb <- ggplot2::ggplot(dd, ggplot2::aes(.data$k, .data$y, colour = .data$q)) + shade(min(dd$y) / 1.05) + ggplot2::geom_line() + ggplot2::geom_point(size = 1.6) + vl +
    ggplot2::scale_y_log10() + ggplot2::scale_x_continuous(breaks = brk) + ggplot2::scale_colour_manual(values = c(`between-fold dispersion` = "#2c7fb8", `held-out true risk` = "grey15"), name = NULL) +
    ggplot2::labs(x = NULL, y = "relative to its minimum (log)", title = sprintf("(b) Between-fold dispersion: k_sel = %d, k_ps = %d%s", sel$k_sel, sel$k_ps, if (!is.null(sel$k_oracle)) sprintf(", oracle = %d", sel$k_oracle) else "")) +
    .th() + ggplot2::theme(legend.position = if (is.null(sel$Rbar)) "none" else "bottom", axis.text.x = ggplot2::element_blank())
  if (!is.null(sel$k_oracle)) pb <- pb + ggplot2::annotate("point", x = sel$k_oracle, y = max(dd$y) * 1.15, shape = 8, size = 2.6, colour = "#b8860b")
  L <- sel$LS; b <- which.min(colMeans(L))
  dl <- data.frame(k = Ks, e = colMeans(L) - mean(L[, b]), se = apply(L - L[, b], 2, stats::sd) / sqrt(nrow(L)))
  pc <- ggplot2::ggplot(dl, ggplot2::aes(.data$k, .data$e)) + shade(-Inf) + ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$e - .data$se, ymax = .data$e + .data$se), fill = "#27ae60", alpha = 0.2) + ggplot2::geom_line(colour = "#27ae60") +
    ggplot2::geom_point(colour = "#27ae60", size = 1.2) + vl + ggplot2::scale_x_continuous(breaks = brk) + ggplot2::labs(x = "k", y = "excess log score") + .th()
  left <- pb / pc + patchwork::plot_layout(heights = c(1.6, 1))
  if (compare_brier) {
    Bm <- sel$BS; bb <- which.min(colMeans(Bm))
    db <- data.frame(k = Ks, e = 1e4 * (colMeans(Bm) - mean(Bm[, bb])), se = 1e4 * apply(Bm - Bm[, bb], 2, stats::sd) / sqrt(nrow(Bm)))
    pe <- ggplot2::ggplot(db, ggplot2::aes(.data$k, .data$e)) + shade(-Inf) + ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$e - .data$se, ymax = .data$e + .data$se), fill = "#d35400", alpha = 0.2) + ggplot2::geom_line(colour = "#d35400") +
      ggplot2::geom_point(colour = "#d35400", size = 1.2) + vl + ggplot2::scale_x_continuous(breaks = brk) + ggplot2::labs(x = "k", y = "excess Brier (1e-4)") + .th()
    left <- pb / (pc + ggplot2::labs(x = NULL)) / pe + patchwork::plot_layout(heights = c(1.6, 1, 1))
  }
  if (is.null(model)) return(pa | left)
  fin <- is.finite(model$tau_grid); dt <- data.frame(tau = model$tau_grid[fin], l = model$lcpl[fin]); lInf <- model$lcpl[!fin]
  pd <- ggplot2::ggplot(dt, ggplot2::aes(.data$tau, .data$l)) + ggplot2::geom_hline(yintercept = lInf, linetype = 3, colour = "grey40") + ggplot2::geom_line() +
    ggplot2::geom_point(data = dt[dt$tau == model$tau, ], colour = "#c0392b", size = 2.2) + ggplot2::scale_x_log10() +
    ggplot2::annotate("text", x = max(dt$tau), y = lInf, label = "tau = Inf", vjust = -0.5, hjust = 1, size = 2.8) +
    ggplot2::labs(x = expression(tau ~ "(log scale)"), y = "LCPL", title = sprintf("(c) Radius at k = %d: %s", model$k, format(model$tau))) + .th()
  (pa | pd) / left + patchwork::plot_layout(heights = c(1, 1.4))
}

## Weights of a model at V: stored ones if V is NULL, otherwise computed.
.weights_at <- function(model, V, cores) {
  if (is.null(V)) { if (!is.null(model$lambda_new)) return(list(V = model$Vnew, L = model$lambda_new))
    if (.p_of(model$data) != 1) stop("Supply V (new conditioning values) or fit with Vnew.")
    V <- matrix(seq(0.0025, 0.9975, length.out = 200)) }
  V <- .as_V(V, .p_of(model$data)); list(V = V, L = ccm_weights(model, V, cores = cores))
}

#' Fitted conditional Spearman's rho and mixture weights
#'
#' p = 1: \eqn{\hat\rho_S(v)} (black) with the components' \eqn{\rho_S} (grey lines), the optional reference
#' \eqn{\tilde\rho_S} (dashed grey) and truth (dashed orange), above the stacked weights \eqn{\lambda_\ell(v)}
#' coloured by each component's \eqn{\rho_S}; a legend lists the components. p = 2: the surface
#' \eqn{\hat\rho_S(v_1,v_2)} interpolated from the evaluation points, the dominant component at each point
#' (colour = its \eqn{\rho_S}, opacity = its weight) and, with a truth, the true surface. With \code{index}
#' (a function of V, e.g. \code{function(V) V[,1]*V[,2]} for FR2), the p = 1 display is drawn along the index,
#' with weights kernel-averaged over it. With a mixture truth (e.g. MIX), the true weight of its first component is
#' drawn as a dashed line on the weight panel.
#' @param model A \code{ccm_model}.
#' @param V Evaluation points (default: stored new conditioning values, or a grid of 200 points when p = 1).
#' @param truth Optional \code{ccm_truth}.
#' @param reference_h Optional bandwidth of the reference \eqn{\tilde\rho_S} (p = 1).
#' @param index Optional index function for p >= 2.
#' @param bw Bandwidth of the kernel average along the index.
#' @param cores Cores for the dissimilarities.
#' @return A patchwork object.
#' @export
ccm_plot_weights <- function(model, V = NULL, truth = NULL, reference_h = NULL, index = NULL, bw = 0.025, cores = 1L) {
  .need(c("ggplot2", "patchwork")); W <- .weights_at(model, V, cores); V <- W$V; L <- W$L; rs <- .component_rho(model); p <- ncol(V)
  rh <- drop(L %*% rs); oo <- order(-rs); lab <- sprintf("C%d", seq_along(oo))
  key <- sprintf("%s: %s (%s), size %d, rho_S = %.2f", lab, VineCopula::BiCopName(model$fits$family[oo], short = FALSE),
                 ifelse(model$fits$par2[oo] == 0, sprintf("%.2f", model$fits$par[oo]), sprintf("%.2f, %.2f", model$fits$par[oo], model$fits$par2[oo])), model$sizes[oo], rs[oo])
  ttl <- sprintf("k = %d, h = %.3f, tau = %s", model$k, model$h, format(model$tau))
  if (p == 1 || !is.null(index)) {
    x <- if (p == 1) V[, 1] else index(V); xl <- if (p == 1) "v" else "index"
    if (p == 1) { o <- order(x); xs <- x[o]; Ls <- L[o, , drop = FALSE]; rline <- data.frame(x = xs, r = rh[o]) } else {
      xs <- seq(min(x), max(x), length.out = 201); Kw <- outer(xs, x, function(a, b) stats::dnorm((a - b) / bw)); Kw <- Kw / rowSums(Kw)
      Ls <- Kw %*% L; rline <- NULL }
    p1 <- ggplot2::ggplot() + ggplot2::geom_hline(yintercept = rs, colour = "grey85", linewidth = 0.3)
    if (!is.null(reference_h) && p == 1) { r <- ccm_rho_reference(model$data, reference_h, xs)
      p1 <- p1 + ggplot2::geom_line(data = data.frame(x = xs, r = r$rho), ggplot2::aes(.data$x, .data$r), colour = "grey45", linetype = 2, linewidth = 0.6, na.rm = TRUE) }
    if (!is.null(truth$rho)) { tt <- if (p == 1) data.frame(x = xs, r = truth$rho(matrix(xs))) else { j <- order(x); data.frame(x = x[j], r = truth$rho(V[j, , drop = FALSE])) }
      p1 <- p1 + ggplot2::geom_line(data = tt, ggplot2::aes(.data$x, .data$r), colour = "#d95f02", linetype = 2, linewidth = 0.7) }
    p1 <- if (is.null(rline)) p1 + ggplot2::geom_point(data = data.frame(x = x, r = rh), ggplot2::aes(.data$x, .data$r), size = 0.3, alpha = 0.3) else
      p1 + ggplot2::geom_line(data = rline, ggplot2::aes(.data$x, .data$r), linewidth = 0.9)
    p1 <- p1 + ggplot2::scale_y_continuous(limits = c(-1, 1)) + ggplot2::labs(x = NULL, y = expression(rho[S]), title = "Conditional Spearman's rho", subtitle = ttl) + .th()
    dw <- do.call(rbind, lapply(seq_along(oo), function(j) data.frame(x = xs, id = lab[j], w = Ls[, oo[j]], r = rs[oo[j]])))
    dw$id <- factor(dw$id, rev(lab))
    cum <- t(apply(Ls[, oo, drop = FALSE], 1, cumsum)); if (length(oo) == 1) cum <- matrix(cum, ncol = 1)   # top edge of band C_j (C1 at the bottom)
    tl <- do.call(rbind, lapply(seq_along(oo), function(j) { i <- which.max(Ls[, oo[j]])
      data.frame(x = min(max(xs[i], stats::quantile(xs, 0.05)), stats::quantile(xs, 0.95)), y = cum[i, j] - Ls[i, oo[j]] / 2, id = lab[j], w = Ls[i, oo[j]]) }))
    tl <- tl[tl$w > 0.15, ]
    p2 <- ggplot2::ggplot(dw, ggplot2::aes(.data$x, .data$w, fill = .data$r, group = .data$id)) + ggplot2::geom_area(colour = "white", linewidth = 0.15) + .fill_rho() +
      ggplot2::geom_text(data = tl, ggplot2::aes(.data$x, .data$y, label = .data$id), inherit.aes = FALSE, size = 2.8, colour = "grey10") +
      ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1)) + ggplot2::labs(x = xl, y = "weight", title = "Mixture weights") + .th()
    if (p == 1 && identical(truth$type, "mixture"))                     # true weight of the first true component (dashed)
      p2 <- p2 + ggplot2::geom_line(data = data.frame(x = xs, b = truth$weights(matrix(xs))[, 1]), ggplot2::aes(.data$x, .data$b), inherit.aes = FALSE, linetype = 2, linewidth = 0.6)
    leg <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = rev(seq_along(oo)), label = key, hjust = 0, size = 2.6) + ggplot2::xlim(0, 1) +
      ggplot2::ylim(0.5, length(oo) + 0.5) + ggplot2::theme_void()
    return((p1 | p2) / leg + patchwork::plot_layout(heights = c(1, 0.05 + 0.045 * length(oo))))
  }
  pts <- .Vdf(.Vmat(model$data))
  pa <- .surface(.interp_grid(V[, 1], V[, 2], rh), "Fitted rho surface", ttl, pts)
  dm <- data.frame(v1 = V[, 1], v2 = V[, 2], r = rs[max.col(L, "first")], w = apply(L, 1, max))
  pb <- ggplot2::ggplot(dm, ggplot2::aes(.data$v1, .data$v2, colour = .data$r, alpha = .data$w)) + ggplot2::geom_point(size = 0.6) + .col_rho("rho_S of the\ndominant component") +
    ggplot2::scale_alpha(range = c(0.15, 1), limits = c(0, 1), name = "its weight") + ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = expression(v[1]), y = expression(v[2]), title = "Dominant component") + .th(8)
  out <- pa + pb
  if (!is.null(truth$rho)) out <- out + .surface(.interp_grid(V[, 1], V[, 2], truth$rho(V)), "True rho surface", NULL, pts)
  out
}

#' Local error against the truth (simulations)
#'
#' \eqn{R(v)=\|\hat C(\cdot\mid v)-C(\cdot\mid v)\|^2_{L^2}} along \eqn{v} (p = 1) or as an interpolated surface (p = 2).
#' Several models (e.g. different n) can be passed as a named list for p = 1.
#' @param model A \code{ccm_model} or a named list of them.
#' @param truth A \code{ccm_truth}.
#' @param V Evaluation points (default: stored new conditioning values).
#' @param cores Cores.
#' @return A ggplot object.
#' @export
ccm_plot_local_error <- function(model, truth, V = NULL, cores = 1L) {
  .need("ggplot2"); ms <- if (inherits(model, "ccm_model")) list(model = model) else model
  d <- do.call(rbind, lapply(names(ms), function(nm) { m <- ms[[nm]]; W <- .weights_at(m, V, cores)
    r <- if (is.null(V) && !is.null(m$risk_new)) m$risk_new else ccm_risk(m, W$V, truth, lambda = W$L)
    cbind(.Vdf(W$V), R = 1e4 * r, model = nm) }))
  if (!("v2" %in% names(d))) {
    d <- d[order(d$model, d$v1), ]
    return(ggplot2::ggplot(d, ggplot2::aes(.data$v1, .data$R, colour = .data$model)) + ggplot2::geom_line() + ggplot2::geom_vline(xintercept = 0.5, linetype = 3, colour = "grey50") +
      ggplot2::labs(x = "v", y = expression("local error (" * 10^-4 * ")"), colour = NULL, title = "Local L2 error of the estimator") + .th())
  }
  d <- d[d$model == d$model[1], ]; gdf <- .interp_grid(d$v1, d$v2, d$R)
  ggplot2::ggplot(gdf, ggplot2::aes(.data$v1, .data$v2)) + ggplot2::geom_raster(ggplot2::aes(fill = .data$z)) +
    ggplot2::scale_fill_viridis_c(name = "x 1e-4", na.value = "white") + ggplot2::geom_contour(ggplot2::aes(z = .data$z), colour = "white", linewidth = 0.2, bins = 8, na.rm = TRUE) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + ggplot2::labs(x = expression(v[1]), y = expression(v[2]), title = "Local L2 error of the estimator") + .th(8)
}

#' Comparison of several complete fits
#'
#' For a named list of \code{ccm_fit} objects (for example the same setting at several sample sizes): the selected
#' bandwidth, \eqn{k_{sel}} and \eqn{k_{ps}}, and, in simulations, the risks at the new conditioning values and the
#' held-out risk ratio to the oracle resolution, one line per bandwidth rule.
#' @param fits Named list of \code{ccm_fit} objects; the names label the x axis (e.g. \code{c("500", "1000", "1500")}).
#' @return A patchwork object.
#' @export
ccm_plot_compare <- function(fits) {
  .need(c("ggplot2", "patchwork"))
  S <- do.call(rbind, lapply(names(fits), function(nm) cbind(case = nm, as.data.frame(unclass(summary(fits[[nm]]))))))
  S$case <- factor(S$case, names(fits))
  E <- rbind(data.frame(case = S$case, rule = S$rule, k_rule = "k_sel", k = S$k_sel, R = if (is.null(S$risk_sel_1e4)) NA else S$risk_sel_1e4, rel = if (is.null(S$Rbar_ratio_sel)) NA else S$Rbar_ratio_sel),
             data.frame(case = S$case, rule = S$rule, k_rule = "k_ps", k = S$k_ps, R = if (is.null(S$risk_ps_1e4)) NA else S$risk_ps_1e4, rel = if (is.null(S$Rbar_ratio_ps)) NA else S$Rbar_ratio_ps))
  base <- function(d, y, yl) ggplot2::ggplot(d, ggplot2::aes(.data$case, .data[[y]], colour = .data$rule, linetype = .data$k_rule, group = interaction(.data$rule, .data$k_rule))) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 2) + ggplot2::labs(x = NULL, y = yl, colour = "h rule", linetype = "k rule") + .th()
  ph <- ggplot2::ggplot(S, ggplot2::aes(.data$case, .data$h, colour = .data$rule, group = .data$rule)) + ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
    ggplot2::labs(x = NULL, y = "selected h", colour = "h rule") + .th()
  pl <- list(ph, base(E, "k", "selected k"))
  if (!all(is.na(E$R))) pl <- c(pl, list(base(E, "R", "risk at new v (1e-4)")))
  if (!all(is.na(E$rel))) pl <- c(pl, list(base(E, "rel", "held-out risk / oracle") + ggplot2::geom_hline(yintercept = 1, colour = "grey50")))
  patchwork::wrap_plots(pl, ncol = 1) + patchwork::plot_layout(guides = "collect")
}
