#' Exploratory analysis of the working pseudo-sample
#'
#' (a) The CPIT pairs \eqn{(W_1,W_2)}, pooled over the conditioning values: their joint law is the partial
#' copula, whose Spearman's rho \eqn{\hat\rho_S^P} is given in the title. When \eqn{p=1}, the points are
#' coloured by the conditioning value. (b) The reference conditional Spearman's rho \eqn{\tilde\rho_S} at
#' the selected bandwidth: a curve along \eqn{v} for \eqn{p=1}, with \eqn{\hat\rho_S^P} (dotted) and the
#' observed conditioning values (ticks), or a surface over \eqn{(v_1,v_2)} for \eqn{p=2}, with the observed
#' conditioning values. With a truth (simulations), the true conditional Spearman's rho is added: as a dashed
#' curve for \eqn{p=1}, as a third panel for \eqn{p=2}.
#'
#' @param fit A \code{ccm_fit} (output of \code{ccmix::ccm_pipeline}).
#' @param rule Bandwidth rule whose bandwidth is used for the reference (default: the first in the fit).
#' @param h Optional bandwidth overriding the one of \code{rule}.
#' @param truth Optional \code{ccm_truth}; defaults to the truth stored in the fit, if any.
#' @param colour_by_v For \eqn{p=1}, colour the CPIT pairs by \eqn{v}.
#' @param min_neff Minimum effective size of the reference (passed to \code{ccmix::ccm_rho_reference}).
#' @param ng Grid size per axis of the surfaces (\eqn{p=2}).
#' @return A patchwork object.
#' @examples
#' \dontrun{
#' fit <- readRDS("fit.rds")
#' ccv_eda(fit)
#' }
#' @export
ccv_eda <- function(fit, rule = NULL, h = NULL, truth = NULL, colour_by_v = TRUE, min_neff = 25, ng = 90) {
  rule <- .rule(fit, rule); d <- fit$data; p <- .p(d); if (is.null(h)) h <- unname(fit$h[[rule]])
  if (is.null(truth)) truth <- fit$truth
  rP <- cor(rank(d$w1), rank(d$w2))
  pa <- ggplot(d, aes(.data$w1, .data$w2))
  pa <- if (p == 1 && colour_by_v) pa + geom_point(aes(colour = .data$v1), size = 0.5, alpha = 0.8) +
    scale_colour_viridis_c(name = "v", breaks = c(0, 0.5, 1), limits = c(0, 1)) else pa + geom_point(size = 0.35, alpha = 0.6)
  pa <- .square(pa, expression(W[1]), expression(W[2])) +
    labs(title = bquote(bold("(a) CPIT pairs,")~bold(hat(rho))[bold(S)]^bold(P)~bold("="~.(sprintf("%.2f", rP))))) + .TH() +
    theme(legend.key.height = unit(0.35, "cm"), legend.key.width = unit(0.25, "cm"))
  if (p == 1) {
    vg <- seq(0.005, 0.995, by = 0.005); ref <- data.frame(v = vg, r = ccmix::ccm_rho_reference(d, h, vg, min_neff)$rho)
    pb <- ggplot() + geom_hline(yintercept = rP, colour = .COL$ref, linetype = 3) +
      geom_segment(data = data.frame(v = d$v1), aes(x = .data$v, xend = .data$v, y = -1.19, yend = -1.07), colour = "grey20", alpha = 0.12, linewidth = 0.15) +
      geom_line(data = ref, aes(.data$v, .data$r, colour = "reference"), linewidth = 0.8, na.rm = TRUE)
    lv <- c(reference = .COL$ref)
    if (!is.null(truth$rho)) { pb <- pb + geom_line(data = data.frame(v = vg, r = truth$rho(matrix(vg))), aes(.data$v, .data$r, colour = "truth"), linetype = 2, linewidth = 0.6)
      lv <- c(lv, truth = .COL$truth) }
    pb <- pb + scale_colour_manual(values = lv, name = NULL) + scale_y_continuous(limits = c(-1.19, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) +
      scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
      labs(x = "v", y = expression(rho[S]), title = bquote(bold("(b) Reference")~bold(tilde(rho))[bold(S)]*bold(", h ="~.(sprintf("%.3f", h))))) +
      .TH() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.key.width = unit(0.6, "cm"))
    return(pa + pb + plot_layout(widths = c(1, 1.25)))
  }
  if (p != 2) stop("ccv_eda draws p = 1 or p = 2.")
  g <- seq(0.005, 0.995, length.out = ng); G <- as.matrix(expand.grid(g, g)); obs <- data.frame(v1 = d$v1, v2 = d$v2)
  surf <- function(z, title, pts = FALSE) {
    s <- ggplot(data.frame(v1 = G[, 1], v2 = G[, 2], z = z), aes(.data$v1, .data$v2)) + geom_raster(aes(fill = .data$z)) + .fill_rho() +
      geom_contour(aes(z = .data$z), breaks = seq(-0.8, 0.8, by = 0.2), colour = "white", linewidth = 0.25, na.rm = TRUE)
    if (pts) s <- s + geom_point(data = obs, aes(.data$v1, .data$v2), inherit.aes = FALSE, size = 0.1, alpha = 0.3, colour = "grey5")
    .square(s) + labs(title = title) + .TH()
  }
  pb <- surf(ccmix::ccm_rho_reference(d, h, G, min_neff)$rho, bquote(bold("(b) Reference")~bold(tilde(rho))[bold(S)]*bold(", h ="~.(sprintf("%.3f", h)))), pts = TRUE)
  if (is.null(truth$rho)) return(pa + pb + plot_layout(guides = "collect"))
  pc <- surf(truth$rho(G), "(c) True conditional rho")
  pa + pb + pc + plot_layout(guides = "collect")
}
