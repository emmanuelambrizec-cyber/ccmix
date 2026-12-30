## Internal helpers: access to a ccm_fit, theme and scales shared by every figure, labels of the components.

#' @import ggplot2
#' @importFrom patchwork wrap_plots plot_layout plot_annotation guide_area
#' @importFrom stats cor quantile sd
NULL

utils::globalVariables(".data")

## ---- access ------------------------------------------------------------------------------------
.rule <- function(fit, rule) {
  if (!inherits(fit, "ccm_fit")) stop("'fit' must be a ccm_fit object (output of ccmix::ccm_pipeline).")
  if (is.null(rule)) rule <- names(fit$h)[1]
  if (!rule %in% names(fit$h)) stop("Rule '", rule, "' not in the fit; available: ", paste(names(fit$h), collapse = ", "))
  rule
}
.vcols <- function(data) grep("^v[0-9]+$", names(data), value = TRUE)
.p <- function(data) length(.vcols(data))
.Vobs <- function(data) as.matrix(data[, .vcols(data), drop = FALSE])

## Everything a figure needs about one rule and one resolution of a fit.
.view <- function(fit, rule = NULL, which = c("sel", "ps"), truth = NULL) {
  which <- match.arg(which); rule <- .rule(fit, rule)
  sel <- ccmix::ccm_selection(fit, rule); m <- ccmix::ccm_model(fit, rule, which)
  list(fit = fit, rule = rule, which = which, data = fit$data, p = .p(fit$data), h = unname(fit$h[[rule]]),
       sel = sel, model = m, bw = if (length(fit$bandwidth)) fit$bandwidth[[rule]] else NULL,
       truth = if (is.null(truth)) fit$truth else truth)
}
.rule_name <- function(rule) c(rho = "heuristic rule", brier = "proper rule", fixed = "fixed bandwidth")[[rule]]

## ---- theme, colours ------------------------------------------------------------------------------
.TH <- function(base = 8) theme_bw(base) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(size = base + 0.5, face = "bold"), plot.margin = margin(2, 5, 2, 2), axis.title = element_text(size = base - 0.5))
.COL <- list(sel = "#c0392b", ps = "#8e44ad", cv = "#27ae60", disp = "#2c7fb8", risk = "grey15", truth = "#d95f02",
             ref = "grey55", fit = "black", oracle = "#b8860b", weight = "#08306b")
.fill_rho <- function(name = expression(rho[S])) scale_fill_gradient2(low = "#2166ac", mid = "grey93", high = "#b2182b",
  limits = c(-1, 1), name = name, na.value = "white")
.col_of_rho <- function(r) scales::div_gradient_pal(low = "#2166ac", mid = "grey93", high = "#b2182b")((pmax(pmin(r, 1), -1) + 1) / 2)
.need <- function(pk) for (x in pk) if (!requireNamespace(x, quietly = TRUE))
  stop("Package '", x, "' is needed for this figure: install.packages('", x, "')", call. = FALSE)

## ---- components ------------------------------------------------------------------------------------
## Spearman's rho of each component (stored by ccm_final; otherwise the fitted rho with unit weights).
.comp_rho <- function(m) {
  if (!is.null(m$rhoS)) return(m$rhoS)
  ccmix::ccm_rho(m, matrix(0.5, m$k, .p(m$data)), lambda = diag(m$k))
}
## Short family name and rotation of VineCopula family codes.
.family <- function(f) {
  base <- c(`0` = "I", `1` = "N", `2` = "t", `3` = "Cl", `4` = "Gu", `5` = "Fr", `6` = "Jo", `7` = "BB1", `8` = "BB6", `9` = "BB7", `10` = "BB8")
  f0 <- ifelse(f %in% c(0, 1, 2, 5), f, f %% 10); f0[f0 == 0 & f != 0] <- 10
  rot <- ifelse(f %in% 13:20, "180", ifelse(f %in% 23:30, "90", ifelse(f %in% 33:40, "270", "")))
  nm <- unname(base[as.character(f0)]); nm[is.na(nm)] <- paste0("f", f[is.na(nm)])
  data.frame(name = nm, rotation = rot, stringsAsFactors = FALSE)
}
## Family, rotation and parameters of the components as reported: rotated families by the parameters of the
## unrotated copula, and BB8 at the boundary delta = 1 as the Joe copula it reduces to.
.fits_table <- function(m) {
  fm <- .family(m$fits$family); rot <- fm$rotation %in% c("90", "270")
  par <- ifelse(rot, abs(m$fits$par), m$fits$par); par2 <- ifelse(rot, abs(m$fits$par2), m$fits$par2)
  joe <- fm$name == "BB8" & abs(par2 - 1) < 1e-6; fm$name[joe] <- "Jo"; par2[joe] <- 0
  data.frame(family = fm$name, rotation = fm$rotation, par = par, par2 = par2, stringsAsFactors = FALSE)
}
## Labels C1..C_top for the 'top' largest clusters, numbered by increasing Spearman's rho; "" for the others.
.labels <- function(m, top = 5L) {
  rs <- .comp_rho(m); top <- order(-m$sizes)[seq_len(min(top, m$k))]; shown <- top[order(rs[top])]
  lab <- rep("", m$k); lab[shown] <- sprintf("C%d", seq_along(shown)); lab
}
## Weights at evaluation points: those stored by the pipeline (new conditioning values) when available,
## otherwise computed at a grid (p = 1) or at the observed conditioning values (p = 2).
.weights <- function(v, V = NULL, cores = 1L) {
  m <- v$model
  if (is.null(V)) {
    if (!is.null(m$lambda_new) && !is.null(m$Vnew)) return(list(V = as.matrix(m$Vnew), L = as.matrix(m$lambda_new)))
    V <- if (v$p == 1) matrix(seq(0.0025, 0.9975, length.out = 400)) else .Vobs(v$data)
  }
  V <- as.matrix(V); list(V = V, L = ccmix::ccm_weights(m, V, cores = cores))
}
## Linear interpolation of scattered values on [0,1]^2 to a regular grid (NA outside the convex hull).
.interp <- function(x, y, z, ng = 100) {
  .need("interp"); g <- seq(0.005, 0.995, length.out = ng)
  o <- interp::interp(x, y, z, xo = g, yo = g, linear = TRUE, duplicate = "mean")
  data.frame(v1 = rep(o$x, times = length(o$y)), v2 = rep(o$y, each = length(o$x)), z = as.vector(o$z))
}
.square <- function(g, xlab = expression(v[1]), ylab = expression(v[2])) g +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) + scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  labs(x = xlab, y = ylab)
## Dashed level curve {index(v) = level} on [0,1]^2, drawn from a fine grid.
.level_curve <- function(index, level, colour = "#d95f02") {
  if (is.null(index) || is.null(level)) return(NULL)
  g <- seq(0.001, 0.999, length.out = 300); G <- as.matrix(expand.grid(g, g))
  d <- data.frame(v1 = G[, 1], v2 = G[, 2], s = index(G))
  geom_contour(data = d, aes(.data$v1, .data$v2, z = .data$s), breaks = level, inherit.aes = FALSE,
               colour = colour, linetype = 2, linewidth = 0.4)
}
