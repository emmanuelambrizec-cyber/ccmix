## Section 6 and Sections S6-S7, S9 of the Supplementary Material: figures, tables and the numbers quoted in the text,
## from the results of the Monte Carlo study (mc_results.csv, mc_summary.csv and the median replicates with n = 1500).
## Usage: Rscript replication/render/section6.R
## Writes to replication/output: figures/figure4_simulation_overview.pdf, figure5_selection.pdf, figure6_accuracy.pdf,
## figureS2_FR2_weights.pdf; tables/table1_components.tex, tableS2_components_parameters.tex, tableS5_mc_summary.tex;
## numbers_section6.txt.
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
source(file.path(.self, "common.R"))
LAB <- c(MIX = "MIX", FR1 = "FR1", FR2 = "FR2"); COL_T <- "#d95f02"

## ---------------- the median replicates with n = 1500, heuristic rule ----------------
CASES <- lapply(SETS, function(s) load_case(s, N_MAIN, median_replicate(s))); names(CASES) <- SETS
cat("median replicates (n = 1500):", paste(SETS, sapply(CASES, `[[`, "r"), collapse = ", "), "\n")
dat_of <- function(x) ccm_data(x$U[, c("h12", "h32")], x$U[, intersect(c("U2", "U3"), names(x$U))])
rhoP <- function(x) cor(rank(x$U$h12), rank(x$U$h32))
sidx <- function(V) if (ncol(V) == 2) V[, 1] * V[, 2] else V[, 1]          # FR2: index s = v1 v2 on which the truth depends
PR <- sapply(SETS, function(s) ccm_partial_risk(as.matrix(CASES[[s]]$V), TRUTH[[s]]))       # risk of the partial copula C^P

## ======================= Figure 4: CPIT samples, conditional Spearman's rho (truth, reference, fit) and weights =======================
overview <- function(s, tag) {
  x <- CASES[[s]]; d <- dat_of(x); rp <- rhoP(x); f <- x$fin$sel; V <- as.matrix(x$V); L <- f$lambda; rs <- f$rhoS; p1d <- ncol(V) == 1
  pa <- ggplot(x$U, aes(h12, h32)) + geom_point(size = 0.12, alpha = 0.6, colour = "black") + coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    labs(x = expression(W[1]), y = expression(W[2]), title = sprintf("(%s)", tag[1])) + TH
  sv <- sidx(V); rh <- drop(L %*% rs)
  if (p1d) { xs <- sort(sv); Ls <- L[order(sv), , drop = FALSE]; fit <- data.frame(x = xs, y = rh[order(sv)])
    vg <- seq(0.005, 0.995, by = 0.005); ref <- data.frame(x = vg, y = ccm_rho_reference(d, x$h, vg)$rho); tr <- data.frame(x = vg, y = TRUTH[[s]]$rho(matrix(vg)))
  } else { xs <- seq(quantile(sv, 0.005), quantile(sv, 0.995), length.out = 241)   # FR2: weights averaged along v1 v2, Epanechnikov kernel of bandwidth 0.05
    Kw <- outer(xs, sv, function(a, b) pmax(1 - ((a - b) / 0.05)^2, 0)); Kw <- Kw / rowSums(Kw)
    Ls <- Kw %*% L; fit <- data.frame(x = xs, y = drop(Kw %*% rh))
    Vo <- as.matrix(x$U[, c("U2", "U3")]); ref <- data.frame(x = sidx(Vo), y = ccm_rho_reference(d, x$h, Vo)$rho)
    sg <- seq(0.001, 0.999, length.out = 300); tr <- data.frame(x = sg, y = TRUTH[[s]]$rho(cbind(sg, 1))) }
  xo <- if (p1d) x$U$U2 else sidx(as.matrix(x$U[, c("U2", "U3")]))          # observed conditioning values (rug below -1)
  pb <- ggplot() + geom_hline(yintercept = rp, colour = "grey55", linetype = 3) +
    geom_segment(data = data.frame(x = xo), aes(x = x, xend = x, y = -1.19, yend = -1.07), colour = "grey20", alpha = 0.15, linewidth = 0.2) +
    (if (p1d) geom_line(data = ref, aes(x, y), colour = "grey55", linewidth = 0.9, na.rm = TRUE) else geom_point(data = ref, aes(x, y), colour = "grey60", size = 0.12, alpha = 0.35, na.rm = TRUE)) +
    geom_line(data = tr, aes(x, y), colour = COL_T, linetype = 2, linewidth = 0.6) + geom_line(data = fit, aes(x, y), colour = "black", linewidth = 0.55) +
    scale_y_continuous(limits = c(-1.19, 1), breaks = c(-1, 0, 1)) + scale_x_continuous(expand = c(0.01, 0)) +
    labs(x = NULL, y = expression(rho[S]), title = sprintf("(%s)", tag[2])) + TH
  if (s == "MIX") pb <- pb +                                                   # key, once for the whole row
    annotate("segment", x = 0.03, xend = 0.13, y = c(0.85, 0.62, 0.39), yend = c(0.85, 0.62, 0.39), colour = c(COL_T, "grey55", "black"),
             linetype = c(2, 1, 1), linewidth = c(0.6, 0.9, 0.55)) +
    annotate("text", x = 0.16, y = c(0.85, 0.62, 0.39), label = c("truth", "reference", "fit"), hjust = 0, size = 2.2)
  o <- order(-rs); cum <- t(apply(Ls[, o, drop = FALSE], 1, cumsum))
  dw <- do.call(rbind, lapply(seq_along(o), function(j) data.frame(x = xs, w = Ls[, o[j]], r = rs[o[j]], id = factor(o[j], levels = rev(o)))))
  ## labels of the components shown (C1..C5 by increasing rho_S, as in Table 1): every one is shown, placed at the point of
  ## its band where its weight is largest and moved apart (with a short leader) when labels would overlap
  tl <- do.call(rbind, lapply(seq_along(o), function(j) { w <- Ls[, o[j]]; hi <- which(w >= 0.5 * max(w))   # centre of the region where the band is thick
    i <- hi[which.min(abs(xs[hi] - sum(xs[hi] * w[hi]) / sum(w[hi])))]
    data.frame(x = xs[i], y = cum[i, j] - w[i] / 2, k = o[j]) })); dsp <- disp_of(f)
  tl <- tl[tl$k %in% dsp, ]; tl$lab <- sprintf("C%d", match(tl$k, dsp))
  xr <- range(xs)
  pc <- ggplot(dw, aes(x, w, fill = r, group = id)) + geom_area(colour = "white", linewidth = 0.1) + FILL +
    ggrepel::geom_label_repel(data = tl, aes(x, y, label = lab), inherit.aes = FALSE, size = 2.0, colour = "grey5", fill = alpha("white", 0.85),
      label.size = 0.1, label.padding = unit(0.06, "lines"), label.r = unit(0.05, "lines"), xlim = xr + c(0.02, -0.02) * diff(xr), ylim = c(0.04, 0.96),
      min.segment.length = 0.05, segment.size = 0.25, segment.colour = "grey10", box.padding = 0.12, point.padding = 0, force = 2, max.overlaps = Inf, seed = 1) +
    scale_y_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = xr, ylim = c(0, 1)) +
    labs(x = if (p1d) "v" else expression(v[1] * v[2]), y = "weight", title = sprintf("(%s)", tag[3])) + TH
  list(pa, pb, pc, xo = xo, xr = xr)
}
TOP <- 5
## Components shown (figures, rug and Table 1): the TOP largest clusters, numbered C1..C_TOP by increasing rho_S.
disp_of <- function(f) { top <- order(-f$sizes)[seq_len(min(TOP, f$K))]; top[order(f$rhoS[top])] }
## Cluster rug: one strip per component C1..C_TOP (cluster labels of the final estimator at k_sel) and one for the rest,
## each tick an observation at its conditioning value (s = v1 v2 for FR2); the strip is tinted with the colour of the component's rho_S.
col_rho <- function(r) scales::div_gradient_pal(low = "#2166ac", mid = "grey93", high = "#b2182b")((pmax(pmin(r, 1), -1) + 1) / 2)
cluster_rug <- function(s, xo, xlim, expand) {
  f <- CASES[[s]]$fin$sel; if (is.null(f$lab)) return(NULL)
  dsp <- disp_of(f); rows <- c(sprintf("C%d", seq_along(dsp)), if (f$K > TOP) "rest")
  row_of <- ifelse(f$lab %in% dsp, sprintf("C%d", match(f$lab, dsp)), "rest"); yy <- match(row_of, rev(rows))
  bg <- data.frame(y = seq_along(rows), fill = rev(c(col_rho(f$rhoS[dsp]), if (f$K > TOP) "white")))
  ggplot() + geom_rect(data = bg, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.45, ymax = y + 0.45, fill = fill), colour = "grey80", linewidth = 0.1) +
    scale_fill_identity() +
    geom_segment(data = data.frame(x = xo, y = yy), aes(x = x, xend = x, y = y - 0.36, yend = y + 0.36), colour = "grey5", alpha = 0.35, linewidth = 0.12) +
    scale_y_continuous(breaks = seq_along(rows), labels = rev(rows), expand = c(0, 0.1)) + scale_x_continuous(expand = expand) +
    coord_cartesian(xlim = xlim) + labs(x = NULL, y = NULL) + TH +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = 5.5),
          panel.border = element_blank(), plot.margin = margin(0, 4, 2, 2))
}
## FR2 (p = 2) as surfaces over (v1, v2): the truth with the design (observed v_i), the reference and the fit.
surf <- function(df, title, pts = NULL, xlab = TRUE) {
  g <- ggplot(df, aes(v1, v2)) + geom_raster(aes(fill = z)) + FILL +
    geom_contour(aes(z = z), breaks = seq(-0.8, 0.8, by = 0.2), colour = "white", linewidth = 0.25, na.rm = TRUE)
  if (!is.null(pts)) g <- g + geom_point(data = pts, aes(v1, v2), inherit.aes = FALSE, size = 0.04, alpha = 0.2, colour = "grey5")
  g + coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    labs(x = if (xlab) expression(v[1]) else NULL, y = expression(v[2]), title = title) + TH
}
fr2_surfaces <- function(tag) {
  x <- CASES$FR2; d <- dat_of(x); g <- seq(0.005, 0.995, length.out = 100); G <- as.matrix(expand.grid(g, g))
  obs <- data.frame(v1 = x$U$U2, v2 = x$U$U3)
  st <- surf(data.frame(v1 = G[, 1], v2 = G[, 2], z = TRUTH$FR2$rho(G)), sprintf("(%s) true", tag[1]), obs)
  sr <- surf(data.frame(v1 = G[, 1], v2 = G[, 2], z = ccm_rho_reference(d, x$h, G)$rho), bquote(bold("("*.(tag[2])*") reference")~bold(tilde(rho)[S])))
  V <- as.matrix(x$V); f <- x$fin$sel; o <- interp::interp(V[, 1], V[, 2], drop(f$lambda %*% f$rhoS), xo = g, yo = g, duplicate = "mean")
  sf <- surf(data.frame(v1 = rep(o$x, times = length(o$y)), v2 = rep(o$y, each = length(o$x)), z = as.vector(o$z)), bquote(bold("("*.(tag[3])*") fitted")~bold(hat(rho)[S])))
  list(st, sr, sf)
}
ov <- list(overview("MIX", c("a", "e", "i")), overview("FR1", c("b", "f", "j")), overview("FR2", c("c", "g", "k")))
sf <- fr2_surfaces(c("d", "g", "h"))
## RUG_ROW: position of the cluster strips: 0 = none; 2 = under the concordance row; 3 = under the weight row (Figure 4).
RUG_ROW <- 3L
rugs <- lapply(seq_along(SETS), function(j) { s <- SETS[j]
  if (RUG_ROW == 2) cluster_rug(s, ov[[j]]$xo, c(0, 1), c(0.01, 0)) else if (RUG_ROW == 3) cluster_rug(s, ov[[j]]$xo, ov[[j]]$xr, c(0, 0)) else NULL })
if (RUG_ROW %in% 2:3 && !any(sapply(rugs, is.null))) {
  if (RUG_ROW == 2) for (j in 1:3) { ov[[j]][[2]]$layers <- ov[[j]][[2]]$layers[-2]          # the single rug is replaced by the cluster rug
    ov[[j]][[2]] <- ov[[j]][[2]] + scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) + theme(plot.margin = margin(2, 4, 0, 2)) }
  if (RUG_ROW == 3) for (j in 1:3) { xl <- ov[[j]][[3]]$labels$x                             # x label moves below the cluster rug
    ov[[j]][[3]] <- ov[[j]][[3]] + labs(x = NULL) + theme(plot.margin = margin(2, 4, 0, 2)); rugs[[j]] <- rugs[[j]] + labs(x = xl) +
      theme(axis.text.x = element_text(size = 6.5), axis.title.x = element_text(size = 7.5)) }
  stackc <- function(j, r) if (RUG_ROW == r) (ov[[j]][[r]] / rugs[[j]] + plot_layout(heights = c(1, 0.5))) else ov[[j]][[r]]
  ## column headers (grey strips): MIX, FR1, and FR2 over the third (along v1 v2) and fourth (over (v1, v2)) columns
  hdr <- function(lab) ggplot(data.frame(l = lab)) + facet_wrap(~l) + theme_void() +
    theme(strip.background = element_rect(fill = "grey88", colour = "grey35", linewidth = 0.3),
          strip.text = element_text(size = 8.5, face = "bold", margin = margin(2.5, 0, 2.5, 0)), plot.margin = margin(0, 4, 0, 2))
  els <- list(hdr("MIX"), hdr("FR1"), hdr("FR2"),
              ov[[1]][[1]], ov[[2]][[1]], ov[[3]][[1]], sf[[1]],
              stackc(1, 2), stackc(2, 2), sf[[2]], sf[[3]],            # FR2: reference and fitted surfaces side by side
              stackc(1, 3), stackc(2, 3), stackc(3, 3), guide_area())   # colour scale in the free cell
  design <- "ABCC\nDEFG\nHIJK\nLMNO"
  g1 <- wrap_plots(els, design = design) +
    plot_layout(heights = c(0.13, 1, if (RUG_ROW == 2) 1.5 else 1, if (RUG_ROW == 3) 1.5 else 1), guides = "collect") &
    theme(legend.direction = "horizontal", legend.justification = c(0.5, 0.5), legend.box.just = "center", legend.key.height = unit(0.22, "cm"), legend.key.width = unit(0.5, "cm")) &
    guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5))   # horizontal scale, centred in the free cell
  H1 <- 5.8
} else {
  g1 <- (ov[[1]][[1]] | ov[[2]][[1]] | ov[[3]][[1]] | sf[[1]]) / (ov[[1]][[2]] | ov[[2]][[2]] | ov[[3]][[2]] | sf[[2]]) /
    (ov[[1]][[3]] | ov[[2]][[3]] | ov[[3]][[3]] | sf[[3]]) +
    plot_layout(heights = c(1, 1, 1), guides = "collect") & theme(legend.position = "right", legend.key.height = unit(0.5, "cm"), legend.key.width = unit(0.22, "cm"))
  H1 <- 5.0
}
ggsave(file.path(OUT_FIG, "figure4_simulation_overview.pdf"), g1, width = 6.9, height = H1)

## ======================= Figure 5: selection of the resolution =======================
sel_panels <- function(s, tag) {
  z <- CASES[[s]]$sel; Ks <- z$Ks; gr <- data.frame(K = Ks[!z$inA])
  dd <- rbind(data.frame(K = Ks, y = z$Rbar / min(z$Rbar), q = "held-out true risk"), data.frame(K = Ks, y = z$disp / min(z$disp), q = "between-fold dispersion"))
  brk <- function(l) unique(round(pretty(l, n = 5)))
  vl <- list(geom_vline(xintercept = z$K_sel, colour = "#c0392b", linewidth = 0.6), geom_vline(xintercept = z$K_ps, colour = "#8e44ad", linetype = 2, linewidth = 0.6))
  sh <- geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
  shl <- geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = min(dd$y) / 1.3, ymax = max(dd$y) * 1.6), inherit.aes = FALSE, fill = "grey85")   # log scale: finite limits
  xs <- scale_x_continuous(breaks = brk, expand = c(0.01, 0)); nox <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  ## (top) test statistic T_k = max_{k' != k} sqrt(n) xi(k,k') / sd(k,k') of the confidence set (studentized excess log score)
  Tk <- T_stat(z$Llog)
  de <- data.frame(K = Ks, Tk = pmax(Tk, 0))
  she <- geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = 0, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
  pe <- ggplot(de, aes(K, Tk)) + she + vl + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    geom_line(colour = "#27ae60", linewidth = 0.4) + geom_point(colour = "#27ae60", size = 0.8) + xs + scale_y_sqrt() +
    labs(y = expression(T[k]), title = sprintf("(%s) %s", tag, LAB[s])) + TH + nox
  ## (middle) p-values of the confidence set
  ps <- ggplot(data.frame(K = Ks, p = z$p, inA = z$inA), aes(K, p)) + sh + vl + geom_hline(yintercept = 0.10, linetype = 2, colour = "grey45", linewidth = 0.3) +
    geom_line(colour = "#27ae60", linewidth = 0.4) + geom_point(aes(shape = inA), colour = "#27ae60", size = 0.9, stroke = 0.6) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), guide = "none") + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    xs + labs(y = "p-value") + TH + nox
  ## (bottom) dispersion and held-out true risk, relative to their minima; star = oracle resolution
  pm <- ggplot(dd, aes(K, y, colour = q)) + shl + vl + geom_line(linewidth = 0.45) + geom_point(size = 0.7) +
    annotate("point", x = z$K_oracle, y = max(dd$y) * 1.25, shape = 8, size = 1.8, colour = "#b8860b") +
    scale_y_log10() + xs + scale_colour_manual(values = c(`held-out true risk` = "grey15", `between-fold dispersion` = "#2c7fb8"), name = NULL) +
    labs(x = "k", y = "relative (log)") + TH + theme(legend.position = "bottom", legend.text = element_text(size = 7))
  pe / ps / pm + plot_layout(heights = c(1, 0.8, 1.6))
}
g3 <- (sel_panels("MIX", "a") | sel_panels("FR1", "b") | sel_panels("FR2", "c")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(OUT_FIG, "figure5_selection.pdf"), g3, width = 6.7, height = 3.1)

## ======================= Figure S2: FR2 weight surfaces at k_sel =======================
## All components, ordered by Spearman's rho; the five largest carry the labels C1..C5 of the main figure.
local({ x <- CASES$FR2; f <- x$fin$sel; V <- as.matrix(x$V); g <- seq(0.01, 0.99, length.out = 90)
  dsp <- disp_of(f); tagC <- rep("", f$K); tagC[dsp] <- sprintf("C%d  ", seq_along(dsp))
  S <- do.call(rbind, lapply(order(f$rhoS), function(l) { o <- interp::interp(V[, 1], V[, 2], f$lambda[, l], xo = g, yo = g, duplicate = "mean")
    data.frame(v1 = rep(o$x, times = length(o$y)), v2 = rep(o$y, each = length(o$x)), w = as.vector(o$z),
               comp = sprintf("%s%s, rho %s\nn = %d", tagC[l], fam_txt(f$fits$family[l]), fmt(f$rhoS[l]), f$sizes[l])) }))
  S$comp <- factor(S$comp, unique(S$comp))
  gs <- ggplot(S, aes(v1, v2, fill = w)) + geom_raster() + facet_wrap(~comp, ncol = 6) +
    scale_fill_gradient(low = "white", high = "#08306b", limits = c(0, 1), name = "weight", na.value = "white") +
    geom_contour(aes(z = w), breaks = c(0.25, 0.5, 0.75), colour = "grey40", linewidth = 0.2, na.rm = TRUE) +
    geom_point(data = data.frame(v1 = x$U$U2, v2 = x$U$U3), aes(v1, v2), inherit.aes = FALSE, size = 0.05, alpha = 0.15) +
    stat_function(fun = function(v) 0.5 / v, xlim = c(0.5, 1), inherit.aes = FALSE, linetype = 2, colour = COL_T, linewidth = 0.4) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) + labs(x = expression(v[1]), y = expression(v[2])) + TH + theme(strip.text = element_text(size = 6.5, lineheight = 0.9), axis.text = element_text(size = 5.5))
  ggsave(file.path(OUT_FIG, "figureS2_FR2_weights.pdf"), gs, width = 7.2, height = 3.4) })

## ======================= Table 1: components of the final estimators of Figure 4 =======================
## All components in increasing order of rho_S; the TOP largest, by cluster size, labelled C1..C5 (by increasing rho_S).
blk <- lapply(SETS, function(s) { f <- CASES[[s]]$fin$sel; o <- order(f$rhoS); j <- disp_of(f); tagC <- rep("", f$K); tagC[j] <- sprintf("$C_{%d}$", seq_along(j))
  list(rows = sprintf("%s & %s & %s & %d", tagC[o], fam_tex(f$fits$family[o]), fmt(f$rhoS[o]), f$sizes[o]),
       head = sprintf("%s ($k_{\\mathrm{sel}}=%d$, $\\widehat\\tau=%s$)", LAB[s], f$K, formatC(f$tau, format = "fg", digits = 2))) })
nr <- max(sapply(blk, function(b) length(b$rows)))
t1 <- c("\\begin{tabular}{@{}llrr llrr llrr@{}}", "\\toprule",
  paste0(paste(sprintf("\\multicolumn{4}{c}{%s}", sapply(blk, `[[`, "head")), collapse = " & "), " \\\\"),
  "\\cmidrule(r){1-4}\\cmidrule(lr){5-8}\\cmidrule(l){9-12}",
  paste0(paste(rep(" & Family & $\\rho_S$ & $n_\\ell$", 3), collapse = " &"), " \\\\"), "\\midrule")
for (i in seq_len(nr)) t1 <- c(t1, paste0(paste(sapply(blk, function(b) if (i <= length(b$rows)) b$rows[i] else " & & & "), collapse = " & "), " \\\\"))
t1 <- c(t1, "\\bottomrule", "\\end{tabular}"); writeLines(t1, file.path(OUT_TAB, "table1_components.tex"))

## ======================= Table S2: the same components with their parameters =======================
## Parameters: theta (Frank, Clayton, Gumbel), correlation (Gaussian), (correlation, df) (t), (theta, delta) (BB8);
## for rotated families, the parameter of the unrotated copula.
par_tex <- function(fam, par, par2) { rot <- fam %in% c(23:30, 33:40); p1 <- ifelse(rot, abs(par), par); p2 <- ifelse(rot, abs(par2), par2)
  ifelse(fam %in% c(2, 7:10, 17:20, 27:30, 37:40), sprintf("$(%s,\\ %s)$", fmt(p1), fmt(p2)), sprintf("$%s$", fmt(p1))) }
t2 <- c("\\begin{tabular}{@{}llcrr@{}}", "\\toprule", " & Family & Parameters & $\\rho_S$ & $n_\\ell$ \\\\", "\\midrule")
for (s in SETS) { f <- CASES[[s]]$fin$sel; o <- order(f$rhoS); j <- disp_of(f); tagC <- rep("", f$K); tagC[j] <- sprintf("$C_{%d}$", seq_along(j))
  t2 <- c(t2, sprintf("\\multicolumn{5}{@{}l}{%s (\\(k_{\\mathrm{sel}}=%d\\), \\(\\widehat\\tau=%s\\))} \\\\", LAB[s], f$K, formatC(f$tau, format = "fg", digits = 2)),
    sprintf("%s & %s & %s & $%s$ & %d \\\\", tagC[o], fam_tex(f$fits$family[o]), par_tex(f$fits$family[o], f$fits$par[o], f$fits$par2[o]), fmt(f$rhoS[o]), f$sizes[o]))
  if (s != tail(SETS, 1)) t2 <- c(t2, "\\addlinespace") }
t2 <- gsub("\\$-", "$-", t2); t2 <- c(t2, "\\bottomrule", "\\end{tabular}"); writeLines(t2, file.path(OUT_TAB, "tableS2_components_parameters.tex"))

## ======================= Table S5: Monte Carlo summary =======================
NS <- c(500, 1000, 1500); q <- function(x, p) stats::quantile(x, p, names = FALSE)
t5 <- c("\\begin{tabular}{@{}l r l cc cc r r@{}}", "\\toprule",
  "& & & \\multicolumn{2}{c}{Risk ($\\times10^{-4}$)} & & & & \\\\ \\cmidrule(lr){4-5}",
  "Setting & $n$ & Rule & Mean (SE) & Median ($Q_1$, $Q_3$) & $\\overline R(k_{\\mathrm{sel}})/\\overline R(k^\\circ)$ & $k_{\\mathrm{ps}}=k_{\\mathrm{sel}}$ (\\%) & $k_{\\mathrm{sel}}$ & $\\widehat h$ \\\\",
  "& & & & & median ($Q_3$) & & median & median (IQR) \\\\", "\\midrule")
MRr <- read.csv(MC_RESULTS)
for (s in SETS) { for (n in NS) { for (r in names(RULES)) { g <- MRr[MRr$set == s & MRr$n == n & MRr$rule == r, ]; R <- g$R_sel_1e4
      t5 <- c(t5, sprintf("%s & %s & %s & %s (%s) & %s (%s, %s) & %s (%s) & %d & %d & %s (%s) \\\\",
        if (n == NS[1] && r == "rho") s else "", if (r == "rho") n else "", RULES[[r]],
        fmt(mean(R)), fmt(sd(R) / sqrt(length(R))), fmt(q(R, 0.5)), fmt(q(R, 0.25)), fmt(q(R, 0.75)),
        fmt(q(g$Rbar_ratio_sel, 0.5)), fmt(q(g$Rbar_ratio_sel, 0.75)), round(100 * mean(g$K_ps == g$K_sel)), as.integer(stats::median(g$K_sel)),
        fmt(q(g$h, 0.5), 3), fmt(q(g$h, 0.75) - q(g$h, 0.25), 3))) }
    if (n != tail(NS, 1)) t5 <- c(t5, "\\addlinespace[1pt]") }
  if (s != tail(SETS, 1)) t5 <- c(t5, "\\addlinespace[4pt]") }
t5 <- c(t5, "\\bottomrule", "\\end{tabular}"); writeLines(t5, file.path(OUT_TAB, "tableS5_mc_summary.tex"))

## ======================= Figure 6: risk across n (Monte Carlo, from mc_results.csv) =======================
## Boxes and replicates per setting, bandwidth rule (grouped) and n; diamond: mean, red bar: mean +- 2 Monte Carlo standard errors.
MR <- read.csv(MC_RESULTS)
{
  MR$set <- factor(MR$set, SETS); MR$rule <- factor(MR$rule, names(RULES), c("heuristic rule", "proper rule"))
  NS <- c(500, 1000, 1500); xpos <- function(rule, n) match(n, NS) + ifelse(as.integer(rule) == 2, 3.6, 0)
  MR$x <- xpos(MR$rule, MR$n)
  ## rel: risk relative to C^P (%) or absolute (x 1e-4); common: same y axis in the three panels
  acc_fig <- function(rel, common, file, logy = FALSE) {   # logy: absolute risk on a log scale, with the risk of C^P dashed
  MR$y <- if (rel) 100 * MR$R_sel_1e4 / MR$R_PC_1e4 else MR$R_sel_1e4
  mm <- do.call(rbind, lapply(split(MR, list(MR$set, MR$rule, MR$n), drop = TRUE), function(g)
    data.frame(set = g$set[1], rule = g$rule[1], n = g$n[1], x = g$x[1], m = mean(g$y), se = sd(g$y) / sqrt(nrow(g)))))
  strip <- if (rel || logy) setNames(sprintf('"%s"', LAB[SETS]), SETS) else setNames(sprintf('"%s:"~~R(C^P)~"="~"%s"', LAB[SETS], fmt(1e4 * PR[SETS])), SETS)
  pcl <- data.frame(set = factor(SETS, SETS), y = 1e4 * PR[SETS])
  COLR <- c("heuristic rule" = "#2c7fb8", "proper rule" = "#4d4d4d")
  classic <- TRUE   # TRUE: only points beyond the whiskers; FALSE: every replicate jittered
  ga <- ggplot(MR, aes(x, y, colour = rule, fill = rule)) +
    (if (classic) NULL else geom_jitter(width = 0.14, height = 0, size = 0.35, alpha = 0.3, show.legend = FALSE)) +
    (if (classic) geom_boxplot(aes(group = x), width = 0.62, alpha = 0.18, outlier.shape = 1, outlier.size = 0.9, outlier.stroke = 0.4, outlier.alpha = 1, linewidth = 0.35)
     else geom_boxplot(aes(group = x), width = 0.62, alpha = 0.12, outlier.shape = NA, linewidth = 0.35)) +
    geom_errorbar(data = mm, aes(x, ymin = m - 2 * se, ymax = m + 2 * se), inherit.aes = FALSE, width = 0.32, colour = "#d7191c", linewidth = 0.75) +
    geom_point(data = mm, aes(x, m), inherit.aes = FALSE, shape = 23, size = 1.15, fill = "gold", colour = "black", stroke = 0.35) +
    geom_vline(xintercept = 3.8, colour = "grey75", linewidth = 0.3) +
    scale_x_continuous(breaks = c(1:3, 1:3 + 3.6), labels = rep(NS, 2), expand = expansion(add = 0.5)) +
    (if (logy) list(geom_hline(data = pcl, aes(yintercept = y), linetype = 2, colour = "grey25", linewidth = 0.4),
                    geom_text(data = pcl, aes(x = 4.3 - 0.5, y = y, label = sprintf('R(C^P)=="%s"', fmt(y))), inherit.aes = FALSE, parse = TRUE, vjust = -0.4, size = 2.4, colour = "grey25"),
                    scale_y_log10(expand = expansion(mult = c(0.04, 0.12))))
     else scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.04)))) +
    facet_wrap(~set, scales = if (common) "fixed" else "free_y", nrow = 1, labeller = as_labeller(strip, default = label_parsed)) +
    scale_colour_manual(values = COLR, name = NULL) + scale_fill_manual(values = COLR, name = NULL) +
    labs(x = "n", y = if (rel) expression("risk relative to " * C^P * " (%)") else if (logy) expression("risk (" %*% 10^{-4} * ", log scale)") else expression("risk (" %*% 10^{-4} * ")")) + TH +
    theme(legend.position = "top", legend.margin = margin(0, 0, -6, 0), panel.grid.major.x = element_blank(), strip.text = element_text(size = 7.5))
    ggsave(file.path(OUT_FIG, file), ga, width = 6.7, height = 2.5) }
  ## main text: absolute risk on a common log scale, with the risk of C^P dashed (the gap to the line is the ratio)
  acc_fig(FALSE, TRUE, "figure6_accuracy.pdf", logy = TRUE)
}

## ======================= numbers quoted in the text =======================
MR0 <- read.csv(MC_RESULTS); MS <- read.csv(MC_SUMMARY)
num("Median replicates with n = 1500 (MIX, FR1, FR2)", sapply(CASES, `[[`, "r"))
## Section 6.2
for (s in SETS) { x <- CASES[[s]]; f <- x$fin$sel
  num(sprintf("6.2 %s: Spearman's rho of the CPIT pairs", s), fmt(rhoP(x)))
  num(sprintf("6.2 %s: k_sel, tau-hat", s), c(f$K, formatC(f$tau, format = "fg", digits = 2)))
  num(sprintf("6.2 %s: Frank components (of k_sel)", s), sprintf("%d of %d", sum(f$fits$family == 5), f$K))
  num(sprintf("6.2 %s: range of rho_S of the components", s), fmt(range(f$rhoS))) }
f <- CASES$MIX$fin$sel; st <- abs(f$rhoS) >= 0.95 & f$fits$family == 5
num("6.2 MIX: Frank components with |rho_S| >= 0.95, share of observations (%)", c(sum(st), fmt(100 * sum(f$sizes[st]) / CASES$MIX$n, 0)))
f <- CASES$FR2$fin$sel; fr <- f$fits$family == 5
num("6.2 FR2: Frank components with -0.79 <= rho_S <= -0.37", sum(fr & f$rhoS <= -0.365 & f$rhoS >= -0.795))
## Section 6.3
for (s in SETS) { z <- CASES[[s]]$sel
  num(sprintf("6.3 %s: K_cv; confidence set A-hat", s), c(sprintf("{%s}", paste(z$Ks, collapse = ",")), sprintf("{%s}", paste(z$Ks[z$inA], collapse = ","))))
  num(sprintf("6.3 %s: k_sel, k_ps, oracle k", s), c(z$K_sel, z$K_ps, z$K_oracle))
  num(sprintf("6.3 %s: held-out risk R(k) at k_sel and at the oracle k (x 1e-4)", s), fmt(1e4 * z$Rbar[match(c(z$K_sel, z$K_oracle), z$Ks)]))
  b <- MR0[MR0$set == s & MR0$n == N_MAIN & MR0$r == CASES[[s]]$r, ]
  num(sprintf("6.3 %s: final risk, heuristic and proper rule, same replicate (x 1e-4)", s), fmt(c(b$R_sel_1e4[b$rule == "rho"], b$R_sel_1e4[b$rule == "brier"]))) }
## Section 6.4
num("6.4: risk of the partial copula, MIX, FR1, FR2 (x 1e-4)", fmt(1e4 * PR))
num("6.4: replicates in which the final estimator has a smaller risk than C^P", sprintf("%d of %d", sum(MR0$R_sel < MR0$R_PC), nrow(MR0)))
mh <- function(s) sapply(NS, function(n) mean(MR0$R_sel_1e4[MR0$set == s & MR0$n == n & MR0$rule == "rho"]))
for (s in SETS) num(sprintf("6.4 %s: mean risk, heuristic rule, n = 500, 1000, 1500 (x 1e-4)", s), fmt(mh(s)))
for (s in SETS) num(sprintf("6.4 %s: R(C^P) / mean risk, heuristic rule, n = 500, 1000, 1500", s), fmt(1e4 * PR[[s]] / mh(s), 0))
for (s in c("FR1", "FR2")) for (r in names(RULES)) { qq <- sapply(NS, function(n) q(MR0$R_sel_1e4[MR0$set == s & MR0$n == n & MR0$rule == r], c(.25, .5, .75)))
  num(sprintf("6.4 %s, %s rule: quartiles of the risk decrease with n", s, RULES[[r]]), all(qq[, 1] > qq[, 2] & qq[, 2] > qq[, 3])) }
num("6.4: median of R(k_sel)/R(k_oracle), maximum over setting, rule and n", fmt(max(MS$ratio_sel_med)))
num("6.4: upper quartile of R(k_sel)/R(k_oracle), maximum over setting, rule and n", fmt(max(MS$ratio_sel_q3)))
num("6.4: replicates with k_ps = k_sel (%), range over setting, rule and n", fmt(100 * range(MS$ps_eq_sel), 0))
cz <- MR0[MR0$K_ps != MR0$K_sel, ]; cz$ratio <- cz$R_ps_1e4 / cz$R_sel_1e4
mr <- aggregate(ratio ~ set + n + rule, cz, stats::median)
num("6.4: median of R(k_ps)/R(k_sel) when k_ps != k_sel, maximum in MIX", fmt(max(mr$ratio[mr$set == "MIX"])))
num("6.4: median of R(k_ps)/R(k_sel) when k_ps != k_sel, maximum in FR1 and FR2", fmt(max(mr$ratio[mr$set != "MIX"])))
vv <- CASES$MIX$V[[1]]; num("6.4: share of the new conditioning values with 0.4 < v <= 0.6 (%)", fmt(100 * mean(vv > 0.4 & vv <= 0.6), 0))
TS <- file.path(RESULTS, "mix_transition_share.csv")
if (file.exists(TS)) { z <- read.csv(TS); num("6.4 MIX, n = 1500: median share of the risk from 0.4 < v <= 0.6 (%)", fmt(stats::median(z$share), 0))
} else num("6.4 MIX, n = 1500: median share of the risk from 0.4 < v <= 0.6 (%)", "needs mix_transition_share.csv (simulation/transition_share.R)")
## Section S6
U <- CASES$FR2$U; s12 <- U$U2 * U$U3
num("S6 FR2: observations with v1 v2 > 0.5 and > 0.75 (%)", fmt(100 * c(mean(s12 > 0.5), mean(s12 > 0.75)), 0))
## Section S7
f <- CASES$MIX$fin$sel; num("S7 MIX: theta of the Frank components with |rho_S| >= 0.95", fmt(f$fits$par[f$fits$family == 5 & abs(f$rhoS) >= 0.95], 1))
f <- CASES$FR1$fin$sel; num("S7 FR1: range of theta of the Frank components", fmt(range(f$fits$par[f$fits$family == 5]), 1))
f <- CASES$FR2$fin$sel; j <- disp_of(f); l2 <- j[2]; l3 <- which(f$fits$family == 5 & abs(f$rhoS + 0.55) < 0.005)
if (!is.null(f$lab) && length(l3) == 1) { med <- sapply(c(l3, l2), function(l) stats::median(s12[f$lab == l]))
  num("S7 FR2: true rho_S at the median of v1 v2 in the clusters of the Frank component with rho_S = -0.55 and of C2",
      fmt(TRUTH$FR2$rho(cbind(med, 1)))) }
## Section S9
for (s in SETS) { z <- sapply(NS, function(n) { g <- MR0[MR0$set == s & MR0$n == n, ]; mean(g$R_sel_1e4[g$rule == "brier"]) / mean(g$R_sel_1e4[g$rule == "rho"]) })
  num(sprintf("S9 %s: mean risk, proper rule / heuristic rule, n = 500, 1000, 1500", s), fmt(z, 3)) }
iq <- aggregate(h ~ set + n + rule, MR0, stats::IQR); iq <- merge(iq[iq$rule == "brier", ], iq[iq$rule == "rho", ], by = c("set", "n"))
num("S9: IQR of h-hat, proper rule / heuristic rule, range over setting and n", fmt(range(iq$h.x / iq$h.y), 1))
write_numbers("numbers_section6.txt", "Numbers quoted in Section 6 and Sections S6, S7 and S9")
cat("Section 6 done:", OUTPUT, "\n")
