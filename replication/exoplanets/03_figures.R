## Figures 1-3, Figure S1 and the numbers quoted in the text for the exoplanet illustration, from the fit of 02_fit.R.
## Usage: Rscript replication/exoplanets/03_figures.R
## Writes to replication/output: figures/figure1_exoplanets_data.pdf, figure2_exoplanets_model.pdf,
## figure3_exoplanets_selection.pdf, figureS1_exoplanets_proper_rule.pdf; numbers_exoplanets.txt.
suppressMessages({ library(ccmix); library(ggplot2); library(patchwork) })
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
OUTPUT <- Sys.getenv("CCMIX_OUTPUT", file.path(.self, "..", "output")); OUT_FIG <- file.path(OUTPUT, "figures")
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)
fit <- readRDS(file.path(OUTPUT, "exoplanets", "fit.rds"))
NUM <- character(); num <- function(label, value) NUM <<- c(NUM, sprintf("%-72s %s", label, paste(value, collapse = ", ")))
f3 <- function(x) sprintf("%.3f", x); f2 <- function(x) sprintf("%.2f", x)

m <- ccm_model(fit, "rho", "sel"); d <- m$data; hh <- m$h; v <- d$v1; n <- nrow(d)
TH <- theme_bw(9) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 9.5, face = "bold"))
col_rho <- function(r) scales::div_gradient_pal(low = "#2166ac", mid = "grey93", high = "#b2182b")((pmax(pmin(r, 1), -1) + 1) / 2)
GRN <- "#1b7837"
vg <- seq(0.005, 0.995, by = 0.005)
ref <- ccm_rho_reference(d, hh, matrix(vg)); rhoP <- cor(d$w1, d$w2, method = "spearman")
rug_raw <- geom_segment(data = data.frame(v = v), aes(x = v, xend = v, y = -1.12, yend = -1.02), inherit.aes = FALSE, linewidth = 0.2, alpha = 0.6)

## ======================= Figure 1: CPIT pairs and the reference conditional Spearman's rho at h-hat =======================
p1a <- ggplot(d, aes(w1, w2)) + geom_point(size = 0.9, alpha = 0.7) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = expression(W[1]), y = expression(W[2])) + TH
p1b <- ggplot(ref, aes(v1, rho)) + geom_hline(yintercept = rhoP, linetype = 2, colour = "grey50") +
  annotate("text", x = 0.86, y = rhoP, label = sprintf("hat(rho)[S]^P == bold('%s')", f3(rhoP)), parse = TRUE, vjust = -0.4, size = 2.8) +
  geom_line(linewidth = 0.8, na.rm = TRUE) + rug_raw + scale_y_continuous(limits = c(-1.12, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) +
  labs(x = expression(V), y = expression(tilde(rho)[S](v))) + TH
ggsave(file.path(OUT_FIG, "figure1_exoplanets_data.pdf"), p1a + p1b, width = 7.2, height = 3.3)

## ======================= Figure 2: the final estimator (heuristic rule, k_sel) =======================
## Components C1, ..., Ck by decreasing Spearman's rho (here this also follows increasing flux).
o <- order(-m$rhoS); K <- m$k; tag <- sprintf("C%d", seq_len(K))
ylab_pos <- function(y, gap = 0.14) { for (i in seq_along(y)[-1]) y[i] <- min(y[i], y[i - 1] - gap); y }   # labels of decreasing rho_S, kept apart
L <- ccm_weights(m, matrix(vg))[, o, drop = FALSE]; rfit <- drop(L %*% m$rhoS[o])
CMP <- ccm_table_components(m)[o, ]
joe <- CMP$family == "Survival BB8" & abs(CMP$par2 - 1) < 1e-6            # BB8 with delta = 1 is the Joe copula
fam <- ifelse(joe, "Survival Joe", CMP$family)
par <- ifelse(CMP$par2 == 0 | joe, sprintf("%.2f", CMP$par), sprintf("%.2f, %.2f", CMP$par, CMP$par2))
key <- sprintf('"%s: %s (%s),"~rho[S]=="%.2f,"~n=="%d"', tag, fam, par, m$rhoS[o], m$sizes[o])
p2a <- ggplot() + geom_hline(yintercept = m$rhoS[o], colour = GRN, linewidth = 0.3, alpha = 0.6) +
  annotate("text", x = 1.02, y = ylab_pos(m$rhoS[o]), label = tag, hjust = 0, size = 2.4, colour = GRN, fontface = "bold") +
  geom_line(data = ref, aes(v1, rho), colour = "grey45", linetype = 2, linewidth = 0.6, na.rm = TRUE) +
  geom_line(data = data.frame(v = vg, r = rfit), aes(v, r), linewidth = 0.9) + rug_raw +
  scale_y_continuous(limits = c(-1.12, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) + coord_cartesian(xlim = c(0, 1), clip = "off") +
  labs(x = NULL, y = expression(rho[S]), title = "(a) Conditional Spearman's rho") + TH + theme(plot.margin = margin(2, 14, 0, 2))
dw <- do.call(rbind, lapply(seq_len(K), function(j) data.frame(v = vg, id = tag[j], w = L[, j], r = m$rhoS[o][j])))
dw$id <- factor(dw$id, rev(tag))                                            # C1 at the bottom
cum <- t(apply(L, 1, cumsum))
tl <- do.call(rbind, lapply(seq_len(K), function(j) { i <- which.max(L[, j]); data.frame(v = min(max(vg[i], 0.06), 0.94), y = cum[i, j] - L[i, j] / 2, id = tag[j]) }))
p2b <- ggplot(dw, aes(v, w, fill = r, group = id)) + geom_area(colour = "white", linewidth = 0.15) +
  geom_label(data = tl, aes(v, y, label = id), inherit.aes = FALSE, size = 2.6, label.padding = unit(0.1, "lines"), linewidth = 0.15, fill = "white") +
  scale_fill_gradient2(low = "#2166ac", mid = "grey93", high = "#b2182b", limits = c(-1, 1), name = expression(rho[S])) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = NULL, y = "weight", title = "(b) Mixture weights") + TH + theme(legend.key.height = unit(0.35, "cm"), plot.margin = margin(2, 4, 0, 2))
rg <- data.frame(v = v, y = factor(tag[match(m$lab, o)], rev(tag)))       # cluster of each observation, in C order
bg <- data.frame(y = factor(tag, rev(tag)), col = col_rho(m$rhoS[o]))
p2c <- ggplot() + geom_tile(data = bg, aes(x = 0.5, y = y, fill = I(col)), width = 1, height = 0.9, alpha = 0.55) +
  geom_segment(data = rg, aes(x = v, xend = v, y = as.integer(y) - 0.4, yend = as.integer(y) + 0.4), linewidth = 0.25, alpha = 0.6) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(x = expression(V), y = NULL) + TH +
  theme(panel.grid = element_blank(), axis.text.y = element_text(size = 6.5), axis.ticks.y = element_blank(), plot.margin = margin(0, 4, 2, 2))
leg <- ggplot() + annotate("text", x = 0, y = rev(seq_len(K)), label = key, hjust = 0, size = 2.55, parse = TRUE) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, K + 0.5), expand = c(0, 0)) + theme_void() +
  theme(plot.margin = margin(0, 4, 14, 2))
g2 <- p2a + p2b + leg + p2c + plot_layout(ncol = 2, heights = c(1, 0.42), guides = "collect") & theme(legend.key.height = unit(0.35, "cm"))
ggsave(file.path(OUT_FIG, "figure2_exoplanets_model.pdf"), g2, width = 7.4, height = 3.3, device = cairo_pdf)

## ======================= Figure 3 (heuristic rule) and Figure S1 (proper rule): calibration and selection =======================
THs <- theme_bw(8) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 9, face = "bold"),
                           plot.margin = margin(2, 6, 2, 2), axis.title = element_text(size = 8))
G <- "#27ae60"; RED <- "#c0392b"; cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")
selection_figure <- function(rule, file) {
  bw <- fit$bandwidth[[rule]]; labs_q <- sprintf("%.3f", bw$h_folds)
  if (rule == "rho") {   # (a) trajectories Gamma(h) = (V*(h), L*(h)) of the training sets
    tr <- do.call(rbind, lapply(seq_along(bw$curves), function(q) { a <- bw$curves[[q]]$admissible
      data.frame(q = factor(q), V = a$Rs, L = a$Ls, sel = a$h == bw$h_folds[q]) }))
    pa <- ggplot(tr, aes(V, L, colour = q)) + geom_abline(intercept = 1, slope = -1, linetype = 2, colour = "grey50") +
      geom_path(linewidth = 0.5) + geom_point(data = tr[tr$sel, ], size = 2) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + labs(x = expression("\U1D4B1"^"\u22C6" * (h)), y = expression("\u2112"^"\u22C6" * (h)))
    lp <- c(0.78, 0.72)
  } else {               # (a) cross-validated Brier score of the training sets, in excess of its minimum
    tr <- do.call(rbind, lapply(seq_along(bw$curves), function(q) { a <- bw$curves[[q]]
      data.frame(q = factor(q), h = a$h, E = 1e3 * (a$brier - min(a$brier)), sel = a$h == bw$h_folds[q]) }))
    pa <- ggplot(tr, aes(h, E, colour = q)) + geom_vline(xintercept = bw$h, linetype = 2, colour = "grey50") +
      geom_line(linewidth = 0.5) + geom_point(data = tr[tr$sel, ], size = 2) + coord_cartesian(xlim = c(0.05, 0.5), ylim = c(0, 4.5)) +
      labs(x = "h", y = expression("excess Brier score" ~ (10^{-3})))
    lp <- c(0.8, 0.7) }
  pa <- pa + scale_colour_manual(values = cols, labels = labs_q, name = expression(hat(h)^"(q)")) +
    labs(title = bquote(bold("(a) Bandwidth,")~bold(hat(h))~bold("="~.(sprintf("%.3f", bw$h))))) + THs +
    theme(legend.position = "inside", legend.position.inside = lp, legend.background = element_blank(), legend.key.size = unit(0.28, "cm"),
          legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))
  sel <- ccm_selection(fit, rule); Ks <- sel$Ks; gr <- data.frame(K = Ks[!sel$inA]); Lg <- sel$LS; nn <- nrow(Lg)
  Tk <- sapply(seq_along(Ks), function(j) max(sapply(setdiff(seq_along(Ks), j), function(k) { dd <- Lg[, j] - Lg[, k]; sqrt(nn) * mean(dd) / sd(dd) })))
  vl <- list(geom_vline(xintercept = sel$k_sel, colour = RED, linewidth = 0.6),
             if (sel$k_ps != sel$k_sel) geom_vline(xintercept = sel$k_ps, colour = RED, linewidth = 0.5, linetype = 2))
  sh <- function(lo) geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = lo, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
  nox <- theme(axis.text.x = element_blank(), axis.title.x = element_blank()); xs <- scale_x_continuous(breaks = Ks, expand = c(0.02, 0))
  b1 <- ggplot(data.frame(K = Ks, T = pmax(Tk, 0)), aes(K, T)) + sh(0) + vl + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    geom_line(colour = G, linewidth = 0.45) + geom_point(colour = G, size = 1.4) + scale_y_sqrt() + xs +
    labs(y = expression(T[k]), title = "(b) Selection of k") + THs + nox
  b2 <- ggplot(data.frame(K = Ks, p = sel$p), aes(K, p)) + sh(-Inf) + vl + geom_hline(yintercept = sel$alpha, linetype = 2, colour = "grey45", linewidth = 0.3) +
    geom_line(colour = G, linewidth = 0.45) + geom_point(colour = G, size = 1.4) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + xs +
    labs(y = "p-value") + THs + nox
  b3 <- ggplot(data.frame(K = Ks, dd = sel$disp / min(sel$disp)), aes(K, dd)) + sh(-Inf) + vl + geom_line(colour = "#2c7fb8", linewidth = 0.45) +
    geom_point(colour = "#2c7fb8", size = 1.4) + xs + labs(x = "k", y = "relative\ndispersion") + THs
  pb <- b1 / b2 / b3 + plot_layout(heights = c(1, 0.8, 0.8))
  mm <- ccm_model(fit, rule, "sel"); fin <- is.finite(mm$tau_grid); dt <- data.frame(tau = mm$tau_grid[fin], l = mm$lcpl[fin]); lInf <- mm$lcpl[!fin]
  pc <- ggplot(dt, aes(tau, l)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = 0.3) + geom_hline(yintercept = lInf, linetype = 3, colour = "grey20") +
    geom_line(linewidth = 0.6) + geom_point(data = dt[dt$tau == mm$tau, ], colour = RED, size = 2) + scale_x_log10() +
    annotate("text", x = sqrt(min(dt$tau) * max(dt$tau)), y = lInf, label = "tau == infinity ~ '(global weights)'", parse = TRUE, vjust = 1.5, size = 2.4) +
    annotate("text", x = sqrt(min(dt$tau) * max(dt$tau)), y = 0, label = "independence", vjust = -0.6, size = 2.4) +
    labs(x = expression(tau ~ "(log scale)"), y = "LCPL",
         title = bquote(bold("(c) Radius at k ="~.(mm$k)*":")~bold(hat(tau))~bold("="~.(sprintf("%.3f", mm$tau))))) + THs
  ggsave(file.path(OUT_FIG, file), (pa | pb | pc) + plot_layout(widths = c(1, 1, 1)), width = 7.6, height = 2.9, device = cairo_pdf)
  ## numbers
  R <- if (rule == "rho") "5.5" else "S5"
  num(sprintf("%s (%s rule): fold-wise bandwidths; h-hat", R, if (rule == "rho") "heuristic" else "proper"), c(sprintf("{%s}", paste(labs_q, collapse = ", ")), f3(bw$h)))
  num(sprintf("%s: K_cv; A-hat", R), c(sprintf("{%s}", paste(Ks, collapse = ",")), sprintf("{%s}", paste(Ks[sel$inA], collapse = ","))))
  num(sprintf("%s: p-values of the confidence set, k in K_cv", R), f2(sel$p))
  num(sprintf("%s: T_k, k in K_cv", R), f2(Tk))
  num(sprintf("%s: k_sel, k_ps; minimizer of the dispersion over K_cv", R), c(sel$k_sel, sel$k_ps, Ks[which.min(sel$disp)]))
  for (w in if (sel$k_ps != sel$k_sel) c("sel", "ps") else "sel") { mw <- ccm_model(fit, rule, w); fi <- is.finite(mw$tau_grid)
    num(sprintf("%s: k = %d: tau-hat; LCPL at tau = infinity and at tau-hat", R, mw$k), c(f3(mw$tau), f2(mw$lcpl[!fi]), f2(max(mw$lcpl[fi])))) }
}
selection_figure("rho", "figure3_exoplanets_selection.pdf")
selection_figure("brier", "figureS1_exoplanets_proper_rule.pdf")

## ======================= numbers of Sections 1 and 5.5 =======================
num("1: Spearman's rho of the CPIT pairs", f3(rhoP))
num("1: maximum and minimum of the reference conditional rho (bandwidth h-hat)", f2(range(ref$rho, na.rm = TRUE)[2:1]))
num("1, 5.5: final model (heuristic rule): h-hat, k_sel, tau-hat", c(f3(hh), K, f3(m$tau)))
num("Figure 2: components (family, parameters, rho_S, n)", sprintf("%s: %s (%s), %s, %d", tag, fam, par, f2(m$rhoS[o]), m$sizes[o]))
writeLines(c("Numbers quoted for the exoplanet illustration", strrep("=", 45), NUM), file.path(OUTPUT, "numbers_exoplanets.txt"))
cat(NUM, sep = "\n")
