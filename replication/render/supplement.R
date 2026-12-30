## Sections S3, S8 and S9 of the Supplementary Material: Tables S1, S3 and S4 and Figure S3.
## Usage: Rscript replication/render/supplement.R
## Writes to replication/output: tables/tableS1_brier.tex, tableS3_parsimonious.tex, tableS4_rules.tex,
## figures/figureS3_parsimonious.pdf; numbers_supplement.txt.
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
source(file.path(.self, "common.R"))
MR <- read.csv(MC_RESULTS); NS <- c(500, 1000, 1500)

## ======================= Table S1 (Section S3): Brier score and held-out risk between adjacent resolutions =======================
## Median replicates with n = 1500 (chosen under the heuristic rule), both bandwidth rules on the same replicate.
## For the oracle resolution k° and each adjacent k' in K_cv: Delta R = R(k') - R(k°) and the standard error of the
## mean difference in held-out Brier score, sd(Delta BS_i) / sqrt(n); both x 1e4.
rows <- NULL
for (s in SETS) { r <- median_replicate(s)
  for (rule in names(RULES)) { z <- load_case(s, N_MAIN, r, rule)$sel; Ks <- z$Ks; jo <- which(Ks == z$K_oracle)
    for (kp in intersect(z$K_oracle + c(-1, 1), Ks)) { j <- which(Ks == kp); d <- z$S_te[, j] - z$S_te[, jo]
      rows <- rbind(rows, data.frame(set = s, rule = RULES[[rule]], k_or = z$K_oracle, k_adj = kp,
        dR = 1e4 * (z$Rbar[j] - z$Rbar[jo]), seBS = 1e4 * sd(d) / sqrt(length(d)))) } } }
t1 <- c("\\begin{tabular}{@{}llrrrr@{}}", "\\toprule", "Setting & Bandwidth rule & $k^\\circ$ & $k'$ & $\\Delta\\overline R$ & $\\mathrm{se}_{\\mathrm{BS}}$ \\\\", "\\midrule")
for (i in seq_len(nrow(rows))) { x <- rows[i, ]
  t1 <- c(t1, sprintf("%s & %s & %d & %d & %s & %s \\\\", if (i == 1 || rows$set[i - 1] != x$set) x$set else "", x$rule, x$k_or, x$k_adj, fmt(x$dR, 3), fmt(x$seBS, 3)))
  if (i < nrow(rows) && rows$set[i + 1] != x$set) t1 <- c(t1, "\\addlinespace") }
t1 <- c(t1, "\\bottomrule", "\\end{tabular}"); writeLines(t1, file.path(OUT_TAB, "tableS1_brier.tex"))
fac <- rows$seBS / rows$dR
num("S3: comparisons in which se_BS exceeds Delta R", sprintf("%d of %d", sum(fac > 1), nrow(rows)))
num("S3: se_BS / Delta R, smallest and largest", sprintf("%s (%s %s, k' = %d) and %s (%s %s, k' = %d)",
  fmt(min(fac), 1), rows$set[which.min(fac)], rows$rule[which.min(fac)], rows$k_adj[which.min(fac)],
  fmt(max(fac), 0), rows$set[which.max(fac)], rows$rule[which.max(fac)], rows$k_adj[which.max(fac)]))

## ======================= Table S3 and Figure S3 (Section S8): the parsimonious resolution in MIX =======================
y_all <- MR[MR$set == "MIX" & MR$K_ps != MR$K_sel, ]; y_all$ratio <- y_all$R_ps_1e4 / y_all$R_sel_1e4
t3 <- c("\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule", "Rule & $n$ & Replicates & Min & $Q_1$ & Median & $Q_3$ & Max \\\\", "\\midrule")
for (rule in names(RULES)) { for (n in NS) { g <- y_all$ratio[y_all$rule == rule & y_all$n == n]
    t3 <- c(t3, sprintf("%s & %d & %d & %s \\\\", if (n == NS[1]) RULES[[rule]] else "", n, length(g),
      paste(fmt(stats::quantile(g, c(0, .25, .5, .75, 1), names = FALSE)), collapse = " & "))) }
  if (rule == "rho") t3 <- c(t3, "\\addlinespace") }
t3 <- c(t3, "\\bottomrule", "\\end{tabular}"); writeLines(t3, file.path(OUT_TAB, "tableS3_parsimonious.tex"))

## Figure S3: MIX, n = 1500, heuristic rule. (a) selection in the replicate whose ratio R(k_ps)/R(k_sel) is the median
## over the replicates with k_ps != k_sel; (b) the ratios; (c) the two final risks of each replicate.
RED <- "#c0392b"; PUR <- "#8e44ad"; GRN <- "#27ae60"; BLU <- "#2c7fb8"
TH3 <- TH + theme(plot.margin = margin(2, 5, 2, 2))
y <- subset(y_all, n == 1500 & rule == "rho")
y$cl <- cut(y$ratio, c(0, 1, 1.10, Inf), labels = c("lower risk", "at most 10% higher", "more than 10% higher"))
ex <- y$r[which.min(abs(y$ratio - median(y$ratio)))]
mark <- data.frame(r = c(ex, y$r[which.min(y$ratio)], y$r[which.max(y$ratio)]), tag = c("median", "min", "max"))
CL <- c("lower risk" = "#1a9850", "at most 10% higher" = "grey45", "more than 10% higher" = "#d73027")
s <- load_case("MIX", 1500, ex, "rho")$sel
Ks <- s$Ks; gr <- data.frame(K = Ks[!s$inA]); Tk <- T_stat(s$Llog)
vl <- list(geom_vline(xintercept = s$K_sel, colour = RED, linewidth = 0.6), geom_vline(xintercept = s$K_ps, colour = PUR, linetype = 2, linewidth = 0.6))
xs <- scale_x_continuous(breaks = function(l) unique(round(pretty(l, n = 5))), expand = c(0.01, 0)); nox <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())
she <- geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = 0, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
sh <- geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
pe <- ggplot(data.frame(K = Ks, Tk = pmax(Tk, 0)), aes(K, Tk)) + she + vl + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_line(colour = GRN, linewidth = 0.4) + geom_point(colour = GRN, size = 0.8) + xs + scale_y_sqrt() +
  labs(y = expression(T[k]), title = "(a) Median replicate") + TH3 + nox
ps <- ggplot(data.frame(K = Ks, p = s$p, inA = s$inA), aes(K, p)) + sh + vl + geom_hline(yintercept = 0.10, linetype = 2, colour = "grey45", linewidth = 0.3) +
  geom_line(colour = GRN, linewidth = 0.4) + geom_point(aes(shape = inA), colour = GRN, size = 0.9, stroke = 0.6) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), guide = "none") + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  xs + labs(y = "p-value") + TH3 + nox
dd <- rbind(data.frame(K = Ks, y = s$Rbar / min(s$Rbar), q = "held-out true risk"), data.frame(K = Ks, y = s$disp / min(s$disp), q = "between-fold dispersion"))
shl <- geom_rect(data = gr, aes(xmin = K - 0.5, xmax = K + 0.5, ymin = min(dd$y) / 1.3, ymax = max(dd$y) * 1.6), inherit.aes = FALSE, fill = "grey85")
pm <- ggplot(dd, aes(K, y, colour = q)) + shl + vl + geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.25) +
  geom_line(linewidth = 0.45) + geom_point(size = 0.7) +
  annotate("point", x = s$K_oracle, y = max(dd$y) * 1.25, shape = 8, size = 1.8, colour = "#b8860b") +
  scale_y_log10() + xs + scale_colour_manual(values = c(`held-out true risk` = "grey15", `between-fold dispersion` = BLU), name = NULL) +
  labs(x = "k", y = "relative (log)") + TH3 + theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.margin = margin(0, 0, 0, 0))
pa <- pe / ps / pm + plot_layout(heights = c(1, 0.8, 1.6))
set.seed(3); y$jx <- 1 + runif(nrow(y), -0.12, 0.12); mk <- merge(mark, y[, c("r", "jx", "ratio", "R_sel_1e4", "R_ps_1e4")])   # horizontal jitter of the points in (b)
pb <- ggplot(y, aes(1, ratio)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.3) + geom_hline(yintercept = 1.10, linetype = 3, colour = "#d73027", linewidth = 0.4) +
  geom_boxplot(width = 0.45, outlier.shape = NA, fill = NA, linewidth = 0.35) + geom_point(aes(x = jx, colour = cl), size = 1.3, alpha = 0.9) +
  geom_point(data = mk, aes(x = jx), shape = 21, size = 2.6, colour = "black", stroke = 0.6) +
  scale_colour_manual(values = CL, name = NULL, drop = FALSE) + scale_y_log10(breaks = c(0.5, 0.75, 1, 1.1, 1.5, 2)) +
  scale_x_continuous(limits = c(0.7, 1.3), breaks = NULL) +
  labs(x = NULL, y = expression(R(hat(C)[k[ps]]) / R(hat(C)[k[sel]]) ~ "(log)"), title = "(b) Ratio of final risks") + TH3
lim <- range(c(y$R_sel_1e4, y$R_ps_1e4)) * c(0.95, 1.03)
pc <- ggplot(y, aes(R_sel_1e4, R_ps_1e4)) + geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey40", linewidth = 0.3) +
  geom_abline(intercept = 0, slope = 1.10, linetype = 3, colour = "#d73027", linewidth = 0.4) +
  geom_point(aes(colour = cl), size = 1.3, alpha = 0.9) + geom_point(data = mk, shape = 21, size = 2.6, colour = "black", stroke = 0.6) +
  scale_colour_manual(values = CL, name = NULL, drop = FALSE) + coord_equal(xlim = lim, ylim = lim) +
  labs(x = expression(R(hat(C)[k[sel]]) ~ (10^{-4})), y = expression(R(hat(C)[k[ps]]) ~ (10^{-4})), title = "(c) Final risks") + TH3
g <- (pa | pb | pc) + plot_layout(widths = c(1, 0.62, 1.05), guides = "collect") & theme(legend.position = "bottom", legend.text = element_text(size = 6.5))
ggsave(file.path(OUT_FIG, "figureS3_parsimonious.pdf"), g, width = 7.6, height = 3.6)
b <- grDevices::boxplot.stats(log(y$ratio))
num("S8 MIX, n = 1500, heuristic: replicates with k_ps != k_sel", nrow(y))
num("S8: replicate of panel (a); its A-hat, k_sel, k_ps, oracle k", c(ex, sprintf("{%s}", paste(Ks[s$inA], collapse = ",")), s$K_sel, s$K_ps, s$K_oracle))
num("S8: ratio of final risks in that replicate", fmt(y$ratio[y$r == ex], 3))
num("S8: replicates with ratio above 1.05, 1.10 and the upper whisker", c(sum(y$ratio > 1.05), sum(y$ratio > 1.10), sum(log(y$ratio) > b$stats[5])))
num("S8: upper whisker of the boxplot of the ratio", fmt(exp(b$stats[5])))

## ======================= Table S4 (Section S9): paired comparison of the bandwidth rules =======================
t4 <- c("\\begin{tabular}{@{}lrrr@{}}", "\\toprule", " & $n=500$ & $n=1000$ & $n=1500$ \\\\", "\\midrule")
for (st in SETS) { z <- sapply(NS, function(n) { g <- MR[MR$set == st & MR$n == n, ]; a <- g[g$rule == "brier", ]; b <- g[g$rule == "rho", ]
    d <- a$R_sel[order(a$r)] - b$R_sel[order(b$r)]; stopifnot(identical(sort(a$r), sort(b$r))); mean(d) / (sd(d) / sqrt(length(d))) })
  t4 <- c(t4, sprintf("%s & %s \\\\", st, paste(sprintf("$%s$", fmt(z, 1)), collapse = " & "))) }
t4 <- c(t4, "\\bottomrule", "\\end{tabular}"); writeLines(t4, file.path(OUT_TAB, "tableS4_rules.tex"))
write_numbers("numbers_supplement.txt", "Numbers quoted in Sections S3 and S8 of the Supplementary Material")
cat(t1, t3, t4, sep = "\n")
