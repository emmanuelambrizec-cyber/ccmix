## For each setting at n = N (default 1500), the replicate whose risk at K_sel under the heuristic (rho) bandwidth rule
## is closest to the median over replicates (ties: smallest r). These are the median replicates of Section 6.
## Usage (after collect_results.R): Rscript median_replicates.R [N]      Writes median_reps.csv.
a <- commandArgs(TRUE); N <- if (length(a)) as.integer(a[1]) else 1500L
R <- read.csv("mc_results.csv"); out <- NULL
for (s in c("MIX", "FR1", "FR2")) {
  g <- R[R$set == s & R$n == N & R$rule == "rho" & !is.na(R$R_sel), ]; g <- g[order(g$r), ]
  if (!nrow(g)) { cat("no finished replicates for", s, N, "\n"); next }
  i <- which.min(abs(g$R_sel - median(g$R_sel)))
  out <- rbind(out, data.frame(set = s, n = N, r = g$r[i], h = g$h[i], K_sel = g$K_sel[i], K_ps = g$K_ps[i],
    R_sel_1e4 = 1e4 * g$R_sel[i], median_1e4 = 1e4 * median(g$R_sel), reps = nrow(g)))
}
write.csv(out, "median_reps.csv", row.names = FALSE); print(out, digits = 4)
