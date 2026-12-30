## Share of the risk of the final estimator accrued for 0.4 < v <= 0.6, in MIX with n = 1500 under the heuristic rule,
## for every replicate (Section 6.4). Reads the final fits at k_sel stored by run_replicate.R.
## Usage (after collect_results.R): Rscript transition_share.R      Writes mix_transition_share.csv.
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
OUTROOT <- Sys.getenv("MC_OUT", file.path(.self, "out"))
v <- readRDS(file.path(.self, "engine", "vfresh_p1.rds"))$U2; tr <- v > 0.4 & v <= 0.6
R <- read.csv(file.path(.self, "mc_results.csv")); R <- R[R$set == "MIX" & R$n == 1500 & R$rule == "rho" & !is.na(R$R_sel), ]
share <- sapply(seq_len(nrow(R)), function(i) {
  f <- readRDS(file.path(OUTROOT, "MIX_1500", sprintf("r%03d", R$r[i]), sprintf("final_h%04d_K%d.rds", round(1e4 * R$h[i]), R$K_sel[i])))
  stopifnot(isTRUE(all.equal(f$R, R$R_sel[i]))); 100 * sum(f$Rv[tr]) / sum(f$Rv) })
out <- data.frame(r = R$r, share = share); write.csv(out, file.path(.self, "mix_transition_share.csv"), row.names = FALSE)
cat(sprintf("share of the risk from 0.4 < v <= 0.6 (%%): median %.2f, min %.2f, max %.2f over %d replicates\n", median(share), min(share), max(share), length(share)))
