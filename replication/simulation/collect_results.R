## Gathers all finished replicates and summarizes them. Usage: Rscript collect_results.R
##   mc_results.csv  one row per (setting, n, replicate, bandwidth rule)
##   mc_summary.csv  per (setting, n, rule): replicates, median and quartiles of the risks, reduction relative to the
##                   oracle partial copula, ratio of the held-out risk at K_sel and K_ps to the oracle resolution
##   mc_status.csv   per case: finished, failed (with message) and missing replicates
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
source(file.path(.self, "engine", "common.R"))
OUTROOT <- Sys.getenv("MC_OUT", file.path(.self, "out"))
## oracle partial copula C^P = E_V C(.|V): the best copula constant in v in L2, at the same new conditioning values
ctx <- make_ctx(CFG$N_quad); QQ <- outer(ctx$q0, ctx$q0)
oracle_pc <- function(set) { Vf <- vfresh(set)
  if (set == "MIX") { b <- plogis(20 * Vf$U2 - 10); mp <- mix_oracle_parts(ctx); B <- cbind(b, 1 - b); bb <- colMeans(B)
    return(mean(rowSums((B %*% mp$Gb) * B)) - drop(bb %*% mp$Gb %*% bb)) }
  th <- round(theta_of(Vf), 3); S <- matrix(0, ctx$N + 1, ctx$N + 1); sq <- 0
  for (t in unique(th)) { Ct <- frank_table(t, ctx$N); m <- sum(th == t); S <- S + m * Ct; sq <- sq + m * sum(QQ * Ct * Ct) }
  Cb <- S / length(th); sq / length(th) - sum(QQ * Cb * Cb) }
PC <- sapply(names(SETS), oracle_pc); print(round(1e4 * PC, 3))
dirs <- list.dirs(OUTROOT, recursive = FALSE)
res <- list(); st <- list()
for (d in dirs) { cs <- basename(d); reps <- list.dirs(d, recursive = FALSE)
  ok <- file.exists(file.path(reps, "summary.rds"))
  for (f in file.path(reps[ok], "summary.rds")) { z <- readRDS(f); s <- z$summary; s$sec_total <- sum(z$seconds); res[[length(res) + 1]] <- s }
  st[[cs]] <- data.frame(case = cs, finished = sum(ok), started_not_finished = paste(basename(reps[!ok]), collapse = " ")) }
allc <- unique(unlist(lapply(res, names)))
R <- do.call(rbind, lapply(res, function(x) { for (nm in setdiff(allc, names(x))) x[[nm]] <- NA; x[, allc] }))
R$R_PC <- PC[R$set]; R$red_sel <- 1 - R$R_sel / R$R_PC; R$red_ps <- 1 - R$R_ps / R$R_PC
for (v in c("R_sel", "R_ps", "R_PC")) R[[paste0(v, "_1e4")]] <- 1e4 * R[[v]]
write.csv(R, file.path(.self, "mc_results.csv"), row.names = FALSE)
q3 <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(c(NA, NA, NA)); quantile(x, c(.25, .5, .75), names = FALSE) }
G <- split(R, list(R$set, R$n, R$rule), drop = TRUE)
S <- do.call(rbind, lapply(G, function(g) { a <- q3(1e4 * g$R_sel); b <- q3(1e4 * g$R_ps); c <- q3(g$red_sel); e <- q3(g$Rbar_ratio_sel); f <- q3(g$Rbar_ratio_ps)
  data.frame(set = g$set[1], n = g$n[1], rule = g$rule[1], reps = nrow(g), failed = sum(!is.na(g$fail)),
    R_PC_1e4 = 1e4 * g$R_PC[1], R_sel_q1 = a[1], R_sel_med = a[2], R_sel_q3 = a[3], R_ps_q1 = b[1], R_ps_med = b[2], R_ps_q3 = b[3],
    red_sel_q1 = c[1], red_sel_med = c[2], red_sel_q3 = c[3], ratio_sel_med = e[2], ratio_sel_q3 = e[3], ratio_ps_med = f[2], ratio_ps_q3 = f[3],
    ps_eq_sel = mean(g$K_ps == g$K_sel, na.rm = TRUE), ps_worse = mean(g$R_ps > g$R_sel * (1 + 1e-9), na.rm = TRUE),
    K_sel_med = median(g$K_sel, na.rm = TRUE), h_med = median(g$h, na.rm = TRUE), h_edge = mean(g$h_at_grid_edge, na.rm = TRUE),
    tau_edge = mean(g$tau_at_grid_edge, na.rm = TRUE), hours_med = median(g$sec_total, na.rm = TRUE) / 3600) }))
S <- S[order(match(S$set, names(SETS)), S$n, S$rule), ]
write.csv(S, file.path(.self, "mc_summary.csv"), row.names = FALSE); write.csv(do.call(rbind, st), file.path(.self, "mc_status.csv"), row.names = FALSE)
print(S[, c("set", "n", "rule", "reps", "R_PC_1e4", "R_sel_med", "R_sel_q1", "R_sel_q3", "red_sel_med", "ratio_sel_med", "ps_worse", "hours_med")], digits = 3)
