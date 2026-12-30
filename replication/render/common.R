## Shared paths, loaders and helpers of the render scripts.
## Results are read from replication/results (shipped with the repository) unless CCMIX_RESULTS points to another folder
## with the same layout, e.g. replication/simulation after a full run of the Monte Carlo study:
##   mc_results.csv, mc_summary.csv, median_reps.csv and out/<SET>_<n>/r<rrr>/.
## Figures and tables are written to replication/output (or CCMIX_OUTPUT).
suppressMessages({ library(ggplot2); library(patchwork); library(ccmix) })
.render_dir <- if (exists(".self")) .self else file.path(getwd(), "replication", "render")   # .self: folder of the calling script
REPL <- normalizePath(file.path(.render_dir, ".."))
RESULTS <- Sys.getenv("CCMIX_RESULTS", file.path(REPL, "results"))
OUTPUT <- Sys.getenv("CCMIX_OUTPUT", file.path(REPL, "output"))
OUT_FIG <- file.path(OUTPUT, "figures"); OUT_TAB <- file.path(OUTPUT, "tables")
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE); dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
MC_RESULTS <- file.path(RESULTS, "mc_results.csv"); MC_SUMMARY <- file.path(RESULTS, "mc_summary.csv")
VFRESH_DIR <- file.path(REPL, "simulation", "engine")

SETS <- c("MIX", "FR1", "FR2"); N_MAIN <- 1500; RULE_MAIN <- "rho"
RULES <- c(rho = "heuristic", brier = "proper")
TRUTH <- list(MIX = ccm_truth("MIX"), FR1 = ccm_truth("FR1"), FR2 = ccm_truth("FR2"))
hcode <- function(h) sprintf("%04d", round(1e4 * h))
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)

## A "case": one replicate and one bandwidth rule, with the fields used by the figures and tables.
.fin_std <- function(f) list(K = f$K, tau = f$tau, fits = f$fits[, c("family", "par", "par2")], sizes = as.integer(f$sizes),
                             rhoS = as.numeric(f$rhoS), lambda = as.matrix(f$lambda), Rv = f$Rv, R = f$R, lab = f$lab)
case_dir <- function(set, n, r) file.path(RESULTS, "out", sprintf("%s_%d", set, n), sprintf("r%03d", r))
load_case <- function(set, n, r, rule = RULE_MAIN) {
  dir <- case_dir(set, n, r); D0 <- readRDS(file.path(dir, "data.rds")); h <- readRDS(file.path(dir, "h.rds"))$h[[rule]]
  s <- readRDS(file.path(dir, sprintf("sel_h%s.rds", hcode(h))))
  ff <- function(K) .fin_std(readRDS(file.path(dir, sprintf("final_h%s_K%d.rds", hcode(h), K))))
  V <- readRDS(file.path(VFRESH_DIR, if (set == "FR2") "vfresh_fr2.rds" else "vfresh_p1.rds"))
  list(set = set, n = n, r = r, rule = rule, h = h, U = D0$U, V = as.data.frame(V)[, intersect(c("U2", "U3"), names(V)), drop = FALSE],
       sel = s, fin = list(sel = ff(s$K_sel), ps = ff(s$K_ps)))
}
## Median replicate of Section 6: risk at k_sel under the heuristic rule closest to the median over replicates (ties: smallest r).
median_replicate <- function(set, n = N_MAIN) {
  R <- read.csv(MC_RESULTS); R <- R[R$set == set & R$n == n & R$rule == RULE_MAIN & !is.na(R$R_sel), ]; R <- R[order(R$r), ]
  R$r[which.min(abs(R$R_sel - stats::median(R$R_sel)))]
}

## Test statistic T_k of the confidence set (Section 5.3): T_k = max_{k' != k} sqrt(n) mean(xi_kk') / sd(xi_kk').
T_stat <- function(L) { n <- nrow(L); K <- ncol(L)
  sapply(seq_len(K), function(j) max(sapply(setdiff(seq_len(K), j), function(m) { d <- L[, j] - L[, m]; sqrt(n) * mean(d) / stats::sd(d) }))) }

## Copula family codes of VineCopula as in the tables of the article (superscripts: rotation in degrees).
fam_tex <- function(f) { base <- c(`1` = "N", `2` = "t", `3` = "Cl", `4` = "Gu", `5` = "Fr", `6` = "Jo", `7` = "BB1", `8` = "BB6", `9` = "BB7", `10` = "BB8")
  f0 <- f %% 10; f0[f0 == 0] <- 10; f0[f %in% c(1, 2, 5)] <- f[f %in% c(1, 2, 5)]
  rot <- ifelse(f %in% 13:20, "^{180}", ifelse(f %in% 23:30, "^{90}", ifelse(f %in% 33:40, "^{270}", "")))
  ifelse(rot == "", base[as.character(f0)], sprintf("%s$%s$", base[as.character(f0)], rot)) }
fam_txt <- function(f) gsub("\\$|\\^|\\{|\\}", "", fam_tex(f))

TH <- theme_bw(8) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 8.5, face = "bold"),
                          plot.margin = margin(2, 4, 2, 2), axis.title = element_text(size = 7.5))
FILL <- scale_fill_gradient2(low = "#2166ac", mid = "grey93", high = "#b2182b", limits = c(-1, 1), name = expression(rho[S]))
col_rho <- function(r) scales::div_gradient_pal(low = "#2166ac", mid = "grey93", high = "#b2182b")((pmax(pmin(r, 1), -1) + 1) / 2)

## Numbers quoted in the text: collected as (label, value) and written to a plain-text file.
NUMBERS <- new.env(); NUMBERS$x <- character()
num <- function(label, value) NUMBERS$x <- c(NUMBERS$x, sprintf("%-78s %s", label, paste(value, collapse = ", ")))
write_numbers <- function(file, title) { writeLines(c(title, strrep("=", nchar(title)), NUMBERS$x), file.path(OUTPUT, file)); cat(NUMBERS$x, sep = "\n") }
