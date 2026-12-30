## Exoplanet illustration (Sections 1 and 5.5, Section S5 of the Supplementary Material): the complete procedure
## (Algorithm 2) with both bandwidth rules on the working pseudo-sample of 01_working_sample.R.
## Usage: Rscript replication/exoplanets/02_fit.R [cores]
## Output: replication/output/exoplanets/fit.rds (the ccm_fit object) and run/ (checkpoints: a relaunch resumes).
## Time: about 20 minutes on 2 cores.
## Seeds: folds ccm_folds(., Q = 5, seed = 20261015); base seed 20261105, from which ccm_pipeline derives the subsamples
## of the heuristic rule (seed + 10 + q), the inner splits of the proper rule (seed + 20 + q) and the multiplier
## bootstrap of the confidence set (seed + 30).
library(ccmix)
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
a <- commandArgs(TRUE); cores <- if (length(a)) as.integer(a[1]) else max(1L, parallel::detectCores() - 1L)
out <- Sys.getenv("CCMIX_OUTPUT", file.path(.self, "..", "output")); out <- file.path(out, "exoplanets"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
ws <- readRDS(file.path(.self, "data", "working_sample.rds"))
exo <- ccm_data(W = ws[, c("w1", "w2")], V = ws$v)
folds <- ccm_folds(exo, Q = 5, seed = 20261015)
fit <- ccm_pipeline(exo, rules = c("rho", "brier"), folds = folds, seed = 20261105, cores = cores, dir = file.path(out, "run"))
saveRDS(fit, file.path(out, "fit.rds"))
print(summary(fit))
