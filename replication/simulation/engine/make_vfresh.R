## The 2000 new conditioning values at which the risks are computed (Section 6.1), drawn once from the law of V and
## common to all replicates: uniform for p = 1 (MIX, FR1); Student t copula with correlation 0.5 and 3 degrees of
## freedom for FR2. The stored files vfresh_p1.rds and vfresh_fr2.rds are exactly these draws; this script regenerates
## them and checks that they are identical.  Usage: Rscript make_vfresh.R
suppressMessages(library(VineCopula))
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion")
set.seed(20261020); p1 <- data.frame(U2 = runif(2000))
set.seed(20261019); x <- BiCopSim(2000, family = 2, par = 0.5, par2 = 3); fr2 <- data.frame(U2 = x[, 1], U3 = x[, 2])
cat("vfresh_p1.rds identical: ", identical(p1, readRDS(file.path(.self, "vfresh_p1.rds"))), "\n")
cat("vfresh_fr2.rds identical:", identical(fr2, readRDS(file.path(.self, "vfresh_fr2.rds"))), "\n")
