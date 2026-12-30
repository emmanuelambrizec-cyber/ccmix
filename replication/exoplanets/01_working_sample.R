## Exoplanet working pseudo-sample (Section S1 of the Supplementary Material) from the data of Ma and Ghosh (2021).
## Input: NASA_MRF_confirmed.csv (319 transiting exoplanets), from the Zenodo record 10.5281/zenodo.4774442,
##   file MRF_Bayesian_Mixture.zip (md5 94789f55698a4d772c7fa2a186d49b0a), entry github/NASA_MRF_confirmed.csv
##   (md5 56c9ea0f49c62b6cfdaa2ecf9f94c8e5). Place it in replication/exoplanets/data/.
## Output: replication/exoplanets/data/working_sample.rds (and a .csv copy): columns w1, w2 (CPITs of log mass and
##   log radius given log flux) and v (PIT of log flux).
## Usage: Rscript replication/exoplanets/01_working_sample.R
## The construction is deterministic: no seed is involved.
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
DATA <- file.path(.self, "data"); f <- file.path(DATA, "NASA_MRF_confirmed.csv")
if (!file.exists(f)) stop("Data file not found: ", f, "\nSee the README for the download instructions.")
md5 <- unname(tools::md5sum(f)); if (md5 != "56c9ea0f49c62b6cfdaa2ecf9f94c8e5") warning("NASA_MRF_confirmed.csv has md5 ", md5, ", not the one of the Zenodo record.")
dat <- read.csv(f, stringsAsFactors = FALSE)
stopifnot(nrow(dat) == 319, !anyNA(dat[, c("pl_bmasse", "pl_rade", "pl_flux")]), all(dat[, c("pl_bmasse", "pl_rade", "pl_flux")] > 0))

## log10 scale, as in Ma and Ghosh (2021); only ranks and copulas are used below
x1 <- log10(dat$pl_bmasse); x2 <- log10(dat$pl_rade); z <- log10(dat$pl_flux)
pobs <- function(x) rank(x, ties.method = "average") / (length(x) + 1)

## CPIT of y given flux: h-function of the transformation local likelihood estimator of the copula of (y, flux)
## (log-quadratic fit, nearest-neighbour bandwidths; Geenens, Charpentier and Paindaveine, 2017; kdecopula)
cpit <- function(y, v) { u <- cbind(pobs(y), pobs(v))
  fit <- kdecopula::kdecop(udata = u, method = "TLL2nn", info = FALSE)
  pmin(pmax(kdecopula::hkdecop(u = u, obj = fit, cond.var = 2L), 0), 1) }
ws <- data.frame(w1 = cpit(x1, z), w2 = cpit(x2, z), v = pobs(z))
saveRDS(ws, file.path(DATA, "working_sample.rds")); write.csv(ws, file.path(DATA, "working_sample.csv"), row.names = FALSE)
cat(sprintf("working sample: n = %d; Spearman's rho of the CPIT pairs = %.3f\n", nrow(ws), cor(ws$w1, ws$w2, method = "spearman")))
