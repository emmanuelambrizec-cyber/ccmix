## Graphical pipeline for a ccmix fit.
## Usage: Rscript run_report.R <fit.rds> <output folder> [FR2]
## With the third argument FR2, the weights are also drawn along v1 v2 and the curve v1 v2 = 0.5 is added.
suppressMessages({ library(ccmix); library(ccmixviz) })
a <- commandArgs(TRUE); fit <- readRDS(a[1])
if (length(a) >= 3 && a[3] == "FR2") {
  ccv_report(fit, a[2], index = function(V) V[, 1] * V[, 2], level = 0.5, index_label = "v1 v2")
} else ccv_report(fit, a[2])
