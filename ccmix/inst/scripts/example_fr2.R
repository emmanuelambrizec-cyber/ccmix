## p = 2: simulation setting FR2 of the article at n = 1500 (the bundled sample, seed 20261019).
## True conditional copula: Frank(theta(v)), theta(v) = (4 v1 v2 - 2)^3; conditioning pair from a t copula (0.5, 3).
## Complete procedure with both bandwidth rules, risks at 2000 new conditioning values, plots and tables.
## Time: several hours of CPU; run it on a cluster node (see run_example.slurm). Usage: Rscript example_fr2.R [cores]
library(ccmix)
a <- commandArgs(TRUE); cores <- if (length(a)) as.integer(a[1]) else max(1L, parallel::detectCores() - 1L)
out <- "fr2_out"; dir.create(out, showWarnings = FALSE)

## 1. Working pseudo-sample: CPIT pair (h13.2, h42.3), conditioning values (U2, U3)
load(system.file("extdata", "FR2_1500.RData", package = "ccmix"))                 # objects Ucond, U, n, seed_sim
fr2 <- ccm_data(W = Ucond[, c("h13.2", "h42.3")], V = Ucond[, c("U2", "U3")])
## identical to ccm_simulate_setting("FR2", 1500, 20261019)
folds <- ccm_folds(fr2, Q = 5, seed = 20261015)                                   # Hilbert-curve stratification
truth <- ccm_truth("FR2"); Vnew <- ccm_fresh_V(2)

## 2. Complete procedure; truth and Vnew add held-out true risks, the oracle resolution and the final risks
fit <- ccm_pipeline(fr2, rules = c("rho", "brier"), folds = folds, seed = 20261105, truth = truth, Vnew = Vnew,
                    cores = cores, dir = file.path(out, "run"))
saveRDS(fit, file.path(out, "fit.rds"))

## 3. Tables (risks x 1e-4; the partial-copula benchmark is printed below the summary)
S <- summary(fit); print(S); write.csv(as.data.frame(S), file.path(out, "summary.csv"), row.names = FALSE)
for (r in names(fit$h)) {
  sel <- ccm_selection(fit, r); cat("\n==== rule:", r, "====\n"); print(sel)
  write.csv(ccm_table_selection(sel), file.path(out, sprintf("selection_%s.csv", r)), row.names = FALSE)
  for (w in c("sel", "ps")) write.csv(ccm_table_components(ccm_model(fit, r, w)), file.path(out, sprintf("components_%s_k%s.csv", r, w)), row.names = FALSE)
}

## 4. Plots
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE) && requireNamespace("interp", quietly = TRUE)) {
  sv <- function(g, f, w, h) ggplot2::ggsave(file.path(out, f), g, width = w, height = h)
  m <- ccm_model(fit, "rho", "sel")
  sv(ccm_plot_data(fr2, h = m$h, truth = truth), "data_reference_truth.pdf", 11, 3.8)    # CPITs, reference and true rho surfaces
  sv(ccm_plot_bandwidth(fit), "bandwidth_rules.pdf", 10, 4.5)
  for (r in names(fit$h)) { m <- ccm_model(fit, r, "sel")
    sv(ccm_plot_selection(ccm_selection(fit, r), m), sprintf("selection_%s.pdf", r), 7.6, 6.6)
    sv(ccm_plot_weights(m, truth = truth), sprintf("rho_surface_dominant_%s.pdf", r), 11, 3.8)
    sv(ccm_plot_weights(m, truth = truth, index = function(V) V[, 1] * V[, 2]), sprintf("weights_along_index_%s.pdf", r), 7.6, 4.3)
    sv(ccm_plot_local_error(m, truth), sprintf("local_error_%s.pdf", r), 5, 4.5) }
}

## 5. The fitted conditional copula as a pair-copula (vine building blocks)
m <- ccm_model(fit, "rho", "sel"); V <- rbind(c(0.2, 0.3), c(0.8, 0.9)); L <- ccm_weights(m, V, cores = cores)
W <- cbind(c(0.3, 0.6), c(0.4, 0.7))
print(data.frame(V, cdf = ccm_cdf(m, W, V, lambda = L), pdf = ccm_pdf(m, W, V, lambda = L),
                 h1 = ccm_hfunc(m, W, V, cond = 1, lambda = L), rho = ccm_rho(m, V, lambda = L), rho_true = truth$rho(V)))
cat("done: see", out, "\n")
