## Smoke test of the complete procedure (about 15 minutes on 1-2 cores): small simulated sample, reduced settings.
## The numbers are not meaningful; the point is that every stage runs on your installation.
library(ccmix)
cores <- max(1L, parallel::detectCores() - 1L)
d <- ccm_simulate_setting("MIX", 200, seed = 1)
ctl <- ccm_control(B_rho = 10, inner_R = 2, B_star = 1000, k0_max = 15)
fit <- ccm_pipeline(d, rules = c("rho", "brier"), h_grid = seq(0.10, 0.40, by = 0.05), seed = 1, control = ctl,
                    truth = ccm_truth("MIX"), Vnew = matrix(seq(0.01, 0.99, length.out = 100)), cores = cores)
print(summary(fit))
m <- ccm_model(fit, "rho")
print(m)
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  pdf("example_quick.pdf", width = 9, height = 6)
  print(ccm_plot_data(d, fit$h[["rho"]], truth = ccm_truth("MIX")))
  print(ccm_plot_bandwidth(fit))
  print(ccm_plot_selection(ccm_selection(fit, "rho"), m))
  print(ccm_plot_weights(m, truth = ccm_truth("MIX")))
  print(ccm_plot_local_error(m, ccm_truth("MIX")))
  dev.off(); cat("plots: example_quick.pdf\n")
}
