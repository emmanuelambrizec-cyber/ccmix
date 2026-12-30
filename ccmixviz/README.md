# ccmixviz

Figures for conditional-copula mixtures fitted with **ccmix**. The package takes the output of
`ccmix::ccm_pipeline()` (a `ccm_fit` object) and draws the whole analysis, from the working
pseudo-sample to the fitted model. Every function returns a ggplot2/patchwork object.

## Install

From the root of the repository, after `ccmix`:

```bash
R CMD INSTALL ccmixviz
```

Imports ggplot2, patchwork and scales; `interp` (surfaces, p = 2) and `ggrepel` (labels of the
weights) are suggested.

## The pipeline

| Step | Function | What it shows |
|---|---|---|
| Exploratory analysis | `ccv_eda(fit)` | CPIT pairs (partial copula, with its Spearman's rho) and the reference conditional rho at the selected bandwidth: a curve for p = 1, a surface for p = 2; the truth in simulations |
| Bandwidth | `ccv_bandwidth(fit, rule)` | Heuristic rule: trajectories (V*, L*) of the training sets. Proper rule: excess cross-validated Brier score of each training set |
| Resolution | `ccv_selection(fit, rule)` | T_k, p-values of the confidence set, between-fold dispersion (and held-out true risk with the oracle in simulations) |
| Radius | `ccv_radius(fit, rule)` | LCPL over the radius grid, with the global-weights and independence references |
| All three | `ccv_calibration(fit, rule)` | Bandwidth, resolution and radius side by side |
| Fitted model | `ccv_model(fit, rule)` | p = 1: fitted, reference and true conditional rho; stacked weights with the largest components labelled C1, ...; cluster membership along v. p = 2: reference, fitted and true rho surfaces, and, with an `index`, rho and weights along it |
| Weights, p = 2 | `ccv_weight_surfaces(fit, rule)` | One contour surface per component on a common square-root scale, with an optional level curve of an index |
| Components | `ccv_components(fit, rule)`, `ccv_components_latex()` | Family, parameters, Spearman's rho and cluster size, as a data frame and as a booktabs table |
| Local risk | `ccv_local_risk(fit, rule)` | Simulations only: local L2 risk at the new conditioning values |
| Report | `ccv_report(fit, dir)` | Writes all figures and tables of every rule (and of k_ps when it differs from k_sel) |

`rule` is `"rho"` (heuristic) or `"brier"` (proper); `which = "ps"` draws the parsimonious resolution.

## Example

```r
library(ccmix); library(ccmixviz)
fit <- readRDS("replication/output/exoplanets/fit.rds")   # output of ccm_pipeline
ccv_report(fit, "figures")                         # everything, both rules

ccv_calibration(fit, "rho")                        # one figure
ggplot2::ggsave("calibration.pdf", ccv_calibration(fit, "rho"), width = 7.6, height = 2.9)

## A p = 2 simulation whose truth depends on v1 v2 (FR2): weights along the index and the
## independence curve v1 v2 = 0.5 on the weight surfaces
ix <- function(V) V[, 1] * V[, 2]
ccv_model(fit2, index = ix, index_label = "v1 v2")
ccv_weight_surfaces(fit2, index = ix, level = 0.5)
```

The weights are those stored by `ccm_pipeline(..., Vnew = )` at new conditioning values when
available; otherwise they are computed on a grid (p = 1) or at the observed conditioning values
(p = 2). Labels C1, ..., C5 are the five largest clusters, numbered by increasing Spearman's rho,
as in the article.
