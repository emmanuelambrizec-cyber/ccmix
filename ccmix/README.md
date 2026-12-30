# ccmix

R package for the estimator of the article *Finite-Mixture Estimation of Bivariate Conditional Copulas through Local Dependence Clustering* (Ambriz, Joly, Filippone and Ombao). It estimates a bivariate conditional copula $C(\cdot\mid \mathbf v)$, $\mathbf v\in[0,1]^p$, as

$$
\widehat C(\cdot\mid\mathbf v)=\sum_{\ell=1}^{k}\lambda_\ell^{\widehat\tau}(\mathbf v)\,\widehat C_\ell(\cdot),
$$

a finite mixture of parametric copulas. The components are fitted to clusters of a candidate-copula dissimilarity, and the weights are cluster frequencies in balls of the same dissimilarity. The package implements the complete procedure of the article (Algorithm 2), from the bandwidth to the final estimator, for $p=1$ and $p=2$.

## Installation

Requirements: R ≥ 4.1, a C++17 compiler, and the R packages `Rcpp`, `VineCopula`, `digest` and `pbivnorm`; `ggplot2`, `patchwork` and `interp` for the plots (`interp` only for $p=2$ surfaces); `testthat` for the tests. From the root of the repository:

```bash
R CMD INSTALL ccmix
Rscript -e 'testthat::test_package("ccmix")'     # about a minute
```

or, from R, `remotes::install_github("emmanuelambrizec-cyber/ccmix", subdir = "ccmix")`.

The only compiled file is `src/engine.cpp`, which computes the exact $L^2$ integrals between weighted empirical (step) copulas: the dissimilarity and the integrated Brier score of the proper bandwidth rule. It is compiled once, at installation; forked workers inherit the compiled library. If installation fails at the compilation step, check the toolchain with `Rcpp::evalCpp("1 + 1")`: on Ubuntu/Debian install `build-essential` and `r-base-dev`, on macOS run `xcode-select --install`, on Windows install the Rtools that matches your R version. With an R from conda-forge, install the conda compilers in the same environment (`conda install -c conda-forge compilers`); the `environment.yml` at the root of the repository already includes them.

## Quick start

```r
library(ccmix)

## working pseudo-sample: CPIT pairs W (n x 2) and conditioning values V (n x p), all in [0, 1]
d <- ccm_simulate_setting("FR1", n = 500, seed = 1)          # or ccm_data(W = <n x 2>, V = <n x p>)

fit <- ccm_pipeline(d, rules = c("rho", "brier"), seed = 1, cores = 4, dir = "runs/fr1")
summary(fit)

m <- ccm_model(fit, rule = "rho", which = "sel")    # final estimator at k_sel, heuristic bandwidth rule
m                                                   # components
ccm_plot_weights(m, reference_h = m$h)              # fitted rho and stacked weights
ccm_plot_selection(ccm_selection(fit, "rho"), m)    # confidence set, dispersion, LCPL
```

With `dir`, every stage is saved and a relaunch resumes where it stopped. `cores` uses forked processes (Unix-alikes; sequential on Windows).

## The procedure, function by function

`ccm_pipeline()` runs everything. Each stage is also exported, so it can be run, inspected or replaced on its own.

| Step | Function | Article | What it does |
|---|---|---|---|
| Input | `ccm_data(W, V)` | §2.1 | working pseudo-sample $\{(\mathbf w_i,\mathbf v_i)\}$; the estimation of the conditional margins is an input |
| Folds | `ccm_folds(data, Q, seed)` | §3.1, S2 | $Q$ folds stratified in $\mathbf v$ (order in $v$ for $p=1$, Hilbert curve for $p=2$) |
| Bandwidth | `ccm_bandwidth(data, folds, rule)` | §3.3–3.5 | `"brier"`: proper rule, cross-validated integrated Brier score; `"rho"`: heuristic rule, stability and locality of the kernel conditional Spearman's rho. Applied in each training set; $\widehat h$ = median |
| Reference | `ccm_rho_reference(data, h, at)` | §3.5 | kernel conditional Spearman's rho $\tilde\rho_S(\mathbf v)$ |
| Dissimilarity | `ccm_dissimilarity(data, h, Vnew)` | §4.1 | candidate-copula dissimilarity between observations (and new points); exact, in C++ |
| Hierarchy | `ccm_hierarchy(D)` | §4.2 | parent-function hierarchy |
| Raw partition | `ccm_raw_groups(hier, k0)` | §4.2 | partition at raw resolution $k_0$ |
| Mature path | `ccm_mature_path(hier, m_min, k0_max)` | §4.3 | first $k_0$ giving each number $k$ of mature groups |
| Absorption | `ccm_absorb(groups, data, h, m_min)` | §4.3 | copula-guided absorption of immature groups |
| Components | inside `ccm_resolutions()` | §4.4 | families by AIC (`VineCopula::BiCopSelect`) |
| Weights | `ccm_ball_weights(Dx, lab, k, tau)` | §4.5 | ball frequencies, with the global weights when a ball is empty |
| Radius | `ccm_lcpl(data, D, groups, fits)` | §4.6 | leave-one-out conditional pseudo-likelihood over the radius grid |
| Estimators | `ccm_resolutions(data, h)` | §4.6 | $\widehat C_{[k]}$ for every available $k$ |
| Out of fold | `ccm_cv(data, folds, h)` | §5.1–5.2 | fold-wise estimators; held-out log score and Brier score (and true risk in simulations) |
| Selection | `ccm_select(cv)` | §5.3–5.4 | confidence set $\widehat{\mathcal A}$, between-fold dispersion, $k_{\rm sel}$, $k_{\rm ps}$ |
| Confidence set | `ccm_cvc(L, fold)` | §5.3 | cross-validation with confidence (Gaussian multiplier bootstrap) |
| Final | `ccm_final(data, h, k)` | §5.5 | full-sample estimator at the selected resolution |

`summary(fit)` gives one row per bandwidth rule; `ccm_model(fit, rule, which)` and `ccm_selection(fit, rule)` extract the final estimators and the selection.

## Settings, grids and seeds

The constants of the article are the defaults of `ccm_control()`:

| Setting | Default | Meaning |
|---|---|---|
| `Q` (argument of `ccm_pipeline`) | 5 | folds |
| `B_rho`, `kappa`, `m0`, `gamma0` | 100, 0.8, 25, 0.95 | heuristic rule: subsamples, subsampling fraction, minimum effective size, support fraction |
| `inner_Q`, `inner_R` | 5, 10 | proper rule: inner folds and independent inner splits |
| `m_min`, `k0_max` | 20, 60 | minimum cluster size; raw resolutions $k_0=2,\dots,60$ |
| `alpha`, `B_star` | 0.10, 5000 | level and bootstrap draws of the confidence set |
| `N_disp` | 128 | quadrature of the dispersion (risks, Brier score and LCPL use 512) |

- **Kernel:** radial Epanechnikov, $K_h(\mathbf u)=(1-\|\mathbf u\|^2/h^2)_+$.
- **Bandwidth grid**, common to both rules: `ccm_h_grid(p)` $=\{0.010,0.012,\dots,\sqrt p/2\}$.
- **Radius grid:** `ccm_tau_grid()`: steps of 0.0002 up to 0.02, of 0.002 up to 0.06 and of 0.005 up to 0.15, plus $\tau=\infty$.
- **Component families:** Gaussian, t, Clayton, Gumbel, Frank, BB1, BB6, BB7 and BB8, with rotations (VineCopula codes `c(1:10)[-6]`), selected by AIC.

**Seeds.** Every random step derives from the base `seed` of `ccm_pipeline`: folds `seed + 1` (unless `folds` is given); subsamples of training set $q$ in the heuristic rule `seed + 10 + q`; inner splits of training set $q$ in the proper rule `seed + 20 + q`; multiplier bootstrap of the confidence set `seed + 30`.

## Plots and tables

All plots return `ggplot2`/`patchwork` objects; save them with `ggplot2::ggsave()`. The companion package `ccmixviz`, in the same repository, draws the figures of a complete fit in the layout of the article.

| Function | Shows |
|---|---|
| `ccm_plot_data(data, h, truth)` | CPIT pairs, and the reference $\tilde\rho_S$ as a curve ($p=1$) or surface ($p=2$); truth if known |
| `ccm_plot_bandwidth(fit or bandwidth)` | heuristic rule: trade-off trajectories $(\mathcal V^\star,\mathcal L^\star)$ per training set; proper rule: Brier curves per training set; median $h$ |
| `ccm_plot_selection(sel, model)` | p-values of the confidence set, between-fold dispersion (and $\bar R(k)$ with the oracle in simulations), excess log score, LCPL$(\tau)$ of the final model |
| `ccm_plot_selection(sel, model, compare_brier = TRUE)` | the same, plus the confidence set computed with the Brier score (reference only) and the excess held-out Brier score |
| `ccm_plot_weights(model, V, truth, reference_h, index)` | $p=1$: $\widehat\rho_S(v)$ and stacked weights coloured by each component's $\rho_S$, with a component legend (and the true weight for a mixture truth such as MIX); $p=2$: $\widehat\rho_S$ surface, dominant-component map, true surface; with `index` (e.g. $s=v_1v_2$ in FR2), the $p=1$ display along the index |
| `ccm_plot_local_error(model or list, truth)` | local $L^2$ error along $v$ (several $n$ at once) or over the plane |
| `ccm_plot_compare(list of fits)` | across fits (e.g. sample sizes): selected $h$, $k_{\rm sel}$ and $k_{\rm ps}$, risks and held-out risk ratios, per bandwidth rule |

| Table | Contents |
|---|---|
| `summary(fit)` | per rule: $\widehat h$ and its fold values, $\mathcal K_{\rm cv}$, $\widehat{\mathcal A}$, $k_{\rm sel}$, $k_{\rm ps}$, radii; in simulations $\bar R(k)/\bar R(k^\circ)$, risks at new $\mathbf v$ and the partial-copula benchmark |
| `ccm_table_components(model)` | family, parameters, Kendall's tau, Spearman's rho, size and share of each component |
| `ccm_table_selection(sel)` | per $k$: p-value, membership in $\widehat{\mathcal A}$, relative dispersion, held-out log and Brier scores, $\bar R(k)$ relative to the oracle |
| `ccm_table_bandwidth(fit)` | fold-wise and median $h$ of each rule |
| `ccm_table_bandwidth(fit)` | fold-wise and median $h$ of each rule |

## Using a fitted model

A `ccm_model` is a bivariate copula for every $\mathbf v$. The weights do not depend on $\mathbf w$, so every quantity below is the weighted sum of those of the components:

```r
V <- matrix(c(0.2, 0.5, 0.8))                 # m x p conditioning values
L <- ccm_weights(m, V)                        # m x k weights
ccm_cdf(m, W, V, lambda = L)                  # C(w | v)
ccm_pdf(m, W, V, lambda = L)                  # c(w | v)
ccm_hfunc(m, W, V, cond = 1, lambda = L)      # dC(w1, w2 | v) / dw1
ccm_hinv(m, u, w1, V, cond = 1, lambda = L)   # inverse in w2
ccm_simulate(m, V, lambda = L)                # one draw of (W1, W2) per row of V
ccm_rho(m, V, lambda = L)                     # fitted conditional Spearman's rho
```

The h-functions and their inverses are what a vine needs from a pair copula. Computing the weights requires the dissimilarities between the new points and the training observations; compute `L` once and pass it with `lambda =`.

## Simulation settings and examples

`ccm_simulate_setting("MIX" | "FR1" | "FR2", n, seed)` draws the working pseudo-samples of the settings of Section 6, with exact CPITs; `ccm_truth()` gives their true conditional copulas, `ccm_risk(model, V, truth)` the risk at new conditioning values and `ccm_partial_risk(V, truth)` the partial-copula benchmark. `ccm_fresh_V(p)` returns the 2000 new conditioning values used for the risks (`inst/extdata/vfresh_p1.rds`, `vfresh_fr2.rds`). `inst/extdata/FR2_1500.RData` holds an FR2 sample with $n=1500$, equal to `ccm_simulate_setting("FR2", 1500, 20261019)`.

Scripts in `system.file("scripts", package = "ccmix")`:

| Script | What it runs |
|---|---|
| `example_quick.R` | check of the installation, about 15 minutes on 1–2 cores: every stage on a simulated MIX sample with $n=200$, with reduced settings (the numbers are not meaningful) |
| `example_fr2.R` | $p=2$: the complete procedure on the bundled FR2 sample, with risks, plots and tables; several hours of CPU |
| `run_example.slurm` | SLURM template that runs one of the examples on a cluster node |

The scripts that reproduce the results of the article are in `replication/` at the root of the repository.

## Computing time

The cost is dominated by the bandwidth rules (many bandwidths in each of the five training sets), the dissimilarities ($O(n^2)$ pairs, each $O(n\log n)$) and the fold-wise fits. For the exoplanet data ($n=319$), the complete procedure with both rules takes about 20 minutes on 2 cores. For $n=1500$, one bandwidth in one training set takes about 25 s under the heuristic rule and 15 s under the proper rule, and the dissimilarities of one fold about 25 core-minutes; run such samples on a cluster node.

## Extending the code

The kernel, the dissimilarity and its C++ engine, both bandwidth rules, the hierarchy, absorption, components, radius, weights, out-of-fold evaluation, selection and the evaluation functions are written for general $p$. Specific to $p\le2$ are the stratification of the folds (for $p>2$, `ccm_folds` returns unrestricted random folds, which the method allows; a $p$-dimensional Hilbert ordering is the natural extension), the surface plots and the FR2 simulator. `ccm_hfunc`, `ccm_hinv` and `ccm_simulate` are the hooks for a vine: the pseudo-observations produced by one tree can be passed to the next with `ccm_data(W, V)`, which accepts any $p$.

## Package layout

```
ccmix/
├── R/
│   ├── data.R            ccm_data, ccm_folds (stratified, Hilbert curve)
│   ├── kernel.R          kernel, weighted margins, dissimilarity, kernel Spearman's rho
│   ├── bandwidth.R       ccm_control, proper and heuristic bandwidth rules
│   ├── hierarchy.R       parent function, raw partitions, mature path
│   ├── components.R      component fits, absorption
│   ├── radius.R          grids, ball weights, LCPL
│   ├── resolution.R      resolution-indexed estimators, final estimator
│   ├── cv.R              out-of-fold evaluation
│   ├── select.R          confidence set, dispersion, k_sel and k_ps
│   ├── pipeline.R        complete procedure, accessors, summary
│   ├── model.R           weights, cdf, pdf, h-functions, inverse, simulation, rho
│   ├── quadrature.R      integrals of parametric copulas on a fixed grid
│   ├── truth.R           true copulas, risks, partial-copula benchmark, simulators
│   ├── plots.R, tables.R
│   └── RcppExports.R     generated by Rcpp::compileAttributes()
├── src/engine.cpp        exact L2 integrals of step copulas
├── inst/extdata/         FR2 sample, new conditioning values
├── inst/scripts/         examples and a SLURM template
├── man/                  help pages (generated by roxygen2)
└── tests/testthat/       unit tests
```

## License

GPL (≥ 3).
