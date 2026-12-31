# Finite-mixture estimation of bivariate conditional copulas

Code and replication material for

> Emmanuel Ambriz, Emilien Joly, Maurizio Filippone and Hernando Ombao. *Finite-Mixture Estimation of Bivariate Conditional Copulas through Local Dependence Clustering.*

The repository contains the R package `ccmix`, which implements the estimator (Algorithm 2 of the article), the companion package `ccmixviz` for figures of fitted models, and the scripts that reproduce the results of the article and its Supplementary Material.

```
ccmix/                    R package: the estimator, its stages, evaluation of fitted models, simulators of Section 6
ccmixviz/                 R package: figures for fits of ccmix (optional; not needed for the replication)
replication/
├── exoplanets/           exoplanet illustration: working pseudo-sample, fit, Figures 1-3 and S1
├── simulation/           Monte Carlo study of Section 6, as run on the cluster
│   ├── engine/           procedure used in the study (R and C++), settings, simulators, new conditioning values
│   ├── run_replicate.R   one replicate of the complete procedure
│   ├── slurm/            job arrays for the 900 replicates
│   ├── collect_results.R, median_replicates.R, transition_share.R
├── render/               figures, tables and numbers of Section 6 and Sections S3, S6-S9
├── results/              results of the Monte Carlo study (summaries and the replicates shown in the figures)
└── output/               created by the scripts: figures, tables and the numbers quoted in the text
environment.yml           R environment (conda-forge)
```

## Installation

The computations of the article used R 4.5.2 with Rcpp 1.1.2, VineCopula 2.6.1, digest 0.6.39, pbivnorm 0.6.0, mvtnorm 1.3-3 and OpenBLAS 0.3.30, all from conda-forge. `environment.yml` creates this environment, together with the packages used for the figures and a C++ compiler:

```bash
git clone https://github.com/emmanuelambrizec-cyber/ccmix.git
cd ccmix
conda env create -f environment.yml          # or: micromamba create -f environment.yml
conda activate ccmix
R CMD INSTALL ccmix                          # compiles the C++ engine
R CMD INSTALL ccmixviz                       # optional
Rscript -e 'testthat::test_package("ccmix")' # about a minute
```

Without conda, install R ≥ 4.1, a C++17 compiler and the R packages `Rcpp`, `VineCopula`, `digest`, `pbivnorm`, `mvtnorm`, `ggplot2`, `patchwork`, `scales`, `interp`, `ggrepel` and `kdecopula`; then `R CMD INSTALL ccmix`. Other versions of these packages should give the same results up to numerical precision, but only the versions above were used. The package documentation is in [`ccmix/README.md`](ccmix/README.md).

All commands below are run from the root of the repository, in the activated environment.

## Replication

There are three levels, from minutes to a computing cluster. Every script writes to `replication/output/`: figures as PDF, tables as LaTeX (`booktabs`), and the numbers quoted in the text, with labels, in `numbers_*.txt`.

### Level 1: figures and tables of the simulation study from the stored results (minutes)

```bash
Rscript replication/render/section6.R      # Figures 4-6, S2; Tables 1, S2, S5; numbers of Sections 6, S6, S7 and S9
Rscript replication/render/supplement.R    # Tables S1, S3, S4; Figure S3; numbers of Sections S3 and S8
```

They read `replication/results/`, which holds the summaries of the 900 replicates of the Monte Carlo study (`mc_results.csv`, one row per replicate and bandwidth rule; `mc_summary.csv`; `median_reps.csv`; `mix_transition_share.csv`) and the complete output of the replicates shown in the figures: the median replicates with n = 1500 (MIX r = 44, FR1 r = 95, FR2 r = 96) and the replicate of Figure S3 (MIX r = 45). `mix_transition_share.csv` holds, for each MIX replicate with n = 1500, the share of the risk accrued for 0.4 < v ≤ 0.6 (Section 6.4), computed from the final fits of the 100 replicates by `simulation/transition_share.R`.

### Level 2: the exoplanet illustration and single replicates (about 20 minutes to a few hours)

**Exoplanet data.** The data of Ma and Ghosh (2021, *MNRAS* 505, 3853–3865) are distributed by its authors in the Zenodo record [10.5281/zenodo.4774442](https://doi.org/10.5281/zenodo.4774442) (version v3); they are not redistributed here. Download `MRF_Bayesian_Mixture.zip` (626 MB, md5 `94789f55698a4d772c7fa2a186d49b0a`) and extract `github/NASA_MRF_confirmed.csv` (md5 `56c9ea0f49c62b6cfdaa2ecf9f94c8e5`) into `replication/exoplanets/data/`:

```bash
unzip -j MRF_Bayesian_Mixture.zip github/NASA_MRF_confirmed.csv -d replication/exoplanets/data
Rscript replication/exoplanets/01_working_sample.R    # CPITs of log mass and log radius given log flux (Section S1); seconds
Rscript replication/exoplanets/02_fit.R 2             # Algorithm 2, both bandwidth rules; about 20 minutes on 2 cores
Rscript replication/exoplanets/03_figures.R           # Figures 1, 2, 3 and S1; numbers of Sections 1, 5.5 and S5
```

**One replicate of the Monte Carlo study.** Any replicate can be run on its own and compared with its row of `replication/results/mc_results.csv`:

```bash
cd replication/simulation
Rscript run_replicate.R FR2 500 1 4       # setting, n, replicate, cores; output in out/FR2_500/r001/
```

A replicate takes a median of about 5 core-hours with n = 500, 10 with n = 1000 and 21 with n = 1500 (up to 12, 24 and 51); stages are saved as they finish, and a relaunch resumes.

### Level 3: the complete Monte Carlo study (cluster)

The study has 3 settings × 3 sample sizes × 100 replicates. Each replicate runs the complete procedure under both bandwidth rules, from the simulated sample to the risk of the final estimators at the 2000 new conditioning values. It was run as SLURM job arrays, mostly with 16 CPUs per task, about 11,600 core-hours in total. From `replication/simulation`:

```bash
bash slurm/submit_all.sh pilot         # replicate 1 of each of the 9 cases
bash slurm/submit_all.sh 2-100         # the remaining replicates (resubmitting a range resumes unfinished replicates)
Rscript collect_results.R              # mc_results.csv, mc_summary.csv, mc_status.csv
Rscript median_replicates.R            # median_reps.csv
Rscript transition_share.R             # mix_transition_share.csv (Section 6.4)
cd ../..
CCMIX_RESULTS=replication/simulation Rscript replication/render/section6.R
CCMIX_RESULTS=replication/simulation Rscript replication/render/supplement.R
```

Adapt the partition and the activation of the environment in `slurm/replicate_array.slurm` to your cluster. `CCMIX_RESULTS` points the render scripts to the new results instead of the stored ones.

## Where each result comes from

| Result | Script | Output in `replication/output/` |
|---|---|---|
| Figure 1, Figure 2 | `exoplanets/03_figures.R` | `figure1_exoplanets_data.pdf`, `figure2_exoplanets_model.pdf` |
| Figure 3, Figure S1 | `exoplanets/03_figures.R` | `figure3_exoplanets_selection.pdf`, `figureS1_exoplanets_proper_rule.pdf` |
| Numbers of Sections 1, 5.5 and S5 | `exoplanets/03_figures.R` | `numbers_exoplanets.txt` |
| Figure 4, Figure 5, Figure 6 | `render/section6.R` | `figure4_simulation_overview.pdf`, `figure5_selection.pdf`, `figure6_accuracy.pdf` |
| Table 1, Table S2 | `render/section6.R` | `table1_components.tex`, `tableS2_components_parameters.tex` |
| Figure S2, Table S5 | `render/section6.R` | `figureS2_FR2_weights.pdf`, `tableS5_mc_summary.tex` |
| Numbers of Sections 6, S6, S7 and S9 | `render/section6.R` | `numbers_section6.txt` |
| Table S1 (Section S3) | `render/supplement.R` | `tableS1_brier.tex` |
| Figure S3, Table S3 (Section S8) | `render/supplement.R` | `figureS3_parsimonious.pdf`, `tableS3_parsimonious.tex` |
| Table S4 (Section S9) | `render/supplement.R` | `tableS4_rules.tex` |
| Numbers of Sections S3 and S8 | `render/supplement.R` | `numbers_supplement.txt` |

Figures and tables are written to `figures/` and `tables/`.

## Seeds

All random numbers are generated with R's Mersenne-Twister generator and inversion for normal deviates.

**Monte Carlo study** (`replication/simulation/engine/common.R`). Replicate r of setting s with sample size n has the base seed

  seed₀ = 20261105 + 10⁶·i(s) + 10⁴·⌊n/500⌋ + r,  i(MIX) = 1, i(FR1) = 2, i(FR2) = 3,

listed in the column `seed` of `mc_results.csv`. Every random step of the replicate derives from it:

| Step | Seed |
|---|---|
| Simulated sample (D-vine of Section S6) | seed₀ |
| Stratified folds (Section S2) | seed₀ + 1 |
| Subsamples of training set q, heuristic rule (Section 3.4) | seed₀ + 10 + q |
| Inner splits of training set q, proper rule (Section 3.3) | seed₀ + 20 + q |
| Multiplier bootstrap of the confidence set (Section 5.3) | seed₀ + 30 |

The 2000 new conditioning values (`engine/vfresh_p1.rds`, `engine/vfresh_fr2.rds`), common to all replicates, were drawn with seed 20261020 (uniform, p = 1) and 20261019 (t copula, FR2); `engine/make_vfresh.R` regenerates them.

**Exoplanet illustration** (`replication/exoplanets/02_fit.R`). Folds: `ccm_folds(data, Q = 5, seed = 20261015)`. Base seed 20261105, from which `ccm_pipeline` derives the subsamples (seed + 10 + q), the inner splits (seed + 20 + q) and the bootstrap (seed + 30). The working pseudo-sample involves no randomness.

**Figures.** The labels of Figure 4 are placed with `ggrepel` (seed 1), and the points of Figure S3(b) are jittered horizontally with seed 3.

## The two implementations

`replication/simulation/engine/` is the code of the Monte Carlo study exactly as it was run, apart from comments, file names and the removal of unused functions. `ccmix` implements the same procedure as a package, with each stage as a function; it was used for the exoplanet illustration and is the code to use for new data.

## Citation

```bibtex
@unpublished{AmbrizJolyFilipponeOmbao2026,
  author = {Ambriz, Emmanuel and Joly, Emilien and Filippone, Maurizio and Ombao, Hernando},
  title  = {Finite-Mixture Estimation of Bivariate Conditional Copulas through Local Dependence Clustering},
  year   = {2026},
  note   = {Manuscript}
}
```

## License

GPL (≥ 3); see [LICENSE](LICENSE). Contact: Emmanuel Ambriz, emmanuel.ambrizlobato@kaust.edu.sa.
