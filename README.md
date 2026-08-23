# Detecting Spatial Health Disparities Using Disease Maps

This repository contains the reproducibility code for the paper
**Detecting Spatial Health Disparities Using Disease Maps**. The current
workflow has two components:

- [`data analysis/`](<data analysis/>): the California SEER real-data analysis;
- [`Simulation experiments/`](<Simulation experiments/>): all simulation
  experiments reported in Supplementary Section S5.

Generated MCMC draws, logs, tables, and figures are not committed. Every
driver and assessment script creates its required output directories and saves
the corresponding artifacts when run.

## Installation

Run all commands from the repository root. In RStudio, open
`graphical-models-for-boundary-detection.Rproj`; from a terminal, change to the
directory containing that file.

Install the required R packages with:

```r
source("install.R")
```

The samplers are compiled with `Rcpp::sourceCpp()` and require a working C/C++
toolchain: Rtools on Windows, Xcode command-line tools on macOS, or the system
compiler toolchain on Linux. The C++ code uses `RcppArmadillo`.

## Repository structure

```text
data analysis/
  data/                                  immutable SEER inputs
  exploratory_figures_seer.R            main Figures 1--3 and Figure S7
  disease_graph_schematics.R             main Figure 4
  main_multiple_chains_tempering.R       reported adaptive-tempering fits
  sampler_multiple_chains_tempering.cpp
  postprocess_multiple_chains_tempering.R
  main_multiple_chains.R                 non-tempered sampler comparison
  sampler_multiple_chains.cpp
  postprocess_multiple_chains.R
  sensitivity_analysis_multichain.R      three-specification sensitivity
  posterior_predictive_checks_multichain.R
  sampler_sensitivity_multichain.R       tempering versus non-tempering
  validate_seer_manuscript_artifacts.R

Simulation experiments/
  common/                                shared simulation implementation
  MCAR comparison/
  Misspecified model/
  Lee Mitchell comparison/
  Multivariate Li comparison/
  README.md                              complete simulation run order
  SAMPLER_AUDIT.md                       audit of superseded samplers
```

The R drivers are the supported user interface. They construct and validate
the design matrices, adjacency matrices, county and disease ordering, seeds,
and initialization regimes before calling the C++ samplers.

## Real-data analysis

### Inputs

The committed files in `data analysis/data/` are:

- `SIR_adjusted.csv`: observed and expected cancer counts and standardized
  incidence ratios for the 58 California counties;
- `covariates.csv`: county demographic and socioeconomic variables;
- `smoking.csv`: county smoking prevalence;
- `insurance.csv`, `race.csv`, and `sex.csv`: additional variables used in
  the exploratory data preparation.

### Observed-data and disease-graph figures

These scripts do not require posterior samples:

```sh
Rscript "data analysis/exploratory_figures_seer.R"
Rscript "data analysis/disease_graph_schematics.R"
```

They create main Figures 1--4 and Supplementary Figure S7 under
`data analysis/exploratory_figures/`.

### Reported six-chain adaptive-tempering fits

All three SEER specifications use an unstructured between-disease graph:

| Specification | Environment value | Mean model | Adjacency model |
|---|---|---|---|
| Adjacency | `adj` | Cancer-specific intercepts | Learned from smoking, population over 65, and poverty |
| Mean--Adjacency | `meanadj` | Cancer-specific intercepts and slopes for the three covariates | Learned from the same covariates |
| Mean | `mean` | Same covariate-adjusted mean as Mean--Adjacency | Fixed geographic adjacency |

The reported configuration consists of six independently initialized
adaptive-tempering samplers, each with 16 temperatures and inverse-temperature
endpoint 0.01. Each run uses 50,000 warm-up iterations and retains 25,000 cold
posterior draws after thinning every 10 iterations.

Run one specification at a time. For Adjacency:

```r
Sys.setenv(
  MCMC_TEMPERING_SPECIFICATION = "adj",
  MCMC_TEMPERING_MODE = "hotter_final",
  MCMC_TEMPERING_N_TEMPERATURES = "16",
  MCMC_TEMPERING_BETA_HOT = "0.01",
  MCMC_TEMPERING_ENDPOINT_STRATEGY = "fixed",
  MCMC_TEMPERING_REUSE = "true"
)
source("data analysis/main_multiple_chains_tempering.R")
source("data analysis/postprocess_multiple_chains_tempering.R")
```

Repeat after replacing `adj` by `meanadj` and `mean`. The sampler writes to:

```text
data analysis/multiple_chains_tempering_output/
  <specification>/hotter_final/
    ladders/
    checkpoints/
    diagnostics/
    postprocessing/
```

The post-processing script automatically finds the selected run. It creates
posterior summaries, rank-normalized split R-hat, bulk and tail ESS, MCSE,
FDR curves, disease-specific boundary maps, shared and mutual boundary maps,
non-adjacency maps where applicable, and an artifact manifest.

### Independent non-tempered sampler comparison

The transition-kernel sensitivity analysis uses six independently initialized
non-tempered chains for each specification. For example:

```r
Sys.setenv(
  MCMC_MULTICHAIN_SPECIFICATION = "adj",
  MCMC_MULTICHAIN_MODE = "production"
)
source("data analysis/main_multiple_chains.R")
source("data analysis/postprocess_multiple_chains.R")
```

Repeat for `meanadj` and `mean`. Outputs are written automatically under:

```text
data analysis/multiple_chains_output/<specification>/production/
```

### Sensitivity, posterior predictive checks, and sampler comparison

After the three adaptive-tempering runs have been post-processed, run:

```r
source("data analysis/sensitivity_analysis_multichain.R")
source("data analysis/posterior_predictive_checks_multichain.R")
```

The sensitivity script writes to `data analysis/sensitivity/`. The posterior
predictive script uses all 150,000 retained cold draws per specification by
default and writes to `data analysis/ppc/`.

After both the adaptive-tempering and non-tempered fits have been
post-processed for all three specifications, run:

```r
source("data analysis/sampler_sensitivity_multichain.R")
```

This writes the transition-kernel comparison to
`data analysis/sampler_sensitivity/`. Finally, after all real-data artifacts
have been generated, run:

```r
source("data analysis/validate_seer_manuscript_artifacts.R")
```

The validator checks the existence and provenance of every currently reported
SEER table and figure and writes
`data analysis/validation/seer_manuscript_artifact_manifest.csv`.

### Complete manuscript artifact index

Searchable `# RESULT:` comments identify the producing blocks in each script.
This index covers all numbered figures and tables in the current main article
and Supplementary Material.

| Manuscript artifact | Producing script | Generated file or family |
|---|---|---|
| Main Figures 1--3 | `exploratory_figures_seer.R` | `figure_1_seer_cancer_sir_maps.pdf`, `figure_2_seer_morans_i_by_distance_band.pdf`, `figure_3_seer_covariate_maps.pdf` |
| Main Figure 4 | `disease_graph_schematics.R` | `figure_4_disease_graph_schematics.pdf` |
| Main Figures 5--8 | `postprocess_multiple_chains_tempering.R`, specification `adj` | `pooled_fdr_boundary_maps_adj.pdf`, `shared_fdr_boundary_maps_adj.pdf`, `mutual_fdr_boundary_maps_adj.pdf`, `pooled_non_adjacency_maps_adj.pdf` |
| Tables S1--S7 and S10; Figure S1 | `Simulation experiments/Misspecified model/assessment.R` | `table_S1_*`--`table_S7_*`, `table_S10_*`, and `figure_S1_waic_densities_dagar_and_mcar.pdf` |
| Tables S8, S9, and S11 | `Simulation experiments/MCAR comparison/assessment.R` | `table_S8_*`, `table_S9_*`, and `table_S11_*` |
| Tables S12--S13 | `Simulation experiments/Lee Mitchell comparison/assessment.R` | `table_S12_*` and `table_S13_*` |
| Table S14 | `Simulation experiments/Multivariate Li comparison/Li_et_al_2015/assessment.R` | `table_S14_proposed_dgp_independent_car_fit.*` |
| Table S15 and the Cholesky summaries in Section S5.4 | `Simulation experiments/Multivariate Li comparison/Our method/assessment.R` | `table_S15_independent_car_dgp_proposed_fit.*` and `section_S5_4_relative_offdiagonal_A_magnitudes.*` |
| Table S16; Figures S2--S6 | `postprocess_multiple_chains_tempering.R`, specification `adj` | `pooled_table_S16_adj.*`, `pooled_fdr_curves_adj.pdf`, and the `pooled_*_adj.pdf` posterior-summary files |
| Figure S7 | `exploratory_figures_seer.R` | `named_map_multichain_california_counties.*` |
| Table S17; Figures S8--S16 | `postprocess_multiple_chains_tempering.R`, specification `meanadj` | `pooled_table_S17_meanadj.*` and specification-specific `pooled_*`, `shared_*`, and `mutual_*` files |
| Table S18; Figures S17--S24 | `postprocess_multiple_chains_tempering.R`, specification `mean` | `pooled_table_S18_mean.*` and specification-specific `pooled_*`, `shared_*`, and `mutual_*` files |
| Table S19; Figures S25--S26 | `sensitivity_analysis_multichain.R` | `boundary_sensitivity_table_multichain_three_specifications.*`, `boundary_probability_agreement_multichain_three_specifications.*`, and `boundary_maps_multichain_meanadj_vs_mean.*` |
| Tables S20--S22; Figures S27--S28 | `sampler_sensitivity_multichain.R` | `sampler_convergence_comparison_*`, `sampler_boundary_robustness_*`, `sampler_fitted_log_risk_agreement_*`, and `sampler_boundary_probability_agreement_*` |
| Table S23; Figures S29--S30 | `posterior_predictive_checks_multichain.R` | `observation_ppc_summary_multichain_three_specifications.*`, `ppc_multichain_three_specifications.*`, and `observed_vs_fitted_ppc_multichain_three_specifications.*` |

An asterisk denotes both machine-readable `.csv` and manuscript-ready `.tex`,
or both `.pdf` and `.png`, when the producing script writes both formats.
The current main article has no numbered tables; Tables S1--S23 are all in the
Supplementary Material. Additional CSV files saved beside these artifacts are
the machine-readable sources for numerical statements and diagnostics.

## Simulation experiments

Only the workflows under [`Simulation experiments/`](<Simulation experiments/>)
are used for the current manuscript. The superseded root-level directories
`CAR/`, `Misspecified models/`, `Lee_Mitchell_comparison/`, and
`Multivariate_Li_comparison/` are ignored and must not be used.

Each simulated dataset is fitted with one serial MCMC chain. Independent
replications are distributed across six Windows-compatible PSOCK workers. In
production mode, each experiment uses 100 replications, 10,000 warm-up
iterations, 10,000 retained draws, and no thinning. Metropolis proposal scales
and covariance matrices adapt during warm-up and are frozen before retained
sampling.

See [`Simulation experiments/README.md`](<Simulation experiments/README.md>)
for model definitions, quick mode, resuming runs, and the generated directory
structure. The production run order is given below.

### MCAR comparison

Run this assessment before the misspecification assessment because Figure S1
combines MCAR and DAGAR WAIC values.

```sh
Rscript "Simulation experiments/MCAR comparison/simulate_unstructured.R"
Rscript "Simulation experiments/MCAR comparison/simulate_directed.R"
Rscript "Simulation experiments/MCAR comparison/simulate_undirected.R"
Rscript "Simulation experiments/MCAR comparison/assessment.R"
```

This produces Tables S8, S9, and S11 and the MCAR source values for Figure S1.

### Disease-graph misspecification

```sh
Rscript "Simulation experiments/Misspecified model/simulate_unstructured.R"
Rscript "Simulation experiments/Misspecified model/simulate_directed.R"
Rscript "Simulation experiments/Misspecified model/simulate_undirected.R"
Rscript "Simulation experiments/Misspecified model/assessment.R"
```

For each generating graph, a dataset is generated once and then fitted
sequentially with the unstructured, directed, and undirected disease-graph
models. The assessment produces Tables S1--S7 and S10 and Figure S1.

### Lee--Mitchell comparison

```sh
Rscript "Simulation experiments/Lee Mitchell comparison/run_comparison.R"
Rscript "Simulation experiments/Lee Mitchell comparison/assessment.R"
```

This produces Tables S12 and S13.

### Multivariate Li comparison

```sh
Rscript "Simulation experiments/Multivariate Li comparison/Li_et_al_2015/run_comparison.R"
Rscript "Simulation experiments/Multivariate Li comparison/Li_et_al_2015/assessment.R"
Rscript "Simulation experiments/Multivariate Li comparison/Our method/run_comparison.R"
Rscript "Simulation experiments/Multivariate Li comparison/Our method/assessment.R"
```

The two assessments produce Tables S14 and S15 and the off-diagonal
Cholesky-factor summaries reported in Section S5.4.

Every simulation assessment also saves ESS, MCSE, acceptance-rate, runtime,
and run-status summaries. Generated artifacts are placed in experiment-local
`results/` directories and are ignored by Git.

## Runtime and restart behavior

Model fitting is computationally intensive and machine dependent. The reported
adaptive-tempering SEER fits can require many hours per specification. The
simulation drivers run six replications concurrently by default; directed
between-disease fits are substantially slower than unstructured and undirected
fits. Post-processing and assessment scripts generally take seconds to a few
minutes.

Both empirical and simulation drivers save completed units independently.
Rerunning a driver reuses compatible completed output unless its documented
force/reuse option requests refitting. Do not delete completed chain or
replicate files after a partial failure.

## Git inclusion policy

The repository should contain source code, immutable input data, and
documentation only.

Included:

- the whitelisted R and C++ files under `data analysis/`;
- immutable files under `data analysis/data/`;
- all source and documentation under `Simulation experiments/`, except
  generated `results/` directories;
- `install.R`, this README, and project metadata.

Ignored:

- all empirical MCMC output, post-processing output, logs, tables, and figures;
- all simulation `results/` directories;
- the superseded root-level simulation directories;
- local manuscript PDFs, agent metadata, and R/RStudio session files.

Because `.gitignore` does not affect files already tracked, use the following
one-time migration after updating `.gitignore`. `git rm --cached` removes the
old simulation trees from the Git index but leaves the local files on disk.

```sh
git rm -r --cached -- "CAR" "Lee_Mitchell_comparison" "Misspecified models" "Multivariate_Li_comparison"
git add -- .gitignore README.md install.R "data analysis" "Simulation experiments"
git status --short
```

Verify that only the new simulations are tracked:

```sh
git ls-files -- "Simulation experiments"
git ls-files -- "CAR" "Lee_Mitchell_comparison" "Misspecified models" "Multivariate_Li_comparison"
git check-ignore -v -- "CAR" "Lee_Mitchell_comparison" "Misspecified models" "Multivariate_Li_comparison"
```

The second `git ls-files` command should return no paths, while
`git check-ignore` should report the matching `.gitignore` rules. After
reviewing `git status` and the staged diff:

```sh
git diff --cached --stat
git commit -m "Replace legacy simulations with reproducible workflows"
git push
```

Do not use `git add -f` on generated result directories.
