# Detecting Spatial Health Disparities Using Disease Maps

This repository contains the reproducibility code for the paper **Detecting
Spatial Health Disparities Using Disease Maps**. It reproduces the California
SEER analysis and every simulation result reported in the article and
Supplementary Material.

The supported workflows are:

- [`data analysis/`](<data analysis/>): SEER model fitting, posterior
  summaries, sensitivity analyses, sampler comparisons, and posterior
  predictive checks;
- [`Simulation experiments/`](<Simulation experiments/>): all simulation
  experiments reported in Supplementary Section S5.

Generated MCMC draws, checkpoints, logs, tables, figures, and diagnostics are
not committed to Git. The scripts create their output directories when needed
and save all reported artifacts in named files.

## 1. Installation

Clone the repository and run all commands from its root directory:

```sh
git clone https://github.com/lucaaiello/graphical-models-for-boundary-detection.git
cd graphical-models-for-boundary-detection
```

In RStudio, the same root directory can be opened through
`graphical-models-for-boundary-detection.Rproj`.

Install any missing R packages with:

```r
source("install.R")
```

The samplers are compiled at run time with `Rcpp::sourceCpp()` and require a
working C/C++ toolchain: Rtools on Windows, the Xcode command-line tools on
macOS, or the corresponding system compiler toolchain on Linux. The C++
samplers use `RcppArmadillo`. Spatial data manipulation and plotting use `sf`.

The reference results were generated on 64-bit Windows 11 with R 4.4.1 and
six parallel workers. Recorded core package versions include Rcpp 1.0.12,
RcppArmadillo 15.2.3-1, Matrix 1.7-0, sf 1.0-21, spdep 1.3-13, and posterior
1.6.1. `install.R` installs missing packages from CRAN; package versions are
not pinned by a lockfile. Each new simulation run records `sessionInfo()` in
its `run_metadata.rds` file so that the software environment used for a rerun
can be audited.

The exploratory California map script obtains 2016 cartographic-boundary
county geometry through `tigris::counties()`. Its first execution therefore
requires internet access unless those data are already present in the local
`tigris` cache. The SEER counts and covariates themselves are committed under
`data analysis/data/`.

## 2. Repository structure

```text
data analysis/
  data/                                  committed SEER inputs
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
```

The R scripts are the supported reproducibility interface. They construct and
validate the data, design matrices, adjacency matrices, county and disease
ordering, random seeds, and initialization regimes before calling the C++
samplers. Exported C++ entry points such as `MADAGAR_chain()` and
`MADAGAR_tempered_segment()` are implementation components rather than a
separate public API.

Searchable `# RESULT:` comments occur immediately before code blocks that
write manuscript artifacts. This is more stable than documenting line
numbers, which change as scripts are maintained.

## 3. SEER real-data analysis

### 3.1 Inputs

The committed files under `data analysis/data/` are:

- `SIR_adjusted.csv`: observed and expected cancer counts and standardized
  incidence ratios for 58 California counties;
- `covariates.csv`: county demographic and socioeconomic variables;
- `smoking.csv`: county smoking prevalence;
- `insurance.csv`, `race.csv`, and `sex.csv`: variables used in exploratory
  data preparation.

All paths in the SEER scripts are relative to the repository root; no
machine-specific `setwd()` call is required.

### 3.2 Exploratory and disease-graph figures

These scripts do not require posterior samples:

```sh
Rscript "data analysis/exploratory_figures_seer.R"
Rscript "data analysis/disease_graph_schematics.R"
```

They create:

```text
data analysis/exploratory_figures/
  figure_1_seer_cancer_sir_maps.pdf
  figure_2_seer_morans_i_by_distance_band.pdf
  figure_3_seer_covariate_maps.pdf
  figure_4_disease_graph_schematics.pdf
  named_map_multichain_california_counties.pdf
```

The named county map is also saved as a PNG for Supplementary Figure S7.

### 3.3 Reported adaptive-tempering fits

The three reported SEER specifications all use the unstructured
between-disease graph. Their official names and internal command values are:

| Official name | Internal value | Mean model | Adjacency model |
|---|---|---|---|
| Learned–adjacency | `adj` | Cancer-specific intercepts | Learned using smoking, population over 65, and poverty |
| Mean–adjusted learned–adjacency | `meanadj` | Cancer-specific intercepts and slopes for the three covariates | Learned using the same covariates |
| Mean–adjusted fixed–adjacency | `mean` | The same covariate-adjusted mean as `meanadj` | Fixed geographic adjacency |

For each specification, the reported workflow runs six independently
initialized adaptive-tempering ladders. Each ladder uses 16 inverse
temperatures ranging from 1 to 0.01, 50,000 warm-up sweeps, and 250,000
post-warm-up sweeps. Retaining every tenth cold-posterior sweep gives 25,000
draws per ladder and 150,000 pooled draws per specification. Proposal scales,
proposal covariances, and intermediate temperatures are adapted during
warm-up and then frozen before posterior sampling.

Run one specification at a time. For Learned–adjacency:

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

Repeat after changing only `MCMC_TEMPERING_SPECIFICATION` to `meanadj` and
then `mean`. Each run writes to:

```text
data analysis/multiple_chains_tempering_output/
  <specification>/hotter_final/
    ladders/          completed ladder files
    checkpoints/      restart checkpoints
    diagnostics/      run status and tempering diagnostics
    postprocessing/
      diagnostics/    R-hat, ESS, MCSE, and related summaries
      figures/        boundary maps used in the main article
      supplement/     posterior tables and figures used in the supplement
```

With `MCMC_TEMPERING_REUSE="true"`, compatible completed ladders are reused.
The driver does not silently reuse a ladder whose stored specification,
settings, seed, or initialization metadata are incompatible. After fitting,
check:

```text
diagnostics/ladder_run_status_<specification>.csv
```

Every ladder should have status `ok` or `reused`. After post-processing,
inspect `postprocessing/postprocessing_summary.txt` and
`postprocessing/artifact_manifest_<specification>.csv`; every required
artifact should be marked `available`.

### 3.4 Independent non-tempered fits

The sampler-sensitivity analysis also fits each specification with six
independently initialized, non-tempered chains using the same overdispersed
initialization regimes. Each chain uses 300,000 warm-up iterations and 500,000
sampling iterations, retaining every tenth draw for 50,000 retained draws per
chain.

For Learned–adjacency:

```r
Sys.setenv(
  MCMC_MULTICHAIN_SPECIFICATION = "adj",
  MCMC_MULTICHAIN_MODE = "production"
)
source("data analysis/main_multiple_chains.R")
source("data analysis/postprocess_multiple_chains.R")
```

Repeat for `meanadj` and `mean`. Outputs are selected and written
automatically under:

```text
data analysis/multiple_chains_output/<specification>/production/
```

No output-directory argument is required by the post-processing wrapper.

### 3.5 Cross-specification analyses and validation

After all three adaptive-tempering fits have been post-processed, run:

```r
source("data analysis/sensitivity_analysis_multichain.R")
source("data analysis/posterior_predictive_checks_multichain.R")
```

The sensitivity analysis writes named tables, figures, diagnostics, and an
artifact manifest under `data analysis/sensitivity/`. The posterior predictive
script uses all 150,000 retained cold-posterior draws per specification by
default and writes its outputs and manifest under `data analysis/ppc/`.

After the adaptive-tempering and non-tempered fits have both been
post-processed for all three specifications, run:

```r
source("data analysis/sampler_sensitivity_multichain.R")
```

This creates the reported sampling-strategy sensitivity comparisons under
`data analysis/sampler_sensitivity/`.

Finally, after all SEER artifacts have been generated, run:

```r
source("data analysis/validate_seer_manuscript_artifacts.R")
```

The validator checks the existence and recorded provenance of every reported
SEER table and figure and writes:

```text
data analysis/validation/seer_manuscript_artifact_manifest.csv
```

The validator is a final audit; it does not fit a model or regenerate a
missing artifact.

### 3.6 SEER artifact index

| Manuscript artifact | Producing script | Generated file or family |
|---|---|---|
| Main Figures 1--3 | `exploratory_figures_seer.R` | `figure_1_seer_cancer_sir_maps.pdf`, `figure_2_seer_morans_i_by_distance_band.pdf`, `figure_3_seer_covariate_maps.pdf` |
| Main Figure 4 | `disease_graph_schematics.R` | `figure_4_disease_graph_schematics.pdf` |
| Main Figures 5--8 | `postprocess_multiple_chains_tempering.R`, `adj` | `pooled_fdr_boundary_maps_adj.pdf`, `shared_fdr_boundary_maps_adj.pdf`, `mutual_fdr_boundary_maps_adj.pdf`, `pooled_non_adjacency_maps_adj.pdf` |
| Table S16; Figures S2--S6 | `postprocess_multiple_chains_tempering.R`, `adj` | `pooled_table_S16_adj.*`, `pooled_fdr_curves_adj.pdf`, and the `pooled_*_adj.pdf` posterior summaries |
| Figure S7 | `exploratory_figures_seer.R` | `named_map_multichain_california_counties.*` |
| Table S17; Figures S8--S16 | `postprocess_multiple_chains_tempering.R`, `meanadj` | `pooled_table_S17_meanadj.*` and the specification-specific `pooled_*`, `shared_*`, and `mutual_*` files |
| Table S18; Figures S17--S24 | `postprocess_multiple_chains_tempering.R`, `mean` | `pooled_table_S18_mean.*` and the specification-specific `pooled_*`, `shared_*`, and `mutual_*` files |
| Table S19; Figures S25--S26 | `sensitivity_analysis_multichain.R` | `boundary_sensitivity_table_multichain_three_specifications.*`, `boundary_probability_agreement_multichain_three_specifications.*`, `boundary_maps_multichain_meanadj_vs_mean.*` |
| Tables S20--S22; Figures S27--S28 | `sampler_sensitivity_multichain.R` | `sampler_convergence_comparison_*`, `sampler_boundary_robustness_*`, `sampler_fitted_log_risk_agreement_*`, `sampler_boundary_probability_agreement_*` |
| Main-article global PPC table; Figures S29--S30 | `posterior_predictive_checks_multichain.R` | `global_ppc_summary_main_multichain_three_specifications.*`, `ppc_multichain_three_specifications.*`, `observed_vs_fitted_ppc_multichain_three_specifications.*` |
| Table S23: observation-level PPC diagnostics across 232 county--cancer observations | `posterior_predictive_checks_multichain.R` | `data analysis/ppc/tables/observation_ppc_diagnostic_summary_multichain_three_specifications.csv`; `data analysis/ppc/tables/observation_ppc_diagnostic_summary_multichain_three_specifications.tex` |

For the specification-specific post-processing, main-article maps are saved
under `postprocessing/figures/`, while supplementary tables and interval/FDR
figures are saved under `postprocessing/supplement/`. Learned-adjacency models
also produce `pooled_non_adjacency_maps_<specification>.pdf`. An asterisk in
the index denotes paired machine-readable and manuscript-ready formats (for
example, `.csv` and `.tex`, or `.pdf` and `.png`) where both are produced.

## 4. Simulation experiments

Each simulated dataset is fitted with one serial MCMC chain. Parallelization
is across independent simulation replications, not across chains: six
Windows-compatible PSOCK workers are used by default. Production runs use 100
replications, 10,000 warm-up iterations, 10,000 retained draws, and thinning
equal to one. All Metropolis proposal adaptation occurs during warm-up and is
frozen before retained sampling.

The defaults are equivalent to:

```text
SIMULATION_MODE=production
SIMULATION_WORKERS=6
SIMULATION_FORCE=false
```

Each completed fitting unit is saved separately as a compact replicate-level
RDS file. When `SIMULATION_FORCE=false`, a driver reuses a completed file only
when its stored source fingerprint, settings, and random seed match the
requested run. Thus an interrupted experiment can be restarted without
discarding compatible completed work.

### 4.1 Required execution order

Run the MCAR assessment before the misspecification assessment because the
combined WAIC density plot in Figure S1 uses results from both experiments.

#### MCAR comparison

```sh
Rscript "Simulation experiments/MCAR comparison/simulate_unstructured.R"
Rscript "Simulation experiments/MCAR comparison/simulate_directed.R"
Rscript "Simulation experiments/MCAR comparison/simulate_undirected.R"
Rscript "Simulation experiments/MCAR comparison/assessment.R"
```

The assessment produces Tables S8, S9, and S11 and writes the MCAR WAIC source
values used in Figure S1.

#### Disease-graph misspecification

```sh
Rscript "Simulation experiments/Misspecified model/simulate_unstructured.R"
Rscript "Simulation experiments/Misspecified model/simulate_directed.R"
Rscript "Simulation experiments/Misspecified model/simulate_undirected.R"
Rscript "Simulation experiments/Misspecified model/assessment.R"
```

For each generating graph, every dataset is generated once and then fitted
sequentially with the unstructured, directed, and undirected disease-graph
models. The assessment produces Tables S1--S7 and S10 and Figure S1.

#### Lee--Mitchell comparison

```sh
Rscript "Simulation experiments/Lee Mitchell comparison/run_comparison.R"
Rscript "Simulation experiments/Lee Mitchell comparison/assessment.R"
```

The assessment produces Tables S12 and S13.

#### Multivariate Li comparison

```sh
Rscript "Simulation experiments/Multivariate Li comparison/Li_et_al_2015/run_comparison.R"
Rscript "Simulation experiments/Multivariate Li comparison/Li_et_al_2015/assessment.R"
Rscript "Simulation experiments/Multivariate Li comparison/Our method/run_comparison.R"
Rscript "Simulation experiments/Multivariate Li comparison/Our method/assessment.R"
```

The assessments produce Tables S14 and S15 and the off-diagonal
Cholesky-factor summaries reported in Section S5.4.

### 4.2 Simulation outputs and completion checks

Each experiment writes to its own automatically created `results/` directory.
The directory contains replicate files, `run_status.csv`, `run_metadata.rds`,
and the tables, figures, or diagnostics needed for that experiment. A
production simulation stage is complete only when `run_status.csv` contains
all 100 expected replications for every fitted model and every status is `ok`
or `reused`. Run the corresponding `assessment.R` only after that check.

The assessment scripts save the reported manuscript artifacts as well as:

```text
results/diagnostics/mcmc_diagnostics_by_replicate.csv
results/diagnostics/mcmc_diagnostics_summary.csv
results/diagnostics/metropolis_acceptance_summary.csv
results/diagnostics/runtime_summary.csv
```

The complete production suite creates 1,600 compact replicate-level files:
900 for disease-graph misspecification, 300 for the MCAR comparison, 200 for
the Lee--Mitchell comparison, and 200 for the two multivariate Li workflows.

### 4.3 Simulation artifact index

| Manuscript artifact | Producing script | Generated file or family |
|---|---|---|
| Tables S1--S7 and S10; Figure S1 | `Misspecified model/assessment.R` | `table_S1_*`--`table_S7_*`, `table_S10_*`, `figure_S1_waic_densities_dagar_and_mcar.pdf` |
| Tables S8, S9, and S11 | `MCAR comparison/assessment.R` | `table_S8_*`, `table_S9_*`, `table_S11_*` |
| Tables S12--S13 | `Lee Mitchell comparison/assessment.R` | `table_S12_*`, `table_S13_*` |
| Table S14 | `Multivariate Li comparison/Li_et_al_2015/assessment.R` | `table_S14_proposed_dgp_independent_car_fit.*` |
| Table S15 and Section S5.4 Cholesky summaries | `Multivariate Li comparison/Our method/assessment.R` | `table_S15_independent_car_dgp_proposed_fit.*`, `section_S5_4_relative_offdiagonal_A_magnitudes.*` |

## 5. Reference runtimes, storage, and restart behavior

Runtimes are machine-, compiler-, and memory-dependent. The following values
are empirical wall-clock times from the reference Windows 11/R 4.4.1 runs with
six workers and are intended for planning, not as performance guarantees.

| Workflow | Approximate production time |
|---|---:|
| Adaptive tempering: Learned–adjacency | 16.8 hours |
| Adaptive tempering: Mean–adjusted learned–adjacency | 16.2 hours |
| Adaptive tempering: Mean–adjusted fixed–adjacency | 13.9 hours |
| All three adaptive-tempering specifications, run sequentially | 47 hours |
| Non-tempered Learned–adjacency | 1.7 hours |
| Non-tempered Mean–adjusted learned–adjacency | 1.7 hours |
| Non-tempered Mean–adjusted fixed–adjacency | 1.3 hours |
| All three non-tempered specifications, run sequentially | 4.7 hours |
| MCAR unstructured driver | 0.5 hour |
| MCAR directed driver | 7.6 hours |
| MCAR undirected driver | 0.5 hour |
| Each misspecified-model driver | 9--10 hours |
| Lee--Mitchell comparison | about 20 minutes |
| Multivariate Li independent-CAR workflow | about 20 minutes |
| Multivariate Li proposed-model workflow | about 40 minutes |
| Complete simulation suite, run sequentially | about 37 hours |

Post-processing and assessment usually require seconds to a few minutes.

The three adaptive-tempering result directories require approximately 6.8
GiB in total, and the three non-tempered result directories approximately 9.1
GiB. Allow at least 20 GiB of free disk space before reproducing all SEER
workflows. The 1,600 compact simulation replicate files occupy approximately
32 MB in the reference run; the complete generated simulation output tree,
including tables, figures, and diagnostics, occupies approximately 87 MB.

For memory safety, run only one six-worker SEER specification at a time. Both
SEER and simulation drivers save computational units independently and reuse
compatible completed output. After an interruption, rerun the same command
with reuse enabled rather than deleting valid ladder, chain, or replicate
files.

## 6. Reproducibility checklist

Before comparing regenerated output with the manuscript:

1. confirm that the scripts were launched from the repository root and that
   the C++ toolchain compiled the samplers successfully;
2. check every SEER ladder/chain status file and every simulation
   `run_status.csv` for the expected number of `ok` or `reused` units;
3. run the relevant post-processing or assessment script only after its input
   fits are complete;
4. inspect the generated artifact manifests and post-processing summaries;
5. run `validate_seer_manuscript_artifacts.R` last for the SEER analysis.

Monte Carlo output is reproducible for the documented seeds and settings on
the reference setup. Exact bitwise equality across operating systems,
compilers, BLAS/LAPACK implementations, or package versions is not guaranteed;
substantive summaries should instead be compared within their reported Monte
Carlo uncertainty.
