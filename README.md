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

The revision's code, inputs, and documentation are organized in the existing
GitHub project folders. The supplementary ZIP is exported from the matching
GitHub revision. Both contain source, inputs, and documentation. Saved draws,
checkpoints, fitted objects, logs, generated tables, and figures are created
by the workflows. Retained analyses from the preceding revision are reproduced
using their original settings and seeds, as identified in the simulation design.

## 1. Installation

Run all commands from the root of the extracted supplementary ZIP or the
matching GitHub checkout.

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

The revised SEER fits were generated on a Linux cluster with R 4.6.1
and six parallel workers. The earlier Windows 11/R 4.4.1 environment used
core package versions including Rcpp 1.0.12,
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
  run_seer.R                            production SEER entry point
  main_multiple_chains_tempering.R       reported adaptive-tempering fits
  sampler_seer_gibbs.cpp                 production C++ sampler
  postprocess_multiple_chains_tempering.R
  main_multiple_chains.R                 non-tempered sampler comparison
  postprocess_multiple_chains.R
  sensitivity_analysis_multichain.R      three-specification sensitivity
  posterior_predictive_checks_multichain.R
  sampler_sensitivity_multichain.R       tempering versus non-tempering
  validate_seer_manuscript_artifacts.R

Simulation experiments/
  common/                                shared samplers and frozen county design
  MCAR comparison/                       CAR fits and directed timing benchmark
  Misspecified model/                    main simulation fits and assessment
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

The [data dictionary](<data analysis/data/DATA_DICTIONARY.md>) defines the
columns and units in these files.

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
The scripts regenerate the county-level values and maps for Figures 1 and 3
with standalone panel dimensions. Figure 4 redraws the three disease graphs
in a single file. The article uses the original panel layouts for those figures.

### 3.3 Reported adaptive-tempering fits

The three reported SEER specifications all use the unstructured
between-disease graph. Their official names and internal command values are:

| Official name | Internal value | Mean model | Adjacency model |
|---|---|---|---|
| Learned–adjacency | `adj` | Cancer-specific intercepts | Learned using smoking, population over 65, and poverty |
| Mean–adjusted learned–adjacency | `meanadj` | Cancer-specific intercepts and slopes for the three covariates | Learned using the same covariates |
| Mean–adjusted fixed–adjacency | `mean` | The same covariate-adjusted mean as `meanadj` | Fixed geographic adjacency |

For each specification, the reported workflow uses the covariance prior
`IW_4(6, 0.2 I_4)` and the scalar Gibbs update for latent Gaussian
coordinates. It runs six independent ladders of 16 replicas, spanning
inverse temperatures from 1 to 0.01. Each replica runs 50,000 warm-up sweeps
and 1,000,000 sampling sweeps. Keeping every tenth cold draw yields 100,000
draws per ladder and 600,000 pooled draws per specification. Proposal
parameters and intermediate temperatures are adapted during warm-up and
held fixed during sampling.

Run each specification from the repository root.

```sh
Rscript "data analysis/run_seer.R" tempered adj
Rscript "data analysis/run_seer.R" tempered meanadj
Rscript "data analysis/run_seer.R" tempered mean
```

Append `smoke` to check compilation and the data setup with a short run.
The full workflow fits the model and post-processes the saved cold draws.
Each run writes to:

```text
data analysis/multiple_chains_tempering_output/
  <specification>/seer_full/
    ladders/          completed ladder files and diagnostics
    checkpoints/      warm-up snapshots and sampling chunks
    diagnostics/      run status and tempering diagnostics
    postprocessing/
      diagnostics/    R-hat, ESS, MCSE, and related summaries
      figures/        boundary maps used in the main article
      supplement/     posterior tables and figures used in the supplement
```

With `MCMC_TEMPERING_REUSE=true` (the default), matching completed ladders
are reused. To regenerate derived outputs only, set
`MCMC_TEMPERING_POSTPROCESS_SPECIFICATION` to the specification and run
`Rscript "data analysis/postprocess_multiple_chains_tempering.R"`.
After fitting, check:

```text
diagnostics/ladder_run_status_<specification>.csv
```

Every ladder should have status `ok` or `reused`. After post-processing,
inspect `postprocessing/postprocessing_summary.txt` and
`postprocessing/artifact_manifest_<specification>.csv`; every required
artifact should be marked `available`.

### 3.4 Independent non-tempered fits

The sampler-sensitivity analysis uses the same prior and scalar Gibbs
update at inverse temperature 1. Each specification has six independent
chains with 50,000 warm-up sweeps and 1,000,000 sampling sweeps, retaining
100,000 draws per chain.

```sh
Rscript "data analysis/run_seer.R" non_tempered adj
Rscript "data analysis/run_seer.R" non_tempered meanadj
Rscript "data analysis/run_seer.R" non_tempered mean
```

The full workflow writes to
`data analysis/multiple_chains_output/<specification>/production/`.
To regenerate just the derived outputs, set
`MCMC_MULTICHAIN_POSTPROCESS_SPECIFICATION` and run
`Rscript "data analysis/postprocess_multiple_chains.R"`.

### 3.5 Cross-specification analyses and validation

After all three adaptive-tempering fits have been post-processed, run:

```r
source("data analysis/sensitivity_analysis_multichain.R")
source("data analysis/posterior_predictive_checks_multichain.R")
```

The sensitivity analysis writes named tables, figures, diagnostics, and an
artifact manifest under `data analysis/sensitivity/`. The posterior predictive
script uses all 600,000 retained cold-posterior draws per specification by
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

### 3.6 Monte Carlo precision reported in the text

For the primary fit, use the CSV files under
`data analysis/multiple_chains_tempering_output/adj/seer_full/postprocessing/diagnostics/`.
The centered spatial effects are in `rhat_ess_mcse_centered_phi_adj.csv`
and the fitted log-risks are in `rhat_ess_mcse_log_risk_adj.csv`.
In each file, count the rows with `relative_mcse_mean` at or below
0.05 and 0.10 and take the median and maximum of that column to reproduce
the precision summaries in Section S7.4. The file
`boundary_cutoff_mcse_adj.csv` contains the 20 disease-specific edges nearest
the pooled FDR cutoff for each of the four cancers. It supplies the relative
MCSE median and maximum and the largest absolute MCSE from `mcse_mean`.
Use `diagnostic_overview_adj.csv` for the R-hat and bulk ESS values in
Section 5. The earlier diagnostics quoted in the reply letter are historical
values from the preceding submission.

### 3.7 SEER artifact index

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

See the [r3 simulation reproducibility guide](<Simulation experiments/README.md>)
for the full design, fit and assessment commands, and output index. The
workflow regenerates all 16 performance settings and the paired DAGAR–CAR
timing comparison from the recorded seeds and frozen county design.

## 5. Reference runtimes, storage, and restart behavior

Runtimes depend on the machine, compiler, and available memory. The revised
SEER workflows use four times as many retained cold draws as the earlier
tempered fits. Reserve space for six cold-draw files per specification, along
with checkpoints and post-processing outputs. The primary adaptive-tempering
fit alone stores about 3.2 GiB in its six cold-chain files.

The simulation guide describes how to regenerate the paired timing
measurements. Elapsed times will vary with the hardware and software.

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
   `run_status.csv` for the expected number of `ok`, `completed`, or `reused` units;
3. run the relevant post-processing or assessment script only after its input
   fits are complete;
4. inspect the generated artifact manifests and post-processing summaries;
5. run `validate_seer_manuscript_artifacts.R` last for the SEER analysis.

Monte Carlo output is reproducible for the documented seeds and settings on
the reference setup. Exact bitwise equality across operating systems,
compilers, BLAS/LAPACK implementations, or package versions is not guaranteed;
substantive summaries should instead be compared within their reported Monte
Carlo uncertainty.
