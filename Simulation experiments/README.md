# Reproducing the r3 simulation results

This directory reproduces the simulation results in Supplementary Section S5
by fitting the 16 performance settings and the paired DAGAR–CAR timing
benchmark from the recorded seeds. The simulations use synthetic outcomes
and the California county graph. All simulation inputs are bundled with the code.

## Refit from the seeds

Work from the root of the GitHub checkout or the ZIP exported from that
revision. The reference fits were run with R 4.4.1 and six PSOCK workers.
[Software versions](common/software.csv)
records the R, package, and spatial-library versions in the reference
environment. Refitting can require a C++ build toolchain, such as the Rtools
release matching the installed version of R on Windows. Install the packages
needed for the simulation if they are missing.

```sh
Rscript --vanilla -e 'install.packages(c("CARBayes", "ggplot2", "Matrix", "mvtnorm", "posterior", "Rcpp", "RcppArmadillo", "RcppEigen"), repos = "https://cloud.r-project.org")'
Rscript --vanilla "Simulation experiments/reproduce.R" --plan
Rscript --vanilla "Simulation experiments/reproduce.R" --fit
Rscript --vanilla "Simulation experiments/reproduce.R" --assess
```

Each setting uses 100 replications, each with 10,000 warm-up iterations
and 10,000 retained iterations, with thinning equal to one. The default
is six workers. Set `SIMULATION_WORKERS` to choose a different worker
count before starting. Each driver saves completed replications individually.
To resume an interrupted run, use the same command, worker count, and software
environment. The `--assess` command reads the outputs of `--fit` and
writes the files listed below to `reproduced/fresh/`. The timing runs used an
Intel Core i7-10750H on Windows with six workers and BLAS thread limits set to
one. Rerun timings depend on the hardware, compiler, and workload.

| Supplement item | Output |
|---|---|
| Tables S1–S11, S11a, and S15 | `table_S*.csv` |
| Tables S12–S13, Lee and Mitchell | `table_S12_lee_mitchell_adjacency_comparison.*` and `table_S13_lee_mitchell_boundary_comparison.*` |
| Table S14, independent CAR comparison | `table_S14_proposed_dgp_independent_car_fit.*` |
| Figure S1 | `figure_S1_waic_densities_dagar_and_mcar.pdf` and `figure_S1_waic.csv` |
| S5.2 per-iteration timing comparison | `timing_summary.csv` and `paired_timings.csv` |
| S5.4 relative off-diagonal magnitudes | `relative_offdiagonal_A.csv` |

[design.csv](design.csv) identifies every data-generating and fitted model
used in r3 and its result directory. It distinguishes the 16 performance
settings from the six benchmark settings. Three DAGAR fits serve both
purposes, giving 1,900 distinct fits across 100 replications. For matched-model
performance the CAR fits use CAR-generated data. For timings, both models in
each pair use the same DAGAR-generated dataset. Fit order alternates across
replications. The directed timing pairs use the optimized DAGAR and dense CAR
samplers. If an optimized directed pair spans two resumed sessions, the
timing output identifies it.

The main r3 fitting drivers and joint assessment live in `Misspecified model/`.
The design file routes outputs to the existing experiment folders and selects
the r3 fit for each affected setting and the original fit for each unaffected
setting.

- `MCAR comparison/` contains the revised unstructured and directed matched
  MCAR fits under `results/r3/`, the original undirected matched fit, and the
  optimized directed benchmark under `results/r3_directed_timing/`.
  Its assessment reads the same matched fits as the joint assessment.
- `Multivariate Li comparison/Li_et_al_2015/` reproduces the independent-CAR
  comparator for Table S14. The revised reverse comparison is under
  `Multivariate Li comparison/Our method/results/r3/`. Its assessment produces
  Table S15 and the off-diagonal Cholesky ratios in Section S5.4.

Use `reproduce.R --fit` to recreate the r3 fits, including the retained
undirected fits and the unchanged comparators.

[The frozen county design](common/county_design.rds) provides the ordered
adjacency, covariate, and model inputs for one- and four-disease datasets.
[SHA256SUMS](common/SHA256SUMS) records the design file checksum.
The [shared generator](common/simulation_helpers.R) documents how the design
is constructed. The dataset seed is its replicate number. The main revision
and optimized directed pair use fit seeds equal to
`1000000 + 1000 * cell + replicate`, with the original cell numbers retained
in the drivers. The other fits preserve the original model-specific seed
formula in `simulation_fit_seed()`. The Lee–Mitchell comparator uses
`2000000 + replicate`.

All affected unstructured multivariate fits use an inverse-Wishart prior
with six degrees of freedom and scale `0.2 I`. The workflow keeps the r2
Lee–Mitchell comparison and reruns its original scripts for a fresh fit.
