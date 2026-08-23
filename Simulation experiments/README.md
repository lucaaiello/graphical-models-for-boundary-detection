# Simulation experiments

This directory is the complete reproducibility workflow for the simulation
results in Supplementary Section S5. Superseded simulation folders that may
exist at the repository root are ignored and are not inputs to this workflow.

Each simulated dataset is analyzed with one serial MCMC chain. The R drivers
parallelize independent replications over six Windows-compatible PSOCK workers
by default. No fit uses multiple chains or parallel tempering. All
Metropolis--Hastings proposal scales and covariance matrices are adapted only
during warm-up and are then frozen before retained sampling.

## Reproducibility defaults

The production defaults are common to every experiment:

- 100 independent replications;
- 10,000 warm-up iterations per fit;
- 10,000 retained draws per fit;
- thinning equal to one;
- six PSOCK workers;
- generation concentration parameter 5 and fitting concentration parameter 1;
- 15 mixture atoms.

The replicate identifier is the data-generation seed. Each fitted model also
has a deterministic model-specific seed, so results do not depend on worker
scheduling or on which other fitted models precede it.

To perform a short software check from an R session, use:

```r
Sys.setenv(
  SIMULATION_MODE = "quick",
  SIMULATION_WORKERS = "2"
)
source("Simulation experiments/MCAR comparison/simulate_unstructured.R")
```

Quick mode is not suitable for manuscript inference. Before a production run,
restart R or use `Sys.unsetenv()` for any `SIMULATION_*` overrides. Existing
replicate files are reused only when their saved model, seed, and MCMC metadata
match the requested run. Set `SIMULATION_FORCE=true` to refit matching files.

## Statistical implementation

The shared Gaussian sampler is implemented in
[`common/gaussian_sampler.hpp`](common/gaussian_sampler.hpp). Thin C++ wrappers
select the spatial and inter-disease graph model required by each experiment.
The implementation enforces the following invariant after every accepted
update of `rho`, `eta`, or a cross-disease dependence parameter:

1. rebuild the spatial precision and marginal latent variances;
2. recompute the deterministic Gaussian-CDF transform of `r`;
3. recompute mixture allocations and spatial effects;
4. include both the latent-Gaussian and observation-likelihood changes in the
   Metropolis--Hastings ratio.

For learned-adjacency CAR experiments, the common generator and fitter use the
proper CAR precision described in Supplementary Section S3,

```text
Q_d = D_d - rho_d W_d,
```

where `D_d` contains the row sums of the current learned adjacency `W_d`. If
adjacency learning isolates a county, the corresponding diagonal entry is set
to one, treating that county as an independent singleton with unit precision.
This convention is required because the covariate-informed adjacency rule can
produce isolated counties. The same definition is used by every new MCAR
generator and fitter.

See [`SAMPLER_AUDIT.md`](SAMPLER_AUDIT.md) for the audit of the superseded
simulation samplers.

## Run order and manuscript artifacts

Each assessment script places a searchable `# RESULT:` comment immediately
before the block that writes every manuscript table or figure. `# RESULT
SOURCE:` and `# RESULT NUMBER:` mark machine-readable inputs for a figure or a
numerical statement in the Supplementary Material.

Run all commands from the repository root. Every driver creates its output
directories automatically. Replicate-level outputs are compact `.rds` files;
assessment scripts create only manuscript tables/figures and reproducibility
diagnostics.

### 1. MCAR comparison

```sh
Rscript "Simulation experiments/MCAR comparison/simulate_unstructured.R"
Rscript "Simulation experiments/MCAR comparison/simulate_directed.R"
Rscript "Simulation experiments/MCAR comparison/simulate_undirected.R"
Rscript "Simulation experiments/MCAR comparison/assessment.R"
```

The three generators fit the same graph and spatial model used to generate
their data. The assessment writes Tables S8, S9, and S11, the MCAR WAIC input
for Figure S1, and ESS/MCSE, acceptance, and runtime summaries.

### 2. Disease-graph misspecification

```sh
Rscript "Simulation experiments/Misspecified model/simulate_unstructured.R"
Rscript "Simulation experiments/Misspecified model/simulate_directed.R"
Rscript "Simulation experiments/Misspecified model/simulate_undirected.R"
Rscript "Simulation experiments/Misspecified model/assessment.R"
```

Within a worker, each dataset is generated once and then fitted sequentially by
the unstructured, directed, and undirected graph models. The assessment writes
Tables S1--S7 and S10, Figure S1 and its source values, and ESS/MCSE,
acceptance, and runtime summaries. Run the MCAR assessment first because Figure
S1 combines DAGAR and MCAR WAIC values.

### 3. Lee--Mitchell comparison

```sh
Rscript "Simulation experiments/Lee Mitchell comparison/run_comparison.R"
Rscript "Simulation experiments/Lee Mitchell comparison/assessment.R"
```

Each worker generates one dataset and fits the proposed univariate sampler and
the CARBayes Lee--Mitchell model sequentially to that same dataset. The
assessment writes Tables S12 and S13 and the diagnostic summaries.

### 4. Multivariate Li comparison

```sh
Rscript "Simulation experiments/Multivariate Li comparison/Li_et_al_2015/run_comparison.R"
Rscript "Simulation experiments/Multivariate Li comparison/Li_et_al_2015/assessment.R"
Rscript "Simulation experiments/Multivariate Li comparison/Our method/run_comparison.R"
Rscript "Simulation experiments/Multivariate Li comparison/Our method/assessment.R"
```

The first pair writes Table S14. The second pair writes Table S15 and the
off-diagonal Cholesky-factor magnitudes reported in Section S5.4. Both sides
also write ESS/MCSE, acceptance, and runtime summaries.

## Generated directory structure

Generated `results/` directories are excluded from Git. Their common structure
is:

```text
results/
  <setting>/
    replicates/
      replicate_001.rds
      ...
    run_status.csv
    run_metadata.rds
  tables/
    table_S*.csv
    table_S*.tex
  figures/
    figure_S*.pdf
  diagnostics/
    mcmc_diagnostics_by_replicate.csv
    mcmc_diagnostics_summary.csv
    metropolis_acceptance_summary.csv
    runtime_summary.csv
```

Not every experiment needs every subdirectory. In particular, only the
misspecification assessment creates Figure S1. Failed fits are recorded without
discarding completed replications; rerunning the same driver resumes the
unfinished experiment.
