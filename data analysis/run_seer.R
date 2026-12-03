# Run from the repository root: Rscript "data analysis/run_seer.R" tempered adj
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3 || !args[[1L]] %in% c("tempered", "non_tempered") ||
    !args[[2L]] %in% c("adj", "mean", "meanadj")) {
  stop('Usage: Rscript "data analysis/run_seer.R" tempered|non_tempered adj|mean|meanadj [full|smoke]',
       call. = FALSE)
}
workflow <- args[[1L]]
specification <- args[[2L]]
mode <- if (length(args) == 3L) args[[3L]] else "full"
if (!mode %in% c("full", "smoke")) stop("Choose full or smoke.", call. = FALSE)

slots <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", unset = "6")))
if (is.na(slots) || slots < 1L) stop("NSLOTS must be a positive integer.", call. = FALSE)
Sys.setenv(
  SEER_GIBBS_WORKERS = min(slots, 6L),
  SEER_GIBBS_FULL_DRAWS = 100000L,
  SEER_LATENT_UPDATE = "gibbs",
  SEER_GIBBS_LATENT_NEIGHBORHOOD = "0",
  SEER_GIBBS_ATOM_SLICE = "0",
  OMP_NUM_THREADS = 1L, OPENBLAS_NUM_THREADS = 1L, MKL_NUM_THREADS = 1L
)
if (workflow == "tempered") {
  run_mode <- if (mode == "full") "seer_full" else "seer_pilot_smoke"
  root <- Sys.getenv("MCMC_TEMPERING_OUTPUT_ROOT",
                     unset = file.path("data analysis", "multiple_chains_tempering_output"))
  run_dir <- file.path(root, specification, run_mode)
  Sys.setenv(
    MCMC_TEMPERING_MODE = run_mode,
    MCMC_TEMPERING_SPECIFICATION = specification,
    MCMC_TEMPERING_N_TEMPERATURES = if (mode == "full") 16L else 3L,
    MCMC_TEMPERING_BETA_HOT = "0.01",
    MCMC_TEMPERING_ENDPOINT_STRATEGY = "fixed",
    MCMC_TEMPERING_POSTPROCESS_MODE = run_mode,
    MCMC_TEMPERING_POSTPROCESS_SPECIFICATION = specification,
    MCMC_TEMPERING_POSTPROCESS_INPUT = run_dir,
    MCMC_TEMPERING_POSTPROCESS_OUTPUT = file.path(run_dir, "postprocessing"),
    MCMC_POSTPROCESS_WORKFLOW = "tempering"
  )
  ladders <- file.path(run_dir, "ladders", paste0("ladder_", seq_len(6L)))
  completed <- mode == "full" &&
    identical(tolower(Sys.getenv("MCMC_TEMPERING_REUSE", unset = "true")), "true") &&
    all(file.exists(paste0(ladders, "_cold_chain.rds")))
  if (completed) {
    manifest <- readRDS(file.path(run_dir, "run_manifest.rds"))
    if (!identical(manifest$model_specification, specification) ||
        !identical(manifest$run_mode, run_mode) ||
        !isTRUE(manifest$retained_draws == 100000L) ||
        !identical(manifest$sampler_md5,
                   unname(tools::md5sum(file.path("data analysis", "sampler_seer_gibbs.cpp"))))) {
      stop("Saved cold draws do not match the production fit.", call. = FALSE)
    }
    if (!all(file.exists(paste0(ladders, "_diagnostics.rds")))) {
      stop("All cold draws are present. Restore the six ladder diagnostics for post-processing.",
           call. = FALSE)
    }
  } else {
    source(file.path("data analysis", "main_multiple_chains_tempering.R"))
  }
  if (identical(Sys.getenv("MCMC_TEMPERING_MODE"), "seer_full")) {
    source(file.path("data analysis", "postprocess_multiple_chains_tempering.R"))
  }
} else {
  run_mode <- if (mode == "full") "production" else "smoke"
  root <- Sys.getenv(
    "MCMC_MULTICHAIN_OUTPUT_ROOT", unset = file.path("data analysis", "multiple_chains_output")
  )
  status_file <- file.path(root, specification, run_mode, "multiple_chains_run_status.rds")
  if (mode == "full" && file.exists(status_file) &&
      !isTRUE(readRDS(status_file)$settings$retained_draws == 100000L)) {
    stop("An earlier fit occupies the production directory. Archive it or set MCMC_MULTICHAIN_OUTPUT_ROOT.",
         call. = FALSE)
  }
  Sys.setenv(
    MCMC_MULTICHAIN_MODE = run_mode,
    MCMC_MULTICHAIN_SPECIFICATION = specification,
    MCMC_MULTICHAIN_POSTPROCESS_MODE = run_mode,
    MCMC_MULTICHAIN_POSTPROCESS_SPECIFICATION = specification,
    MCMC_MULTICHAIN_POSTPROCESS_INPUT = file.path(root, specification, run_mode),
    MCMC_MULTICHAIN_POSTPROCESS_OUTPUT = file.path(root, specification, run_mode, "postprocessing")
  )
  source(file.path("data analysis", "main_multiple_chains.R"))
  if (identical(Sys.getenv("MCMC_MULTICHAIN_MODE"), "production")) {
    source(file.path("data analysis", "postprocess_multiple_chains.R"))
  }
}
