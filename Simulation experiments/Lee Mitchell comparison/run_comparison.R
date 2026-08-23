rm(list = ls())

# Produces the replicate-level inputs for Supplementary Table S12 (adjacency
# recovery) and Table S13 (boundary recovery). Each worker generates one
# dataset and then runs our corrected single-chain sampler and the
# Lee--Mitchell CARBayes fit sequentially on that same dataset.

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) file.path(dirname(sub("^--file=", "", script_arg[1L])), "..", "..") else getwd()
while (!file.exists(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))
simulation_require_packages(c(
  "Rcpp", "RcppArmadillo", "posterior", "mvtnorm", "CARBayes"
))

settings <- simulation_settings()
context <- simulation_context(1L)
experiment_dir <- file.path(repo_root, "Simulation experiments", "Lee Mitchell comparison")
output_root <- file.path(experiment_dir, "results")
our_directory <- file.path(output_root, "our_method", "replicates")
lee_directory <- file.path(output_root, "lee_mitchell", "replicates")
simulation_create_directories(c(output_root, our_directory, lee_directory))
simulation_print_settings("Lee--Mitchell comparison", settings, output_root)

compact_lee_mitchell <- function(fit, dataset, context, settings, elapsed_seconds) {
  samples <- fit$samples
  diagnostic_groups <- list(
    simulation_diagnostics_group(as.matrix(samples$beta), "beta"),
    simulation_diagnostics_group(as.matrix(samples$phi), "phi"),
    simulation_diagnostics_group(as.matrix(samples$alpha), "alpha"),
    simulation_diagnostics_group(as.matrix(samples$tau2), "tau2"),
    simulation_diagnostics_group(as.matrix(samples$nu2), "nu2")
  )
  diagnostics <- do.call(rbind, diagnostic_groups)
  diagnostics$relative_mcse <- diagnostics$mcse_mean / diagnostics$posterior_sd
  boundary_matrix <- fit$localised.structure$W.border.prob
  adjacency_matrix <- fit$localised.structure$W.posterior
  list(
    metadata = list(
      replicate = dataset$generation$replicate,
      data_seed = dataset$generation$seed,
      fit_seed = as.integer(2000000L + dataset$generation$replicate),
      true_graph = "unstructured",
      fitted_graph = "lee_mitchell",
      spatial_model = "Leroux CAR",
      mcmc = settings[c("burn", "retained", "thin")],
      elapsed_seconds = elapsed_seconds,
      created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    ),
    truth = dataset$truth,
    boundary_probabilities = matrix(boundary_matrix[context$edges], nrow = 1L),
    posterior_adjacency = matrix(adjacency_matrix[context$edges], nrow = 1L),
    diagnostics = diagnostics,
    acceptance = as.list(fit$accept),
    state_checks = list()
  )
}

common_file <- file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R")
sampler_file <- file.path(experiment_dir, "sampler_sim_gaussian_unstructured_DAGAR_univariate.cpp")
replication_ids <- seq_len(settings$replications)
worker_count <- min(settings$workers, length(replication_ids))
cluster <- parallel::makeCluster(worker_count, type = "PSOCK", outfile = "")
on.exit(parallel::stopCluster(cluster), add = TRUE)
parallel::clusterExport(cluster, c("common_file", "sampler_file"), envir = environment())
parallel::clusterEvalQ(cluster, {
  source(common_file)
  simulation_require_packages(c(
    "Rcpp", "RcppArmadillo", "posterior", "mvtnorm", "CARBayes"
  ))
  Rcpp::sourceCpp(sampler_file, rebuild = FALSE, showOutput = FALSE)
  NULL
})
parallel::clusterExport(
  cluster,
  c("settings", "context", "our_directory", "lee_directory", "compact_lee_mitchell"),
  envir = environment()
)

results <- parallel::parLapplyLB(cluster, replication_ids, function(replicate_id) {
  dataset <- tryCatch(
    simulation_generate_dataset(
      context, "unstructured", "DAGAR", replicate_id,
      settings$generation_alpha, settings$n_atoms
    ),
    error = function(error) error
  )
  if (inherits(dataset, "error")) {
    return(list(
      simulation_worker_error(
        dataset, replicate_id, "our_method",
        file.path(our_directory, sprintf("replicate_%03d.rds", replicate_id))
      ),
      simulation_worker_error(
        dataset, replicate_id, "lee_mitchell",
        file.path(lee_directory, sprintf("replicate_%03d.rds", replicate_id))
      )
    ))
  }

  our_file <- file.path(our_directory, sprintf("replicate_%03d.rds", replicate_id))
  our_status <- tryCatch(
    simulation_run_one_fit(
      dataset, context, "unstructured", "DAGAR", settings, our_file
    ),
    error = function(error) simulation_worker_error(
      error, replicate_id, "our_method", our_file
    )
  )

  lee_file <- file.path(lee_directory, sprintf("replicate_%03d.rds", replicate_id))
  lee_seed <- as.integer(2000000L + replicate_id)
  lee_reusable <- FALSE
  if (file.exists(lee_file) && !settings$force) {
    existing <- tryCatch(readRDS(lee_file), error = function(error) NULL)
    expected_mcmc <- settings[c("burn", "retained", "thin")]
    lee_reusable <- !is.null(existing) &&
      identical(existing$metadata$replicate, replicate_id) &&
      identical(existing$metadata$data_seed, dataset$generation$seed) &&
      identical(existing$metadata$fit_seed, lee_seed) &&
      identical(existing$metadata$mcmc, expected_mcmc)
  }
  lee_status <- if (lee_reusable) {
    data.frame(
      replicate = replicate_id, fit = "lee_mitchell", status = "reused",
      output_file = lee_file, elapsed_seconds = NA_real_, stringsAsFactors = FALSE
    )
  } else {
    tryCatch({
      if (file.exists(lee_file) && !settings$force) {
        message("Replacing incompatible existing output: ", lee_file)
      }
      set.seed(lee_seed)
      simulated_data <- data.frame(y = dataset$y, X = context$X_one[, 2L])
      started <- proc.time()[["elapsed"]]
      fit <- CARBayes::S.CARdissimilarity(
        formula = y ~ X,
        data = simulated_data,
        family = "gaussian",
        W = context$adjacency,
        Z = list(Z = context$Z),
        W.binary = TRUE,
        burnin = settings$burn,
        n.sample = settings$burn + settings$retained * settings$thin,
        thin = settings$thin
      )
      elapsed <- proc.time()[["elapsed"]] - started
      compact <- compact_lee_mitchell(fit, dataset, context, settings, elapsed)
      temporary <- paste0(lee_file, ".tmp-", Sys.getpid())
      saveRDS(compact, temporary, compress = "xz")
      if (file.exists(lee_file)) unlink(lee_file)
      if (!file.rename(temporary, lee_file)) stop("Could not finalize: ", lee_file)
      stale_error <- sub("[.]rds$", "_error.rds", lee_file)
      if (file.exists(stale_error)) unlink(stale_error)
      rm(fit, compact)
      invisible(gc())
      data.frame(
        replicate = replicate_id, fit = "lee_mitchell", status = "completed",
        output_file = lee_file, elapsed_seconds = elapsed, stringsAsFactors = FALSE
      )
    }, error = function(error) {
      simulation_worker_error(error, replicate_id, "lee_mitchell", lee_file)
    })
  }
  list(our_status, lee_status)
})
parallel::stopCluster(cluster)
on.exit(NULL, add = FALSE)
simulation_finalize_run(results, output_root, settings, "Lee--Mitchell comparison")
