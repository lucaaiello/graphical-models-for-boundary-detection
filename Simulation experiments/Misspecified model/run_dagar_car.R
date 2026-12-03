script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
revision_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1L]]),
                                     winslash = "/", mustWork = TRUE))
common_file <- file.path(dirname(revision_dir), "common", "simulation_helpers.R")
sampler_file <- file.path(dirname(common_file), "sampler_dagar_car.cpp")
source(common_file)

iw <- list(df = 6, scale = 0.2)
settings <- list(replications = 100L, burn = 10000L, retained = 10000L,
                 thin = 1L, fit_alpha = 1, generation_alpha = 5, n_atoms = 15L)
plan <- data.frame(
  true_graph   = c("unstructured", "unstructured", "directed", "undirected",
                   "undirected", "undirected", "unstructured", "independent"),
  true_spatial = c(rep("DAGAR", 6), "CAR", "CAR"),
  fit_graph    = c("unstructured", "unstructured", "unstructured", "unstructured",
                   "undirected", "undirected", "unstructured", "unstructured"),
  fit_spatial  = c("DAGAR", "CAR", "DAGAR", "DAGAR", "DAGAR", "CAR", "CAR", "DAGAR"),
  production   = c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE),
  timing       = c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE)
)
# Keep the published fit seeds. The optimized directed benchmark uses cells
# 4 and 5 in MCAR comparison/run_directed_timing.R.
plan$cell <- c(1L, 2L, 3L, 6L, 7L, 8L, 9L, 10L)
plan$replicates <- settings$replications
plan$dataset <- paste(tolower(plan$true_spatial), plan$true_graph, sep = "_")
plan$output <- paste0(plan$dataset, "__", tolower(plan$fit_spatial), "_", plan$fit_graph)
stopifnot(!anyDuplicated(plan$output), sum(plan$replicates) == 800L,
          sum(plan$replicates[plan$production]) == 500L,
          sum(plan$replicates[plan$timing]) == 400L,
          sum(plan$replicates[plan$timing & plan$production]) == 100L)
for (pair in split(plan[plan$timing, ], plan$true_graph[plan$timing])) {
  stopifnot(nrow(pair) == 2L, length(unique(pair$dataset)) == 1L,
            setequal(pair$fit_spatial, c("CAR", "DAGAR")),
            all(pair$true_graph == pair$fit_graph))
}

run_revision_fit <- function(cell, dataset, context, provenance, fit_directory) {
  replicate_id <- dataset$generation$replicate
  output_file <- file.path(fit_directory, "replicates",
                           sprintf("replicate_%03d.rds", replicate_id))
  fit_seed <- as.integer(1000000L + 1000L * cell$cell + replicate_id)
  identity <- list(provenance = provenance, dataset = dataset$generation,
                   model = as.list(cell),
                   iw = if (cell$fit_graph == "unstructured") iw else NULL,
                   fit_seed = fit_seed)
  status <- data.frame(cell = cell$cell, replicate = replicate_id,
                       status = "failed", elapsed_seconds = NA_real_,
                       file = output_file, message = "")
  tryCatch({
    if (file.exists(output_file)) {
      saved <- readRDS(output_file)
      if (!identical(saved$metadata$revision, identity) ||
          length(saved$metadata$elapsed_seconds) != 1L ||
          !is.finite(saved$metadata$elapsed_seconds) ||
          saved$metadata$elapsed_seconds <= 0 ||
          !is.matrix(saved$boundary_probabilities)) {
        stop("Existing result is incompatible or incomplete. Use a separate output directory.")
      }
      status$status <- "reused"
      status$elapsed_seconds <- saved$metadata$elapsed_seconds
      return(status)
    }

    disease_adjacency <- switch(cell$fit_graph,
      directed = context$directed_graph, undirected = context$undirected_graph,
      unstructured = matrix(0, context$q, context$q)
    )
    set.seed(fit_seed)
    start <- proc.time()[["elapsed"]]
    fit <- revision_sample(dataset$y, context$X, context$Z, context$q,
                           context$adjacency, disease_adjacency, settings$fit_alpha,
                           settings$n_atoms, settings$retained, settings$burn,
                           settings$thin, cell$fit_spatial, cell$fit_graph,
                           iw$df, iw$scale)
    elapsed <- proc.time()[["elapsed"]] - start
    compact <- simulation_compact_fit(fit, dataset, context, cell$fit_graph,
                                      cell$fit_spatial, settings, elapsed, fit_seed)
    compact$metadata$revision <- identity
    temporary <- tempfile(pattern = "fit-", tmpdir = dirname(output_file))
    on.exit(unlink(temporary), add = TRUE)
    saveRDS(compact, temporary, compress = "xz")
    if (!file.rename(temporary, output_file)) stop("Could not finalize ", output_file)
    status$status <- "completed"
    status$elapsed_seconds <- elapsed
    message(cell$output, " replicate ", replicate_id, " in ", round(elapsed, 1), " s")
    status
  }, error = function(error) {
    status$message <- conditionMessage(error)
    message(cell$output, " replicate ", replicate_id, " failed. ", status$message)
    status
  })
}

run_revision_dataset <- function(replicate_id, cells, context, provenance, fit_directories) {
  # The timing pair is consecutive on one worker, with order alternating by seed.
  timed <- which(cells$timing)
  if (length(timed) && replicate_id %% 2L == 0L) timed <- rev(timed)
  order <- c(timed, which(!cells$timing))
  dataset <- simulation_generate_dataset(context, cells$true_graph[[1L]],
    cells$true_spatial[[1L]], replicate_id, settings$generation_alpha, settings$n_atoms)
  do.call(rbind, lapply(order, function(i) {
    cell <- cells[i, , drop = FALSE]
    run_revision_fit(cell, dataset, context, provenance, fit_directories[[cell$output]])
  }))
}

write_revision_timings <- function(status, plan, output_root) {
  observed <- merge(status, plan, by = "cell")
  timed <- observed[observed$timing, ]
  timed$seconds_per_iteration <- timed$elapsed_seconds /
    (settings$burn + settings$retained * settings$thin)
  by_model <- split(timed, timed$fit_spatial)
  paired <- merge(
    by_model$DAGAR[c("true_graph", "dataset", "replicate", "seconds_per_iteration")],
    by_model$CAR[c("true_graph", "dataset", "replicate", "seconds_per_iteration")],
    by = c("true_graph", "dataset", "replicate"), suffixes = c("_DAGAR", "_CAR")
  )
  stopifnot(nrow(paired) == sum(plan$replicates[plan$timing]) / 2L)
  paired$planned_first_fit <- ifelse(paired$replicate %% 2L == 1L, "DAGAR", "CAR")
  paired$DAGAR_over_CAR <- paired$seconds_per_iteration_DAGAR /
    paired$seconds_per_iteration_CAR
  summary <- do.call(rbind, lapply(split(paired, paired$true_graph), function(rows) {
    data.frame(graph = rows$true_graph[[1L]], paired_replicates = nrow(rows),
      mean_seconds_per_iteration_DAGAR = mean(rows$seconds_per_iteration_DAGAR),
      mean_seconds_per_iteration_CAR = mean(rows$seconds_per_iteration_CAR),
      median_paired_DAGAR_over_CAR = median(rows$DAGAR_over_CAR))
  }))
  utils::write.csv(paired, file.path(output_root, "paired_timings.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(output_root, "timing_summary.csv"), row.names = FALSE)
  print(summary, row.names = FALSE)
}

compile_revision <- function() {
  cache <- file.path(tempdir(), "iw_dagar_revision_rcpp")
  simulation_create_directories(cache)
  build <- Rcpp::sourceCpp(sampler_file, cacheDir = cache, showOutput = FALSE)
  bindings <- list.files(build$buildDirectory, pattern = "[.]cpp[.]R$",
                         full.names = TRUE)
  if (length(bindings) != 1L || !is.function(revision_sample)) {
    stop("Could not locate the generated Rcpp sampler bindings.")
  }
  normalizePath(bindings[[1L]], winslash = "/", mustWork = TRUE)
}

load_revision_worker <- function(helpers, bindings) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  loadNamespace("Rcpp")
  loadNamespace("RcppArmadillo")
  sys.source(helpers, envir = .GlobalEnv)
  # Load the controller's compiled DLL through its generated bindings. Workers
  # do not enter the shared sourceCpp cache or invoke the compiler.
  sys.source(bindings, envir = .GlobalEnv)
  if (!is.function(revision_sample)) stop("Compiled sampler is unavailable.")
  Sys.getpid()
}

start_revision_workers <- function(workers, bindings) {
  cluster <- parallel::makeCluster(workers, type = "PSOCK", outfile = "")
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterExport(cluster, c("settings", "iw", "run_revision_fit",
    "run_revision_dataset"), envir = environment())
  pids <- unlist(parallel::clusterCall(cluster, load_revision_worker, common_file, bindings))
  message("Loaded the compiled sampler on ", length(pids), " PSOCK workers.")
  ready <- TRUE
  cluster
}

main <- function() {
  arguments <- commandArgs(TRUE)
  if (identical(arguments, "--plan") || identical(arguments, "--plan-final")) {
    print(plan[c("true_graph", "true_spatial", "fit_graph", "fit_spatial",
                 "cell", "timing", "replicates")], row.names = FALSE)
    cat(sum(plan$replicates), " distinct fits\n", sep = "")
    return(invisible(NULL))
  }
  if (length(arguments) != 1L || !arguments %in% c("--run", "--run-final", "--check")) {
    stop("Specify --plan, --plan-final, --check, --run-final, or --run.")
  }

  thread_env <- c(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  do.call(Sys.setenv, as.list(thread_env))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm", "Matrix"))
  compiler <- c(sampler_file, file.path(dirname(common_file), "gaussian_sampler_dagar_car.hpp"))
  sources <- c(compiler, common_file, file.path(revision_dir, "run_dagar_car.R"))
  use_design <- !nzchar(Sys.getenv("IW_DAGAR_OUTPUT_DIR"))
  if (use_design) sources <- c(sources, file.path(dirname(revision_dir), "design.csv"))
  source_hashes <- setNames(unname(tools::md5sum(sources)), basename(sources))
  if (anyNA(source_hashes)) stop("Could not read the simulation source files.")
  workers <- suppressWarnings(as.integer(Sys.getenv("SIMULATION_WORKERS", "6")))
  if (is.na(workers) || workers < 1L) stop("SIMULATION_WORKERS must be a positive integer.")
  if (identical(arguments, "--check")) {
    bindings <- compile_revision()
    source(file.path(revision_dir, "check_dagar_car.R"), local = TRUE)
    check_revision_algebra()
    cluster <- start_revision_workers(workers, bindings)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    return(invisible(NULL))
  }

  output_root <- Sys.getenv("IW_DAGAR_OUTPUT_DIR", file.path(revision_dir, "results", "r3"))
  simulation_create_directories(output_root)
  output_root <- normalizePath(output_root, winslash = "/", mustWork = TRUE)
  lock <- file.path(output_root, ".run-lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("The output directory has an active run lock.")
  on.exit(unlink(lock, recursive = TRUE, force = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))

  fit_directories <- if (use_design) {
    simulation_r3_output_directories(dirname(revision_dir), plan)
  } else {
    setNames(file.path(output_root, plan$output), plan$output)
  }
  simulation_create_directories(file.path(fit_directories, "replicates"))
  provenance <- list(source_md5 = source_hashes, mcmc = settings, workers = workers,
                     machine = Sys.info()[["nodename"]], r_version = R.version.string,
                     blas = utils::sessionInfo()$BLAS, threads = thread_env,
                     packages = vapply(c("mvtnorm", "Rcpp", "RcppArmadillo", "Matrix"),
                                       function(p) as.character(utils::packageVersion(p)), ""))
  specification <- list(provenance = provenance, iw = iw, plan = plan)
  spec_file <- file.path(output_root, "run_spec.rds")
  if (!file.exists(spec_file) || !identical(readRDS(spec_file), specification)) {
    existing <- list.files(fit_directories, pattern = "^replicate_[0-9]{3}[.]rds$",
                           recursive = TRUE)
    if (length(existing)) {
      stop("Run settings differ from saved settings. Set IW_DAGAR_OUTPUT_DIR to a new directory.")
    }
    # An aborted startup can leave a run specification before any fit is saved.
    saveRDS(specification, spec_file)
  }
  utils::write.csv(plan, file.path(output_root, "fit_plan.csv"), row.names = FALSE)
  bindings <- compile_revision()
  context <- simulation_context(4L)
  cluster <- start_revision_workers(workers, bindings)
  on.exit(parallel::stopCluster(cluster), add = TRUE, after = FALSE)

  status <- data.frame()
  for (group in unique(plan$dataset)) {
    cells <- plan[plan$dataset == group, , drop = FALSE]
    completed <- parallel::parLapplyLB(cluster, seq_len(settings$replications),
      run_revision_dataset, cells = cells, context = context,
      provenance = provenance, fit_directories = fit_directories)
    status <- rbind(status, do.call(rbind, completed))
    utils::write.csv(status, file.path(output_root, "run_status.csv"), row.names = FALSE)
  }
  if (any(status$status == "failed")) {
    stop(sum(status$status == "failed"), " fit(s) failed. See run_status.csv.")
  }
  stopifnot(nrow(status) == sum(plan$replicates))
  write_revision_timings(status, plan, output_root)
}

main()
