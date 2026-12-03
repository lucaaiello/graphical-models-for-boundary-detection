script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
revision_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1L]]),
                                     winslash = "/", mustWork = TRUE))
common_file <- file.path(dirname(revision_dir), "common", "simulation_helpers.R")
sampler_file <- file.path(dirname(common_file), "sampler_dagar_car_directed.cpp")
source(common_file)

iw <- list(df = 6, scale = 0.2)
settings <- list(replications = 100L, burn = 10000L, retained = 10000L,
                 thin = 1L, fit_alpha = 1, generation_alpha = 5, n_atoms = 15L)
plan <- data.frame(true_graph = "directed", true_spatial = "DAGAR",
                   fit_graph = "directed", fit_spatial = c("DAGAR", "CAR"),
                   production = FALSE, timing = TRUE, cell = c(4L, 5L))
# Keep the baseline cell IDs because they determine the sampler seeds.
plan$replicates <- settings$replications
plan$dataset <- paste(tolower(plan$true_spatial), plan$true_graph, sep = "_")
plan$output <- paste0(plan$dataset, "__", tolower(plan$fit_spatial), "_", plan$fit_graph)
stopifnot(!anyDuplicated(plan$output), sum(plan$replicates) == 200L)

run_revision_fit <- function(cell, dataset, context, provenance, output_root, session) {
  replicate_id <- dataset$generation$replicate
  output_file <- file.path(output_root, cell$output, "replicates",
                           sprintf("replicate_%03d.rds", replicate_id))
  fit_seed <- as.integer(1000000L + 1000L * cell$cell + replicate_id)
  identity <- list(provenance = provenance, dataset = dataset$generation,
                   model = as.list(cell),
                   fit_seed = fit_seed)
  status <- data.frame(cell = cell$cell, replicate = replicate_id,
                       status = "failed", elapsed_seconds = NA_real_,
                       session = NA_character_, file = output_file, message = "")
  tryCatch({
    if (file.exists(output_file)) {
      saved <- readRDS(output_file)
      if (!identical(saved$metadata$revision, identity) ||
          length(saved$metadata$elapsed_seconds) != 1L ||
          !is.finite(saved$metadata$elapsed_seconds) ||
          saved$metadata$elapsed_seconds <= 0 ||
          length(saved$metadata$timing_session) != 1L ||
          !is.matrix(saved$boundary_probabilities)) {
        stop("Existing result is incompatible or incomplete. Use a separate output directory.")
      }
      status$status <- "reused"
      status$elapsed_seconds <- saved$metadata$elapsed_seconds
      status$session <- saved$metadata$timing_session
      return(status)
    }

    set.seed(fit_seed)
    start <- proc.time()[["elapsed"]]
    fit <- revision_sample(dataset$y, context$X, context$Z, context$q,
                           context$adjacency, context$directed_graph, settings$fit_alpha,
                           settings$n_atoms, settings$retained, settings$burn,
                           settings$thin, cell$fit_spatial, cell$fit_graph,
                           iw$df, iw$scale)
    elapsed <- proc.time()[["elapsed"]] - start
    compact <- simulation_compact_fit(fit, dataset, context, cell$fit_graph,
                                      cell$fit_spatial, settings, elapsed, fit_seed)
    compact$metadata$revision <- identity
    compact$metadata$timing_session <- session
    temporary <- tempfile(pattern = "fit-", tmpdir = dirname(output_file))
    on.exit(unlink(temporary), add = TRUE)
    saveRDS(compact, temporary, compress = "xz")
    if (!file.rename(temporary, output_file)) stop("Could not finalize ", output_file)
    status$status <- "completed"
    status$elapsed_seconds <- elapsed
    status$session <- session
    message(cell$output, " replicate ", replicate_id, " in ", round(elapsed, 1), " s")
    status
  }, error = function(error) {
    status$message <- conditionMessage(error)
    message(cell$output, " replicate ", replicate_id, " failed. ", status$message)
    status
  })
}

run_revision_dataset <- function(replicate_id, cells, context, provenance, output_root, session) {
  # The timing pair is consecutive on one worker, with order alternating by seed.
  order <- if (replicate_id %% 2L == 1L) c(1L, 2L) else c(2L, 1L)
  dataset <- simulation_generate_dataset(context, cells$true_graph[[1L]],
    cells$true_spatial[[1L]], replicate_id, settings$generation_alpha, settings$n_atoms)
  do.call(rbind, lapply(order, function(i) {
    run_revision_fit(cells[i, , drop = FALSE], dataset, context, provenance, output_root, session)
  }))
}

write_revision_timings <- function(status, output_root) {
  observed <- merge(status, plan, by = "cell")
  timed <- observed[observed$timing, ]
  timed$seconds_per_iteration <- timed$elapsed_seconds /
    (settings$burn + settings$retained * settings$thin)
  by_model <- split(timed, timed$fit_spatial)
  paired <- merge(
    by_model$DAGAR[c("true_graph", "dataset", "replicate", "seconds_per_iteration", "session")],
    by_model$CAR[c("true_graph", "dataset", "replicate", "seconds_per_iteration", "session")],
    by = c("true_graph", "dataset", "replicate"), suffixes = c("_DAGAR", "_CAR")
  )
  stopifnot(nrow(paired) == settings$replications)
  paired$same_session <- paired$session_DAGAR == paired$session_CAR
  paired$planned_first_fit <- ifelse(paired$replicate %% 2L == 1L, "DAGAR", "CAR")
  paired$DAGAR_over_CAR <- paired$seconds_per_iteration_DAGAR /
    paired$seconds_per_iteration_CAR
  summary <- do.call(rbind, lapply(split(paired, paired$true_graph), function(rows) {
    data.frame(graph = rows$true_graph[[1L]], paired_replicates = nrow(rows),
      pairs_split_across_sessions = sum(!rows$same_session),
      mean_seconds_per_iteration_DAGAR = mean(rows$seconds_per_iteration_DAGAR),
      mean_seconds_per_iteration_CAR = mean(rows$seconds_per_iteration_CAR),
      median_paired_DAGAR_over_CAR = median(rows$DAGAR_over_CAR))
  }))
  utils::write.csv(paired, file.path(output_root, "paired_timings.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(output_root, "timing_summary.csv"), row.names = FALSE)
  print(summary, row.names = FALSE)
}

compile_revision <- function() {
  cache <- file.path(tempdir(), "directed_optimization_rcpp")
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
  loadNamespace("RcppEigen")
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
  if (identical(arguments, "--plan")) {
    print(plan[c("cell", "true_graph", "true_spatial", "fit_graph", "fit_spatial",
                 "replicates")], row.names = FALSE)
    cat("100 directed DAGAR/dense CAR pairs = 200 fits\n")
    return(invisible(NULL))
  }
  if (length(arguments) != 1L || !arguments %in% c("--run", "--check")) {
    stop("Specify --plan, --check, or --run. Only --run starts MCMC fits.")
  }

  thread_env <- c(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  do.call(Sys.setenv, as.list(thread_env))
  Sys.setenv(PKG_CXXFLAGS = paste(Sys.getenv("PKG_CXXFLAGS"), "-Wno-ignored-attributes"))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  packages <- c("Rcpp", "RcppArmadillo", "RcppEigen", "posterior", "mvtnorm", "Matrix")
  simulation_require_packages(packages)
  compiler <- c(sampler_file, file.path(dirname(common_file), "gaussian_sampler_directed.hpp"))
  sources <- c(compiler, common_file, file.path(revision_dir, "run_directed_timing.R"))
  source_hashes <- setNames(unname(tools::md5sum(sources)), basename(sources))
  if (anyNA(source_hashes)) stop("Could not read the simulation source files.")
  workers <- suppressWarnings(as.integer(Sys.getenv("SIMULATION_WORKERS", "6")))
  if (is.na(workers) || workers < 1L) stop("SIMULATION_WORKERS must be a positive integer.")
  if (identical(arguments, "--check")) {
    bindings <- compile_revision()
    cluster <- start_revision_workers(workers, bindings)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    cat("Compiled optimized sampler and verified worker startup. No fits launched.\n")
    return(invisible(NULL))
  }

  output_root <- file.path(revision_dir, "results", "r3_directed_timing")
  simulation_create_directories(output_root)
  output_root <- normalizePath(output_root, winslash = "/", mustWork = TRUE)
  lock <- file.path(output_root, ".run-lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("The output directory has an active run lock.")
  on.exit(unlink(lock, recursive = TRUE, force = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))

  simulation_create_directories(file.path(output_root, plan$output, "replicates"))
  provenance <- list(source_md5 = source_hashes, mcmc = settings, workers = workers,
                     machine = Sys.info()[["nodename"]], r_version = R.version.string,
                     blas = utils::sessionInfo()$BLAS, threads = thread_env,
                     packages = vapply(packages,
                                       function(p) as.character(utils::packageVersion(p)), ""))
  specification <- list(provenance = provenance, iw = iw, plan = plan)
  spec_file <- file.path(output_root, "run_spec.rds")
  if (!file.exists(spec_file) || !identical(readRDS(spec_file), specification)) {
    existing <- list.files(output_root, pattern = "^replicate_[0-9]{3}[.]rds$",
                           recursive = TRUE)
    if (length(existing)) {
      stop("Run settings differ from the saved settings in ", output_root, ".")
    }
    # An aborted startup can leave a run specification before any fit is saved.
    saveRDS(specification, spec_file)
  }
  utils::write.csv(plan, file.path(output_root, "fit_plan.csv"), row.names = FALSE)
  bindings <- compile_revision()
  context <- simulation_context(4L)
  cluster <- start_revision_workers(workers, bindings)
  on.exit(parallel::stopCluster(cluster), add = TRUE, after = FALSE)

  session <- paste(format(Sys.time(), tz = "UTC", format = "%Y-%m-%dT%H:%M:%SZ"),
                   Sys.getpid(), sep = "/")
  completed <- parallel::parLapplyLB(cluster, seq_len(settings$replications),
    run_revision_dataset, cells = plan, context = context,
    provenance = provenance, output_root = output_root, session = session)
  status <- do.call(rbind, completed)
  utils::write.csv(status, file.path(output_root, "run_status.csv"), row.names = FALSE)
  if (any(status$status == "failed")) {
    stop(sum(status$status == "failed"), " fit(s) failed. See run_status.csv.")
  }
  stopifnot(nrow(status) == sum(plan$replicates))
  write_revision_timings(status, output_root)
}

main()
