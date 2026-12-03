script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", script[[1L]]), mustWork = TRUE))
experiments <- dirname(directory)
common_file <- file.path(experiments, "common", "simulation_helpers.R")
sampler_file <- file.path(dirname(common_file), "sampler_dagar_car_directed.cpp")
source(common_file)

settings <- list(replications = 100L, burn = 10000L, retained = 10000L,
                 thin = 1L, fit_alpha = 1, generation_alpha = 5, n_atoms = 15L)
plan <- data.frame(
  true_graph = c("unstructured", "undirected", "directed"),
  true_spatial = c("DAGAR", "DAGAR", "CAR"),
  fit_graph = "directed",
  fit_spatial = c("DAGAR", "DAGAR", "CAR"),
  replicates = settings$replications
)
plan$output <- with(plan, paste0(tolower(true_spatial), "_", true_graph, "__",
                                tolower(fit_spatial), "_", fit_graph))
stopifnot(!anyDuplicated(plan$output), sum(plan$replicates) == 300L)
tasks <- plan[rep(seq_len(nrow(plan)), each = settings$replications), ]
tasks$replicate <- rep(seq_len(settings$replications), nrow(plan))
tasks$fit_seed <- mapply(simulation_fit_seed, tasks$replicate,
                         tasks$fit_graph, tasks$fit_spatial, USE.NAMES = FALSE)

generate_task_data <- function(task, context) {
  simulation_generate_dataset(context, task$true_graph, task$true_spatial,
                              task$replicate, settings$generation_alpha, settings$n_atoms)
}

load_worker <- function(helpers, bindings, settings) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  loadNamespace("Rcpp")
  loadNamespace("RcppArmadillo")
  loadNamespace("RcppEigen")
  sys.source(helpers, envir = .GlobalEnv)
  sys.source(bindings, envir = .GlobalEnv)
  assign("settings", settings, envir = .GlobalEnv)
  stopifnot(is.function(revision_sample))
  Sys.getpid()
}

run_task <- function(index, tasks, context, provenance, fit_directories) {
  task <- tasks[index, ]
  output <- file.path(fit_directories[[task$output]], "replicates",
                      sprintf("replicate_%03d.rds", task$replicate))
  identity <- list(provenance = provenance, task = as.list(task))
  status <- data.frame(setting = task$output, replicate = task$replicate,
                       status = "failed", elapsed_seconds = NA_real_,
                       file = output, message = "")
  tryCatch({
    if (file.exists(output)) {
      saved <- readRDS(output)
      stopifnot(identical(saved$metadata$revision, identity),
                is.matrix(saved$boundary_probabilities),
                is.finite(saved$metadata$elapsed_seconds),
                saved$metadata$elapsed_seconds > 0)
      status$status <- "reused"
      status$elapsed_seconds <- saved$metadata$elapsed_seconds
      return(status)
    }
    data <- generate_task_data(task, context)
    set.seed(task$fit_seed)
    start <- proc.time()[["elapsed"]]
    fit <- revision_sample(data$y, context$X, context$Z, context$q,
                           context$adjacency, context$directed_graph,
                           settings$fit_alpha, settings$n_atoms, settings$retained,
                           settings$burn, settings$thin, task$fit_spatial,
                           task$fit_graph, 6, 0.2)
    elapsed <- proc.time()[["elapsed"]] - start
    compact <- simulation_compact_fit(fit, data, context, task$fit_graph,
                                      task$fit_spatial, settings, elapsed, task$fit_seed)
    compact$metadata$revision <- identity
    temporary <- tempfile("fit-", tmpdir = dirname(output))
    on.exit(unlink(temporary), add = TRUE)
    saveRDS(compact, temporary, compress = "xz")
    if (!file.rename(temporary, output)) stop("Could not finalize ", output)
    status$status <- "completed"
    status$elapsed_seconds <- elapsed
    message(task$output, " replicate ", task$replicate, " in ", round(elapsed, 1), " s")
    status
  }, error = function(error) {
    status$message <- conditionMessage(error)
    message(output, " failed. ", status$message)
    status
  })
}

main <- function(mode) {
  if (identical(mode, "--plan")) {
    print(plan, row.names = FALSE)
    cat("300 fits, each with 10,000 warm-up and 10,000 retained iterations.\n")
    return(invisible(NULL))
  }
  if (!identical(mode, "--check") && !identical(mode, "--run")) {
    stop("Use --plan, --check, or --run. Only --run launches fits.")
  }
  thread_env <- c(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  do.call(Sys.setenv, as.list(thread_env))
  Sys.setenv(PKG_CXXFLAGS = paste(Sys.getenv("PKG_CXXFLAGS"), "-Wno-ignored-attributes"))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  packages <- c("Rcpp", "RcppArmadillo", "RcppEigen", "posterior", "mvtnorm", "Matrix")
  simulation_require_packages(packages)
  workers <- suppressWarnings(as.integer(Sys.getenv("SIMULATION_WORKERS", "6")))
  if (is.na(workers) || workers < 1L) stop("SIMULATION_WORKERS must be a positive integer.")

  if (identical(mode, "--run")) {
    output_root <- file.path(directory, "results", "r3_directed")
    simulation_create_directories(output_root)
    lock <- file.path(output_root, ".run-lock")
    if (!dir.create(lock, showWarnings = FALSE)) stop("The output directory has an active run lock.")
    on.exit(unlink(lock, recursive = TRUE, force = TRUE), add = TRUE)
    writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
    sources <- c(sampler_file, file.path(dirname(common_file), "gaussian_sampler_directed.hpp"),
                 common_file, file.path(directory, "run_directed_fits.R"),
                 file.path(experiments, "design.csv"))
    source_hashes <- setNames(unname(tools::md5sum(sources)), basename(sources))
    stopifnot(!anyNA(source_hashes))
    provenance <- list(source_md5 = source_hashes, settings = settings, workers = workers,
                       machine = Sys.info()[["nodename"]], r_version = R.version.string,
                       blas = utils::sessionInfo()$BLAS, threads = thread_env,
                       packages = vapply(packages, function(x) as.character(packageVersion(x)), ""))
    specification <- list(provenance = provenance, plan = plan)
    fit_directories <- simulation_r3_output_directories(experiments, plan)
    spec_file <- file.path(output_root, "run_spec.rds")
    saved_spec <- tryCatch(readRDS(spec_file), error = function(e) NULL)
    if (!identical(saved_spec, specification)) {
      if (length(list.files(fit_directories, "^replicate_[0-9]{3}[.]rds$", recursive = TRUE))) {
        stop("Existing fits were produced under a different run specification.")
      }
      saveRDS(specification, spec_file)
    }
    simulation_create_directories(file.path(fit_directories, "replicates"))
    utils::write.csv(plan, file.path(output_root, "fit_plan.csv"), row.names = FALSE)
  }

  context <- simulation_context(4L)
  build <- Rcpp::sourceCpp(sampler_file, showOutput = FALSE)
  bindings <- list.files(build$buildDirectory, "[.]cpp[.]R$", full.names = TRUE)
  stopifnot(length(bindings) == 1L)
  bindings <- normalizePath(bindings, winslash = "/", mustWork = TRUE)
  cluster <- parallel::makeCluster(workers, type = "PSOCK", outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE, after = FALSE)
  pids <- parallel::clusterCall(cluster, load_worker, common_file, bindings, settings)
  message("Loaded the optimized sampler on ", length(pids), " workers.")
  parallel::clusterExport(cluster, "generate_task_data")

  if (identical(mode, "--check")) {
    cat("Loaded the optimized directed sampler and verified worker startup. No fits launched.\n")
    return(invisible(NULL))
  }
  results <- parallel::parLapplyLB(cluster, seq_len(nrow(tasks)), run_task, tasks = tasks,
                                  context = context, provenance = provenance,
                                  fit_directories = fit_directories, chunk.size = 1L)
  status <- do.call(rbind, results)
  utils::write.csv(status, file.path(output_root, "run_status.csv"), row.names = FALSE)
  stopifnot(nrow(status) == 300L)
  if (any(status$status == "failed")) {
    stop(sum(status$status == "failed"), " fit(s) failed. See run_status.csv.")
  }
  cat("Run status for the 300 directed refits is saved in ", output_root, "\n", sep = "")
}

main(commandArgs(TRUE))
