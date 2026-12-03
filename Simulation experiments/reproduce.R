# The r3 simulation workflow. Run with --plan, --fit or --assess.
script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
experiments <- dirname(normalizePath(sub("^--file=", "", script[[1L]]), mustWork = TRUE))
source(file.path(experiments, "common", "simulation_helpers.R"))

design <- utils::read.csv(file.path(experiments, "design.csv"), encoding = "UTF-8")
stopifnot(sum(design$performance) == 16L, sum(design$timing) == 6L,
          sum(design$timing & design$performance) == 3L, !anyDuplicated(design$source))
replication_ids <- seq_len(100L)
paired_inputs <- c(
  baseline = "Misspecified model/results/r3/paired_timings.csv",
  directed = "MCAR comparison/results/r3_directed_timing/paired_timings.csv"
)

run_script <- function(root, relative, arguments = character()) {
  executable <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  rscript <- file.path(R.home("bin"), executable)
  status <- system2(rscript, c("--vanilla", shQuote(file.path(root, relative)), arguments))
  if (status != 0L) stop(relative, " failed with exit status ", status, call. = FALSE)
}

fit <- function() {
  simulation_require_packages(c("CARBayes", "ggplot2", "Matrix", "mvtnorm", "posterior",
                                "Rcpp", "RcppArmadillo", "RcppEigen"))
  settings <- simulation_settings()
  stopifnot(settings$replications == 100L, settings$burn == 10000L,
            settings$retained == 10000L, settings$thin == 1L)
  run_script(experiments, "Misspecified model/run_dagar_car.R", "--run-final")
  run_script(experiments, "MCAR comparison/run_directed_timing.R", "--run")
  run_script(experiments, "Misspecified model/run_directed_fits.R", "--run")
  for (graph in c("unstructured", "directed")) {
    run_script(experiments, paste0("Misspecified model/simulate_", graph, ".R"))
  }
  run_script(experiments, "MCAR comparison/simulate_undirected.R")
  run_script(experiments, "Multivariate Li comparison/Li_et_al_2015/run_comparison.R")
  run_script(experiments, "Lee Mitchell comparison/run_comparison.R")
}

write_timings <- function(root, output) {
  baseline <- utils::read.csv(file.path(root, paired_inputs[["baseline"]]))
  directed <- utils::read.csv(file.path(root, paired_inputs[["directed"]]))
  graphs <- c("unstructured", "directed", "undirected")
  combined <- lapply(graphs, function(graph) {
    data <- if (graph == "directed") directed else baseline
    rows <- data[data$true_graph == graph, , drop = FALSE]
    rows <- rows[order(rows$replicate), ]
    stopifnot(identical(rows$replicate, replication_ids),
              all(rows$dataset == paste0("dagar_", graph)),
              all(rows$planned_first_fit == ifelse(rows$replicate %% 2L, "DAGAR", "CAR")))
    columns <- c("true_graph", "dataset", "replicate", "planned_first_fit",
                 "seconds_per_iteration_DAGAR", "seconds_per_iteration_CAR")
    rows$same_session <- if ("same_session" %in% names(rows)) rows$same_session else NA
    rows <- rows[c(columns, "same_session")]
    stopifnot(all(is.finite(rows$seconds_per_iteration_DAGAR) & rows$seconds_per_iteration_DAGAR > 0),
              all(is.finite(rows$seconds_per_iteration_CAR) & rows$seconds_per_iteration_CAR > 0))
    rows$DAGAR_over_CAR <- rows$seconds_per_iteration_DAGAR / rows$seconds_per_iteration_CAR
    rows
  })
  summary <- do.call(rbind, lapply(combined, function(rows) {
    data.frame(graph = rows$true_graph[[1L]], paired_replicates = nrow(rows),
      mean_seconds_per_iteration_DAGAR = mean(rows$seconds_per_iteration_DAGAR),
      mean_seconds_per_iteration_CAR = mean(rows$seconds_per_iteration_CAR),
      median_paired_DAGAR_over_CAR = stats::median(rows$DAGAR_over_CAR),
      pairs_split_across_sessions = if (all(is.na(rows$same_session))) NA_integer_ else sum(!rows$same_session))
  }))
  utils::write.csv(do.call(rbind, combined), file.path(output, "paired_timings.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(output, "timing_summary.csv"), row.names = FALSE)
}

assessment_scripts <- c(
  "Misspecified model/assessment.R",
  "Lee Mitchell comparison/assessment.R",
  "Multivariate Li comparison/Li_et_al_2015/assessment.R"
)

assess <- function(root, output) {
  expected <- sprintf("replicate_%03d.rds", replication_ids)
  for (path in file.path(root, design$source[design$performance], "replicates")) {
    files <- list.files(path, "^replicate_[0-9]{3}[.]rds$")
    if (!setequal(files, expected)) stop("Expected 100 complete replications in ", path, call. = FALSE)
  }
  for (script in assessment_scripts) run_script(root, script)
  simulation_create_directories(output)
  core <- file.path(root, "Misspecified model", "results", "r3", "assessment_r3")
  core_files <- c(paste0("table_S", c(1:11, "11a", 15), ".csv"), "source_manifest.csv",
                  "relative_offdiagonal_A.csv", "figure_S1_waic.csv",
                  "figure_S1_waic_densities_dagar_and_mcar.pdf")
  lee <- file.path(root, "Lee Mitchell comparison", "results", "tables")
  li <- file.path(root, "Multivariate Li comparison", "Li_et_al_2015", "results", "tables")
  lee_files <- c("table_S12_lee_mitchell_adjacency_comparison", "table_S13_lee_mitchell_boundary_comparison")
  li_file <- "table_S14_proposed_dgp_independent_car_fit"
  artifacts <- c(file.path(core, core_files),
                 file.path(lee, paste0(rep(lee_files, each = 2L), c(".csv", ".tex"))),
                 file.path(li, paste0(li_file, c(".csv", ".tex"))))
  if (!all(file.copy(artifacts, output, overwrite = TRUE))) stop("Could not collect all results.")
  write_timings(root, output)
  message("Simulation tables, figure and timing summaries are in ", output)
}

main <- function(mode) {
  if (identical(mode, "--plan")) {
    print(design[c("setting", "true_graph", "true_spatial", "fit_graph", "fit_spatial", "performance", "timing")],
          row.names = FALSE)
    cat("1,600 performance fits and 600 timing fits, with 300 shared: 1,900 distinct fits.\n")
    return(invisible(NULL))
  }
  if (length(mode) != 1L || !mode %in% c("--fit", "--assess")) {
    stop("Use --plan, --fit, or --assess. Only --fit runs MCMC.", call. = FALSE)
  }
  Sys.setenv(SIMULATION_CONTEXT_FILE = normalizePath(file.path(experiments, "common", "county_design.rds"), mustWork = TRUE))
  if (mode == "--fit") {
    # The assessment and first driver share the same location for these fits.
    Sys.unsetenv("IW_DAGAR_OUTPUT_DIR")
    return(invisible(fit()))
  }
  Sys.unsetenv(c("SIMULATION_MODE", "SIMULATION_REPLICATIONS", "SIMULATION_BURN",
                 "SIMULATION_RETAINED", "SIMULATION_THIN"))
  assess(experiments, file.path(experiments, "reproduced", "fresh"))
}

main(commandArgs(TRUE))
