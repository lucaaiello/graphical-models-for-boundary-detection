rm(list = ls())

# Supplementary Table S12: adjacency recovery for our method and Lee--Mitchell.
# Supplementary Table S13: fixed-T boundary recovery for both methods.
# Additional reproducibility output: ESS, MCSE, acceptance, and runtime summaries.

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) file.path(dirname(sub("^--file=", "", script_arg[1L])), "..", "..") else getwd()
while (!file.exists(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))
source(file.path(repo_root, "Simulation experiments", "common", "assessment_helpers.R"))

experiment_dir <- file.path(repo_root, "Simulation experiments", "Lee Mitchell comparison")
results_root <- file.path(experiment_dir, "results")
table_dir <- file.path(results_root, "tables")
diagnostic_dir <- file.path(results_root, "diagnostics")
simulation_create_directories(c(table_dir, diagnostic_dir))
context <- simulation_context(1L)
our_results <- assessment_read_results(file.path(results_root, "our_method", "replicates"))
lee_results <- assessment_read_results(file.path(results_root, "lee_mitchell", "replicates"))

our_adjacency <- assessment_adjacency_performance(our_results, context)
lee_adjacency_metrics <- t(vapply(lee_results, function(result) {
  truth <- result$truth$W[[1L]][context$edges]
  assessment_confusion(result$posterior_adjacency[1L, ], truth)
}, numeric(2)))
table_S12 <- data.frame(
  method = c("Our method", "Lee and Mitchell (2012)"),
  specificity = c(our_adjacency$specificity, mean(lee_adjacency_metrics[, "specificity"])),
  sensitivity = c(our_adjacency$sensitivity, mean(lee_adjacency_metrics[, "sensitivity"]))
)
# RESULT: Supplementary Table S12 - Lee--Mitchell adjacency comparison --------
assessment_save_table(
  table_S12, table_dir, "table_S12_lee_mitchell_adjacency_comparison",
  "Adjacency detection comparison between our method and Lee and Mitchell (2012).",
  "tab:simulation_lee_mitchell_adjacency",
  column_names = c("Method", "Specificity", "Sensitivity")
)

thresholds <- seq(45, 105, by = 5)
our_performance <- assessment_wide_performance(
  assessment_boundary_performance(our_results, "top", thresholds), "threshold"
)
lee_performance <- assessment_wide_performance(
  assessment_boundary_performance(lee_results, "top", thresholds), "threshold"
)
mean_selected_boundaries <- function(results, thresholds) {
  vapply(thresholds, function(threshold) {
    counts <- vapply(results, function(result) {
      sum(assessment_select_top(result$boundary_probabilities[1L, ], threshold))
    }, integer(1L))
    mean(counts)
  }, numeric(1L))
}
table_S13 <- data.frame(
  T = thresholds,
  our_selected = mean_selected_boundaries(our_results, thresholds),
  our_specificity = our_performance$specificity_d1,
  our_sensitivity = our_performance$sensitivity_d1,
  lee_selected = mean_selected_boundaries(lee_results, thresholds),
  lee_specificity = lee_performance$specificity_d1,
  lee_sensitivity = lee_performance$sensitivity_d1
)
# RESULT: Supplementary Table S13 - Lee--Mitchell boundary comparison ---------
assessment_save_table(
  table_S13, table_dir, "table_S13_lee_mitchell_boundary_comparison",
  paste(
    "Boundary detection comparison between our method and Lee and Mitchell (2012).",
    "Selected counts, specificity, and sensitivity are averaged over the simulated datasets.",
    "All ties at each rank cutoff are retained."
  ),
  "tab:simulation_lee_mitchell_boundaries",
  column_names = c(
    "T", "Our mean selected", "Our specificity", "Our sensitivity",
    "Lee--Mitchell mean selected", "Lee--Mitchell specificity", "Lee--Mitchell sensitivity"
  )
)
assessment_save_diagnostics(
  list(our_method = our_results, lee_mitchell = lee_results), diagnostic_dir
)
message("Lee--Mitchell assessment artifacts written to: ", results_root)
