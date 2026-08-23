rm(list = ls())

# Supplementary Table S14: fixed-T boundary recovery when proposed-model data
# are fitted by the independent fixed-adjacency CAR comparison.
# Additional reproducibility output: ESS, MCSE, acceptance, and runtime summaries.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) file.path(dirname(sub("^--file=", "", script_arg[1L])), "..", "..", "..") else getwd()
while (!file.exists(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))
source(file.path(repo_root, "Simulation experiments", "common", "assessment_helpers.R"))

experiment_dir <- file.path(
  repo_root, "Simulation experiments", "Multivariate Li comparison", "Li_et_al_2015"
)
results_root <- file.path(experiment_dir, "results")
setting <- "true_unstructured_dagar_fit_independent_car"
results <- assessment_read_results(file.path(results_root, setting, "replicates"))
table_dir <- file.path(results_root, "tables")
diagnostic_dir <- file.path(results_root, "diagnostics")
simulation_create_directories(c(table_dir, diagnostic_dir))

performance <- assessment_boundary_performance(
  results, "top", thresholds = seq(45, 105, by = 5)
)
table_S14 <- assessment_wide_performance(performance, "threshold")
table_S14 <- table_S14[c(
  "threshold", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S14 - independent-CAR fit to proposed-model data -
assessment_save_table(
  table_S14, table_dir, "table_S14_proposed_dgp_independent_car_fit",
  "Boundary detection when data are generated under the proposed multivariate model and fitted using independent fixed-adjacency CAR models.",
  "tab:simulation_li_independent_car",
  column_names = c("T", rep(c("Specificity", "Sensitivity"), 4))
)
assessment_save_diagnostics(list(proposed_dgp_independent_car_fit = results), diagnostic_dir)
message("Li et al. comparison assessment artifacts written to: ", results_root)
