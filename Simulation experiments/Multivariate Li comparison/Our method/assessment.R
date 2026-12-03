rm(list = ls())

# Supplementary Table S15: fixed-T boundary recovery when independent-CAR data
# are fitted by the proposed model.
# Supplementary Section S5.4 number: relative off-diagonal Cholesky magnitudes.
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

experiments <- file.path(repo_root, "Simulation experiments")
experiment_dir <- file.path(experiments, "Multivariate Li comparison", "Our method")
results_root <- file.path(experiment_dir, "results")
design <- utils::read.csv(file.path(experiments, "design.csv"), encoding = "UTF-8")
setting <- subset(design, performance & true_graph == "independent" & true_spatial == "CAR" &
                    fit_graph == "unstructured" & fit_spatial == "DAGAR")
stopifnot(nrow(setting) == 1L)
results <- assessment_read_results(file.path(experiments, setting$source, "replicates"))
stopifnot(all(vapply(results, function(result) {
  identical(result$metadata$revision$iw, list(df = 6, scale = 0.2))
}, logical(1L))))
table_dir <- file.path(results_root, "tables")
diagnostic_dir <- file.path(results_root, "diagnostics")
simulation_create_directories(c(table_dir, diagnostic_dir))

performance <- assessment_boundary_performance(
  results, "top", thresholds = seq(45, 105, by = 5)
)
table_S15 <- assessment_wide_performance(performance, "threshold")
table_S15 <- table_S15[c(
  "threshold", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S15 - proposed fit to independent-CAR data -------
assessment_save_table(
  table_S15, table_dir, "table_S15_independent_car_dgp_proposed_fit",
  "Boundary detection when data are generated under independent fixed-adjacency CAR models and fitted using the proposed multivariate DAGAR model.",
  "tab:simulation_li_proposed_fit",
  column_names = c("T", rep(c("Specificity", "Sensitivity"), 4))
)

# RESULT NUMBER: Supplementary Section S5.4 - relative Cholesky magnitudes -----
assessment_save_table(
  assessment_relative_offdiagonal(results), table_dir, "section_S5_4_relative_offdiagonal_A_magnitudes",
  "Relative absolute magnitudes of off-diagonal elements of the posterior mean Cholesky factor when data are generated independently.",
  "tab:simulation_li_relative_A",
  digits = 6L,
  column_names = c("Row", "Column", "Relative magnitude")
)
assessment_save_diagnostics(list(independent_car_dgp_proposed_fit = results), diagnostic_dir)
message("Our-method comparison assessment artifacts written to: ", results_root)
