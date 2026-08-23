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

experiment_dir <- file.path(
  repo_root, "Simulation experiments", "Multivariate Li comparison", "Our method"
)
results_root <- file.path(experiment_dir, "results")
setting <- "true_independent_car_fit_unstructured_dagar"
results <- assessment_read_results(file.path(results_root, setting, "replicates"))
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

dependence_matrices <- lapply(results, function(result) {
  values <- result$posterior_means$dependence
  A <- matrix(0, 4, 4)
  index <- 1L
  for (row in 1:4) {
    for (column in 1:row) {
      A[row, column] <- values[index]
      index <- index + 1L
    }
  }
  A
})
mean_A <- Reduce("+", dependence_matrices) / length(dependence_matrices)
# Match the reported calculation exactly: first average the posterior-mean
# Cholesky matrices across replicates, then scale by the median diagonal of
# that averaged matrix.
diagonal_scale <- stats::median(abs(diag(mean_A)))
relative_A <- abs(mean_A) / diagonal_scale
relative_A[upper.tri(relative_A, diag = TRUE)] <- NA_real_
dependence_pairs <- which(lower.tri(relative_A), arr.ind = TRUE)
relative_table <- data.frame(
  row = dependence_pairs[, 1L],
  column = dependence_pairs[, 2L],
  relative_magnitude = relative_A[dependence_pairs],
  row.names = NULL
)
# RESULT NUMBER: Supplementary Section S5.4 - relative Cholesky magnitudes -----
assessment_save_table(
  relative_table, table_dir, "section_S5_4_relative_offdiagonal_A_magnitudes",
  "Relative absolute magnitudes of off-diagonal elements of the posterior mean Cholesky factor when data are generated independently.",
  "tab:simulation_li_relative_A",
  digits = 6L,
  column_names = c("Row", "Column", "Relative magnitude")
)
assessment_save_diagnostics(list(independent_car_dgp_proposed_fit = results), diagnostic_dir)
message("Our-method comparison assessment artifacts written to: ", results_root)
