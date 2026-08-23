rm(list = ls())

# Produces the unstructured-MCAR inputs to Supplementary Tables S8, S9, and
# S11 and the CAR panel of Figure S1. Assessment artifacts are written by
# assessment.R after all three MCAR scripts have completed.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) file.path(dirname(sub("^--file=", "", script_arg[1L])), "..", "..") else getwd()
while (!file.exists(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))

experiment_dir <- file.path(repo_root, "Simulation experiments", "MCAR comparison")
simulation_execute_matching(
  repo_root = repo_root,
  experiment_directory = experiment_dir,
  graph_kind = "unstructured",
  spatial_kind = "CAR",
  sampler_filename = "sampler_sim_gaussian_unstructured_CAR.cpp",
  experiment_label = "MCAR comparison: unstructured disease graph"
)
