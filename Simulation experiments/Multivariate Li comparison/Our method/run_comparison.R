rm(list = ls())

# Produces the replicate-level inputs for Supplementary Table S15 and the
# reported cross-disease-dependence ratios: independent fixed-adjacency CAR
# data are fitted with the proposed unstructured multivariate DAGAR model.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) file.path(dirname(sub("^--file=", "", script_arg[1L])), "..", "..", "..") else getwd()
while (!file.exists(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))

experiment_dir <- file.path(
  repo_root, "Simulation experiments", "Multivariate Li comparison", "Our method"
)
simulation_execute_cross_model(
  repo_root = repo_root,
  experiment_directory = experiment_dir,
  true_graph = "independent",
  true_spatial = "CAR",
  fit_graph = "unstructured",
  fit_spatial = "DAGAR",
  sampler_filename = "sampler_sim_gaussian_unstructured_DAGAR.cpp",
  experiment_label = "Li et al. comparison: independent CAR DGP fitted by our method"
)
