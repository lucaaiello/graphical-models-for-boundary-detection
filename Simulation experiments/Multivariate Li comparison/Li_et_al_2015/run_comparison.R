rm(list = ls())

# Produces the replicate-level inputs for Supplementary Table S14: data are
# generated under the proposed unstructured multivariate DAGAR model and fitted
# with four independent fixed-adjacency CAR components.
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
  repo_root, "Simulation experiments", "Multivariate Li comparison", "Li_et_al_2015"
)
simulation_execute_cross_model(
  repo_root = repo_root,
  experiment_directory = experiment_dir,
  true_graph = "unstructured",
  true_spatial = "DAGAR",
  fit_graph = "independent",
  fit_spatial = "CAR",
  sampler_filename = "sampler_sim_gaussian_unstructured_CAR_indep.cpp",
  experiment_label = "Li et al. comparison: proposed DGP fitted by independent CAR"
)
