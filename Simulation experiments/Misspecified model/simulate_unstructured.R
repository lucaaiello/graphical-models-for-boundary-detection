rm(list = ls())

# Generates each unstructured-DAGAR dataset once, then fits the unstructured,
# directed, and undirected disease-graph models sequentially. These compact
# outputs feed Supplementary Tables S1--S7 and S10 and Figure S1.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) file.path(dirname(sub("^--file=", "", script_arg[1L])), "..", "..") else getwd()
while (!file.exists(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R"))

experiment_dir <- file.path(repo_root, "Simulation experiments", "Misspecified model")
simulation_execute_misspecified(
  repo_root = repo_root,
  experiment_directory = experiment_dir,
  true_graph = "unstructured",
  experiment_label = "Disease-graph misspecification: unstructured DGP"
)
