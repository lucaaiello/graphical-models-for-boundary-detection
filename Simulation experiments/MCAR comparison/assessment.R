rm(list = ls())

# Supplementary Table S8: FDR boundary detection under matching MCAR models.
# Supplementary Table S9: fixed-T boundary detection under matching MCAR models.
# Supplementary Table S11: adjacency recovery under matching MCAR models.
# Figure S1 input: CAR WAIC values (the combined figure is produced by the
# Misspecified model/assessment.R script after both experiments are complete).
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

experiments <- file.path(repo_root, "Simulation experiments")
experiment_dir <- file.path(experiments, "MCAR comparison")
results_root <- file.path(experiment_dir, "results")
table_dir <- file.path(results_root, "tables")
diagnostic_dir <- file.path(results_root, "diagnostics")
simulation_create_directories(c(table_dir, diagnostic_dir))

graphs <- c("unstructured", "directed", "undirected")
display_graph <- setNames(c("Unstructured", "Directed", "Undirected"), graphs)
design <- utils::read.csv(file.path(experiments, "design.csv"), encoding = "UTF-8")
matching <- subset(design, performance & true_spatial == "CAR" & fit_spatial == "CAR" &
                     true_graph == fit_graph)
stopifnot(nrow(matching) == length(graphs), setequal(matching$true_graph, graphs))
result_sets <- setNames(lapply(graphs, function(graph) {
  assessment_read_results(
    file.path(experiments, matching$source[matching$true_graph == graph], "replicates")
  )
}), graphs)
context <- readRDS(file.path(experiments, "common", "county_design.rds"))[["4"]]

fdr_long <- do.call(rbind, lapply(graphs, function(graph) {
  value <- assessment_r3_fdr_performance(result_sets[[graph]])
  value$graph <- display_graph[[graph]]
  value
}))
fdr_table <- assessment_wide_performance(fdr_long, "graph")
fdr_table <- fdr_table[c(
  "graph", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S8 - MCAR posterior-FDR boundary detection -------
assessment_save_table(
  fdr_table, table_dir, "table_S8_mcar_fdr_boundary_detection",
  "Boundary detection with MCAR spatial dependence under the corresponding true disease-graph model and the posterior-FDR rule.",
  "tab:simulation_mcar_fdr",
  column_names = c("Disease graph", rep(c("Specificity", "Sensitivity"), 4))
)

threshold_long <- do.call(rbind, lapply(graphs, function(graph) {
  value <- assessment_boundary_performance(
    result_sets[[graph]], "top", thresholds = c(85, 90, 95, 100, 105)
  )
  value$graph <- display_graph[[graph]]
  value
}))
threshold_table <- assessment_wide_performance(threshold_long, c("graph", "threshold"))
threshold_table <- threshold_table[c(
  "graph", "threshold",
  as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S9 - MCAR fixed-T boundary detection -------------
assessment_save_table(
  threshold_table, table_dir, "table_S9_mcar_threshold_boundary_detection",
  "Boundary detection with MCAR spatial dependence under the corresponding true disease-graph model for fixed numbers of selected edges.",
  "tab:simulation_mcar_threshold",
  column_names = c("Disease graph", "T", rep(c("Specificity", "Sensitivity"), 4))
)

adjacency_long <- do.call(rbind, lapply(graphs, function(graph) {
  value <- assessment_adjacency_performance(result_sets[[graph]], context)
  value$graph <- display_graph[[graph]]
  value
}))
adjacency_table <- assessment_wide_performance(adjacency_long, "graph")
adjacency_table <- adjacency_table[c(
  "graph", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S11 - MCAR adjacency recovery --------------------
assessment_save_table(
  adjacency_table, table_dir, "table_S11_mcar_adjacency_recovery",
  "Adjacency recovery with MCAR spatial dependence under the corresponding true disease-graph model.",
  "tab:simulation_mcar_adjacency",
  column_names = c("Disease graph", rep(c("Specificity", "Sensitivity"), 4))
)

waic <- do.call(rbind, lapply(graphs, function(graph) {
  data.frame(
    replicate = vapply(result_sets[[graph]], function(x) x$metadata$replicate, integer(1)),
    graph = display_graph[[graph]],
    spatial_model = "MCAR",
    waic = vapply(result_sets[[graph]], function(x) x$waic, numeric(1))
  )
}))
# RESULT SOURCE: Supplementary Figure S1 - MCAR WAIC values --------------------
utils::write.csv(waic, file.path(table_dir, "figure_S1_mcar_waic_values.csv"), row.names = FALSE)
assessment_save_diagnostics(result_sets, diagnostic_dir)
message("MCAR assessment artifacts written to: ", results_root)
