rm(list = ls())

# Supplementary Tables S1--S5: the complete 3 x 3 disease-graph experiment.
# Supplementary Tables S6, S7, and S10: correctly specified DAGAR subsets.
# Supplementary Figure S1: DAGAR and MCAR WAIC densities (requires completion
# of the sibling MCAR comparison experiment and its assessment.R script).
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
simulation_require_packages("ggplot2")

experiment_dir <- file.path(repo_root, "Simulation experiments", "Misspecified model")
results_root <- file.path(experiment_dir, "results")
table_dir <- file.path(results_root, "tables")
figure_dir <- file.path(results_root, "figures")
diagnostic_dir <- file.path(results_root, "diagnostics")
simulation_create_directories(c(table_dir, figure_dir, diagnostic_dir))

graphs <- c("unstructured", "directed", "undirected")
display_graph <- setNames(c("Unstructured", "Directed", "Undirected"), graphs)
result_sets <- list()
for (true_graph in graphs) {
  for (fit_graph in graphs) {
    key <- paste(true_graph, fit_graph, sep = "__")
    result_sets[[key]] <- assessment_read_results(file.path(
      results_root, paste0("true_", true_graph), paste0("fit_", fit_graph), "replicates"
    ))
  }
}
context <- simulation_context(4L)

# Table S1: mean WAIC differences relative to the correctly specified fit.
waic_means <- matrix(NA_real_, 3L, 3L, dimnames = list(graphs, graphs))
waic_values <- list()
for (true_graph in graphs) {
  for (fit_graph in graphs) {
    key <- paste(true_graph, fit_graph, sep = "__")
    values <- vapply(result_sets[[key]], function(x) x$waic, numeric(1))
    waic_means[true_graph, fit_graph] <- mean(values)
    waic_values[[key]] <- data.frame(
      replicate = vapply(result_sets[[key]], function(x) x$metadata$replicate, integer(1)),
      true_graph = true_graph,
      fit_graph = fit_graph,
      spatial_model = "DAGAR",
      waic = values
    )
  }
}
waic_difference <- sweep(waic_means, 1L, diag(waic_means), "-")
table_S1 <- data.frame(
  true_graph = display_graph[rownames(waic_difference)],
  unstructured = waic_difference[, "unstructured"],
  directed = waic_difference[, "directed"],
  undirected = waic_difference[, "undirected"],
  row.names = NULL
)
# RESULT: Supplementary Table S1 - WAIC differences ---------------------------
assessment_save_table(
  table_S1, table_dir, "table_S1_waic_relative_differences",
  "WAIC relative differences for the 3 by 3 disease-graph simulation grid.",
  "tab:simulation_waic_differences",
  digits = 2L,
  column_names = c("True/Fit", "Unstructured", "Directed", "Undirected")
)
utils::write.csv(do.call(rbind, waic_values),
                 file.path(table_dir, "figure_S1_dagar_waic_values.csv"), row.names = FALSE)

# Tables S2--S4: use the unstructured fitted graph for all three DGPs.
unstructured_fit_sets <- setNames(lapply(graphs, function(true_graph) {
  result_sets[[paste(true_graph, "unstructured", sep = "__")]]
}), graphs)
fdr_unstructured <- do.call(rbind, lapply(graphs, function(true_graph) {
  value <- assessment_boundary_performance(unstructured_fit_sets[[true_graph]], "fdr")
  value$true_graph <- display_graph[[true_graph]]
  value
}))
table_S2 <- assessment_wide_performance(fdr_unstructured, "true_graph")
table_S2 <- table_S2[c(
  "true_graph", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S2 - unstructured-fit FDR boundaries ------------
assessment_save_table(
  table_S2, table_dir, "table_S2_unstructured_fit_fdr_boundary_detection",
  "Boundary detection under the three true disease graphs using the unstructured graph fit and the posterior-FDR rule.",
  "tab:simulation_unstructured_fit_fdr",
  column_names = c("True disease graph", rep(c("Specificity", "Sensitivity"), 4))
)

threshold_unstructured <- do.call(rbind, lapply(graphs, function(true_graph) {
  value <- assessment_boundary_performance(
    unstructured_fit_sets[[true_graph]], "top", thresholds = c(85, 90, 95, 100, 105)
  )
  value$true_graph <- display_graph[[true_graph]]
  value
}))
table_S3 <- assessment_wide_performance(threshold_unstructured, c("true_graph", "threshold"))
table_S3 <- table_S3[c(
  "true_graph", "threshold",
  as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S3 - unstructured-fit fixed-T boundaries --------
assessment_save_table(
  table_S3, table_dir, "table_S3_unstructured_fit_threshold_boundary_detection",
  "Boundary detection under the three true disease graphs using the unstructured graph fit and fixed numbers of selected edges.",
  "tab:simulation_unstructured_fit_threshold",
  column_names = c("True disease graph", "T", rep(c("Specificity", "Sensitivity"), 4))
)

adjacency_unstructured <- do.call(rbind, lapply(graphs, function(true_graph) {
  value <- assessment_adjacency_performance(unstructured_fit_sets[[true_graph]], context)
  value$true_graph <- display_graph[[true_graph]]
  value
}))
table_S4 <- assessment_wide_performance(adjacency_unstructured, "true_graph")
table_S4 <- table_S4[c(
  "true_graph", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S4 - unstructured-fit adjacency recovery --------
assessment_save_table(
  table_S4, table_dir, "table_S4_unstructured_fit_adjacency_recovery",
  "Adjacency recovery under the three true disease graphs using the unstructured graph fit.",
  "tab:simulation_unstructured_fit_adjacency",
  column_names = c("True disease graph", rep(c("Specificity", "Sensitivity"), 4))
)

# Table S5: root median squared errors for all common model parameters.
parameter_order <- c(
  "beta", paste0("phi", 1:4), paste0("gamma", 1:4),
  "theta", "taud", "v", "taus", "rho", "eta", "A", "alpha", "rho_disease"
)
parameter_display <- c(
  beta = "$\\beta$", phi1 = "$\\phi_1$", phi2 = "$\\phi_2$",
  phi3 = "$\\phi_3$", phi4 = "$\\phi_4$", gamma1 = "$\\gamma_1$",
  gamma2 = "$\\gamma_2$", gamma3 = "$\\gamma_3$", gamma4 = "$\\gamma_4$",
  theta = "$\\theta$", taud = "$\\tau_{dis}$", v = "$V$", taus = "$\\tau$",
  rho = "$\\rho$", eta = "$\\eta$", A = "$A$", alpha = "$\\alpha$",
  rho_disease = "$\\rho_{dis}$"
)
rmse_matrix <- matrix(
  NA_real_, length(parameter_order), 9L,
  dimnames = list(parameter_order, character(9L))
)
column <- 1L
for (true_graph in graphs) {
  for (fit_graph in graphs) {
    key <- paste(true_graph, fit_graph, sep = "__")
    common <- assessment_rmse(result_sets[[key]])
    rmse_matrix[names(common), column] <- common
    if (identical(true_graph, fit_graph)) {
      dependence_name <- c(
        unstructured = "A", directed = "alpha", undirected = "rho_disease"
      )[[fit_graph]]
      rmse_matrix[dependence_name, column] <-
        assessment_dependence_rmse(result_sets[[key]])
    }
    colnames(rmse_matrix)[column] <- paste0(true_graph, "_", fit_graph)
    column <- column + 1L
  }
}
table_S5 <- data.frame(parameter = unname(parameter_display[parameter_order]), rmse_matrix,
                       check.names = FALSE, row.names = NULL)
# RESULT: Supplementary Table S5 - parameter root median squared errors --------
assessment_save_table(
  table_S5, table_dir, "table_S5_root_median_squared_error",
  "Root median squared error for model parameters under all disease-graph simulation settings.",
  "tab:simulation_rmse",
  column_names = c(
    "Parameter",
    paste(rep(unname(display_graph), each = 3L),
          rep(unname(display_graph), times = 3L), sep = " / ")
  )
)

# Tables S6, S7, and S10: correctly specified DAGAR fits (diagonal of grid).
matching_sets <- setNames(lapply(graphs, function(graph) {
  result_sets[[paste(graph, graph, sep = "__")]]
}), graphs)
matching_fdr <- do.call(rbind, lapply(graphs, function(graph) {
  value <- assessment_boundary_performance(matching_sets[[graph]], "fdr")
  value$graph <- display_graph[[graph]]
  value
}))
table_S6 <- assessment_wide_performance(matching_fdr, "graph")
table_S6 <- table_S6[c(
  "graph", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S6 - matching-DAGAR FDR boundaries --------------
assessment_save_table(
  table_S6, table_dir, "table_S6_dagar_fdr_boundary_detection",
  "Boundary detection with DAGAR spatial dependence under the corresponding true disease-graph model and the posterior-FDR rule.",
  "tab:simulation_dagar_fdr",
  column_names = c("Disease graph", rep(c("Specificity", "Sensitivity"), 4))
)

matching_threshold <- do.call(rbind, lapply(graphs, function(graph) {
  value <- assessment_boundary_performance(
    matching_sets[[graph]], "top", thresholds = c(85, 90, 95, 100, 105)
  )
  value$graph <- display_graph[[graph]]
  value
}))
table_S7 <- assessment_wide_performance(matching_threshold, c("graph", "threshold"))
table_S7 <- table_S7[c(
  "graph", "threshold",
  as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S7 - matching-DAGAR fixed-T boundaries ----------
assessment_save_table(
  table_S7, table_dir, "table_S7_dagar_threshold_boundary_detection",
  "Boundary detection with DAGAR spatial dependence under the corresponding true disease-graph model for fixed numbers of selected edges.",
  "tab:simulation_dagar_threshold",
  column_names = c("Disease graph", "T", rep(c("Specificity", "Sensitivity"), 4))
)

matching_adjacency <- do.call(rbind, lapply(graphs, function(graph) {
  value <- assessment_adjacency_performance(matching_sets[[graph]], context)
  value$graph <- display_graph[[graph]]
  value
}))
table_S10 <- assessment_wide_performance(matching_adjacency, "graph")
table_S10 <- table_S10[c(
  "graph", as.vector(rbind(paste0("specificity_d", 1:4), paste0("sensitivity_d", 1:4)))
)]
# RESULT: Supplementary Table S10 - matching-DAGAR adjacency recovery ---------
assessment_save_table(
  table_S10, table_dir, "table_S10_dagar_adjacency_recovery",
  "Adjacency recovery with DAGAR spatial dependence under the corresponding true disease-graph model.",
  "tab:simulation_dagar_adjacency",
  column_names = c("Disease graph", rep(c("Specificity", "Sensitivity"), 4))
)

# Figure S1: correctly specified DAGAR and MCAR WAIC distributions.
dagar_waic <- do.call(rbind, lapply(graphs, function(graph) {
  results <- matching_sets[[graph]]
  data.frame(
    replicate = vapply(results, function(x) x$metadata$replicate, integer(1)),
    graph = display_graph[[graph]],
    spatial_model = "DAGAR",
    waic = vapply(results, function(x) x$waic, numeric(1))
  )
}))
mcar_waic_file <- file.path(
  repo_root, "Simulation experiments", "MCAR comparison", "results", "tables",
  "figure_S1_mcar_waic_values.csv"
)
if (!file.exists(mcar_waic_file)) {
  stop(
    "Figure S1 requires the MCAR assessment output: ", mcar_waic_file,
    ". Run MCAR comparison/assessment.R first.", call. = FALSE
  )
}
mcar_waic <- utils::read.csv(mcar_waic_file, stringsAsFactors = FALSE)
unknown_mcar_graphs <- setdiff(unique(mcar_waic$graph), unname(display_graph))
if (length(unknown_mcar_graphs)) {
  stop(
    "Figure S1 MCAR input contains unexpected disease-graph labels: ",
    paste(unknown_mcar_graphs, collapse = ", "),
    call. = FALSE
  )
}
combined_waic <- rbind(dagar_waic, mcar_waic[names(dagar_waic)])
# RESULT SOURCE: Supplementary Figure S1 - combined DAGAR and MCAR WAIC values -
utils::write.csv(combined_waic,
                 file.path(table_dir, "figure_S1_waic_values_dagar_and_mcar.csv"), row.names = FALSE)
medians <- stats::aggregate(waic ~ graph + spatial_model, combined_waic, stats::median)
figure_S1 <- ggplot2::ggplot(
  combined_waic, ggplot2::aes(x = waic, colour = graph, fill = graph)
) +
  ggplot2::geom_density(alpha = 0.12, linewidth = 0.8) +
  ggplot2::geom_vline(
    data = medians,
    ggplot2::aes(xintercept = waic, colour = graph),
    linetype = "dotted", linewidth = 0.7, show.legend = FALSE
  ) +
  ggplot2::facet_wrap(~spatial_model, nrow = 1L, scales = "free") +
  ggplot2::labs(x = "WAIC", y = "Density", colour = "Disease graph", fill = "Disease graph") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
# RESULT: Supplementary Figure S1 - DAGAR and MCAR WAIC densities -------------
ggplot2::ggsave(
  file.path(figure_dir, "figure_S1_waic_densities_dagar_and_mcar.pdf"),
  figure_S1, width = 10, height = 4.8, units = "in"
)

assessment_save_diagnostics(result_sets, diagnostic_dir)
message("Misspecified-model assessment artifacts written to: ", results_root)
