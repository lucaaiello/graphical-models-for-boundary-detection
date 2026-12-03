# Rebuild the main simulation summaries using the r3 fit sources in design.csv.
script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script)) {
  file.path(dirname(sub("^--file=", "", script[[1L]])), "..", "..")
} else {
  getwd()
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)
while (!file.exists(file.path(repo_root, "Simulation experiments", "design.csv"))) {
  parent <- dirname(repo_root)
  if (identical(parent, repo_root)) stop("Could not locate the repository root.", call. = FALSE)
  repo_root <- parent
}
experiments <- file.path(repo_root, "Simulation experiments")
source(file.path(experiments, "common", "simulation_helpers.R"))
source(file.path(experiments, "common", "assessment_helpers.R"))
simulation_require_packages(c("ggplot2", "Matrix"))

output <- file.path(experiments, "Misspecified model", "results", "r3", "assessment_r3")
simulation_create_directories(output)
write_table <- function(number, data) {
  utils::write.csv(data, file.path(output, paste0("table_S", number, ".csv")), row.names = FALSE)
}
graphs <- c("unstructured", "directed", "undirected")
display <- setNames(c("Unstructured", "Directed", "Undirected", "Independent"), c(graphs, "independent"))
design <- utils::read.csv(file.path(experiments, "design.csv"), encoding = "UTF-8")
design <- design[design$assessment == "main", ]
design <- design[order(design$setting), ]
stopifnot(identical(design$setting, seq_len(13L)))
fits <- lapply(seq_len(nrow(design)), function(i) {
  cell <- design[i, ]
  results <- assessment_read_results(file.path(experiments, cell$source, "replicates"), 100L)
  for (result in results) {
    meta <- result$metadata
    stopifnot(meta$true_graph == cell$true_graph, meta$fitted_graph == cell$fit_graph,
              meta$spatial_model == cell$fit_spatial,
              meta$mcmc$burn == 10000L, meta$mcmc$retained == 10000L, meta$mcmc$thin == 1L)
    if (!is.null(meta$revision$dataset)) {
      stopifnot(meta$revision$dataset$spatial == cell$true_spatial)
    }
    if (!is.null(meta$revision$task)) {
      stopifnot(meta$revision$task$true_spatial == cell$true_spatial)
    }
    if (cell$fit_graph == "unstructured") {
      stopifnot(identical(meta$revision$iw, list(df = 6, scale = 0.2)))
    }
  }
  results
})
utils::write.csv(design, file.path(output, "source_manifest.csv"), row.names = FALSE)
context <- readRDS(file.path(experiments, "common", "county_design.rds"))[["4"]]
unstructured_dagar <- c(1L, 4L, 7L)
matching_dagar <- c(1L, 5L, 9L)
matching_car <- 10:12

fdr_ids <- unique(c(unstructured_dagar, matching_dagar, matching_car))
fdr <- setNames(lapply(fits[fdr_ids], assessment_r3_fdr_performance), fdr_ids)
for (a in fdr) stopifnot(all(a$posterior_fdr <= 0.05 | is.nan(a$posterior_fdr)))

boundary_table <- function(cells, metric) {
  wide <- lapply(cells, function(i) {
    results <- if (metric == "rank") {
      assessment_boundary_performance(fits[[i]], "top", thresholds = seq(85L, 105L, 5L))
    } else if (metric == "adjacency") {
      assessment_adjacency_performance(fits[[i]], context)
    } else {
      fdr[[as.character(i)]]
    }
    results$graph <- unname(display[design$true_graph[[i]]])
    keys <- if (metric == "rank") c("graph", "threshold") else "graph"
    assessment_wide_performance(results, keys)
  })
  do.call(rbind, wide)
}
waic_values <- function(cell) vapply(fits[[cell]], function(result) result$waic, numeric(1L))
waic <- matrix(vapply(1:9, function(i) mean(waic_values(i)), numeric(1L)),
               nrow = 3L, byrow = TRUE, dimnames = list(NULL, graphs))
write_table(1, data.frame(graph = unname(display[graphs]), sweep(waic, 1L, diag(waic), "-")))
write_table(2, boundary_table(unstructured_dagar, "fdr"))
write_table(3, boundary_table(unstructured_dagar, "rank"))
write_table(4, boundary_table(unstructured_dagar, "adjacency"))

rmse <- lapply(1:9, function(i) {
  error <- c(assessment_rmse(fits[[i]]), A = NA_real_, kappa = NA_real_, rho_dis = NA_real_)
  if (i %in% matching_dagar) {
    error[[c("A", "kappa", "rho_dis")[[match(i, matching_dagar)]]]] <- assessment_dependence_rmse(fits[[i]])
  }
  error
})
write_table(5, data.frame(parameter = names(rmse[[1L]]), do.call(cbind, rmse)))

write_table(6, boundary_table(matching_dagar, "fdr"))
write_table(7, boundary_table(matching_dagar, "rank"))
write_table(8, boundary_table(matching_car, "fdr"))
write_table(9, boundary_table(matching_car, "rank"))
write_table(10, boundary_table(matching_dagar, "adjacency"))
write_table(11, boundary_table(matching_car, "adjacency"))
write_table("11a", do.call(rbind, lapply(c(matching_dagar, matching_car, 4L, 7L), function(i) {
  data.frame(spatial = design$fit_spatial[[i]], true_graph = unname(display[design$true_graph[[i]]]),
             fit_graph = unname(display[design$fit_graph[[i]]]), fdr[[as.character(i)]])
})))

reverse_li <- assessment_boundary_performance(fits[[13L]], "top", thresholds = seq(45L, 105L, 5L))
write_table(15, assessment_wide_performance(reverse_li, "threshold"))
utils::write.csv(assessment_relative_offdiagonal(fits[[13L]]),
                 file.path(output, "relative_offdiagonal_A.csv"), row.names = FALSE)

figure_data <- do.call(rbind, lapply(c(matching_dagar, matching_car), function(i) {
  data.frame(replicate = seq_along(fits[[i]]), graph = unname(display[design$true_graph[[i]]]),
             spatial_model = design$fit_spatial[[i]], waic = waic_values(i))
}))
utils::write.csv(figure_data, file.path(output, "figure_S1_waic.csv"), row.names = FALSE)
medians <- stats::aggregate(waic ~ graph + spatial_model, figure_data, stats::median)
figure <- ggplot2::ggplot(figure_data, ggplot2::aes(x = waic, colour = graph, fill = graph)) +
  ggplot2::geom_density(alpha = 0.12, linewidth = 0.8) +
  ggplot2::geom_vline(data = medians, ggplot2::aes(xintercept = waic, colour = graph),
                      linetype = "dotted", linewidth = 0.7, show.legend = FALSE) +
  ggplot2::facet_wrap(~spatial_model, nrow = 1L, scales = "free") +
  ggplot2::labs(x = "WAIC", y = "Density", colour = "Disease graph", fill = "Disease graph") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(output, "figure_S1_waic_densities_dagar_and_mcar.pdf"),
                figure, width = 10, height = 4.8, units = "in")
cat("Wrote the r3 summaries for the original design to ", output, "\n", sep = "")
