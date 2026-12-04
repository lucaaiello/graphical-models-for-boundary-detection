# Shared assessment helpers for simulation tables, diagnostics, and Figure S1.

assessment_read_results <- function(
    directory, expected = simulation_settings()$replications) {
  files <- sort(list.files(directory, pattern = "^replicate_[0-9]{3}[.]rds$", full.names = TRUE))
  if (!length(files)) stop("No replicate files found in: ", directory, call. = FALSE)
  if (!is.null(expected) && length(files) != expected) {
    stop(
      "Expected ", expected, " replicate files in ", directory,
      " but found ", length(files), ".", call. = FALSE
    )
  }
  results <- lapply(files, readRDS)
  ids <- vapply(results, function(x) x$metadata$replicate, integer(1))
  if (anyDuplicated(ids)) stop("Duplicate replicate identifiers in: ", directory, call. = FALSE)
  if (!identical(sort(ids), seq_len(length(ids)))) {
    stop("Replicate identifiers are not the complete sequence 1, ..., n in: ",
         directory, call. = FALSE)
  }
  results[order(ids)]
}

assessment_confusion <- function(selected, truth) {
  selected <- as.logical(selected)
  truth <- as.logical(truth)
  tp <- sum(selected & truth)
  tn <- sum(!selected & !truth)
  fp <- sum(selected & !truth)
  fn <- sum(!selected & truth)
  c(
    specificity = if (tn + fp) tn / (tn + fp) else NA_real_,
    sensitivity = if (tp + fn) tp / (tp + fn) else NA_real_
  )
}

assessment_select_top <- function(probabilities, number) {
  if (number < 1L) return(rep(FALSE, length(probabilities)))
  number <- min(as.integer(number), length(probabilities))
  threshold <- sort(probabilities, decreasing = TRUE)[number]
  probabilities >= threshold
}

assessment_select_fdr <- function(probabilities, level = 0.05) {
  ordered <- sort(probabilities, decreasing = TRUE)
  estimated_fdr <- cumsum(1 - ordered) / seq_along(ordered)
  eligible <- which(estimated_fdr <= level)
  if (!length(eligible)) return(rep(FALSE, length(probabilities)))
  threshold <- ordered[max(eligible)]
  probabilities >= threshold
}

assessment_boundary_performance <- function(results, method = c("fdr", "top"),
                                            thresholds = NULL, fdr_level = 0.05) {
  method <- match.arg(method)
  q <- nrow(results[[1L]]$boundary_probabilities)
  thresholds <- if (identical(method, "fdr")) NA_integer_ else as.integer(thresholds)
  rows <- list()
  row_index <- 1L
  for (threshold in thresholds) {
    metrics <- array(NA_real_, c(length(results), q, 2L))
    for (replicate in seq_along(results)) {
      result <- results[[replicate]]
      for (disease in seq_len(q)) {
        selected <- if (identical(method, "fdr")) {
          assessment_select_fdr(result$boundary_probabilities[disease, ], fdr_level)
        } else {
          assessment_select_top(result$boundary_probabilities[disease, ], threshold)
        }
        metrics[replicate, disease, ] <- assessment_confusion(
          selected, result$truth$boundaries[disease, ]
        )
      }
    }
    for (disease in seq_len(q)) {
      rows[[row_index]] <- data.frame(
        threshold = threshold,
        disease = disease,
        specificity = mean(metrics[, disease, 1L], na.rm = TRUE),
        sensitivity = mean(metrics[, disease, 2L], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1L
    }
  }
  do.call(rbind, rows)
}

assessment_r3_fdr_performance <- function(results, level = 0.05) {
  diseases <- seq_len(nrow(results[[1L]]$boundary_probabilities))
  replicates <- lapply(results, function(result) {
    t(vapply(diseases, function(disease) {
      probabilities <- result$boundary_probabilities[disease, ]
      truth <- result$truth$boundaries[disease, ]
      # Evaluate each cutoff with its entire tie group.
      cutoffs <- sort(unique(probabilities))
      fdr <- vapply(cutoffs, function(t) {
        mean(1 - probabilities[probabilities >= t])
      }, numeric(1L))
      eligible <- which(fdr <= level)
      selected <- if (length(eligible)) {
        probabilities >= cutoffs[eligible[[1L]]]
      } else {
        rep(FALSE, length(probabilities))
      }
      discoveries <- sum(selected)
      c(assessment_confusion(selected, truth),
        n_true = sum(truth),
        realized_fdp = if (discoveries) sum(selected & !truth) / discoveries else 0,
        posterior_fdr = if (discoveries) mean(1 - probabilities[selected]) else NA_real_)
    }, numeric(5L)))
  })
  metrics <- Reduce("+", lapply(replicates, function(x) replace(x, is.na(x), 0)))
  observations <- Reduce("+", lapply(replicates, function(x) !is.na(x)))
  data.frame(disease = diseases, metrics / observations)
}

assessment_relative_offdiagonal <- function(results) {
  q <- nrow(results[[1L]]$boundary_probabilities)
  average_A <- matrix(0, q, q)
  average_A[upper.tri(average_A, diag = TRUE)] <- Reduce("+", lapply(results, function(result) {
    result$posterior_means$dependence
  })) / length(results)
  average_A <- t(average_A)
  pairs <- which(lower.tri(average_A), arr.ind = TRUE)
  data.frame(row = pairs[, 1L], column = pairs[, 2L],
             relative_magnitude = abs(average_A[pairs]) / median(abs(diag(average_A))))
}

assessment_estimated_adjacency <- function(result, context) {
  eta <- result$posterior_means$eta
  W <- simulation_adjacencies(context, eta = eta, learned = TRUE)
  t(vapply(seq_len(context$q), function(disease) {
    W[[disease]][context$edges]
  }, numeric(nrow(context$edges))))
}

assessment_adjacency_performance <- function(results, context) {
  q <- context$q
  metrics <- array(NA_real_, c(length(results), q, 2L))
  for (replicate in seq_along(results)) {
    result <- results[[replicate]]
    estimated <- assessment_estimated_adjacency(result, context)
    for (disease in seq_len(q)) {
      truth <- result$truth$W[[disease]][context$edges]
      metrics[replicate, disease, ] <- assessment_confusion(
        estimated[disease, ], truth
      )
    }
  }
  do.call(rbind, lapply(seq_len(q), function(disease) {
    data.frame(
      disease = disease,
      specificity = mean(metrics[, disease, 1L], na.rm = TRUE),
      sensitivity = mean(metrics[, disease, 2L], na.rm = TRUE)
    )
  }))
}

assessment_wide_performance <- function(performance, group_columns) {
  keys <- unique(performance[group_columns])
  rows <- lapply(seq_len(nrow(keys)), function(index) {
    selected <- rep(TRUE, nrow(performance))
    for (column in group_columns) {
      selected <- selected & performance[[column]] == keys[[column]][index]
    }
    current <- performance[selected, , drop = FALSE]
    output <- keys[index, , drop = FALSE]
    for (disease in sort(unique(current$disease))) {
      output[[paste0("specificity_d", disease)]] <-
        current$specificity[current$disease == disease][1L]
      output[[paste0("sensitivity_d", disease)]] <-
        current$sensitivity[current$disease == disease][1L]
    }
    output
  })
  do.call(rbind, rows)
}

assessment_rmse <- function(results) {
  q <- nrow(results[[1L]]$boundary_probabilities)
  n <- length(results[[1L]]$truth$phi) / q
  # The simulated outcomes use within-disease centered spatial effects.
  # Put the fitted effects on that scale and transfer their means to the intercepts.
  results <- lapply(results, function(result) {
    phi <- matrix(result$posterior_means$phi, nrow = n, ncol = q)
    truth_phi <- matrix(result$truth$phi, nrow = n, ncol = q)
    spatial_means <- colMeans(phi)
    coefficients_per_disease <- length(result$posterior_means$beta) / q
    intercepts <- 1L + (seq_len(q) - 1L) * coefficients_per_disease
    result$posterior_means$beta[intercepts] <-
      result$posterior_means$beta[intercepts] + spatial_means
    result$posterior_means$phi <- as.vector(sweep(phi, 2L, spatial_means))
    result$truth$phi <- as.vector(sweep(truth_phi, 2L, colMeans(truth_phi)))
    result
  })
  squared_error <- function(estimate_name, truth_name, indices = NULL) {
    vapply(results, function(result) {
      estimate <- result$posterior_means[[estimate_name]]
      truth <- result$truth[[truth_name]]
      if (!is.null(indices)) {
        estimate <- estimate[indices]
        truth <- truth[indices]
      }
      sum((estimate - truth)^2)
    }, numeric(1))
  }
  values <- c(beta = sqrt(stats::median(squared_error("beta", "beta"))))
  for (disease in seq_len(q)) {
    indices <- ((disease - 1L) * n + 1L):(disease * n)
    values[paste0("phi", disease)] <-
      sqrt(stats::median(squared_error("phi", "phi", indices)))
  }
  for (disease in seq_len(q)) {
    indices <- ((disease - 1L) * n + 1L):(disease * n)
    values[paste0("gamma", disease)] <-
      sqrt(stats::median(squared_error("r", "r", indices)))
  }
  mapping <- c(
    theta = "theta", taud = "taud", v = "v", taus = "taus",
    rho = "rho", eta = "eta"
  )
  free_breaks <- seq_len(length(results[[1L]]$truth$theta) - 1L)
  for (name in names(mapping)) {
    indices <- if (name == "v") free_breaks else NULL
    values[name] <- sqrt(stats::median(squared_error(name, mapping[[name]], indices)))
  }
  values
}

assessment_dependence_rmse <- function(results) {
  errors <- vapply(results, function(result) {
    estimate <- result$posterior_means$dependence
    truth <- result$truth$dependence
    if (!length(estimate) || length(estimate) != length(truth)) return(NA_real_)
    sum((estimate - truth)^2)
  }, numeric(1))
  if (all(is.na(errors))) NA_real_ else sqrt(stats::median(errors, na.rm = TRUE))
}

assessment_diagnostics <- function(results) {
  rows <- lapply(results, function(result) {
    diagnostics <- result$diagnostics
    diagnostics$replicate <- result$metadata$replicate
    diagnostics
  })
  all <- do.call(rbind, rows)
  groups <- split(all, all$group)
  finite_statistic <- function(x, fun) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    fun(x)
  }
  summary <- do.call(rbind, lapply(groups, function(group) {
    data.frame(
      group = group$group[1L],
      median_ess_bulk = finite_statistic(group$ess_bulk, stats::median),
      minimum_ess_bulk = finite_statistic(group$ess_bulk, min),
      median_ess_tail = finite_statistic(group$ess_tail, stats::median),
      minimum_ess_tail = finite_statistic(group$ess_tail, min),
      median_relative_mcse = finite_statistic(group$relative_mcse, stats::median),
      maximum_relative_mcse = finite_statistic(group$relative_mcse, max),
      stringsAsFactors = FALSE
    )
  }))
  rownames(summary) <- NULL
  list(all = all, summary = summary)
}

assessment_acceptance <- function(results) {
  rows <- lapply(results, function(result) {
    values <- unlist(result$acceptance, use.names = TRUE)
    if (!length(values)) return(NULL)
    data.frame(
      replicate = result$metadata$replicate,
      update = names(values),
      acceptance = as.numeric(values),
      stringsAsFactors = FALSE
    )
  })
  rows <- rows[vapply(rows, function(x) !is.null(x) && nrow(x) > 0L, logical(1))]
  if (!length(rows)) return(data.frame())
  all <- do.call(rbind, rows)
  all <- all[is.finite(all$acceptance), , drop = FALSE]
  if (!nrow(all)) return(data.frame())
  means <- stats::aggregate(acceptance ~ update, all, mean)
  minima <- stats::aggregate(acceptance ~ update, all, min)
  maxima <- stats::aggregate(acceptance ~ update, all, max)
  names(means)[2L] <- "mean_acceptance"
  names(minima)[2L] <- "minimum_acceptance"
  names(maxima)[2L] <- "maximum_acceptance"
  Reduce(function(left, right) merge(left, right, by = "update"),
         list(means, minima, maxima))
}

assessment_runtime <- function(results) {
  per_fit <- vapply(results, function(x) x$metadata$elapsed_seconds, numeric(1))
  iterations <- vapply(results, function(x) {
    x$metadata$mcmc$burn + x$metadata$mcmc$retained * x$metadata$mcmc$thin
  }, numeric(1))
  data.frame(
    mean_seconds_per_fit = mean(per_fit),
    median_seconds_per_fit = stats::median(per_fit),
    mean_seconds_per_iteration = mean(per_fit / iterations),
    median_seconds_per_iteration = stats::median(per_fit / iterations)
  )
}

assessment_escape_latex <- function(x) {
  x <- as.character(x)
  math <- grepl("^[$].*[$]$", x)
  escaped <- x
  escaped[!math] <- gsub("\\\\", "\\\\textbackslash{}", escaped[!math])
  escaped[!math] <- gsub("_", "\\_", escaped[!math], fixed = TRUE)
  escaped[!math] <- gsub("%", "\\%", escaped[!math], fixed = TRUE)
  escaped[!math] <- gsub("&", "\\&", escaped[!math], fixed = TRUE)
  escaped
}

assessment_write_tex <- function(data, file, caption, label, digits = 3L,
                                 column_names = names(data), align = NULL) {
  formatted <- data
  for (column in seq_along(formatted)) {
    if (is.numeric(formatted[[column]])) {
      formatted[[column]] <- ifelse(
        is.na(formatted[[column]]), "--",
        formatC(formatted[[column]], format = "f", digits = digits)
      )
    } else {
      formatted[[column]] <- ifelse(is.na(formatted[[column]]), "--", as.character(formatted[[column]]))
    }
  }
  if (is.null(align)) align <- paste0("l", paste(rep("r", ncol(data) - 1L), collapse = ""))
  lines <- c(
    "\\begin{table}[!htbp]",
    "\\centering",
    "\\small",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{", label, "}"),
    paste0("\\begin{tabular}{", align, "}"),
    "\\hline",
    paste0(paste(assessment_escape_latex(column_names), collapse = " & "), " \\\\"),
    "\\hline"
  )
  body <- apply(formatted, 1L, function(row) {
    paste0(paste(assessment_escape_latex(row), collapse = " & "), " \\\\")
  })
  lines <- c(lines, body, "\\hline", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file, useBytes = TRUE)
  invisible(file)
}

assessment_save_table <- function(data, directory, stem, caption, label,
                                  digits = 3L, column_names = names(data)) {
  simulation_create_directories(directory)
  csv <- file.path(directory, paste0(stem, ".csv"))
  tex <- file.path(directory, paste0(stem, ".tex"))
  utils::write.csv(data, csv, row.names = FALSE)
  assessment_write_tex(data, tex, caption, label, digits, column_names)
  c(csv = csv, tex = tex)
}

assessment_save_diagnostics <- function(result_sets, output_directory) {
  detail_rows <- list()
  summary_rows <- list()
  acceptance_rows <- list()
  runtime_rows <- list()
  index <- 1L
  for (name in names(result_sets)) {
    diagnostics <- assessment_diagnostics(result_sets[[name]])
    diagnostics$all$setting <- name
    diagnostics$summary$setting <- name
    acceptance <- assessment_acceptance(result_sets[[name]])
    if (nrow(acceptance)) acceptance$setting <- name
    runtime <- assessment_runtime(result_sets[[name]])
    runtime$setting <- name
    detail_rows[[index]] <- diagnostics$all
    summary_rows[[index]] <- diagnostics$summary
    if (nrow(acceptance)) acceptance_rows[[index]] <- acceptance
    runtime_rows[[index]] <- runtime
    index <- index + 1L
  }
  simulation_create_directories(output_directory)
  utils::write.csv(do.call(rbind, detail_rows),
                   file.path(output_directory, "mcmc_diagnostics_by_replicate.csv"), row.names = FALSE)
  utils::write.csv(do.call(rbind, summary_rows),
                   file.path(output_directory, "mcmc_diagnostics_summary.csv"), row.names = FALSE)
  if (length(acceptance_rows)) {
    utils::write.csv(do.call(rbind, acceptance_rows),
                     file.path(output_directory, "metropolis_acceptance_summary.csv"),
                     row.names = FALSE)
  }
  utils::write.csv(do.call(rbind, runtime_rows),
                   file.path(output_directory, "runtime_summary.csv"), row.names = FALSE)
  invisible(TRUE)
}
