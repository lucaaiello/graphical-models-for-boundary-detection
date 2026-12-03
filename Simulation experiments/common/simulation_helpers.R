# Shared simulation, fitting, and compact-output helpers.
#
# The simulation scripts source this file on the controller and on every PSOCK
# worker.  A worker runs one complete MCMC fit serially; parallelism is only
# across independent simulation replications.

simulation_repo_root <- function(start = getwd()) {
  current <- normalizePath(start, winslash = "/", mustWork = TRUE)
  repeat {
    marker <- file.path(current, "Simulation experiments", "common", "gaussian_sampler.hpp")
    if (file.exists(marker)) return(current)
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Could not locate the repository root from: ", start, call. = FALSE)
    }
    current <- parent
  }
}

simulation_require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Missing required package(s): ", paste(missing, collapse = ", "),
      ". Run install.R from the repository root.", call. = FALSE
    )
  }
  invisible(TRUE)
}

simulation_settings <- function() {
  mode <- tolower(Sys.getenv("SIMULATION_MODE", "production"))
  if (!mode %in% c("production", "quick")) {
    stop("SIMULATION_MODE must be 'production' or 'quick'.", call. = FALSE)
  }
  defaults <- if (identical(mode, "production")) {
    list(replications = 100L, burn = 10000L, retained = 10000L, thin = 1L)
  } else {
    list(replications = 2L, burn = 100L, retained = 100L, thin = 1L)
  }
  read_positive_integer <- function(name, default) {
    value <- Sys.getenv(name, "")
    if (!nzchar(value)) return(as.integer(default))
    parsed <- suppressWarnings(as.integer(value))
    if (is.na(parsed) || parsed < 1L) {
      stop(name, " must be a positive integer.", call. = FALSE)
    }
    parsed
  }
  list(
    mode = mode,
    replications = read_positive_integer("SIMULATION_REPLICATIONS", defaults$replications),
    burn = read_positive_integer("SIMULATION_BURN", defaults$burn),
    retained = read_positive_integer("SIMULATION_RETAINED", defaults$retained),
    thin = read_positive_integer("SIMULATION_THIN", defaults$thin),
    workers = read_positive_integer("SIMULATION_WORKERS", 6L),
    force = tolower(Sys.getenv("SIMULATION_FORCE", "false")) %in% c("1", "true", "yes"),
    fit_alpha = 1,
    generation_alpha = 5,
    n_atoms = 15L
  )
}

simulation_create_directories <- function(paths) {
  for (path in unique(paths)) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE)) {
      stop("Could not create output directory: ", path, call. = FALSE)
    }
  }
  invisible(paths)
}

simulation_print_settings <- function(experiment, settings, output_root) {
  message("Simulation experiment: ", experiment)
  message("Start time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
  message(
    "Mode: ", settings$mode,
    " | replications: ", settings$replications,
    " | workers: ", settings$workers
  )
  message(
    "Per fit: warm-up ", settings$burn,
    " | retained draws ", settings$retained,
    " | thinning ", settings$thin
  )
  message("Output root: ", normalizePath(output_root, winslash = "/", mustWork = FALSE))
}

standardized_neighbor_differences <- function(x, adjacency) {
  differences <- matrix(0, nrow(adjacency), ncol(adjacency))
  neighboring <- which(adjacency != 0, arr.ind = TRUE)
  values <- abs(x[neighboring[, 1L]] - x[neighboring[, 2L]])
  scale <- stats::sd(values)
  if (!is.finite(scale) || scale <= 0) {
    stop("Neighboring covariate differences have zero or invalid SD.", call. = FALSE)
  }
  differences[neighboring] <- values / scale
  differences
}

simulation_r3_output_directories <- function(experiments, plan) {
  design <- utils::read.csv(file.path(experiments, "design.csv"), encoding = "UTF-8")
  design <- design[design$assessment == "main" | design$timing, ]
  keys <- with(design, paste0(tolower(true_spatial), "_", true_graph, "__",
                              tolower(fit_spatial), "_", fit_graph))
  directory <- design$source[match(plan$output, keys)]
  stopifnot(!anyDuplicated(keys), !anyNA(directory), !anyDuplicated(directory))
  setNames(file.path(experiments, directory), plan$output)
}

simulation_context <- function(q = 4L) {
  context_file <- Sys.getenv("SIMULATION_CONTEXT_FILE")
  if (nzchar(context_file)) {
    context <- readRDS(context_file)[[as.character(q)]]
    if (is.null(context)) stop("No simulation inputs for q = ", q, call. = FALSE)
    return(context)
  }
  simulation_require_packages(c("maps", "sf", "spdep", "mapproj", "Matrix"))
  county_map <- maps::map("county", "california", fill = TRUE, plot = FALSE)
  county_sf <- sf::st_as_sf(county_map)
  sf::st_crs(county_sf) <- NA
  county_id <- sub("^.*[,]", "", county_sf$ID)
  coordinates <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(county_sf)))
  neighbors <- spdep::poly2nb(county_sf, row.names = county_id)
  n <- length(neighbors)
  adjacency <- vapply(
    neighbors,
    function(index) {
      result <- numeric(n)
      result[index] <- 1
      result
    },
    numeric(n)
  )
  adjacency <- 1 * ((adjacency + t(adjacency)) > 0)
  diag(adjacency) <- 0

  latitude_range <- round(stats::quantile(coordinates[, 2L], c(0.25, 0.75)))
  projected <- mapproj::mapproject(
    coordinates[, 1L], coordinates[, 2L],
    projection = "albers", param = latitude_range
  )
  preliminary <- order(projected$x - projected$y)
  preliminary_adjacency <- adjacency[preliminary, preliminary, drop = FALSE]
  preliminary_neighbors <- lapply(seq_len(n), function(i) which(preliminary_adjacency[i, ] == 1))
  previous_counts <- vapply(
    2:n,
    function(i) length(intersect(preliminary_neighbors[[i]], seq_len(i - 1L))),
    integer(1)
  )
  disconnected_in_order <- c(1L, which(previous_counts == 0L) + 1L)
  final_permutation <- c(
    preliminary[disconnected_in_order], preliminary[-disconnected_in_order]
  )
  ordered_adjacency <- adjacency[final_permutation, final_permutation, drop = FALSE]
  if (any(rowSums(ordered_adjacency) == 0)) {
    stop("The ordered California graph contains an isolated county.", call. = FALSE)
  }

  set.seed(160495)
  X_one <- cbind(intercept = 1, covariate = stats::rnorm(n))
  X <- as.matrix(Matrix::bdiag(replicate(q, X_one, simplify = FALSE)))
  Z <- standardized_neighbor_differences(X_one[, 2L], ordered_adjacency)
  edges <- which(lower.tri(ordered_adjacency) & ordered_adjacency == 1, arr.ind = TRUE)
  colnames(edges) <- c("county_1", "county_2")

  directed_graph <- matrix(0, q, q)
  if (q >= 4L) {
    directed_graph[2, 1] <- 1
    directed_graph[3, 2] <- 1
    directed_graph[4, 1] <- 1
    directed_graph[4, 3] <- 1
  }
  undirected_graph <- matrix(0, q, q)
  if (q >= 4L) {
    undirected_graph[cbind(c(1, 2, 3, 4), c(2, 3, 4, 1))] <- 1
    undirected_graph <- 1 * ((undirected_graph + t(undirected_graph)) > 0)
  }

  beta_by_disease <- if (q == 1L) {
    matrix(c(2, 8), nrow = 1L)
  } else {
    rbind(c(2, 8), c(3, 7), c(4, 6), c(5, 5))[seq_len(q), , drop = FALSE]
  }
  list(
    n = n,
    q = q,
    nq = n * q,
    adjacency = ordered_adjacency,
    final_permutation = final_permutation,
    county_id = county_id,
    edges = edges,
    X_one = X_one,
    X = X,
    Z = Z,
    beta_by_disease = beta_by_disease,
    beta = as.vector(t(beta_by_disease)),
    taud = rep(500, q),
    rho = c(0.2, 0.8, 0.4, 0.6)[seq_len(q)],
    eta = c(0.4, 0.2, 0.3, 0.5)[seq_len(q)],
    directed_graph = directed_graph,
    undirected_graph = undirected_graph
  )
}

simulation_stick_weights <- function(v) {
  weights <- numeric(length(v))
  remainder <- 1
  if (length(v) > 1L) {
    for (index in seq_len(length(v) - 1L)) {
      weights[index] <- remainder * v[index]
      remainder <- remainder * (1 - v[index])
    }
  }
  weights[length(v)] <- remainder
  weights
}

simulation_adjacencies <- function(context, eta = context$eta, learned = TRUE) {
  if (!learned) return(replicate(context$q, context$adjacency, simplify = FALSE))
  lapply(seq_len(context$q), function(disease) {
    result <- context$adjacency
    neighboring <- context$adjacency != 0
    result[neighboring] <- as.numeric(
      exp(-context$Z[neighboring] * eta[disease]) >= 0.5
    )
    diag(result) <- 0
    1 * ((result + t(result)) > 0)
  })
}

simulation_spatial_precision <- function(W, rho, spatial_kind) {
  n <- nrow(W)
  if (identical(spatial_kind, "DAGAR")) {
    W_lower <- W
    W_lower[upper.tri(W_lower, diag = TRUE)] <- 0
    previous <- rowSums(W_lower)
    tau <- (1 + (previous - 1) * rho^2) / (1 - rho^2)
    B <- matrix(0, n, n)
    indices <- which(W_lower != 0, arr.ind = TRUE)
    if (nrow(indices)) {
      for (index in seq_len(nrow(indices))) {
        row <- indices[index, 1L]
        column <- indices[index, 2L]
        B[row, column] <- rho / (1 + (previous[row] - 1) * rho^2)
      }
    }
    return(t(diag(n) - B) %*% diag(tau) %*% (diag(n) - B))
  }
  # Proper CAR precision used in Supplementary Section S3.  An area with no
  # retained neighbors is treated as a singleton component with unit
  # precision; for every non-isolated area this is exactly D - rho W, with D
  # equal to the learned-adjacency degree matrix.
  degree <- pmax(rowSums(W), 1)
  diag(degree) - rho * W
}

simulation_true_dependence <- function(context, graph_kind) {
  q <- context$q
  n <- context$n
  if (identical(graph_kind, "unstructured")) {
    A <- matrix(0, q, q)
    A[lower.tri(A, diag = TRUE)] <- 1
    return(list(A = A, reported = A[lower.tri(A, diag = TRUE)]))
  }
  if (identical(graph_kind, "directed")) {
    if (q != 4L) stop("The directed simulation graph is defined for q = 4.", call. = FALSE)
    reported <- c(0.3, 0.5, 0.4, 0.4, 0.5, 0.4, 0.8, 0.1)
    A_full <- matrix(0, n * q, n * q)
    index <- 1L
    for (disease in seq_len(q)) {
      for (parent in seq_len(disease - 1L)) {
        if (context$directed_graph[disease, parent] != 0) {
          rows <- ((disease - 1L) * n + 1L):(disease * n)
          columns <- ((parent - 1L) * n + 1L):(parent * n)
          A_full[rows, columns] <-
            reported[index] * diag(n) + reported[index + 1L] * context$adjacency
          index <- index + 2L
        }
      }
    }
    return(list(A_full = A_full, reported = reported))
  }
  if (identical(graph_kind, "undirected")) {
    return(list(rho_disease = 0.25, reported = 0.25))
  }
  if (identical(graph_kind, "independent")) return(list(reported = numeric()))
  stop("Unknown graph kind: ", graph_kind, call. = FALSE)
}

simulation_latent_covariance <- function(context, graph_kind, spatial_kind,
                                         learned_adjacency = graph_kind != "independent") {
  W <- simulation_adjacencies(context, learned = learned_adjacency)
  Q <- Map(simulation_spatial_precision, W, context$rho,
           MoreArgs = list(spatial_kind = spatial_kind))
  inverse_Q <- lapply(Q, solve)
  block_inverse_Q <- as.matrix(Matrix::bdiag(inverse_Q))
  dependence <- simulation_true_dependence(context, graph_kind)
  n <- context$n
  q <- context$q
  covariance <- if (identical(graph_kind, "unstructured")) {
    transform <- kronecker(dependence$A, diag(n))
    transform %*% block_inverse_Q %*% t(transform)
  } else if (identical(graph_kind, "directed")) {
    inverse_H <- solve(diag(n * q) - dependence$A_full)
    inverse_H %*% block_inverse_Q %*% t(inverse_H)
  } else if (identical(graph_kind, "undirected")) {
    L <- diag(rowSums(context$undirected_graph)) -
      dependence$rho_disease * context$undirected_graph
    R <- as.matrix(Matrix::bdiag(lapply(Q, chol)))
    solve(t(R) %*% kronecker(L, diag(n)) %*% R)
  } else {
    block_inverse_Q
  }
  list(
    covariance = 0.5 * (covariance + t(covariance)),
    W = W,
    Q = Q,
    dependence = dependence
  )
}

simulation_generate_dataset <- function(context, graph_kind, spatial_kind,
                                        replicate_id, generation_alpha = 5,
                                        n_atoms = 15L) {
  simulation_require_packages("mvtnorm")
  # The replicate identifier is the data-generation seed in every experiment.
  # This removes the legacy one-off seed substitution for replicate 59 and
  # makes the same DGP replicate reproducible independently of worker order.
  seed <- as.integer(replicate_id)
  set.seed(seed)
  latent <- simulation_latent_covariance(context, graph_kind, spatial_kind)
  r <- as.numeric(mvtnorm::rmvnorm(1L, mean = numeric(context$nq),
                                   sigma = latent$covariance))
  v <- stats::rbeta(n_atoms, 1, generation_alpha)
  weights <- simulation_stick_weights(v)
  F <- stats::pnorm(r, sd = sqrt(diag(latent$covariance)))
  allocations <- findInterval(F, cumsum(weights)) + 1L
  allocations <- pmin(allocations, n_atoms)
  theta <- stats::rnorm(n_atoms, sd = sqrt(10))
  phi <- theta[allocations]
  centered_phi <- phi
  for (disease in seq_len(context$q)) {
    indices <- ((disease - 1L) * context$n + 1L):(disease * context$n)
    centered_phi[indices] <- phi[indices] - mean(phi[indices])
  }
  y <- as.numeric(context$X %*% context$beta + centered_phi +
                    stats::rnorm(context$nq, sd = sqrt(1 / rep(context$taud, each = context$n))))
  true_boundaries <- t(vapply(seq_len(context$q), function(disease) {
    offset <- (disease - 1L) * context$n
    phi[offset + context$edges[, 1L]] != phi[offset + context$edges[, 2L]]
  }, logical(nrow(context$edges))))
  list(
    y = y,
    truth = list(
      beta = context$beta,
      taud = context$taud,
      phi = phi,
      centered_phi = centered_phi,
      r = r,
      theta = theta,
      v = v,
      rho = context$rho,
      eta = context$eta,
      taus = 0.1,
      dependence = latent$dependence$reported,
      W = latent$W,
      boundaries = true_boundaries
    ),
    generation = list(
      replicate = replicate_id,
      seed = seed,
      graph = graph_kind,
      spatial = spatial_kind,
      alpha = generation_alpha,
      n_atoms = n_atoms
    )
  )
}

simulation_edge_probabilities <- function(phi_draws, context) {
  result <- matrix(0, context$q, nrow(context$edges))
  for (disease in seq_len(context$q)) {
    offset <- (disease - 1L) * context$n
    left <- phi_draws[, offset + context$edges[, 1L], drop = FALSE]
    right <- phi_draws[, offset + context$edges[, 2L], drop = FALSE]
    result[disease, ] <- colMeans(left != right)
  }
  result
}

simulation_boundary_counts <- function(phi_draws, context) {
  result <- matrix(0, nrow(phi_draws), context$q)
  for (disease in seq_len(context$q)) {
    offset <- (disease - 1L) * context$n
    left <- phi_draws[, offset + context$edges[, 1L], drop = FALSE]
    right <- phi_draws[, offset + context$edges[, 2L], drop = FALSE]
    result[, disease] <- rowSums(left != right)
  }
  colnames(result) <- paste0("disease_", seq_len(context$q))
  result
}

simulation_posterior_adjacency <- function(eta_draws, context) {
  result <- array(0, c(context$n, context$n, context$q))
  neighboring <- context$adjacency != 0
  for (disease in seq_len(context$q)) {
    probabilities <- vapply(
      seq_len(nrow(eta_draws)),
      function(draw) {
        values <- numeric(sum(neighboring))
        values[] <- exp(-context$Z[neighboring] * eta_draws[draw, disease]) >= 0.5
        values
      },
      numeric(sum(neighboring))
    )
    current <- matrix(0, context$n, context$n)
    current[neighboring] <- rowMeans(probabilities)
    result[, , disease] <- current
  }
  result
}

simulation_waic <- function(fit, y, X, context) {
  draws <- nrow(fit$phi)
  log_likelihood <- matrix(0, draws, context$nq)
  for (disease in seq_len(context$q)) {
    rows <- ((disease - 1L) * context$n + 1L):(disease * context$n)
    columns <- ((disease - 1L) * 2L + 1L):(disease * 2L)
    mean_draws <- fit$beta[, columns, drop = FALSE] %*% t(X[rows, columns, drop = FALSE]) +
      fit$phi[, rows, drop = FALSE]
    precision <- fit$taud[, disease]
    residual <- sweep(mean_draws, 2L, y[rows], "-")
    log_likelihood[, rows] <-
      0.5 * log(precision / (2 * pi)) - 0.5 * precision * residual^2
  }
  maximum <- apply(log_likelihood, 2L, max)
  lppd <- sum(maximum + log(colMeans(exp(sweep(log_likelihood, 2L, maximum, "-")))))
  penalty <- sum(apply(log_likelihood, 2L, stats::var))
  -2 * (lppd - penalty)
}

simulation_diagnostics_group <- function(draws, group) {
  simulation_require_packages("posterior")
  draws <- as.matrix(draws)
  if (!ncol(draws) || nrow(draws) < 4L) return(data.frame())
  varying <- vapply(seq_len(ncol(draws)), function(column) {
    value <- stats::sd(draws[, column])
    is.finite(value) && value > 0
  }, logical(1))
  if (!any(varying)) return(data.frame())
  metrics <- lapply(which(varying), function(column) {
    values <- draws[, column]
    posterior_sd <- stats::sd(values)
    data.frame(
      group = group,
      variable = colnames(draws)[column] %||% paste0(group, "_", column),
      ess_bulk = suppressWarnings(posterior::ess_bulk(values)),
      ess_tail = suppressWarnings(posterior::ess_tail(values)),
      mcse_mean = suppressWarnings(posterior::mcse_mean(values)),
      posterior_sd = posterior_sd,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, metrics)
}

`%||%` <- function(left, right) {
  if (is.null(left) || !length(left) || is.na(left)) right else left
}

simulation_fit_diagnostics <- function(fit, boundary_counts) {
  name_columns <- function(x, prefix) {
    x <- as.matrix(x)
    if (!ncol(x)) return(x)
    colnames(x) <- paste0(prefix, "_", seq_len(ncol(x)))
    x
  }
  groups <- list(
    simulation_diagnostics_group(name_columns(fit$beta, "beta"), "beta"),
    simulation_diagnostics_group(name_columns(fit$taud, "taud"), "taud"),
    simulation_diagnostics_group(name_columns(fit$theta, "theta"), "theta"),
    simulation_diagnostics_group(name_columns(fit$v, "v"), "stick_breaking"),
    simulation_diagnostics_group(name_columns(fit$taus, "taus"), "atom_precision"),
    simulation_diagnostics_group(name_columns(fit$rho, "rho"), "rho"),
    simulation_diagnostics_group(name_columns(fit$eta, "eta"), "eta"),
    simulation_diagnostics_group(name_columns(fit$dependence, "dependence"), "dependence"),
    simulation_diagnostics_group(name_columns(fit$r, "r"), "latent_r"),
    simulation_diagnostics_group(name_columns(boundary_counts, "boundary_count"), "boundary_count")
  )
  result <- do.call(rbind, groups[vapply(groups, nrow, integer(1)) > 0L])
  result$relative_mcse <- result$mcse_mean / result$posterior_sd
  result
}

simulation_compact_fit <- function(fit, dataset, context, fit_graph, spatial_kind,
                                   settings, elapsed_seconds, fit_seed) {
  boundary_probabilities <- simulation_edge_probabilities(fit$phi, context)
  boundary_counts <- simulation_boundary_counts(fit$phi, context)
  posterior_means <- lapply(
    fit[c("beta", "taud", "phi", "theta", "rho", "v", "r", "eta", "taus", "dependence")],
    function(value) if (is.null(dim(value))) mean(value) else colMeans(value)
  )
  list(
    metadata = list(
      replicate = dataset$generation$replicate,
      data_seed = dataset$generation$seed,
      fit_seed = fit_seed,
      true_graph = dataset$generation$graph,
      fitted_graph = fit_graph,
      spatial_model = spatial_kind,
      mcmc = settings[c("burn", "retained", "thin", "fit_alpha", "n_atoms")],
      elapsed_seconds = elapsed_seconds,
      created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    ),
    truth = dataset$truth,
    posterior_means = posterior_means,
    boundary_probabilities = boundary_probabilities,
    boundary_count_summary = t(apply(boundary_counts, 2L, stats::quantile,
                                     probs = c(0.025, 0.5, 0.975))),
    posterior_adjacency_probability = simulation_posterior_adjacency(fit$eta, context),
    waic = simulation_waic(fit, dataset$y, context$X, context),
    diagnostics = simulation_fit_diagnostics(fit, boundary_counts),
    acceptance = fit$acceptance[setdiff(names(fit$acceptance), "r_by_coordinate")],
    state_checks = fit$state_checks
  )
}

simulation_call_sampler <- function(dataset, context, fit_graph, spatial_kind,
                                    settings) {
  arguments <- list(
    y = dataset$y,
    X = context$X,
    Z = context$Z,
    q = context$q,
    adjacency = context$adjacency
  )
  if (identical(fit_graph, "directed")) {
    arguments$disease_adjacency <- context$directed_graph
  } else if (identical(fit_graph, "undirected")) {
    arguments$disease_adjacency <- context$undirected_graph
  }
  arguments <- c(
    arguments,
    list(
      alpha = settings$fit_alpha,
      n_atoms = settings$n_atoms,
      runs = settings$retained,
      burn = settings$burn,
      thin = settings$thin
    )
  )
  function_name <- paste0(
    "sample_sim_gaussian_", fit_graph, "_", spatial_kind
  )
  if (identical(fit_graph, "independent")) {
    function_name <- "sample_sim_gaussian_unstructured_CAR_indep"
  }
  if (!exists(function_name, mode = "function", inherits = TRUE)) {
    stop("Compiled sampler function is unavailable: ", function_name, call. = FALSE)
  }
  do.call(get(function_name, mode = "function", inherits = TRUE), arguments)
}

simulation_fit_seed <- function(replicate_id, fit_graph, spatial_kind) {
  graph_code <- c(
    unstructured = 11L, directed = 22L, undirected = 33L, independent = 44L
  )[[fit_graph]]
  spatial_code <- c(DAGAR = 1000L, CAR = 2000L)[[spatial_kind]]
  if (is.null(graph_code) || is.null(spatial_code)) {
    stop("Cannot construct a fit seed for ", fit_graph, "/", spatial_kind, ".",
         call. = FALSE)
  }
  as.integer(1000000L + 100L * as.integer(replicate_id) + graph_code + spatial_code)
}

simulation_output_matches <- function(output_file, dataset, fit_graph, spatial_kind,
                                      settings, fit_seed) {
  if (!file.exists(output_file)) return(FALSE)
  existing <- tryCatch(readRDS(output_file), error = function(error) NULL)
  if (is.null(existing) || is.null(existing$metadata)) return(FALSE)
  expected_mcmc <- settings[c("burn", "retained", "thin", "fit_alpha", "n_atoms")]
  identical(existing$metadata$replicate, dataset$generation$replicate) &&
    identical(existing$metadata$data_seed, dataset$generation$seed) &&
    identical(existing$metadata$fit_seed, fit_seed) &&
    identical(existing$metadata$true_graph, dataset$generation$graph) &&
    identical(existing$metadata$fitted_graph, fit_graph) &&
    identical(existing$metadata$spatial_model, spatial_kind) &&
    identical(existing$metadata$mcmc, expected_mcmc)
}

simulation_run_one_fit <- function(dataset, context, fit_graph, spatial_kind,
                                   settings, output_file) {
  fit_seed <- simulation_fit_seed(
    dataset$generation$replicate, fit_graph, spatial_kind
  )
  if (!settings$force && simulation_output_matches(
    output_file, dataset, fit_graph, spatial_kind, settings, fit_seed
  )) {
    return(data.frame(
      replicate = dataset$generation$replicate,
      fit = fit_graph,
      status = "reused",
      output_file = output_file,
      elapsed_seconds = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  if (file.exists(output_file) && !settings$force) {
    message("Replacing incompatible existing output: ", output_file)
  }
  message(
    "Worker ", Sys.getpid(), " starting replicate ",
    dataset$generation$replicate, " (", fit_graph, "/", spatial_kind, ")"
  )
  set.seed(fit_seed)
  started <- proc.time()[["elapsed"]]
  fit <- simulation_call_sampler(dataset, context, fit_graph, spatial_kind, settings)
  elapsed <- proc.time()[["elapsed"]] - started
  compact <- simulation_compact_fit(
    fit, dataset, context, fit_graph, spatial_kind, settings, elapsed, fit_seed
  )
  temporary <- paste0(output_file, ".tmp-", Sys.getpid())
  saveRDS(compact, temporary, compress = "xz")
  if (file.exists(output_file)) unlink(output_file)
  if (!file.rename(temporary, output_file)) {
    stop("Could not finalize replicate output: ", output_file, call. = FALSE)
  }
  stale_error <- sub("[.]rds$", "_error.rds", output_file)
  if (file.exists(stale_error)) unlink(stale_error)
  rm(fit, compact)
  invisible(gc())
  message(
    "Worker ", Sys.getpid(), " completed replicate ",
    dataset$generation$replicate, " (", fit_graph, "/", spatial_kind,
    ") in ", round(elapsed, 1), " seconds"
  )
  data.frame(
    replicate = dataset$generation$replicate,
    fit = fit_graph,
    status = "completed",
    output_file = output_file,
    elapsed_seconds = elapsed,
    stringsAsFactors = FALSE
  )
}

simulation_run_psock <- function(replication_ids, workers, worker_function) {
  workers <- min(as.integer(workers), length(replication_ids))
  cluster <- parallel::makeCluster(workers, type = "PSOCK", outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterSetRNGStream(cluster, iseed = 160495)
  parallel::parLapplyLB(cluster, replication_ids, worker_function)
}

simulation_status_table <- function(results) {
  collect_rows <- function(value) {
    if (is.data.frame(value)) return(list(value))
    if (!is.list(value)) return(list())
    unlist(lapply(value, collect_rows), recursive = FALSE)
  }
  rows <- collect_rows(results)
  if (!length(rows)) return(data.frame())
  do.call(rbind, rows)
}

simulation_worker_error <- function(error, replicate_id, fit, output_file) {
  error_file <- sub("[.]rds$", "_error.rds", output_file)
  saveRDS(
    list(
      replicate = replicate_id,
      fit = fit,
      message = conditionMessage(error),
      calls = sys.calls(),
      time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    ),
    error_file
  )
  data.frame(
    replicate = replicate_id,
    fit = fit,
    status = "failed",
    output_file = output_file,
    elapsed_seconds = NA_real_,
    message = conditionMessage(error),
    stringsAsFactors = FALSE
  )
}

simulation_finalize_run <- function(results, output_root, settings, experiment) {
  status <- simulation_status_table(results)
  utils::write.csv(status, file.path(output_root, "run_status.csv"), row.names = FALSE)
  saveRDS(
    list(
      experiment = experiment,
      settings = settings,
      completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
      status = status,
      session_info = utils::sessionInfo()
    ),
    file.path(output_root, "run_metadata.rds")
  )
  if (nrow(status) && any(status$status == "failed")) {
    stop(
      sum(status$status == "failed"),
      " fit(s) failed. Completed fits were retained; see run_status.csv and *_error.rds.",
      call. = FALSE
    )
  }
  message("Finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
  invisible(status)
}

simulation_execute_matching <- function(repo_root, experiment_directory,
                                        graph_kind, spatial_kind,
                                        sampler_filename, experiment_label) {
  simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm"))
  settings <- simulation_settings()
  context <- simulation_context(4L)
  output_root <- file.path(
    experiment_directory, "results",
    paste0("true_", graph_kind, "_fit_", graph_kind)
  )
  replicate_directory <- file.path(output_root, "replicates")
  simulation_create_directories(c(output_root, replicate_directory))
  simulation_print_settings(experiment_label, settings, output_root)

  common_file <- file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R")
  sampler_file <- file.path(experiment_directory, sampler_filename)
  if (!file.exists(sampler_file)) stop("Missing sampler: ", sampler_file, call. = FALSE)
  replication_ids <- seq_len(settings$replications)
  worker_count <- min(settings$workers, length(replication_ids))
  cluster <- parallel::makeCluster(worker_count, type = "PSOCK", outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterExport(cluster, c("common_file", "sampler_file"), envir = environment())
  parallel::clusterEvalQ(cluster, {
    source(common_file)
    simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm"))
    Rcpp::sourceCpp(sampler_file, rebuild = FALSE, showOutput = FALSE)
    NULL
  })
  parallel::clusterExport(
    cluster,
    c("context", "settings", "replicate_directory", "graph_kind", "spatial_kind"),
    envir = environment()
  )
  results <- parallel::parLapplyLB(cluster, replication_ids, function(replicate_id) {
    output_file <- file.path(
      replicate_directory, sprintf("replicate_%03d.rds", replicate_id)
    )
    tryCatch({
      dataset <- simulation_generate_dataset(
        context, graph_kind, spatial_kind, replicate_id,
        settings$generation_alpha, settings$n_atoms
      )
      simulation_run_one_fit(
        dataset, context, graph_kind, spatial_kind, settings, output_file
      )
    }, error = function(error) {
      simulation_worker_error(error, replicate_id, graph_kind, output_file)
    })
  })
  parallel::stopCluster(cluster)
  on.exit(NULL, add = FALSE)
  simulation_finalize_run(results, output_root, settings, experiment_label)
}

simulation_execute_misspecified <- function(repo_root, experiment_directory,
                                            true_graph, experiment_label, fit_graphs) {
  simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm"))
  settings <- simulation_settings()
  context <- simulation_context(4L)
  output_root <- file.path(experiment_directory, "results", paste0("true_", true_graph))
  replicate_directories <- setNames(
    file.path(output_root, paste0("fit_", fit_graphs), "replicates"), fit_graphs
  )
  simulation_create_directories(c(output_root, unname(replicate_directories)))
  simulation_print_settings(experiment_label, settings, output_root)

  common_file <- file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R")
  sampler_files <- file.path(
    experiment_directory,
    paste0("sampler_sim_gaussian_", fit_graphs, "_DAGAR.cpp")
  )
  if (any(!file.exists(sampler_files))) {
    stop("Missing sampler(s): ", paste(sampler_files[!file.exists(sampler_files)], collapse = ", "),
         call. = FALSE)
  }
  replication_ids <- seq_len(settings$replications)
  worker_count <- min(settings$workers, length(replication_ids))
  cluster <- parallel::makeCluster(worker_count, type = "PSOCK", outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterExport(cluster, c("common_file", "sampler_files"), envir = environment())
  parallel::clusterEvalQ(cluster, {
    source(common_file)
    simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm"))
    for (sampler_file in sampler_files) {
      Rcpp::sourceCpp(sampler_file, rebuild = FALSE, showOutput = FALSE)
    }
    NULL
  })
  parallel::clusterExport(
    cluster,
    c("context", "settings", "replicate_directories", "fit_graphs", "true_graph"),
    envir = environment()
  )
  results <- parallel::parLapplyLB(cluster, replication_ids, function(replicate_id) {
    dataset <- tryCatch(
      simulation_generate_dataset(
        context, true_graph, "DAGAR", replicate_id,
        settings$generation_alpha, settings$n_atoms
      ),
      error = function(error) error
    )
    if (inherits(dataset, "error")) {
      return(lapply(fit_graphs, function(fit_graph) {
        output_file <- file.path(
          replicate_directories[[fit_graph]], sprintf("replicate_%03d.rds", replicate_id)
        )
        simulation_worker_error(dataset, replicate_id, fit_graph, output_file)
      }))
    }
    lapply(fit_graphs, function(fit_graph) {
      output_file <- file.path(
        replicate_directories[[fit_graph]], sprintf("replicate_%03d.rds", replicate_id)
      )
      tryCatch(
        simulation_run_one_fit(
          dataset, context, fit_graph, "DAGAR", settings, output_file
        ),
        error = function(error) {
          simulation_worker_error(error, replicate_id, fit_graph, output_file)
        }
      )
    })
  })
  parallel::stopCluster(cluster)
  on.exit(NULL, add = FALSE)
  simulation_finalize_run(results, output_root, settings, experiment_label)
}

simulation_execute_cross_model <- function(repo_root, experiment_directory,
                                           true_graph, true_spatial,
                                           fit_graph, fit_spatial,
                                           sampler_filename,
                                           experiment_label) {
  simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm"))
  settings <- simulation_settings()
  context <- simulation_context(4L)
  output_root <- file.path(
    experiment_directory, "results",
    paste0("true_", true_graph, "_", tolower(true_spatial),
           "_fit_", fit_graph, "_", tolower(fit_spatial))
  )
  replicate_directory <- file.path(output_root, "replicates")
  simulation_create_directories(c(output_root, replicate_directory))
  simulation_print_settings(experiment_label, settings, output_root)

  common_file <- file.path(repo_root, "Simulation experiments", "common", "simulation_helpers.R")
  sampler_file <- file.path(experiment_directory, sampler_filename)
  if (!file.exists(sampler_file)) stop("Missing sampler: ", sampler_file, call. = FALSE)
  replication_ids <- seq_len(settings$replications)
  worker_count <- min(settings$workers, length(replication_ids))
  cluster <- parallel::makeCluster(worker_count, type = "PSOCK", outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterExport(cluster, c("common_file", "sampler_file"), envir = environment())
  parallel::clusterEvalQ(cluster, {
    source(common_file)
    simulation_require_packages(c("Rcpp", "RcppArmadillo", "posterior", "mvtnorm"))
    Rcpp::sourceCpp(sampler_file, rebuild = FALSE, showOutput = FALSE)
    NULL
  })
  parallel::clusterExport(
    cluster,
    c("context", "settings", "replicate_directory", "true_graph", "true_spatial",
      "fit_graph", "fit_spatial"),
    envir = environment()
  )
  results <- parallel::parLapplyLB(cluster, replication_ids, function(replicate_id) {
    output_file <- file.path(
      replicate_directory, sprintf("replicate_%03d.rds", replicate_id)
    )
    tryCatch({
      dataset <- simulation_generate_dataset(
        context, true_graph, true_spatial, replicate_id,
        settings$generation_alpha, settings$n_atoms
      )
      simulation_run_one_fit(
        dataset, context, fit_graph, fit_spatial, settings, output_file
      )
    }, error = function(error) {
      simulation_worker_error(error, replicate_id, fit_graph, output_file)
    })
  })
  parallel::stopCluster(cluster)
  on.exit(NULL, add = FALSE)
  simulation_finalize_run(results, output_root, settings, experiment_label)
}
