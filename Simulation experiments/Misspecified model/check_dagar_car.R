check_revision_algebra <- function() {
  context <- simulation_context(4L)
  q <- context$q
  field <- sin(seq_len(context$nq))
  diseases <- seq_len(q)

  for (graph in c("unstructured", "directed", "undirected")) {
    truth <- simulation_true_dependence(context, graph)
    if (graph == "unstructured") diag(truth$A) <- seq(0.7, 1.3, length.out = q)
    disease_adjacency <- switch(graph, directed = context$directed_graph,
      undirected = context$undirected_graph, unstructured = matrix(0, q, q))
    dependence <- switch(graph,
      directed = truth$reported,
      undirected = qlogis((1 + truth$rho_disease) / 2),
      unstructured = unlist(lapply(diseases, function(d) {
        c(truth$A[d, seq_len(d - 1L)], log(truth$A[d, d]))
      }))
    )
    for (spatial in c("DAGAR", "CAR")) {
      reference <- simulation_latent_covariance(context, graph, spatial)
      if (graph == "unstructured") {
        transform <- kronecker(truth$A, diag(context$n))
        inverse_blocks <- as.matrix(Matrix::bdiag(lapply(reference$Q, solve)))
        reference$covariance <- transform %*% inverse_blocks %*% t(transform)
      }
      values <- revision_model_values(
        context$rho, context$eta, dependence, context$adjacency, context$Z,
        disease_adjacency, field, spatial, graph, iw$df, iw$scale
      )
      for (d in diseases) {
        factor <- values$factors[[d]]
        difference <- all.equal(crossprod(factor), unname(reference$Q[[d]]))
        if (!isTRUE(difference)) {
          stop(graph, "/", spatial, " disease ", d, " precision mismatch. ", difference)
        }
        if (spatial == "DAGAR" && graph != "undirected") {
          stopifnot(all(factor[upper.tri(factor)] == 0))
        } else {
          stopifnot(isTRUE(all.equal(factor, chol(unname(reference$Q[[d]])))))
        }
      }
      reference_density <- -0.5 * (
        as.numeric(determinant(reference$covariance, logarithm = TRUE)$modulus) +
        as.numeric(crossprod(field, solve(reference$covariance, field)))
      )
      difference <- all.equal(as.numeric(values$marginal_variance),
                              unname(diag(reference$covariance)))
      if (!isTRUE(difference)) {
        stop(graph, "/", spatial, " marginal variance mismatch. ", difference)
      }
      stopifnot(isTRUE(all.equal(as.numeric(values$log_density), reference_density)))
      if (graph == "unstructured") {
        sigma <- tcrossprod(truth$A)
        log_jacobian <- q * log(2) + sum((q - diseases + 1) * log(diag(truth$A)))
        expected_prior <- -0.5 * (iw$df + q + 1) *
          as.numeric(determinant(sigma, logarithm = TRUE)$modulus) -
          0.5 * iw$scale * sum(diag(solve(sigma))) + log_jacobian +
          sum(log(diag(truth$A)))
        stopifnot(isTRUE(all.equal(as.numeric(values$log_prior), expected_prior)))
      }
    }
  }
  cat("Verified all six graph/spatial combinations and the corrected IW kernel.\n")
}
