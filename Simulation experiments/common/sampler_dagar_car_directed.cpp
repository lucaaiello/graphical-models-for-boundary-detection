// [[Rcpp::depends(RcppArmadillo, RcppEigen)]]
// [[Rcpp::plugins(cpp11)]]
#include "gaussian_sampler_directed.hpp"

using simulation_mcmc::GraphKind;
using simulation_mcmc::SpatialKind;

SpatialKind revision_spatial_kind(const std::string& name) {
  if (name == "DAGAR") return SpatialKind::DAGAR;
  if (name == "CAR") return SpatialKind::CAR;
  if (name == "sparse CAR") return SpatialKind::SparseCAR;
  Rcpp::stop("Unknown spatial model: " + name);
}

GraphKind revision_graph_kind(const std::string& name) {
  if (name == "unstructured") return GraphKind::Unstructured;
  if (name == "directed") return GraphKind::Directed;
  if (name == "undirected") return GraphKind::Undirected;
  Rcpp::stop("Unknown fitted disease graph: " + name);
}

// [[Rcpp::export]]
Rcpp::List revision_sample(
    const arma::vec& y, const arma::mat& X, const arma::mat& Z, int q,
    const arma::mat& adjacency, const arma::mat& disease_adjacency,
    double alpha, int n_atoms, int runs, int burn, int thin,
    const std::string& spatial, const std::string& graph,
    double iw_df, double iw_scale) {
  return simulation_mcmc::run_gaussian_sampler(
    y, X, Z, q, adjacency, disease_adjacency, alpha, n_atoms, runs, burn, thin,
    revision_spatial_kind(spatial), revision_graph_kind(graph), iw_df, iw_scale
  );
}

// Deterministic diagnostics for the compile and algebra check.
// [[Rcpp::export]]
Rcpp::List revision_model_values(
    const arma::vec& rho, const arma::vec& eta, const arma::vec& dependence,
    const arma::mat& adjacency, const arma::mat& Z,
    const arma::mat& disease_adjacency, const arma::vec& field,
    const std::string& spatial, const std::string& graph,
    double iw_df, double iw_scale) {
  const auto spatial_kind = revision_spatial_kind(spatial);
  const auto graph_kind = revision_graph_kind(graph);
  const auto state = simulation_mcmc::build_model_state(
    rho, eta, dependence, adjacency, Z, disease_adjacency, spatial_kind, graph_kind
  );
  if (!state.valid) Rcpp::stop("Invalid model state in the algebra check.");
  Rcpp::List factors(rho.n_elem);
  for (arma::uword d = 0; d < rho.n_elem; ++d) {
    factors[d] = state.spatial.factor[d];
  }
  return Rcpp::List::create(
    Rcpp::Named("factors") = factors,
    Rcpp::Named("log_det_Q") = state.spatial.log_det_Q,
    Rcpp::Named("marginal_variance") = state.marginal_variance,
    Rcpp::Named("log_density") = simulation_mcmc::log_latent_density(
      field, state, graph_kind, adjacency.n_rows, rho.n_elem
    ),
    Rcpp::Named("log_prior") = simulation_mcmc::log_dependence_prior(
      dependence, state, graph_kind, iw_df, iw_scale
    )
  );
}
