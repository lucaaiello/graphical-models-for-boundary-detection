// Corrected single-chain multivariate DAGAR sampler for our method.
// Adaptation is confined to warm-up; simulation replications are parallelized in R.

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "../../common/gaussian_sampler.hpp"

// [[Rcpp::export]]
Rcpp::List sample_sim_gaussian_unstructured_DAGAR(
    const arma::vec& y, const arma::mat& X, const arma::mat& Z,
    int q, const arma::mat& adjacency, double alpha, int n_atoms,
    int runs, int burn, int thin) {
  const arma::mat no_disease_graph(q, q, arma::fill::zeros);
  return simulation_mcmc::run_gaussian_sampler(
    y, X, Z, q, adjacency, no_disease_graph, alpha, n_atoms,
    runs, burn, thin, simulation_mcmc::SpatialKind::DAGAR,
    simulation_mcmc::GraphKind::Unstructured
  );
}
