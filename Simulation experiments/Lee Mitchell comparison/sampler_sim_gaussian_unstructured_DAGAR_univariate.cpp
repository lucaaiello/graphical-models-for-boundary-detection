// Corrected single-chain univariate DAGAR sampler for the Lee--Mitchell comparison.
// Adaptation is confined to warm-up; simulation replications are parallelized in R.

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "../common/gaussian_sampler.hpp"

// [[Rcpp::export]]
Rcpp::List sample_sim_gaussian_unstructured_DAGAR(
    const arma::vec& y, const arma::mat& X, const arma::mat& Z,
    int q, const arma::mat& adjacency, double alpha, int n_atoms,
    int runs, int burn, int thin) {
  if (q != 1) Rcpp::stop("The univariate comparison requires q = 1.");
  const arma::mat no_disease_graph(1, 1, arma::fill::zeros);
  return simulation_mcmc::run_gaussian_sampler(
    y, X, Z, 1, adjacency, no_disease_graph, alpha, n_atoms,
    runs, burn, thin, simulation_mcmc::SpatialKind::DAGAR,
    simulation_mcmc::GraphKind::Unstructured
  );
}
