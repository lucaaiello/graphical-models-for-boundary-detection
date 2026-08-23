// Corrected single-chain sampler for the undirected MCAR experiment.
// Adaptation is confined to warm-up; simulation replications are parallelized in R.

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "../common/gaussian_sampler.hpp"

// [[Rcpp::export]]
Rcpp::List sample_sim_gaussian_undirected_CAR(
    const arma::vec& y, const arma::mat& X, const arma::mat& Z,
    int q, const arma::mat& adjacency, const arma::mat& disease_adjacency,
    double alpha, int n_atoms, int runs, int burn, int thin) {
  return simulation_mcmc::run_gaussian_sampler(
    y, X, Z, q, adjacency, disease_adjacency, alpha, n_atoms,
    runs, burn, thin, simulation_mcmc::SpatialKind::CAR,
    simulation_mcmc::GraphKind::Undirected
  );
}
