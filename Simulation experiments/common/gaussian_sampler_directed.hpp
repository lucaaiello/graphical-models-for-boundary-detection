#ifndef SIMULATION_EXPERIMENTS_GAUSSIAN_SAMPLER_HPP
#define SIMULATION_EXPERIMENTS_GAUSSIAN_SAMPLER_HPP

#include <RcppArmadillo.h>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace simulation_mcmc {

enum class SpatialKind { DAGAR, CAR, SparseCAR };
enum class GraphKind { Unstructured, Directed, Undirected, Independent };

struct SpatialState {
  // Each factor F satisfies Q = F.t() * F. Direct DAGAR factors are lower
  // triangular. The CAR and undirected factors are upper triangular.
  std::vector<arma::mat> factor;
  std::vector<arma::vec> marginal_variance;
  std::vector<arma::mat> inverse_factor;
  arma::vec log_det_Q;
  bool lower_factor;
  bool valid;
};

struct ModelState {
  SpatialState spatial;
  arma::mat A;
  arma::mat A_full;
  arma::mat L_disease;
  arma::vec marginal_variance;
  double rho_disease;
  bool valid;
};

inline double log1pexp_stable(double x) {
  if (x <= -37.0) return std::exp(x);
  if (x <= 18.0) return std::log1p(std::exp(x));
  if (x <= 33.3) return x + std::exp(-x);
  return x;
}

inline double logistic_stable(double x) {
  if (x >= 0.0) {
    const double z = std::exp(-x);
    return 1.0 / (1.0 + z);
  }
  const double z = std::exp(x);
  return z / (1.0 + z);
}

inline double bounded_transform(double x, double lower, double upper) {
  return lower + (upper - lower) * logistic_stable(x);
}

inline double log_unit_jacobian(double x) {
  return x - 2.0 * log1pexp_stable(x);
}

inline double finite_log_acceptance(double value) {
  if (!std::isfinite(value)) return -arma::datum::inf;
  return std::min(0.0, value);
}

inline arma::vec make_probabilities(const arma::vec& v) {
  const int atoms = static_cast<int>(v.n_elem);
  arma::vec probabilities(atoms, arma::fill::zeros);
  double remainder = 1.0;
  for (int atom = 0; atom < atoms - 1; ++atom) {
    probabilities(atom) = remainder * v(atom);
    remainder *= 1.0 - v(atom);
  }
  probabilities(atoms - 1) = remainder;
  return probabilities;
}

inline arma::ivec make_allocations(const arma::vec& F,
                                   const arma::vec& probabilities) {
  arma::vec cumulative = arma::cumsum(probabilities);
  cumulative(cumulative.n_elem - 1) = 1.0;
  arma::ivec allocations(F.n_elem, arma::fill::ones);
  for (arma::uword index = 0; index < F.n_elem; ++index) {
    arma::uword atom = 0;
    while (atom + 1 < cumulative.n_elem && F(index) > cumulative(atom)) {
      ++atom;
    }
    allocations(index) = static_cast<int>(atom + 1);
  }
  return allocations;
}

inline int make_allocation(double F, const arma::vec& probabilities) {
  double cumulative = 0.0;
  for (arma::uword atom = 0; atom < probabilities.n_elem; ++atom) {
    cumulative += probabilities(atom);
    if (F <= cumulative || atom + 1 == probabilities.n_elem) {
      return static_cast<int>(atom + 1);
    }
  }
  return static_cast<int>(probabilities.n_elem);
}

inline arma::vec allocations_to_phi(const arma::vec& theta,
                                    const arma::ivec& allocations) {
  arma::vec phi(allocations.n_elem, arma::fill::zeros);
  for (arma::uword index = 0; index < allocations.n_elem; ++index) {
    const int atom = allocations(index) - 1;
    if (atom < 0 || atom >= static_cast<int>(theta.n_elem)) {
      Rcpp::stop("Invalid mixture allocation.");
    }
    phi(index) = theta(atom);
  }
  return phi;
}

inline double calculate_eta_upper_bound(const arma::mat& Z,
                                        const arma::mat& adjacency) {
  std::vector<double> values;
  for (arma::uword row = 0; row < Z.n_rows; ++row) {
    for (arma::uword col = 0; col < Z.n_cols; ++col) {
      if (adjacency(row, col) != 0.0 && Z(row, col) > 0.0 &&
          std::isfinite(Z(row, col))) {
        values.push_back(Z(row, col));
      }
    }
  }
  if (values.empty()) Rcpp::stop("No positive neighboring covariate differences were found.");
  const std::size_t middle = values.size() / 2;
  std::nth_element(values.begin(), values.begin() + middle, values.end());
  double median = values[middle];
  if (values.size() % 2 == 0) {
    const double lower = *std::max_element(values.begin(), values.begin() + middle);
    median = 0.5 * (lower + median);
  }
  if (!(median > 0.0) || !std::isfinite(median)) {
    Rcpp::stop("The neighboring-difference median is invalid.");
  }
  return -std::log(0.5) / median;
}

inline std::vector<arma::mat> construct_adjacencies(
    const arma::mat& base_adjacency,
    const arma::mat& Z,
    const arma::vec& eta,
    bool learn_adjacency) {
  const int q = static_cast<int>(eta.n_elem);
  std::vector<arma::mat> W(q, base_adjacency);
  if (!learn_adjacency) return W;
  for (int disease = 0; disease < q; ++disease) {
    for (arma::uword row = 0; row < base_adjacency.n_rows; ++row) {
      for (arma::uword col = 0; col < base_adjacency.n_cols; ++col) {
        if (base_adjacency(row, col) != 0.0) {
          W[disease](row, col) =
            std::exp(-Z(row, col) * eta(disease)) >= 0.5 ? 1.0 : 0.0;
        } else {
          W[disease](row, col) = 0.0;
        }
      }
    }
    W[disease].diag().zeros();
    W[disease] = arma::symmatu(W[disease]);
  }
  return W;
}

inline bool sparse_car_factor(const arma::mat& Q, arma::mat& factor) {
  using SparseMatrix = Eigen::SparseMatrix<double>;
  const Eigen::Map<const Eigen::MatrixXd> dense(Q.memptr(), Q.n_rows, Q.n_cols);
  const SparseMatrix precision = dense.sparseView();
  // Keep the county order and the Q = F^T F convention of the dense path.
  Eigen::SimplicialLLT<SparseMatrix, Eigen::Upper, Eigen::NaturalOrdering<int>> chol;
  chol.compute(precision);
  if (chol.info() != Eigen::Success) return false;
  const SparseMatrix upper = chol.matrixU();
  factor.zeros(Q.n_rows, Q.n_cols);
  for (int column = 0; column < upper.outerSize(); ++column) {
    for (SparseMatrix::InnerIterator entry(upper, column); entry; ++entry) {
      factor(entry.row(), entry.col()) = entry.value();
    }
  }
  return true;
}

inline SpatialState build_spatial_state(const arma::vec& rho,
                                        const arma::vec& eta,
                                        const arma::mat& base_adjacency,
                                        const arma::mat& Z,
                                        SpatialKind spatial_kind,
                                        GraphKind graph_kind) {
  const int q = static_cast<int>(rho.n_elem);
  const int n = static_cast<int>(base_adjacency.n_rows);
  SpatialState state;
  state.valid = false;
  const std::vector<arma::mat> W = construct_adjacencies(
    base_adjacency, Z, eta, graph_kind != GraphKind::Independent
  );
  state.lower_factor = spatial_kind == SpatialKind::DAGAR &&
    graph_kind != GraphKind::Undirected;
  state.factor.resize(q);
  state.marginal_variance.resize(q);
  if (graph_kind == GraphKind::Directed) state.inverse_factor.resize(q);
  state.log_det_Q = arma::vec(q, arma::fill::zeros);
  const arma::mat identity = arma::eye(n, n);

  for (int disease = 0; disease < q; ++disease) {
    if (!(rho(disease) > 0.0 && rho(disease) < 1.0)) return state;
    arma::mat Q;
    arma::mat& factor = state.factor[disease];
    if (spatial_kind == SpatialKind::DAGAR) {
      const arma::mat W_lower = arma::trimatl(W[disease], -1);
      const arma::vec previous_neighbors = arma::sum(W_lower, 1);
      arma::vec tau =
        (1.0 + (previous_neighbors - 1.0) * std::pow(rho(disease), 2.0)) /
        (1.0 - std::pow(rho(disease), 2.0));
      if (!tau.is_finite() || arma::any(tau <= 0.0)) return state;
      factor = identity;
      for (int row = 1; row < n; ++row) {
        const double denominator =
          1.0 + (previous_neighbors(row) - 1.0) * std::pow(rho(disease), 2.0);
        for (int col = 0; col < row; ++col) {
          if (W_lower(row, col) != 0.0) {
            factor(row, col) = -rho(disease) / denominator;
          }
        }
      }
      factor.each_col() %= arma::sqrt(tau);
      // The undirected cross-disease blocks depend on the specific upper
      // Cholesky factor, so keep that convention for this model.
      if (!state.lower_factor) Q = factor.t() * factor;
    } else {
      // Proper CAR precision Q = D - rho W.  If adjacency learning isolates
      // an area, use the standard singleton convention D_ii = 1 so that its
      // spatial component remains independent with unit precision.
      arma::vec degree = arma::sum(W[disease], 1);
      degree.elem(arma::find(degree < 1.0)).ones();
      Q = arma::diagmat(degree) - rho(disease) * W[disease];
    }
    if (!state.lower_factor) {
      Q = 0.5 * (Q + Q.t());
      const bool factored = spatial_kind == SpatialKind::SparseCAR
        ? sparse_car_factor(Q, factor) : arma::chol(factor, Q, "upper");
      if (!factored) return state;
    }
    if (!factor.is_finite()) return state;
    arma::mat inverse_factor;
    const bool solved = state.lower_factor
      ? arma::solve(inverse_factor, arma::trimatl(factor), identity,
                    arma::solve_opts::fast + arma::solve_opts::no_approx)
      : arma::solve(inverse_factor, arma::trimatu(factor), identity,
                    arma::solve_opts::fast + arma::solve_opts::no_approx);
    if (!solved || !inverse_factor.is_finite()) return state;
    // Q^{-1} = F^{-1} F^{-T}. Its diagonal is the squared row norms of F^{-1}.
    if (graph_kind == GraphKind::Directed) {
      state.inverse_factor[disease] = std::move(inverse_factor);
    } else {
      state.marginal_variance[disease] = arma::sum(arma::square(inverse_factor), 1);
    }
    state.log_det_Q(disease) = 2.0 * arma::sum(arma::log(factor.diag()));
  }
  state.valid = state.log_det_Q.is_finite();
  return state;
}

inline arma::mat unstructured_A_from_raw(const arma::vec& raw, int q) {
  arma::mat A(q, q, arma::fill::zeros);
  int index = 0;
  for (int row = 0; row < q; ++row) {
    for (int col = 0; col <= row; ++col) {
      A(row, col) = row == col ? std::exp(raw(index)) : raw(index);
      ++index;
    }
  }
  return A;
}

inline arma::vec lower_triangle_values(const arma::mat& A) {
  const int q = static_cast<int>(A.n_rows);
  arma::vec values(q * (q + 1) / 2, arma::fill::zeros);
  int index = 0;
  for (int row = 0; row < q; ++row) {
    for (int col = 0; col <= row; ++col) values(index++) = A(row, col);
  }
  return values;
}

inline arma::mat directed_A_from_raw(const arma::vec& raw,
                                     const arma::mat& disease_adjacency,
                                     const arma::mat& geographic_adjacency,
                                     int n,
                                     int q) {
  arma::mat A(n * q, n * q, arma::fill::zeros);
  int index = 0;
  for (int disease = 0; disease < q; ++disease) {
    for (int parent = 0; parent < disease; ++parent) {
      if (disease_adjacency(disease, parent) != 0.0) {
        if (index + 1 >= static_cast<int>(raw.n_elem)) {
          Rcpp::stop("Directed dependence vector has the wrong length.");
        }
        A.submat(disease * n, parent * n,
                 (disease + 1) * n - 1, (parent + 1) * n - 1) =
          raw(index) * arma::eye(n, n) + raw(index + 1) * geographic_adjacency;
        index += 2;
      }
    }
  }
  if (index != static_cast<int>(raw.n_elem)) {
    Rcpp::stop("Directed dependence vector has unused entries.");
  }
  return A;
}

inline arma::vec independent_marginal_variances(const SpatialState& spatial,
                                                int n,
                                                int q) {
  arma::vec result(n * q, arma::fill::zeros);
  for (int disease = 0; disease < q; ++disease) {
    result.subvec(disease * n, (disease + 1) * n - 1) =
      spatial.marginal_variance[disease];
  }
  return result;
}

inline arma::vec unstructured_marginal_variances(const SpatialState& spatial,
                                                 const arma::mat& A,
                                                 int n,
                                                 int q) {
  arma::vec result(n * q, arma::fill::zeros);
  for (int disease = 0; disease < q; ++disease) {
    arma::vec current(n, arma::fill::zeros);
    for (int component = 0; component <= disease; ++component) {
      current += std::pow(A(disease, component), 2.0) *
        spatial.marginal_variance[component];
    }
    result.subvec(disease * n, (disease + 1) * n - 1) = current;
  }
  return result;
}

inline arma::vec directed_marginal_variances(const SpatialState& spatial,
                                             const arma::mat& A,
                                             const arma::mat& disease_adjacency,
                                             int n, int q) {
  // For each innovation source, solve (I - A) T = blockdiag(F_d^{-1})
  // by disease blocks. Accumulate diag(T T^T) without forming either full matrix.
  arma::vec result(n * q, arma::fill::zeros);
  std::vector<arma::mat> blocks(q);
  for (int source = 0; source < q; ++source) {
    blocks[source] = spatial.inverse_factor[source];
    for (int disease = source; disease < q; ++disease) {
      if (disease != source) {
        blocks[disease].zeros(n, n);
        for (int parent = source; parent < disease; ++parent) {
          if (disease_adjacency(disease, parent) != 0.0) {
            blocks[disease] += A.submat(disease * n, parent * n,
                                        (disease + 1) * n - 1, (parent + 1) * n - 1)
              * blocks[parent];
          }
        }
      }
      result.subvec(disease * n, (disease + 1) * n - 1) +=
        arma::sum(arma::square(blocks[disease]), 1);
    }
  }
  return result;
}

inline ModelState build_model_state(const arma::vec& rho,
                                    const arma::vec& eta,
                                    const arma::vec& dependence_raw,
                                    const arma::mat& base_adjacency,
                                    const arma::mat& Z,
                                    const arma::mat& disease_adjacency,
                                    SpatialKind spatial_kind,
                                    GraphKind graph_kind,
                                    const SpatialState* current_spatial = nullptr) {
  const int n = static_cast<int>(base_adjacency.n_rows);
  const int q = static_cast<int>(rho.n_elem);
  ModelState state;
  state.valid = false;
  state.rho_disease = 0.0;
  state.spatial = current_spatial ? *current_spatial : build_spatial_state(
    rho, eta, base_adjacency, Z, spatial_kind, graph_kind
  );
  if (!state.spatial.valid) return state;

  if (graph_kind == GraphKind::Unstructured) {
    state.A = unstructured_A_from_raw(dependence_raw, q);
    if (!state.A.is_finite() || arma::any(state.A.diag() <= 0.0)) return state;
    state.marginal_variance =
      unstructured_marginal_variances(state.spatial, state.A, n, q);
  } else if (graph_kind == GraphKind::Directed) {
    state.A_full = directed_A_from_raw(
      dependence_raw, disease_adjacency, base_adjacency, n, q
    );
    state.marginal_variance = directed_marginal_variances(
      state.spatial, state.A_full, disease_adjacency, n, q
    );
  } else if (graph_kind == GraphKind::Undirected) {
    if (dependence_raw.n_elem != 1) return state;
    state.rho_disease = bounded_transform(dependence_raw(0), -1.0, 1.0);
    const arma::vec degree = arma::sum(disease_adjacency, 1);
    state.L_disease =
      arma::diagmat(degree) - state.rho_disease * disease_adjacency;
    state.L_disease = 0.5 * (state.L_disease + state.L_disease.t());
    arma::mat inverse_L;
    if (!arma::inv_sympd(inverse_L, state.L_disease) || !inverse_L.is_finite()) {
      return state;
    }
    state.marginal_variance = arma::vec(n * q, arma::fill::zeros);
    for (int disease = 0; disease < q; ++disease) {
      state.marginal_variance.subvec(disease * n, (disease + 1) * n - 1) =
        inverse_L(disease, disease) * state.spatial.marginal_variance[disease];
    }
  } else {
    state.marginal_variance = independent_marginal_variances(state.spatial, n, q);
  }

  state.valid = state.marginal_variance.is_finite() &&
    arma::all(state.marginal_variance > 0.0);
  return state;
}

inline double log_latent_density(const arma::vec& r,
                                 const ModelState& state,
                                 GraphKind graph_kind,
                                 int n,
                                 int q) {
  if (!state.valid) return -arma::datum::inf;
  double result = 0.5 * arma::sum(state.spatial.log_det_Q);

  if (graph_kind == GraphKind::Unstructured) {
    arma::mat inverse_A;
    if (!arma::inv(inverse_A, arma::trimatl(state.A)) || !inverse_A.is_finite()) {
      return -arma::datum::inf;
    }
    result -= n * arma::sum(arma::log(state.A.diag()));
    for (int disease = 0; disease < q; ++disease) {
      arma::vec epsilon(n, arma::fill::zeros);
      for (int component = 0; component <= disease; ++component) {
        epsilon += inverse_A(disease, component) *
          r.subvec(component * n, (component + 1) * n - 1);
      }
      const arma::vec whitened = state.spatial.factor[disease] * epsilon;
      result -= 0.5 * arma::dot(whitened, whitened);
    }
  } else if (graph_kind == GraphKind::Directed) {
    const arma::vec epsilon = (arma::eye(n * q, n * q) - state.A_full) * r;
    for (int disease = 0; disease < q; ++disease) {
      const arma::vec part = epsilon.subvec(disease * n, (disease + 1) * n - 1);
      const arma::vec whitened = state.spatial.factor[disease] * part;
      result -= 0.5 * arma::dot(whitened, whitened);
    }
  } else if (graph_kind == GraphKind::Undirected) {
    arma::mat chol_L;
    if (!arma::chol(chol_L, state.L_disease, "upper")) return -arma::datum::inf;
    result += n * arma::sum(arma::log(chol_L.diag()));
    arma::mat transformed(n, q, arma::fill::zeros);
    for (int disease = 0; disease < q; ++disease) {
      transformed.col(disease) = state.spatial.factor[disease] *
        r.subvec(disease * n, (disease + 1) * n - 1);
    }
    result -= 0.5 * arma::trace(transformed.t() * transformed * state.L_disease);
  } else {
    for (int disease = 0; disease < q; ++disease) {
      const arma::vec part = r.subvec(disease * n, (disease + 1) * n - 1);
      const arma::vec whitened = state.spatial.factor[disease] * part;
      result -= 0.5 * arma::dot(whitened, whitened);
    }
  }
  return std::isfinite(result) ? result : -arma::datum::inf;
}

inline arma::vec sample_latent_prior(const ModelState& state,
                                     GraphKind graph_kind,
                                     int n,
                                     int q) {
  arma::vec epsilon(n * q, arma::fill::zeros);
  for (int disease = 0; disease < q; ++disease) {
    const arma::mat& factor = state.spatial.factor[disease];
    const arma::vec noise = arma::randn<arma::vec>(n);
    arma::vec sample;
    const bool solved = state.spatial.lower_factor
      ? arma::solve(sample, arma::trimatl(factor), noise, arma::solve_opts::fast)
      : arma::solve(sample, arma::trimatu(factor), noise, arma::solve_opts::fast);
    if (!solved) Rcpp::stop("Could not draw the initial spatial field.");
    epsilon.subvec(disease * n, (disease + 1) * n - 1) = sample;
  }
  if (graph_kind == GraphKind::Unstructured) {
    arma::vec r(n * q, arma::fill::zeros);
    for (int disease = 0; disease < q; ++disease) {
      for (int component = 0; component <= disease; ++component) {
        r.subvec(disease * n, (disease + 1) * n - 1) +=
          state.A(disease, component) *
          epsilon.subvec(component * n, (component + 1) * n - 1);
      }
    }
    return r;
  }
  if (graph_kind == GraphKind::Directed) {
    return arma::solve(arma::eye(n * q, n * q) - state.A_full, epsilon);
  }
  if (graph_kind == GraphKind::Undirected) {
    arma::mat inverse_L;
    if (!arma::inv_sympd(inverse_L, state.L_disease)) {
      Rcpp::stop("Could not invert the disease precision during initialization.");
    }
    arma::mat chol_covariance;
    if (!arma::chol(chol_covariance, inverse_L, "lower")) {
      Rcpp::stop("Could not factor the disease covariance during initialization.");
    }
    arma::mat z = arma::randn<arma::mat>(n, q) * chol_covariance.t();
    arma::vec r(n * q, arma::fill::zeros);
    for (int disease = 0; disease < q; ++disease) {
      r.subvec(disease * n, (disease + 1) * n - 1) =
        arma::solve(arma::trimatu(state.spatial.factor[disease]),
                    z.col(disease));
    }
    return r;
  }
  return epsilon;
}

inline double gaussian_allocation_log_likelihood(
    const arma::vec& y,
    const arma::vec& X_beta,
    const arma::vec& theta,
    const arma::ivec& allocations,
    const arma::vec& taud,
    int n) {
  double result = 0.0;
  for (arma::uword index = 0; index < y.n_elem; ++index) {
    const double residual =
      y(index) - X_beta(index) - theta(allocations(index) - 1);
    result -= 0.5 * taud(static_cast<int>(index) / n) * residual * residual;
  }
  return result;
}

inline arma::vec F_from_state(const arma::vec& r, const ModelState& state) {
  return arma::normcdf(
    r,
    arma::vec(r.n_elem, arma::fill::zeros),
    arma::sqrt(state.marginal_variance)
  );
}

inline arma::vec safe_multivariate_normal(const arma::vec& mean,
                                          const arma::mat& covariance) {
  arma::mat symmetric = 0.5 * (covariance + covariance.t());
  if (!symmetric.is_finite()) {
    Rcpp::stop("An adaptive proposal covariance contains non-finite values.");
  }
  double jitter = 1e-10;
  arma::mat chol_lower;
  for (int attempt = 0; attempt < 10; ++attempt) {
    if (arma::chol(chol_lower,
                   symmetric + jitter * arma::eye(symmetric.n_rows, symmetric.n_cols),
                   "lower")) {
      return mean + chol_lower * arma::randn<arma::vec>(mean.n_elem);
    }
    jitter *= 10.0;
  }
  Rcpp::stop("Could not regularize an adaptive proposal covariance.");
}

struct BlockAdaptation {
  arma::vec mean;
  arma::mat covariance;
  arma::mat proposal;
  double log_scale;
  double target;

  BlockAdaptation() : log_scale(0.0), target(0.234) {}

  BlockAdaptation(const arma::vec& initial, double initial_variance,
                  double target_acceptance = 0.234)
    : mean(initial),
      covariance(initial_variance * arma::eye(initial.n_elem, initial.n_elem)),
      proposal(initial_variance * arma::eye(initial.n_elem, initial.n_elem)),
      log_scale(0.0), target(target_acceptance) {}

  void update(const arma::vec& current, double acceptance_probability,
              int iteration) {
    const double gain = std::pow(static_cast<double>(iteration) + 2.0, -0.7);
    const arma::vec difference = current - mean;
    mean += gain * difference;
    covariance = (1.0 - gain) * covariance +
      gain * (difference * difference.t());
    log_scale += gain * (acceptance_probability - target);
    // The +/-50 guard prevents floating-point overflow only; it is not a
    // statistical restriction on the adapted proposal scale.
    const double safe_log_scale = std::max(-50.0, std::min(50.0, log_scale));
    proposal = std::exp(safe_log_scale) *
      (0.5 * (covariance + covariance.t()) +
       1e-10 * arma::eye(covariance.n_rows, covariance.n_cols));
  }
};

inline double log_unstructured_A_prior(const arma::mat& A,
                                       double iw_df, double iw_scale) {
  const int q = static_cast<int>(A.n_rows);
  if (!A.is_finite() || arma::any(A.diag() <= 0.0)) return -arma::datum::inf;
  arma::mat inverse_A;
  if (!arma::inv(inverse_A, arma::trimatl(A)) || !inverse_A.is_finite()) {
    return -arma::datum::inf;
  }
  const arma::mat inverse_sigma = inverse_A.t() * inverse_A;
  const double log_det_sigma = 2.0 * arma::sum(arma::log(A.diag()));
  double log_jacobian = q * std::log(2.0);
  for (int index = 0; index < q; ++index) {
    log_jacobian += (q - index) * std::log(A(index, index));
  }
  const double result =
    -0.5 * (iw_df + q + 1.0) * log_det_sigma + log_jacobian -
    0.5 * iw_scale * arma::trace(inverse_sigma) + arma::sum(arma::log(A.diag()));
  return std::isfinite(result) ? result : -arma::datum::inf;
}

inline double log_dependence_prior(const arma::vec& raw,
                                   const ModelState& state,
                                   GraphKind graph_kind,
                                   double iw_df, double iw_scale) {
  if (graph_kind == GraphKind::Unstructured) {
    return log_unstructured_A_prior(state.A, iw_df, iw_scale);
  }
  if (graph_kind == GraphKind::Directed) {
    return -0.5 * arma::dot(raw, raw) / 100.0;
  }
  if (graph_kind == GraphKind::Undirected) {
    return log_unit_jacobian(raw(0));
  }
  return 0.0;
}

inline arma::vec reported_dependence(const arma::vec& raw,
                                     const ModelState& state,
                                     GraphKind graph_kind) {
  if (graph_kind == GraphKind::Unstructured) return lower_triangle_values(state.A);
  if (graph_kind == GraphKind::Undirected) return arma::vec({state.rho_disease});
  return raw;
}

inline Rcpp::List run_gaussian_sampler(
    const arma::vec& y,
    const arma::mat& X,
    const arma::mat& Z,
    int q,
    const arma::mat& base_adjacency,
    const arma::mat& disease_adjacency,
    double alpha,
    int n_atoms,
    int runs,
    int burn,
    int thin,
    SpatialKind spatial_kind,
    GraphKind graph_kind,
    double iw_df, double iw_scale) {
  if (q < 1 || y.n_elem % q != 0) Rcpp::stop("y and q are incompatible.");
  if (runs < 1 || burn < 0 || thin < 1) Rcpp::stop("Invalid MCMC settings.");
  if (n_atoms < 2) Rcpp::stop("At least two mixture atoms are required.");
  if (graph_kind == GraphKind::Unstructured &&
      (!std::isfinite(iw_df) || iw_df <= q - 1 ||
       !std::isfinite(iw_scale) || iw_scale <= 0.0)) {
    Rcpp::stop("The inverse-Wishart prior requires df > q - 1 and positive scale.");
  }
  const int n = static_cast<int>(y.n_elem) / q;
  const int nq = n * q;
  const int p = static_cast<int>(X.n_cols);
  if (p % q != 0 || X.n_rows != static_cast<arma::uword>(nq)) {
    Rcpp::stop("X must be block diagonal with the same number of columns per disease.");
  }
  const int p_per_disease = p / q;
  const int iterations = burn + runs * thin;
  const bool learn_adjacency = graph_kind != GraphKind::Independent;
  const double eta_upper = calculate_eta_upper_bound(Z, base_adjacency);

  arma::vec beta(p, arma::fill::zeros);
  arma::vec X_beta = X * beta;
  arma::vec taud(q, arma::fill::ones);
  arma::vec theta(n_atoms, arma::fill::zeros);
  double taus = 1.0;
  arma::vec v(n_atoms, arma::fill::value(0.1));
  arma::vec v_raw = arma::log(v) - arma::log(1.0 - v);
  arma::vec rho(q, arma::fill::value(0.5));
  arma::vec rho_raw = arma::log(rho) - arma::log(1.0 - rho);
  arma::vec eta(q, arma::fill::value(std::min(0.1, 0.5 * eta_upper)));
  arma::vec eta_raw(q, arma::fill::zeros);
  for (int disease = 0; disease < q; ++disease) {
    const double fraction = eta(disease) / eta_upper;
    eta_raw(disease) = std::log(fraction) - std::log(1.0 - fraction);
  }

  arma::vec dependence_raw;
  if (graph_kind == GraphKind::Unstructured) {
    dependence_raw = arma::vec(q * (q + 1) / 2, arma::fill::zeros);
  } else if (graph_kind == GraphKind::Directed) {
    int edges = 0;
    for (int disease = 0; disease < q; ++disease) {
      for (int parent = 0; parent < disease; ++parent) {
        if (disease_adjacency(disease, parent) != 0.0) ++edges;
      }
    }
    dependence_raw = arma::vec(2 * edges, arma::fill::zeros);
  } else if (graph_kind == GraphKind::Undirected) {
    dependence_raw = arma::vec(1, arma::fill::zeros);
  } else {
    dependence_raw = arma::vec();
  }

  ModelState state = build_model_state(
    rho, eta, dependence_raw, base_adjacency, Z, disease_adjacency,
    spatial_kind, graph_kind
  );
  if (!state.valid) Rcpp::stop("The initial latent Gaussian state is invalid.");
  arma::vec r = sample_latent_prior(state, graph_kind, n, q);
  double latent_log_density = log_latent_density(r, state, graph_kind, n, q);
  arma::vec F = F_from_state(r, state);
  arma::vec probabilities = make_probabilities(v);
  arma::ivec allocations = make_allocations(F, probabilities);
  arma::vec phi = allocations_to_phi(theta, allocations);

  arma::mat keep_beta(runs, p);
  arma::mat keep_taud(runs, q);
  arma::mat keep_phi(runs, nq);
  arma::mat keep_theta(runs, n_atoms);
  arma::mat keep_rho(runs, q);
  arma::mat keep_v(runs, n_atoms);
  arma::mat keep_r(runs, nq);
  arma::mat keep_eta(runs, q);
  arma::vec keep_taus(runs);
  const int dependence_columns = graph_kind == GraphKind::Independent ? 0 :
    static_cast<int>(reported_dependence(dependence_raw, state, graph_kind).n_elem);
  arma::mat keep_dependence(runs, dependence_columns);

  arma::vec r_mean = r;
  arma::vec r_variance(nq, arma::fill::value(0.1));
  arma::vec r_log_scale(nq, arma::fill::zeros);
  arma::vec r_proposal_variance(nq, arma::fill::value(0.1));
  BlockAdaptation v_adaptation(v_raw, 0.1);
  BlockAdaptation rho_adaptation(rho_raw, 0.05);
  BlockAdaptation eta_adaptation(eta_raw, 0.05);
  BlockAdaptation dependence_adaptation;
  if (graph_kind != GraphKind::Independent) {
    dependence_adaptation = BlockAdaptation(dependence_raw, 0.02);
  }

  arma::vec accepted_r(nq, arma::fill::zeros);
  double accepted_v = 0.0;
  double accepted_rho = 0.0;
  double accepted_eta = 0.0;
  double accepted_dependence = 0.0;
  int retained = 0;
  double maximum_F_gap = 0.0;
  int maximum_allocation_mismatch = 0;

  for (int iteration = 0; iteration < iterations; ++iteration) {
    Rcpp::checkUserInterrupt();

    // Gibbs update for disease-specific regression coefficients.
    for (int disease = 0; disease < q; ++disease) {
      const int row_start = disease * n;
      const int row_end = (disease + 1) * n - 1;
      const int col_start = disease * p_per_disease;
      const int col_end = (disease + 1) * p_per_disease - 1;
      const arma::mat X_block = X.submat(row_start, col_start, row_end, col_end);
      arma::mat precision = taud(disease) * X_block.t() * X_block +
        0.0001 * arma::eye(p_per_disease, p_per_disease);
      arma::mat covariance;
      if (!arma::inv_sympd(covariance, precision)) {
        Rcpp::stop("Regression precision is not positive definite.");
      }
      const arma::vec mean = covariance * taud(disease) * X_block.t() *
        (y.subvec(row_start, row_end) - phi.subvec(row_start, row_end));
      beta.subvec(col_start, col_end) =
        safe_multivariate_normal(mean, covariance);
      X_beta.subvec(row_start, row_end) =
        X_block * beta.subvec(col_start, col_end);
    }

    // Gibbs update for mixture atoms.
    for (int atom = 0; atom < n_atoms; ++atom) {
      double numerator = 0.0;
      double precision = taus;
      for (int index = 0; index < nq; ++index) {
        if (allocations(index) == atom + 1) {
          const int disease = index / n;
          numerator += taud(disease) * (y(index) - X_beta(index));
          precision += taud(disease);
        }
      }
      theta(atom) = R::rnorm(numerator / precision, 1.0 / std::sqrt(precision));
    }
    phi = allocations_to_phi(theta, allocations);

    // Gibbs precision updates.
    for (int disease = 0; disease < q; ++disease) {
      const int start = disease * n;
      const int end = (disease + 1) * n - 1;
      const arma::vec residual = y.subvec(start, end) -
        X_beta.subvec(start, end) - phi.subvec(start, end);
      const double shape = 0.5 * n + 2.0;
      const double rate = 0.5 * arma::dot(residual, residual) + 0.1;
      taud(disease) = R::rgamma(shape, 1.0 / rate);
    }
    taus = R::rgamma(0.5 * n_atoms + 2.0,
                     1.0 / (0.5 * arma::dot(theta, theta) + 1.0));

    // Adaptive component-wise random-walk update for every latent r coordinate.
    for (int index = 0; index < nq; ++index) {
      arma::vec proposed_r = r;
      proposed_r(index) = R::rnorm(r(index), std::sqrt(r_proposal_variance(index)));
      arma::vec proposed_F = F;
      proposed_F(index) = R::pnorm(proposed_r(index), 0.0,
                                   std::sqrt(state.marginal_variance(index)), 1, 0);
      arma::ivec proposed_allocations = allocations;
      proposed_allocations(index) = make_allocation(proposed_F(index), probabilities);
      const double proposed_latent_density =
        log_latent_density(proposed_r, state, graph_kind, n, q);
      const int disease = index / n;
      const double old_residual =
        y(index) - X_beta(index) - theta(allocations(index) - 1);
      const double new_residual =
        y(index) - X_beta(index) - theta(proposed_allocations(index) - 1);
      const double log_acceptance = finite_log_acceptance(
        proposed_latent_density - latent_log_density -
        0.5 * taud(disease) * (new_residual * new_residual -
                               old_residual * old_residual)
      );
      const double acceptance_probability = std::exp(log_acceptance);
      if (R::runif(0.0, 1.0) < acceptance_probability) {
        r = proposed_r;
        F = proposed_F;
        allocations = proposed_allocations;
        phi(index) = theta(allocations(index) - 1);
        latent_log_density = proposed_latent_density;
        accepted_r(index) += 1.0;
      }
      if (iteration < burn) {
        const double gain = std::pow(static_cast<double>(iteration) + 2.0, -0.7);
        const double difference = r(index) - r_mean(index);
        r_mean(index) += gain * difference;
        r_variance(index) = (1.0 - gain) * r_variance(index) +
          gain * difference * difference;
        r_log_scale(index) += gain * (acceptance_probability - 0.44);
        const double safe_log_scale =
          std::max(-50.0, std::min(50.0, r_log_scale(index)));
        r_proposal_variance(index) =
          std::exp(safe_log_scale) * std::max(r_variance(index), 1e-10);
      }
    }

    // Adaptive block update for all stick-breaking variables.
    const arma::vec proposed_v_raw =
      safe_multivariate_normal(v_raw, v_adaptation.proposal);
    arma::vec proposed_v(n_atoms);
    for (int atom = 0; atom < n_atoms; ++atom) {
      proposed_v(atom) = logistic_stable(proposed_v_raw(atom));
    }
    const arma::vec proposed_probabilities = make_probabilities(proposed_v);
    const arma::ivec proposed_allocations = make_allocations(F, proposed_probabilities);
    double log_acceptance_v =
      gaussian_allocation_log_likelihood(
        y, X_beta, theta, proposed_allocations, taud, n
      ) - gaussian_allocation_log_likelihood(
        y, X_beta, theta, allocations, taud, n
      );
    for (int atom = 0; atom < n_atoms; ++atom) {
      log_acceptance_v +=
        proposed_v_raw(atom) - (alpha + 1.0) * log1pexp_stable(proposed_v_raw(atom)) -
        v_raw(atom) + (alpha + 1.0) * log1pexp_stable(v_raw(atom));
    }
    log_acceptance_v = finite_log_acceptance(log_acceptance_v);
    const double probability_v = std::exp(log_acceptance_v);
    if (R::runif(0.0, 1.0) < probability_v) {
      v_raw = proposed_v_raw;
      v = proposed_v;
      probabilities = proposed_probabilities;
      allocations = proposed_allocations;
      phi = allocations_to_phi(theta, allocations);
      accepted_v += 1.0;
    }
    if (iteration < burn) v_adaptation.update(v_raw, probability_v, iteration);

    // Adaptive block update for all disease-specific spatial correlations.
    const arma::vec proposed_rho_raw =
      safe_multivariate_normal(rho_raw, rho_adaptation.proposal);
    arma::vec proposed_rho(q);
    for (int disease = 0; disease < q; ++disease) {
      proposed_rho(disease) = logistic_stable(proposed_rho_raw(disease));
    }
    ModelState proposed_state = build_model_state(
      proposed_rho, eta, dependence_raw, base_adjacency, Z,
      disease_adjacency, spatial_kind, graph_kind
    );
    double log_acceptance_rho = -arma::datum::inf;
    arma::vec proposed_state_F;
    arma::ivec proposed_state_allocations;
    double proposed_latent_density = -arma::datum::inf;
    if (proposed_state.valid) {
      proposed_latent_density =
        log_latent_density(r, proposed_state, graph_kind, n, q);
      proposed_state_F = F_from_state(r, proposed_state);
      proposed_state_allocations = make_allocations(proposed_state_F, probabilities);
      log_acceptance_rho = proposed_latent_density - latent_log_density +
        gaussian_allocation_log_likelihood(
          y, X_beta, theta, proposed_state_allocations, taud, n
        ) - gaussian_allocation_log_likelihood(
          y, X_beta, theta, allocations, taud, n
        );
      for (int disease = 0; disease < q; ++disease) {
        log_acceptance_rho += log_unit_jacobian(proposed_rho_raw(disease)) -
          log_unit_jacobian(rho_raw(disease));
      }
      log_acceptance_rho = finite_log_acceptance(log_acceptance_rho);
    }
    const double probability_rho = std::exp(log_acceptance_rho);
    if (R::runif(0.0, 1.0) < probability_rho) {
      rho_raw = proposed_rho_raw;
      rho = proposed_rho;
      state = proposed_state;
      F = proposed_state_F;
      allocations = proposed_state_allocations;
      phi = allocations_to_phi(theta, allocations);
      latent_log_density = proposed_latent_density;
      accepted_rho += 1.0;
    }
    if (iteration < burn) {
      rho_adaptation.update(rho_raw, probability_rho, iteration);
    }

    // Adaptive adjacency-regression block; absent for fixed-adjacency CAR.
    if (learn_adjacency) {
      const arma::vec proposed_eta_raw =
        safe_multivariate_normal(eta_raw, eta_adaptation.proposal);
      arma::vec proposed_eta(q);
      for (int disease = 0; disease < q; ++disease) {
        proposed_eta(disease) =
          bounded_transform(proposed_eta_raw(disease), 0.0, eta_upper);
      }
      proposed_state = build_model_state(
        rho, proposed_eta, dependence_raw, base_adjacency, Z,
        disease_adjacency, spatial_kind, graph_kind
      );
      double log_acceptance_eta = -arma::datum::inf;
      if (proposed_state.valid) {
        proposed_latent_density =
          log_latent_density(r, proposed_state, graph_kind, n, q);
        proposed_state_F = F_from_state(r, proposed_state);
        proposed_state_allocations = make_allocations(proposed_state_F, probabilities);
        log_acceptance_eta = proposed_latent_density - latent_log_density +
          gaussian_allocation_log_likelihood(
            y, X_beta, theta, proposed_state_allocations, taud, n
          ) - gaussian_allocation_log_likelihood(
            y, X_beta, theta, allocations, taud, n
          );
        for (int disease = 0; disease < q; ++disease) {
          log_acceptance_eta += log_unit_jacobian(proposed_eta_raw(disease)) -
            log_unit_jacobian(eta_raw(disease));
        }
        log_acceptance_eta = finite_log_acceptance(log_acceptance_eta);
      }
      const double probability_eta = std::exp(log_acceptance_eta);
      if (R::runif(0.0, 1.0) < probability_eta) {
        eta_raw = proposed_eta_raw;
        eta = proposed_eta;
        state = proposed_state;
        F = proposed_state_F;
        allocations = proposed_state_allocations;
        phi = allocations_to_phi(theta, allocations);
        latent_log_density = proposed_latent_density;
        accepted_eta += 1.0;
      }
      if (iteration < burn) {
        eta_adaptation.update(eta_raw, probability_eta, iteration);
      }
    }

    // Adaptive dependence block (A, directed alpha coefficients, or rho_dis).
    if (graph_kind != GraphKind::Independent) {
      const arma::vec proposed_dependence_raw = safe_multivariate_normal(
        dependence_raw, dependence_adaptation.proposal
      );
      proposed_state = build_model_state(
        rho, eta, proposed_dependence_raw, base_adjacency, Z,
        disease_adjacency, spatial_kind, graph_kind, &state.spatial
      );
      double log_acceptance_dependence = -arma::datum::inf;
      if (proposed_state.valid) {
        proposed_latent_density =
          log_latent_density(r, proposed_state, graph_kind, n, q);
        proposed_state_F = F_from_state(r, proposed_state);
        proposed_state_allocations = make_allocations(proposed_state_F, probabilities);
        log_acceptance_dependence = proposed_latent_density - latent_log_density +
          gaussian_allocation_log_likelihood(
            y, X_beta, theta, proposed_state_allocations, taud, n
          ) - gaussian_allocation_log_likelihood(
            y, X_beta, theta, allocations, taud, n
          ) + log_dependence_prior(
            proposed_dependence_raw, proposed_state, graph_kind, iw_df, iw_scale
          ) - log_dependence_prior(dependence_raw, state, graph_kind, iw_df, iw_scale);
        log_acceptance_dependence =
          finite_log_acceptance(log_acceptance_dependence);
      }
      const double probability_dependence = std::exp(log_acceptance_dependence);
      if (R::runif(0.0, 1.0) < probability_dependence) {
        dependence_raw = proposed_dependence_raw;
        state = proposed_state;
        F = proposed_state_F;
        allocations = proposed_state_allocations;
        phi = allocations_to_phi(theta, allocations);
        latent_log_density = proposed_latent_density;
        accepted_dependence += 1.0;
      }
      if (iteration < burn) {
        dependence_adaptation.update(
          dependence_raw, probability_dependence, iteration
        );
      }
    }

    if (iteration >= burn && (iteration - burn) % thin == 0) {
      const arma::vec reconstructed_F = F_from_state(r, state);
      maximum_F_gap = std::max(
        maximum_F_gap, arma::max(arma::abs(reconstructed_F - F))
      );
      const arma::ivec reconstructed_allocations =
        make_allocations(reconstructed_F, probabilities);
      maximum_allocation_mismatch = std::max(
        maximum_allocation_mismatch,
        static_cast<int>(arma::accu(reconstructed_allocations != allocations))
      );
      if (maximum_F_gap > 1e-10 || maximum_allocation_mismatch > 0) {
        Rcpp::stop("Latent allocation state became inconsistent.");
      }
      keep_beta.row(retained) = beta.t();
      keep_taud.row(retained) = taud.t();
      keep_phi.row(retained) = phi.t();
      keep_theta.row(retained) = theta.t();
      keep_rho.row(retained) = rho.t();
      keep_v.row(retained) = v.t();
      keep_r.row(retained) = r.t();
      keep_eta.row(retained) = eta.t();
      keep_taus(retained) = taus;
      if (dependence_columns > 0) {
        keep_dependence.row(retained) =
          reported_dependence(dependence_raw, state, graph_kind).t();
      }
      ++retained;
    }
  }

  if (retained != runs) Rcpp::stop("The sampler retained an unexpected number of draws.");
  const double denominator = static_cast<double>(iterations);
  return Rcpp::List::create(
    Rcpp::_["beta"] = keep_beta,
    Rcpp::_["taud"] = keep_taud,
    Rcpp::_["phi"] = keep_phi,
    Rcpp::_["theta"] = keep_theta,
    Rcpp::_["rho"] = keep_rho,
    Rcpp::_["v"] = keep_v,
    Rcpp::_["r"] = keep_r,
    Rcpp::_["eta"] = keep_eta,
    Rcpp::_["taus"] = keep_taus,
    Rcpp::_["dependence"] = keep_dependence,
    Rcpp::_["acceptance"] = Rcpp::List::create(
      Rcpp::_["r_mean"] = arma::mean(accepted_r / denominator),
      Rcpp::_["r_by_coordinate"] = accepted_r / denominator,
      Rcpp::_["v"] = accepted_v / denominator,
      Rcpp::_["rho"] = accepted_rho / denominator,
      Rcpp::_["eta"] = learn_adjacency ? accepted_eta / denominator : NA_REAL,
      Rcpp::_["dependence"] = graph_kind != GraphKind::Independent ?
        accepted_dependence / denominator : NA_REAL
    ),
    Rcpp::_["proposal_variances"] = Rcpp::List::create(
      Rcpp::_["r"] = r_proposal_variance,
      Rcpp::_["v"] = v_adaptation.proposal,
      Rcpp::_["rho"] = rho_adaptation.proposal,
      Rcpp::_["eta"] = eta_adaptation.proposal,
      Rcpp::_["dependence"] = graph_kind != GraphKind::Independent ?
        Rcpp::wrap(dependence_adaptation.proposal) : R_NilValue
    ),
    Rcpp::_["state_checks"] = Rcpp::List::create(
      Rcpp::_["maximum_F_gap"] = maximum_F_gap,
      Rcpp::_["maximum_allocation_mismatch"] = maximum_allocation_mismatch
    )
  );
}

}  // namespace simulation_mcmc

#endif
