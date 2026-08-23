# Audit of the legacy simulation samplers

## Conclusion

The simulation results produced by the legacy samplers should be regenerated.
The old code does not merely lack modern adaptation: several transitions do not
target the stated posterior consistently. The new workflows therefore use the
shared sampler in `common/gaussian_sampler.hpp` and do not read legacy `runs_*`
files.

## Findings

1. **Incorrect Gaussian-CDF scaling.** Several legacy samplers construct the
   allocation transform from a diagonal associated with the latent precision,
   rather than the diagonal of the latent marginal covariance. The required
   deterministic transform is `Phi(r_i / sqrt(Var(r_i)))`.

2. **Stale deterministic allocations.** Accepted updates of spatial
   correlations, adjacency coefficients, and cross-disease covariance or graph
   parameters change the latent covariance. In the legacy code, those updates
   do not consistently recompute the Gaussian-CDF values, allocations, and
   spatial effects or include the induced observation-likelihood change.

3. **Disabled CAR correlation updates.** The `rho` Metropolis step is commented
   out in the legacy CAR samplers, including the independent-CAR comparison.
   Consequently, stored `rho` values do not represent posterior updates.

4. **Inconsistent CAR generators and fitters.** The unstructured and directed
   CAR generators use `D - rho W` based on fixed geographic adjacency, while
   their fitters use the learned-adjacency Leroux precision
   `rho(D-W) + (1-rho)I`. The legacy undirected CAR generator instead uses the
   latter precision. Thus the three reported CAR experiments do not share one
   generator/fitter definition.

5. **Undirected cross-disease density error.** A legacy undirected density
   branch tests whether an off-diagonal element of the disease precision equals
   one. Those elements are `-rho_dis` on graph edges, so the condition omits the
   intended cross-disease quadratic terms.

6. **Cholesky orientation inconsistency.** The legacy undirected CAR code mixes
   upper-triangular Cholesky factors with formulas requiring a consistent
   precision-factor orientation.

7. **Adaptation during retained sampling.** Proposal scales and covariance
   matrices continue to adapt after burn-in in the legacy samplers. The new
   implementation freezes all adaptation before retaining draws.

8. **Post-processing inconsistencies.** Some legacy WAIC calculations insert
   the true observation precision instead of its posterior draws. The legacy
   unstructured covariance RMSE also compares transformed log-diagonal proposal
   coordinates with untransformed Cholesky truth.

9. **Non-paired misspecification fits.** In parts of the old 3 by 3 experiment,
   datasets are regenerated separately for different fitted graph models. The
   new scripts generate each replicate once and fit all three models to the
   same data.

## Corrections in the new workflow

- latent marginal variances are calculated from the current covariance;
- every state-changing update transports its deterministic allocation state
  and includes all posterior-density changes;
- all scalar and block Metropolis proposals adapt during warm-up only;
- `rho` is sampled in every spatial model;
- the undirected density and Cholesky algebra are consistent;
- WAIC uses posterior observation-precision draws;
- RMSE compares parameters on the scale on which they are reported;
- CAR generation and fitting use the documented proper CAR precision
  `D - rho W`, with isolated areas treated as independent unit-precision
  singleton components;
- replicate data and fit seeds are deterministic and separate;
- misspecification fits are paired within replicate;
- compact outputs include ESS, tail ESS, MCSE, acceptance, runtime, and
  deterministic-state consistency checks.
