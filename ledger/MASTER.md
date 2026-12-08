# MASTER (written by the project lead only)

Baseline of pre-existing code: tag `pre-existing` = f384d88 (2026-12-04).

## Gates passed
G0 (2026-12-08): B's U(1) code and HMC ensembles reproduce the exact torus values
(plaquette, d< P >/dbeta, Wilson loops, chi_t) at beta in {0.5,1,2,4,8}, L in {4,8}.

G1 (2026-12-08): the tangent estimator with the residual kept (lagged product, walker
average) is unbiased on 2D U(1), Langevin walker, at beta in {1,2}, L in {4,8}, after
eps -> 0. Run on B's stored HMC ensembles (c/g1, f611299). Notes: 1 of 8 headline values
at 2.3 sigma (lagged, L=4, beta=1); a repeat and the fit over four step sizes are within 2 sigma.
Side runs cost 26-70 generations per configuration with the Langevin walker (merit < 1).

## Current gate
G1b: the tangent estimator is unbiased with an SMD walker.
Walker: stored exact HMC configuration theta_0, fresh momentum pi_0 ~ N(0,1), zeta = 0,
no accept/reject, momentum refresh pi -> c1 pi + c2 u, c1 = exp(-gamma eps), zeta_pi -> c1 zeta_pi.
Variants: {HMC-like (c1 = 0, trajectory length tau), SMD (c1 = exp(-gamma eps))}
x {leapfrog, OMF2}; OMF4 for the HMC-like walker at L=8, beta in {1,2} only.
Steps: eps/eps_max in {0.2, 0.3, 0.45} with eps_max = sqrt(kappa/(8 beta)),
kappa = 4 (leapfrog), 6.51 (OMF2), 9.87 (OMF4).
Points: beta in {1,2}, L in {4,8}, from the stored HMC ensembles. Observable: mean plaquette;
Wilson loops 1x2, 2x2 once their exact d/dbeta values are in reference/.
Order of work:
 1. Deterministic checks: tangent = Series tangent; tangent = finite difference of two
    walkers at beta +- delta with the same momentum draws; <Delta H> falls with the expected
    power of eps; tangent-off field reproduces the ensemble plaquette.
 2. Pilot at L=8, beta=2 (gamma/sqrt(beta) in {0.5,1,2}, tau sqrt(beta) in {0.5,1,2}, horizon).
    The lead fixes gamma, tau and the headline horizon before production.
 3. Production at the four points, all variants, three step sizes.
 4. Extrapolate with a + b eps^2; check with a + b eps^2 + c eps^4.
Pass: |pull| < 2 at eps -> 0 with the residual kept, at the four points, for each variant;
leapfrog and OMF2 agree at eps -> 0. Report the largest eps with bias below 2 sigma,
the force evaluations per configuration, and the merit (as in the HMC report).

## Decisions
- Design: ensembles are generated first (B, HMC with accept/reject); the variance
  reduction runs afterwards as side runs from the stored configurations (C).
  Cost is reported separately (generation, side runs).
- Walkers have no accept/reject; the step-size bias is removed by extrapolation.
- G2 and G3 use fixed physical size L/sqrt(beta) ~ 8 (beta=2: L=12, 4: 16, 8: 24, 16: 32),
  plus one V-scan at fixed beta; L=4,8 at beta<=2 stay for G1 and G1b only.
- G2 measures the unforced tangent to long horizons (beta T up to 10-20) and the
  topological charge, because the G1 growth of <|zeta|^2> over beta T <= 2 may be a transient.
- G3 uses local observables (Wilson loops), where the covariance noise grows with V.

## Open questions
- Is the L=4, beta=1 lagged deviation (-2.3 sigma) noise? Diagnostic at eps = 0.00125 agrees with exact.
- Accept/reject in the side run (bias of the acceptance step not in zeta).
- Exact d/dbeta of Wilson loops for reference/ (to be added).
- Known issue: Lattice.jl test fails in the scalar phi^4 part (Phi4_params called with
  two arguments); pre-existing in vendor, not used for U(1).