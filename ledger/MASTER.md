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

G1b (2026-12-09): SMD and HMC-like walkers are unbiased. At eps -> 0 all 16 lagged-product and
15 of 16 walker-average values are within 2 sigma of exact (the other: +2.17 sigma); leapfrog and
OMF2 agree; OMF4 agrees at L=8. OMF2 is unbiased up to eps/eps_max = 0.37, OMF4 up to 0.45,
leapfrog only up to 0.12. Cost: an independent configuration costs 15-29 force evaluations
(tau_int 0.6-1.1 trajectories), not 130; with that baseline the merit is 0.24-1.19 (single OMF2 step)
and 0.04-0.26 (eps -> 0). "Dropped" at beta=1: its variance ratio grows 3.8-4.1x from L=4 to L=8
(like V), still below 1.

## Current gate
G2: instability map, its cause, and volume dependence. Reports per part.
Points: fixed physical size L/sqrt(beta) ~ 8: (beta, L) = (2,12), (4,16), (8,24), (16,32);
volume scan at beta = 4: L = 8, 16, 32, 64. Exact values: reference/u1_exact_g2.md.
Walker: OMF2, eps/eps_max = 0.28, SMD gamma/sqrt(beta) in {0.5, 1, 2} and HMC-like tau*sqrt(beta) = 1.
G2a growth rates. Unforced tangent (grad O set to 0; H from the real path). Start zeta_theta = B^T w
  (w random, normalised), zeta_pi = 0, so zeta stays in range(B^T); gauge and holonomy components stay 0.
  Horizon T*sqrt(beta) up to 20. Report gamma_2 = lim (1/T) ln E|zeta|^2 and Lambda = lim (1/T) E ln|zeta|,
  growth of the median, tail index (Hill) of |zeta_T|^2 at each horizon; fit window fixed in the pilot.
  Check: for 2*Lambda <= gamma_2.
G2b cause. Along each walker record min_P cos(theta_P), the number of plaquettes with cos < 0, and Q at start and end.
  (i) Compare the walkers with the largest |zeta_T| against all walkers. (ii) Diagnostic intervention
  (labelled as such): tangent with D = beta*max(cos theta_P, 0) instead of beta*cos theta_P; if gamma_2 drops,
  negative curvature drives it.
G2c volume dependence. Variance ratio and merit (with the measured independent-configuration cost) of
  walker average and "dropped", for the mean plaquette and Wilson loops 1x2, 2x2, horizons
  T*sqrt(beta) in {1,2,3,4,6}, across the points above.
Pass: gamma_2 and Lambda with replica errors at all four beta; a statement on what drives gamma_2 > 0;
the volume plot of the variance ratio. Order: checks, pilot (stop, lead fixes the window and grid), production.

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
- Baseline for cost: the standard estimator on every trajectory; independent configuration cost measured.
- Default walker: OMF2 at eps/eps_max = 0.28.

## Open questions
- Is the L=4, beta=1 lagged deviation (-2.3 sigma) noise? Diagnostic at eps = 0.00125 agrees with exact.
- Accept/reject in the side run (bias of the acceptance step not in zeta).
- Exact d/dbeta of Wilson loops for reference/ (to be added).
- Known issue: Lattice.jl test fails in the scalar phi^4 part (Phi4_params called with
  two arguments); pre-existing in vendor, not used for U(1).