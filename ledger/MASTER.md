# MASTER (written by the project lead only)

Baseline of pre-existing code: tag `pre-existing` = f384d88 (2026-12-04).

## Current gate
G1 (opened 2026-12-08): the tangent estimator is unbiased on 2D U(1). Quantity: d<g>/dbeta for g = mean plaquette, from the tangent estimator, against the exact torus value (column du/dbeta, reference/u1_exact.md), at beta in {1, 2}, L in {4, 8}. Test all three residual treatments (dropped, lagged product, walker average). The explicit linearized tangent must equal the Series{Float64,2} automatic tangent. Extrapolate the step size to 0. Pass: agreement within 2 sigma, 1/sqrt(N) error scaling, "dropped" shows a bias that shrinks with T. Instabilities (beta = 4, 8) are G2, not G1. 

G0 closed 2026-12-08 (lead). Target amended: the exact torus plaquette at the same L (`reference/u1_exact.md`), not I1/I0. B's action, gradient and Hessian-vector product reproduce it at beta in {0.5, 1, 2, 4, 8} and L in {4, 8}: chi2 = 14.1, 11.4, 6.0 for 10 points each, largest deviation 1.93 sigma, Gamma-method errors, 4 seeds x 1e6 trajectories per point. Evidence: `src/mc/g0/g0_table.md` and `ledger/B.md`, branch `b/g0-u1` at ee62c26 (runs made at 0240030, cited as 81520cd in the table: same tree). No gate open.

## Decisions
- Tangent dynamics without accept/reject by default; extrapolate the step size to 0.
- Production (B) may add one global instanton update (charge +-1, Metropolis accept/reject; Dürr arXiv:1203.2560, Eichhorn–Hoelbling arXiv:2112.05188) after each HMC trajectory or SMD update. HMC alone freezes the topological charge at large beta (L=8, beta=8: 10 to 16 changes per 1e6 trajectories). The tangent dynamics (C) has no such update.

## Open questions
- Accept/reject in the tangent side run: study whether the step-size extrapolation can be avoided. Compare (A) no test [current default], (B) test at λ=0 with the flip term ignored, (C) test with the flip term ∂_λa·(g(Z')−g(Z_0)) computed from ∂_λΔH, at coarse step size against exact values (free field, then 2D U(1)). C is derived by A for one HMC trajectory with a single final test only, unchecked; several tests per run and the noise of the flip term are open.
