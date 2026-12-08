# MASTER (written by the project lead only)

Baseline of pre-existing code: tag `pre-existing` = f384d88 (2026-12-04).

## Current gate
G0 (not yet opened by the lead): B's action, gradient and Hessian-vector product for 2D U(1) reproduce the exact plaquette u = I1(beta)/I0(beta), with autocorrelation-aware errors, at beta in {0.5, 1, 2, 4, 8} and L in {4, 8}; exact values in `reference/u1_exact.md`.

## Decisions
- Tangent dynamics without accept/reject by default; extrapolate the step size to 0.

## Open questions
- Accept/reject in the tangent side run: study whether the step-size extrapolation can be avoided. Compare (A) no test [current default], (B) test at λ=0 with the flip term ignored, (C) test with the flip term ∂_λa·(g(Z')−g(Z_0)) computed from ∂_λΔH, at coarse step size against exact values (free field, then 2D U(1)). C is derived by A for one HMC trajectory with a single final test only, unchecked; several tests per run and the noise of the flip term are open.
