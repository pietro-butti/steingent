# MASTER (written by the project lead only)

Baseline of pre-existing code: tag `pre-existing` = f384d88 (2026-12-04).

## Current gate
G0 (not yet opened by the lead): B's action, gradient and Hessian-vector product for 2D U(1) reproduce the exact plaquette u = I1(beta)/I0(beta), with autocorrelation-aware errors, at beta in {0.5, 1, 2, 4, 8} and L in {4, 8}; exact values in `reference/u1_exact.md`.

## Decisions
- Tangent dynamics without accept/reject by default; extrapolate the step size to 0.

## Open questions
- Permission to keep/publish/reuse outputs (asked of Originator).
