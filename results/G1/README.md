# G1: the tangent estimator is unbiased on 2D U(1)

Agent C, opened 2026-12-08. Gate text: `ledger/MASTER.md`.

## Specification (fixed before the production runs)

- **Quantity:** d<g>/dβ for g = mean plaquette, against the exact torus value at the same L
  (`reference/u1_exact.md`, column du/dbeta), at β in {1, 2}, L in {4, 8}.
- **Dynamics:** overdamped Langevin, Euler-Maruyama step δ = eps, no accept/reject
  (`docs/conventions.md` §6), with the explicit linearised tangent
  ζ → ζ - eps (Hζ - ∇O) carried alongside (`src/est/LangevinTangent.jl`).
- **Segments:** one continuous stationary chain per replica, cut into segments. At the start of a
  segment ζ = 0 and N_w = 4 side walkers are started from the current field. Horizons
  T_j = j × 0.25/β, j = 1..8, i.e. βT = 0.25 … 2 (the relaxation and growth rates scale with β).
- **Estimators** (V = L², O = Σ_x cos θ_P, g = O/V):
  - standard: (⟨O²⟩ − ⟨O⟩²)/V on all measurements of the main chain;
  - dropped: ⟨∇O(Z_T)·ζ_T⟩/V;
  - lagged product: dropped + (⟨O(Z_0) O(Z_T)⟩ − ⟨O(Z_0)⟩⟨O(Z_T)⟩)/V;
  - walker average: dropped + (⟨O(Z_0) W_T⟩ − ⟨O(Z_0)⟩⟨W_T⟩)/V, W_T = mean of O over the N_w side walkers at time T.
- **Step sizes:** eps × β in {0.0025, 0.005, 0.01}; weighted linear fit in eps, value at eps = 0
  (1 degree of freedom). The parabola through the three points is quoted as a check of the ansatz.
  The three step sizes use different seeds (independent points).
- **Statistics:** 8 replicas (seeds) × 12500 segments per point; Γ-method (ADerrors.jl), each replica
  a separate ensemble ID.
- **Headline horizon:** βT = 1 (j = 4) for the 2-sigma test of the lagged-product and walker-average
  treatments. Chosen from pilot runs at eps = 0.02 (not used in the results): beyond βT ≈ 1.5 the
  second moment of the tangent grows fast and the tangent term has heavy tails. All horizons are
  reported; the headline is not chosen after the fact.
- **Pass:** lagged and walker average agree with exact within 2 sigma at eps → 0; errors scale like
  1/sqrt(N) (first N/64, N/16, N/4, N segments); "dropped" has a bias that shrinks with T.
- **Not in G1:** β = 4, 8 (G2).

## Commands

    julia --project=. src/est/g1_checks.jl                                # deterministic checks (Series = explicit, ...)
    julia --project=. src/est/g1_cost.jl results/G1/g1_cost.md            # cost ratio c (idle machine)
    sh results/G1/run_g1.sh 4                                             # production, 12 points (seeds in the script)
    julia --project=. src/est/g1_analysis.jl results/G1/data results/G1   # tables and csv files
    python3 src/est/g1_plot.py results/G1                                 # plot

Code version and full command are stored in every ensemble file and listed in `g1_table.md`.

## Files

- `g1_table.md`: results (runs, plaquette cross-check, extrapolated values against exact, error scaling, diagnostics).
- `g1_cost.md`: measured cost ratio c.
- `g1_points.csv`, `g1_extrap.csv`, `g1_scaling.csv`, `g1_scaling_slopes.csv`, `g1_diag.csv`, `g1_tails.csv`: the numbers behind the table and the plot.
- `g1_summary.png`: plot.
- `data/`: ensemble files (JLD2, not in git).
