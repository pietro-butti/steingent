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
    python3 src/est/g1_plot.py results/G1                                 # plots

Code version and full command are stored in every ensemble file and listed in `g1_table.md`.

## Files

- `g1_table.md`: results (runs, plaquette cross-check, extrapolated values against exact, error scaling, diagnostics).
- `g1_cost.md`: measured cost ratio c.
- `g1_acceptance.md`: acceptance that an accept/reject step would have given (the production chains have none); `julia --project=. src/est/g1_acceptance.jl results/G1/g1_acceptance.md`.
- `g1_points.csv`, `g1_extrap.csv`, `g1_scaling.csv`, `g1_scaling_slopes.csv`, `g1_diag.csv`, `g1_tails.csv`: the numbers behind the table and the plot.
- `g1_estimators.png`: bias of "dropped" and deviation of the unbiased treatments from exact against the horizon, eps → 0, one column per (L, β).
- `g1_diagnostics.png`: step-size extrapolation, error against N, variance against the horizon, tail of the tangent term (L = 8, β = 2).
- `data/`: ensemble files (JLD2, not in git).

## Branch on GitHub

On the lead's request a branch for GitHub was prepared on 2026-12-08 (`c/g1-nobin` in the workspace, to become `c/g1`
on GitHub): the same commits with every `*.pdf`, `*.png` and `*.csv` file of `results/G1/` filtered out (report PDFs,
plots, figure files and the csv tables). The push from the workspace failed, because the workspace has no GitHub
credentials; the branch is delivered as a patch and a bundle instead. `COMMITS.md` maps the commit hashes. The file lists in this README, in
`hmc/README.md` and in `report/README.md` describe the full branch. The plots are rebuilt from the csv files with the
plot scripts and the reports with LaTeX; the csv files are rebuilt by the analysis scripts from the raw data, which is
not in git.

## Rerun on HMC ensembles

On the lead's request G1 was rerun with the ensemble generated beforehand by B's HMC and the tangent estimators as side
runs on the stored configurations: see `hmc/README.md`. For cost comparisons use `hmc/`; the cost figure of this first run
compares both estimators on the same Langevin chain and does not count the step-size extrapolation.

## Status (2026-12-08)

Runs made with code 2935394, seeds 101-108, 201-208, ..., 1201-1208 (`run_g1.sh`), 114 minutes of core time (29 minutes on 4 cores).
Results in `g1_table.md`; summary and known limits in `ledger/C.md`. Pass or fail is the lead's call.
