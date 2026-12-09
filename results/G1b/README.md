# G1b: the tangent estimator is unbiased with an SMD walker

Agent C, opened 2026-12-09. Specification: `ledger/MASTER.md` (gate G1b). Branch `c/g1b`, based on `origin/c/g1` (bb900b3).

## What is run

- **Configurations:** the stored HMC ensembles of G1 (`results/G1/hmc/data/ens`, B's program, 8 seeds × 12500 per
  (L, β); checked in `results/G1/hmc/ens_table.md`). Not regenerated.
- **Walker** (`src/est/SMDTangent.jl`): from the stored θ_0 with a fresh momentum π_0 ~ N(0,1) and ζ_θ = ζ_π = 0, no
  accept/reject. The integrator is a list of stages P(c) and Q(c) with the coefficients of `Lattice.MolecularDynamics`;
  the tangent follows from the same list: P: ζ_π → ζ_π − c eps (Hζ_θ − ∇O), Q: ζ_θ → ζ_θ + c eps ζ_π, refresh: ζ_π → c1 ζ_π.
  - HMC-like: full refresh (c1 = 0) at the start of every trajectory of length τ.
  - SMD: refresh with c1 = exp(−γ eps) before every step.
  The plain walkers of the walker average start from the same θ_0 with independent momenta and carry no tangent.
- **Estimators:** standard, dropped, lagged product, walker average, as in G1 (header of `src/est/g1b_analysis.jl`).
- **Times** are in units of 1/sqrt(β): horizons T sqrt(β), trajectory length τ sqrt(β), friction γ/sqrt(β).

## A choice of mine that the lead should confirm: step sizes commensurate with the horizon

Horizons and trajectory lengths must be whole numbers of steps, and the same times are needed at every step size for
the extrapolation. So I take eps = u/(n sqrt(β)) with n steps per time unit u, instead of exactly
eps/eps_max ∈ {0.2, 0.3, 0.45}. With u = 2 the three step sizes are within 5 % of the nominal ones:

| integrator | eps_max sqrt(β) | n per u = 2 | eps/eps_max |
|---|---|---|---|
| leapfrog | 0.7071 | 14, 9, 6 | 0.202, 0.314, 0.471 |
| OMF2 | 0.9021 | 11, 7, 5 | 0.202, 0.317, 0.443 |
| OMF4 | 1.1107 | 9, 6, 4 | 0.200, 0.300, 0.450 |

A trajectory length or horizon that is not a multiple of 2/sqrt(β) needs other n (for τ sqrt(β) = 1: leapfrog 7, 5, 3
steps per trajectory, eps/eps_max = 0.202, 0.283, 0.471; OMF2 6, 4, 3: 0.185, 0.277, 0.370; OMF4 5, 3, 2: 0.180, 0.300, 0.450).

## Decisions of the lead (2026-12-09), fixed before production

- HMC-like: τ sqrt(β) = 1; SMD: γ/sqrt(β) = 2; headline horizon T sqrt(β) = 2; N_w = 4.
- Steps per T sqrt(β) = 2: leapfrog 24, 14, 10 (eps/eps_max = 0.118, 0.202, 0.283); OMF2 12, 8, 6 (0.185, 0.277, 0.370);
  OMF4 10, 6, 4 (0.180, 0.300, 0.450; HMC-like, L = 8 only).
- Extrapolation: a + b eps² for leapfrog and OMF2; a + b eps⁴ for OMF4, with a + b eps² next to it and a constant when the
  shifts are below the errors at all three steps.
- L = 8, β = 2: the pilot used the same configurations to choose the settings; the production uses new momentum draws
  (noise offset 1) and the point is labelled "pilot data reused".
- Extra checks, not part of the headline: 5a (spacing of the configurations, cost of an independent configuration),
  5b (variance of "dropped" at β = 1 for L = 4 and 8).

## Commands

    julia --project=. src/est/g1b_checks.jl                                                    # deterministic checks
    julia -t 4 --project=. src/est/g1b_stat_checks.jl results/G1/hmc/data/ens results/G1b 2500 # g1b_stat_checks.md
    julia --project=. src/est/g1b_cost.jl results/G1b                                          # g1b_cost.md (idle machine)
    sh results/G1b/run_pilot.sh 4                                                              # pilot, L = 8, β = 2
    julia --project=. src/est/g1b_analysis.jl results/G1b/data/pilot results/G1b pilot         # g1b_pilot_table.md
    python3 src/est/g1b_pilot_plot.py results/G1b                                              # g1b_pilot.png
    sh results/G1b/run_baseline.sh 4                                                           # extra check 5a: histories (B's driver)
    julia --project=. src/est/g1b_baseline.jl results/G1b/data/baseline results/G1b            # g1b_baseline.md
    sh results/G1b/run_production.sh 4                                                         # production, 18 runs, 29 min on 4 cores
    julia --project=. src/est/g1b_analysis.jl results/G1b/data/prod results/G1b prod           # g1b_prod_table.md (needs g1b_cost.csv, g1b_baseline.csv)
    python3 src/est/g1b_plot.py results/G1b prod                                               # g1b_prod_headline.png

## Files

- `g1b_prod_table.md`: production results (headline against exact, OMF4 forms, agreement between variants, step-size
  bias, cost and merit, extra checks 5a and 5b, all horizons, diagnostics). `g1b_prod_points.csv`, `g1b_prod_extrap.csv`,
  `g1b_prod_cross.csv`, `g1b_prod_diag.csv`: the numbers behind it. `g1b_prod_headline.png`: plot.
- `g1b_baseline.md`, `g1b_baseline.csv`: extra check 5a.
- `g1b_pilot_table.md`, `g1b_pilot_*.csv`, `g1b_pilot.png`: pilot. `g1b_stat_checks.md`, `g1b_cost.md`: checks and cost.
- `data/`: side-run histories and the baseline histories (JLD2, not in git).

## What is in git, and commit hashes

On the lead's request the patch for the production stage leaves out the heavy files: `g1b_prod_points.csv`,
`g1b_prod_extrap.csv`, `g1b_prod_cross.csv`, `g1b_prod_diag.csv`, `g1b_baseline.csv` and `g1b_prod_headline.png`. They are
rebuilt by the analysis, baseline and plot commands above (the analysis needs the raw data, which is not in git; without
`g1b_baseline.csv` it skips the merit with the independent-configuration cost).

The code versions cited in the tables and in the ledger are hashes of the workspace branch. After `git am` the hashes
differ; the commits are identified by their subjects:

| cited as | workspace | on GitHub (`c/g1`) | subject |
|---|---|---|---|
| code of the checks and of the pilot | `79937c9` | `3c3e32e` | C: g1b_stat_checks.jl: asymptotic power of the energy violation at smaller step sizes |
| code of the production and baseline runs | `25ad1d4` | first commit of the production patch | C: G1b production and baseline run scripts, baseline analysis, the lead's decisions in the ledger |
| base of `c/g1b` | `bb900b3` | `bb900b3` | Adding ledger entry for G1b |

## Status (2026-12-09)

Checks, pilot, production and the extra checks are done. Production with code 25ad1d4, pilot with 79937c9.
Summary in `ledger/C.md`. Pass or fail is the lead's call. Wilson loops 1×2 and 2×2 are skipped: `reference/` has their
values but not their exact d/dβ. G2 is not opened.
