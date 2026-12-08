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

## Order of work and status

1. Deterministic checks: `julia --project=. src/est/g1b_checks.jl`; statistical checks:
   `julia -t 4 --project=. src/est/g1b_stat_checks.jl results/G1/hmc/data/ens results/G1b 2500` → `g1b_stat_checks.md`.
2. Cost per step: `julia --project=. src/est/g1b_cost.jl results/G1b` → `g1b_cost.md`.
3. Pilot at L = 8, β = 2: `sh results/G1b/run_pilot.sh 4`, then
   `julia --project=. src/est/g1b_analysis.jl results/G1b/data/pilot results/G1b pilot` → `g1b_pilot_table.md`,
   `python3 src/est/g1b_pilot_plot.py results/G1b` → `g1b_pilot.png`.
4. **Stop:** the lead fixes γ, τ and the headline horizon. Production has not been started.

Wilson loops 1×2 and 2×2 are skipped: `reference/` has their values but not their exact d/dβ.
