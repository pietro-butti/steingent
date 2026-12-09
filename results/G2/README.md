# G2: instability map, its cause, and volume dependence

Agent C (also doing B's job of generating the G2 ensembles, with B's generator unchanged), opened 2026-12-09.
Specification: `ledger/MASTER.md` (gate G2). Branch `c/g2`, based on `main` (d561922).

**Status (2026-12-09): Parts 0, 1 and 2 (ensembles, checks, pilot) done. STOP: the lead fixes the fit window, the horizon
grid and N before production (Part 3). G3 is not opened.**

## Part 0: ensembles (B's job)

- Generator: B's driver `src/mc/u1_hmc.jl` (`run_hmc`), unchanged: HMC with accept/reject, OMF2, one instanton update per
  trajectory, cold start, 2000 thermalisation trajectories. It measures every trajectory (mean plaquette, W(1x2), W(2x2), Q,
  ΔH) and stores a configuration every 2 trajectories (`n_save=2`). No driver of mine was needed.
- Points (β, L): (2,12), (4,16), (8,24), (16,32); volume scan (4,32), (4,64); and (4,8), because its stored configurations
  do not exist (G0 kept histories only). 8 seeds × 10000 trajectories = 5000 configurations each (L = 64: 5000 and 2500).
- Tuning (`g2_tune.jl`, `g2_tune2.jl`, tables `g2_tune.md`, `g2_tune2.md`):
  1. first scan, τ sqrt(β) in {1, 2, 3, 4}: the shortest trajectory is the cheapest per independent configuration at every
     point; τ_int (in trajectories) grows with τ, up to 44 at τ sqrt(β) = 4. Its acceptance was 0.94-0.98 (n_md = 2);
  2. second scan (added after the first), n_md in {1, 2, 3} with the step size iterated towards acceptance 0.90: n_md = 2
     is the cheapest at the six new points; the iteration did not settle (the acceptance falls steeply with eps there);
  3. final: n_md = 2, eps interpolated to acceptance 0.90 between the step sizes of the second scan, τ = 2 eps
     (τ sqrt(β) = 0.84-1.28). Measured acceptance 0.90-0.92 (`g2_ensembles.md`).
- The G1 ensemble at L = 8, β = 2 (pilot) is not in this workspace either; it was generated again with B's `u1_main.jl` and
  the flags and seeds of G1 (`run_g1_L8b2.sh`): mean plaquette 0.69775, 100008 files, 1.27 GB, as in `results/G1/hmc/ens_table.md`.
- Exact values: `reference/u1_exact_g2.md` is not in the repository; `u1_exact_g2.md` here is computed with the functions of
  `reference/exact_u1.py` (`exact_g2.py`; request in `ledger/requests.md`).
- Checks (`g2_ensembles.md`, `src/est/g2_ensembles.jl`): plaquette, W(1x2), W(2x2), chi_t against exact at the 7 points:
  chi2 = 22.7 for 28 values, largest |pull| 1.62; standard estimators of the three β-derivatives: chi2 = 10.1 for 21.
  5 force evaluations per trajectory; an independent configuration costs 8-16 force evaluations for the standard
  estimators (tau_int 0.8-1.6 trajectories), 11-77 for plaquette and Wilson loops (plaquette at β = 16: tau_int 7.7) and up
  to 161 for chi_t (L = 64). 14.6 min wall on 2 cores, 6.2 GB (7.9 GB with the G1 ensemble and the pilot data).

## Part 1: checks (`src/est/g2_checks.jl`, table `g2_checks.md`): 177/177 pass

- Walker `src/est/G2Tangent.jl`: the list integrators of `SMDTangent.jl`; several tangents on the same path: unforced
  (ζ'' + γζ' + Hζ = 0, H from the real path), H+ (D = β max(cos θ_P, 0), the diagnostic intervention), forced (as G1b).
  `Bᵀ` is written there (`Bt!`), on top of B's `plaquette_angles!`, and verified against B's API to 1e-14.
- Same field, bit for bit, and same forced tangent (1e-12) as the G1b walker; the unforced tangent equals the derivative of the
  flow with respect to the start configuration (finite difference, deviation ∝ δ² down to 1e-9).
- Harmonic mode with constant h (field frozen at a smooth charge-Q configuration with constant cos θ_P, ζ_0 an eigenvector
  of H): measured rate = Re(-γ/2 + sqrt(γ²/4 - h)) to 9e-6 at the worst (criterion 1e-3) for 24 cases, γ/sqrt(β) in
  {0.5, 1, 2}, h from -16 to +16; HMC-like against ln|cos(sqrt(h)τ)|/τ, ln cosh(sqrt(-h)τ)/τ to 6e-6. At the production
  step sizes the rate of a growing mode deviates by 0.03-1.8 % (eps/eps_max = 0.277) and 0.05-3.3 % (0.370).
- ζ stays in range(Bᵀ) up to T sqrt(β) = 20: gauge and holonomy components relative to |ζ| below 1.5e-13 in the check, and
  below 3.7e-13 over the 160000 pilot walkers (unforced tangent; 2.3e-12 for the H+ tangent, which decays to |ζ| ~ 1e-3).
  In units of |ζ(0)| = 1 they reach 9e-9 where |ζ|² has grown to 1e7 and more: "zero to 1e-12" holds relative to |ζ|.

## Part 2: pilot at L = 8, β = 2 (`run_pilot.sh`, table `g2a_pilot_L8_b2.md`, plot `g2a_pilot_L8_b2.png`)

Unforced tangent, ζ_θ(0) = Bᵀw/|Bᵀw| (w Gaussian; unit norm), ζ_π(0) = 0. SMD γ/sqrt(β) in {0.5, 1, 2}, HMC-like
τ sqrt(β) = 1, OMF2 at eps sqrt(β) = 1/4 and 1/3 (eps/eps_max = 0.277, 0.370), horizons t = T sqrt(β) = 1..20, N = 20000
walkers (8 seeds × 2500 configurations 50 trajectories apart). Rates are per unit of t (i.e. γ_2/sqrt(β), Λ/sqrt(β)).

| walker | γ_2, t in [3,5] | γ_2, t in [3,6] | 2Λ, t in [12,20] | median rate, [12,20] | H+ tangent: γ_2, [3,6] |
|---|---|---|---|---|---|
| SMD γ/sqrt(β) = 0.5 | 1.541(53) | 1.581(72) | 0.3766(27) | 0.3763(38) | -0.26426(78) |
| SMD γ/sqrt(β) = 1 | 1.426(47) | 1.393(53) | 0.0449(31) | 0.0431(52) | -0.6796(11) |
| SMD γ/sqrt(β) = 2 | 1.097(32) | 1.066(32) | -0.1607(26) | -0.1681(33) | -0.6786(22) |
| HMC-like τ sqrt(β) = 1 | 1.088(40) | 1.107(40) | -0.1558(26) | -0.1578(28) | -0.67054(89) |

(eps/eps_max = 0.277. The values at 0.370 agree: Δγ_2 within 2.1 sigma in [3,5] and 1.3 sigma in [3,6]; Δ(2Λ) = 0.002(4).)

What the pilot shows:
- 2Λ ≤ γ_2 holds everywhere; the gap in [3,6] is 1.2 to 1.3. For SMD γ/sqrt(β) = 2 and for the HMC-like walker the typical tangent
  decays (Λ < 0, median falling) while E|ζ|² grows: the growth of the second moment is carried by rare walkers.
- The sample mean of |ζ|² is reliable only at short horizons: N_eff = (Σ|ζ|²)²/Σ|ζ|⁴ falls by a factor 3 to 4 per unit of t
  (5000 at t = 2, 85-200 at t = 5, 20-100 at t = 6, 6-30 at t = 7, 1-20 beyond t = 8); the Hill index of |ζ|² falls below 2
  at t = 3-4 and below 1 at t = 5-6; mean/median is 7-10 at t = 3 and 70-150 at t = 5. Beyond t = 7 the "rate" of the
  sample mean is noise with a misleading error (in [12,20] the two step sizes differ by up to 17 sigma).
- ln|ζ|² is not Gaussian: its variance grows by about 1 per unit of t, and the lognormal estimate 2Λ + Var/2 gives
  0.5-0.9 in [3,6] where the sample mean gives 1.1-1.6. The second moment sits in a tail heavier than Gaussian.
- E ln|ζ|² has a slow transient: its local rate still drifts until t ≈ 10-12.
- With D = β max(cos θ_P, 0) (H+, diagnostic) γ_2 is negative for all four walkers.

Proposal for the lead (to be fixed before production):
- γ_2: least-squares slope of ln E|ζ|² over t in [3, 6], with N raised to 80000 walkers per setting (2 per stored
  configuration at the new points) so that N_eff at t = 6 is of order 100-400; with N = 20000 the window should end at t = 5.
  A value whose N_eff at the end of the window is below 50 is flagged, not dropped.
- Λ and the median: slope over t in [12, 20].
- Horizon grid t = 1, 2, ..., 20; OMF2 at eps/eps_max = 0.277 (eps sqrt(β) = 1/4), with 0.370 next to it at one point as
  the step-size check.

## Commands

    python3 results/G2/exact_g2.py > results/G2/u1_exact_g2.md                      # exact values at the G2 points
    julia --project=. src/est/g2_checks.jl results/G2                                # Part 1: g2_checks.md (20 s)
    sh results/G2/run_g1_L8b2.sh 2                                                   # G1 ensemble L=8, β=2 again (5 min on 2 cores)
    julia -t 2 --project=. results/G2/g2_tune.jl results/G2                          # tuning, first scan (9 min)
    julia -t 2 --project=. results/G2/g2_tune2.jl results/G2                         # tuning, second scan (5 min)
    sh results/G2/run_ensembles.sh all 2                                             # Part 0: the seven ensembles (15 min on 2 cores)
    julia --project=. src/est/g2_ensembles.jl results/G2/data/ens results/G2         # g2_ensembles.md
    sh results/G2/run_pilot.sh 2                                                     # Part 2: pilot walkers (1.5 min)
    julia --project=. src/est/g2a_analysis.jl results/G2/data/pilot/L8_b2.0 results/G2 pilot_L8_b2 "3,5;3,6;3,7;8,20;12,20"
    python3 src/est/g2a_plot.py results/G2 pilot_L8_b2 "L = 8, β = 2 (pilot)" 3,6 12,20

## Files

- `u1_exact_g2.md`, `exact_g2.py`: exact torus values at the G2 points.
- `g2_tune.md`, `g2_tune2.md` (+ csv), `run_ensembles.sh`, `g2_ensembles.md`, `g2_ensembles.csv`, `g2_ens_cost.csv`: Part 0.
- `g2_checks.md`: Part 1. `run_pilot.sh`, `g2a_pilot_L8_b2.md`, `g2a_pilot_L8_b2_{rates,fit,cause}.csv`, `g2a_pilot_L8_b2.png`: Part 2.
- `report/g2_pilot_report.tex`: 3-page report on Parts 0-2 (LaTeX source; build with `tectonic g2_pilot_report.tex` in `report/`,
  the PDF is not in git).
- `data/`: ensembles, walker histories, logs (not in git).

Code versions: checks c303174; pilot runs 8613e63; ensembles c303174 and 8613e63 (commits of `src/est` during the generation;
the generator code in `src/mc/` is that of `main`, d561922); analysis 0356877.
