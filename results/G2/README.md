# G2: instability map, its cause, and volume dependence

Agent C (also doing B's job of generating the G2 ensembles, with B's generator unchanged), opened 2026-12-09.
Specification: `ledger/MASTER.md` (gate G2). Branch `c/g2`, based on `main` (d561922).

**Status (2026-12-09): Parts 0, 1, 2 done and accepted; Part 3 done: (1) bias check, (2) G2c, (3) G2a and G2b. Pass or fail of
G2 is the lead's call. G3 is not opened.**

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

## Part 3: production. Settings fixed before the runs (2026-12-09)

Fixed by the lead (pre-registered):
- γ_2: slope of ln E|ζ|² over t in [3, 6], N = 80000 walkers per setting (two per stored configuration); Λ and the median over
  t in [12, 20]; horizons t = 1..20; OMF2 at eps/eps_max = 0.277, and 0.370 at one point per β as the step-size check.
  A value with N_eff < 50 at the end of its window is flagged, not dropped; if N_eff(t = 6) < 50 at a point, the window [3, 5] is
  reported as well, labelled as added. γ_2 is a windowed rate, not the asymptotic one.
- Order: (1) bias check 3.0 at each new point; (2) G2c; report and stop; (3) G2a and G2b at β in {2, 4, 8, 16} after the lead's go.
- G2c: t in {1, 2, 3, 4, 6}; SMD at γ/sqrt(β) = 1 and HMC-like at τ sqrt(β) = 1; volume scan at β = 4 (L = 8, 16, 32, 64) and
  the four points of fixed physical size.
- Exact values from `reference/u1_exact_g2.md`.

Fixed by me before the runs (not specified by the lead; defaults of G1b where they exist):
- Bias check 3.0: the two walkers of G2c, eps/eps_max = 0.277 and 0.370, t = 2, walker average with N_w = 4 plain walkers of the
  mean-plaquette derivative, all stored configurations of all 7 points ((4,8) included, its ensemble is new), noise offset 0.
  Criterion of the lead: both step sizes within 2 sigma of exact. With 28 values about one is expected beyond 2 sigma by
  chance; a value beyond 2 sigma gets one independent repeat (noise offset 2), and both and their mean are reported.
- G2c runs: all stored configurations (40000 per point, 20000 at L = 64), one tangent walker and N_w = 4 plain walkers each,
  eps/eps_max = 0.277, noise offset 1.
- Estimators for g in {mean plaquette, W(1x2), W(2x2)}: dropped = <∇g(θ_T)·ζ_T>; walker average = dropped +
  cov(g(θ_0), mean over the plain walkers of O(θ'_T)) (docs/summary.md §4.4: g at the start, ρ_T from the walkers; for the mean
  plaquette this is the G1b estimator). Headline N_w = 4; N_w = 1, 2 from the first plain walkers are tabulated next to it.
- Baseline: standard estimator on every trajectory of the ensemble. Variance ratio = variance per independent sample of the
  baseline over that of the estimator (error² × N / (2 tau_int)). Merit = variance ratio × c_ind/(c_ind + c_side), with c_ind =
  2 tau_int(standard) trajectories (Part 0) and c_side the measured time of the side run to that horizon (`g2c_cost.jl`; dropped:
  tangent walker only). "As run" merit next to it: total cost of trajectories and side runs as actually spaced (every 2nd
  trajectory), no independence assumption. Third column (added after the cost script was tested on one point, before any
  production run): merit in counted force evaluations, c_ind = 2 tau_int × 5 as in Part 0; in time a trajectory costs about 13
  force evaluations, not 5, because of its overheads. Errors of ratios and merits: scatter of the 8 single-seed values.
- Plots: variance ratio and merit against V at β = 4, per observable and treatment, one line per horizon.

Fixed by me before the G2a/G2b runs (lead's go for (3) on 2026-12-09; `run_g2a.sh`):
- The step-size check at 0.370 is run at all four points (each β has one point). Windows printed by the analysis: [3, 6] and
  [12, 20]; [3, 5] is printed as well but quoted only where N_eff(t = 6) < 50, labelled as added.
- G2b (i): the 1 % of walkers with the largest |ζ_θ(t)| against all walkers, at t = 6 (end of the γ_2 window) and t = 20:
  path minimum of min_P cos θ_P, fraction of walkers that meet cos θ_P < 0 on the path, path average of the number of
  plaquettes with cos θ_P < 0, fraction with Q(t) ≠ Q(0). (ii) H+ (diagnostic): γ_2 in [3, 6] against the unforced γ_2 on the
  same paths; "negative curvature drives γ_2" if γ_2(H+) ≤ 0 < γ_2.
- Summary across β: `g2ab_summary.md` and a plot of γ_2 and 2Λ against β per walker.

### Results of (1) bias check and (2) G2c (2026-12-09)

- Reference table: `reference/u1_exact_g2.md` is not on GitHub (origin/main is still d561922), so everything is compared with
  `u1_exact_g2.md` here; the analysis switches to the reference file once it exists.
- Bias check (`g2_bias_table.md`): walker average of d<P>/dβ at t = 2, both walkers, both step sizes, all 7 points: all 28 values
  within 2 sigma of exact (chi2 = 25.8, largest pull +1.98). By step size: mean pull +0.08 at eps/eps_max = 0.277 and +1.02 at 0.370
  (13 of 14 positive, +0.35 % on average): a small positive step-size bias at 0.370 that no single value resolves.
- Cost (`g2c_cost.md`): a side run to t = 2 with 4 plain walkers costs 11.5-15.2 trajectories; a tangent step 1.5 plain steps; in
  time a trajectory costs 9-13 force calls, not the 5 counted.
- G2c (`g2c_table.md`, `g2c_volume_{smd,hmc}.png`, `g2c_beta_{smd,hmc}.png`), mean plaquette, SMD, β = 4, L = 8, 16, 32, 64:

| estimator, horizon | variance ratio | merit | bias (value - exact)/exact |
|---|---|---|---|
| walker average, t = 1 | 4.31(17), 4.904(97), 5.120(98), 5.15(12) | 1.393(78), 1.126(33), 0.935(15), 0.875(35) | none (pulls within 2 sigma) |
| walker average, t = 2 | 5.26(21), 5.911(84), 6.41(13), 6.71(16) | 1.067(64), 0.810(24), 0.682(17), 0.663(33) | none |
| dropped, t = 2 | 22.1(12), 77.6(18), 312.5(55), 1263(37) | 10.11(67), 27.1(11), 88.7(24), 341(16) | -15.2 % at every L |
| dropped, t = 6 | 0.50(56), 2.92(26), 12.69(98), 48.4(28) | 0.12(12), 0.482(35), 1.62(15), 5.84(40) | -3.3(1.1), -2.01(41), -1.68(20), -1.62(15) % |

  Walker average: unbiased (chi2 = 214 for 210 values against exact), variance ratio 2.0-7.8 for t ≤ 4, saturating with V and
  about 1.8 N_w at t = 2 (walker noise dominates); merit above 1 only for the mean plaquette at t ≤ 2 on 8 of 210 cases, and
  falling with V. Dropped: variance ratio and merit grow like V, but the bias is independent of V and is beyond 2 sigma at every
  point and horizon measured except (2,12) at t = 6 with the SMD walker. Wilson loops and the HMC-like walker show the same picture (tables).

### Results of (3) G2a and G2b (2026-12-09)

Tables: `g2ab_summary.md` (across β), `g2a_prod_L<L>_b<β>.md` (per point, all horizons); plot `g2ab_summary.png`.
Rates per unit of t = T sqrt(β), eps/eps_max = 0.277; `*` = N_eff(6) < 50 (flagged). γ_2 is the rate in [3, 6], not the asymptotic one.

| walker | γ_2 [3,6] at β = 2, 4, 8, 16 | 2Λ [12,20] at β = 2, 4, 8, 16 | γ_2 with H+ [3,6] |
|---|---|---|---|
| SMD γ/sqrt(β) = 0.5 | 1.612(34), 1.287(76)*, -0.4410(27), -0.446870(64) | 0.4630(13), -0.29512(81), -0.486793(39), -0.489404(23) | -0.259, -0.418, -0.447, -0.447 |
| SMD γ/sqrt(β) = 1 | 1.413(21), 1.237(68)*, -0.9179(73), -0.930784(66) | 0.1550(14), -0.34454(60), -0.18496(11), -0.144413(94) | -0.655, -0.873, -0.932, -0.931 |
| SMD γ/sqrt(β) = 2 | 1.040(11), 1.034(38), -0.588(39), -0.62995(17) | -0.0653(12), -0.16874(37), -0.133805(91), -0.129406(73) | -0.639, -0.648, -0.631, -0.630 |
| HMC-like τ sqrt(β) = 1 | 1.111(17), 0.920(47)*, -0.3283(12), -0.283449(46) | -0.0628(13), -0.28828(39), -0.217115(36), -0.174559(24) | -0.655, -0.446, -0.329, -0.283 |

- Flagged values at β = 4: N_eff(6) = 20, 24, 49; window [3, 5] (added, as fixed by the lead): 1.308(66), 1.210(54), 0.767(44).
- In the window the second moment grows at β = 2, 4 and decays at β = 8, 16. At β ≥ 8 the decay is not a single exponential
  (local rates drift over the whole horizon), so the two windows measure different things there and γ_2 [3,6] < 2Λ [12,20] in 6
  of 16 cases; ln E|ζ|² ≥ E ln|ζ|² holds at every horizon, and γ_2 ≥ 2Λ in the same window wherever the sample mean is reliable.
  At β = 8 rare walkers begin to dominate E|ζ|² beyond the window (SMD 0.5: N_eff = 2 from t = 8): the asymptotic γ_2 there is open.
- Step size: unresolved at β ≤ 4 (within 2.2 sigma); at β ≥ 8 γ_2 shifts by at most 3.6 % and 2Λ by up to 5 % between 0.277 and 0.370.
- G2b: with H+ γ_2 is negative in all 16 cases; the top 1 % in |ζ| at t = 6 have met more negative curvature (β = 4: minimum of
  cos θ_P -0.997 against -0.80, 1.4 times the plaquettes with cos θ_P < 0, Q changed for 54 % against 20 %; β = 8, SMD: 79 %
  against 54 % met cos θ_P < 0). The density of such plaquettes is 7.6, 0.77, 0.0098, 2e-6 % at β = 2, 4, 8, 16.
  Statement: γ_2 > 0 is driven by negative curvature, i.e. plaquettes with cos θ_P < 0, where Q changes.
- Report: `report/g2_report.tex` (5 pages).

## What is in the patch, and commit hashes

On the lead's request the patch `c-g2.patch` leaves out the figures and the big data files (they are in the workspace branch
`c/g2`, filtered out of every commit of the patch):

- figures: `g2a_pilot_L8_b2.png`, `g2c_volume_{smd,hmc}.png`, `g2c_beta_{smd,hmc}.png`, `g2ab_summary.png`;
- per-horizon data behind the tables and plots: `g2a_pilot_L8_b2_{rates,cause}.csv`, `g2a_prod_L<L>_b<β>_{rates,cause}.csv` (four
  points), `g2c_points.csv`, `g2_bias_points.csv`.

Kept: all code, run scripts, markdown tables (every number of the left-out csv files is in `g2a_*.md`, `g2c_table.md`,
`g2_bias_table.md`), the small csv files (`*_fit.csv`, `g2_tune*.csv`, `g2_ensembles.csv`, `g2_ens_cost.csv`, `g2c_cost.csv`) and
the LaTeX sources of the reports. The left-out files are rebuilt by the analysis and plot commands below; these need the raw
data (`results/G2/data/`, not in git), i.e. the run scripts first. The two reports include the figures, so they build only
after the plots are rebuilt; their PDFs were delivered separately.

The code versions cited in the tables and in the ledger are hashes of the workspace branch. After `git am` the hashes differ;
the commits are identified by their subjects. Cited: c303174 (checks of Part 1), 8613e63 (pilot runs; ensembles, with c303174),
0356877 (pilot analysis), 9563e7a (checks 6, 7; settings of Part 3), 80b9919 and f0f40d6 (cost, bias check, G2c runs), 245abd5
(G2a, G2b runs); base d561922 (`main`).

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
    sh results/G2/run_bias.sh 4                                                      # Part 3 (1): bias check (16 min on 4 cores)
    julia --project=. src/est/g2c_analysis.jl results/G2/data/bias results/G2/data/ens results/G2 bias    # g2_bias_table.md
    julia --project=. src/est/g2c_cost.jl results/G2/data/ens results/G2             # g2c_cost.md (idle machine, 3 min)
    sh results/G2/run_g2c.sh 4                                                       # Part 3 (2): G2c (24 min on 4 cores)
    julia --project=. src/est/g2c_analysis.jl results/G2/data/g2c results/G2/data/ens results/G2 g2c      # g2c_table.md
    python3 src/est/g2c_plot.py results/G2 volume; python3 src/est/g2c_plot.py results/G2 beta
    sh results/G2/run_g2a.sh 4                                                       # Part 3 (3): G2a, G2b (62 min on 4 cores)
    julia --project=. src/est/g2a_analysis.jl results/G2/data/g2a/L12_b2.0 results/G2 prod_L12_b2 "3,6;3,5;12,20"   # and the other three points
    python3 results/G2/g2ab_summary.py                                               # g2ab_summary.md, g2ab_summary.png
    python3 results/G2/report/make_tables.py; (cd results/G2/report && tectonic g2_report.tex)   # report

## Files

- `u1_exact_g2.md`, `exact_g2.py`: exact torus values at the G2 points.
- `g2_tune.md`, `g2_tune2.md` (+ csv), `run_ensembles.sh`, `g2_ensembles.md`, `g2_ensembles.csv`, `g2_ens_cost.csv`: Part 0.
- `g2_checks.md`: Part 1. `run_pilot.sh`, `g2a_pilot_L8_b2.md`, `g2a_pilot_L8_b2_{rates,fit,cause}.csv`, `g2a_pilot_L8_b2.png`: Part 2.
- `report/g2_pilot_report.tex`: 3-page report on Parts 0-2; `report/g2_report.tex` (+ `sec_*.tex`, `tab_*.tex`, `make_tables.py`): 5-page
  report on Part 3 (LaTeX sources; build with `tectonic <file>.tex` in `report/`; the PDFs are not in git).
- Part 3: `run_bias.sh`, `g2_bias_table.md`; `run_g2c.sh`, `g2c_cost.md`, `g2c_table.md`, `g2c_{volume,beta}_{smd,hmc}.png`; `run_g2a.sh`,
  `g2a_prod_*.md`, `g2ab_summary.{py,md,png}` (each with its csv).
- `data/`: ensembles, walker histories, logs (not in git).

Code versions: checks c303174; pilot runs 8613e63; ensembles c303174 and 8613e63 (commits of `src/est` during the generation;
the generator code in `src/mc/` is that of `main`, d561922); analysis 0356877.
