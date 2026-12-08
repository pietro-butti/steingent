# G1 on HMC ensembles (rerun of 2026-12-08, on the lead's request)

The first G1 run (`results/G1/`, files `g1_*`) took its start configurations from the estimator's own Langevin chain.
Here the two parts are decoupled: the ensembles are generated first by an exact algorithm, with B's program, and the
tangent estimators run afterwards as side runs on the stored configurations. Generation and side runs are costed
separately.

## Specification

- **Ensembles:** B's G0 production set-up, unchanged (`src/mc/u1_main.jl`): HMC with accept/reject, OMF2, trajectory
  length 1 (n_md = 6), one instanton update after every trajectory, cold start, 10000 thermalisation trajectories, one
  configuration stored every 10 trajectories. Per (L, β) in {4, 8} × {1, 2}: 8 seeds × 12500 configurations.
- **Side runs** (`src/est/g1h_run.jl`, `side_run!`): from every configuration Z_0, for each step size
  eps × β in {0.0025, 0.005, 0.01}: one tangent walker with ζ_0 = 0 and N_w = 4 plain walkers, Euler-Maruyama Langevin
  without accept/reject, horizons βT = 0.25 … 2. The same configurations serve all step sizes (independent noise).
- **Estimators:** standard (ensemble only, no step size), dropped, lagged product, walker average, as in the first run;
  definitions in the header of `src/est/g1h_analysis.jl`.
- **Step size:** generalised least-squares linear fit in eps with the covariance of the three step sizes (ADerrors),
  value at eps = 0; the parabola through the three points as a check.
- **Headline horizon:** βT = 1, as fixed for the first run. Pass criteria as in `results/G1/README.md`.

## Commands

    sh results/G1/hmc/run_ensembles.sh 4                                                      # B's generator, 12 min on 4 cores
    julia -t 4 --project=. src/est/g1h_ensembles.jl results/G1/hmc/data/ens results/G1/hmc    # ens_table.md, ens_*.csv
    python3 src/est/g1h_ens_plot.py results/G1/hmc                                            # ens_history.png
    julia --project=. src/est/g1h_cost.jl results/G1/hmc                                      # g1h_cost.md (idle machine)
    sh results/G1/hmc/run_side.sh 4                                                           # side runs, 29 min on 4 cores
    julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side results/G1/hmc         # g1h_table.md, g1h_*.csv
    python3 src/est/g1h_plot.py results/G1/hmc                                                # g1h_*.png
    sh results/G1/hmc/run_side_repeat.sh 4                                                    # diagnostics at L = 4, β = 1 (see the script)
    julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side_repeat results/G1/hmc/repeat
    julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side_small_eps results/G1/hmc/small_eps
    python3 src/est/g1h_diag_combine.py results/G1/hmc                                        # diagnostic_L4_b1.md

## Files

- `ens_table.md`, `ens_obs.csv`, `ens_runs.csv`, `ens_acf.csv`, `ens_history.csv`, `ens_history.png`: the ensembles
  (cost, acceptance, autocorrelation, observables against exact, Monte Carlo history).
- `g1h_cost.md`, `g1h_cost.csv`: time per configuration of the generation and of the side runs.
- `g1h_table.md`: results of the rerun. `g1h_points.csv` (values at each step size), `g1h_extrap.csv` (eps → 0),
  `g1h_scaling*.csv`, `g1h_diag.csv`, `g1h_tails.csv`, `g1h_variance_ratio.csv`, `g1h_merit.csv`: the numbers behind it.
- `g1h_estimators.png`, `g1h_diagnostics.png`: plots.
- `diagnostic_L4_b1.md`, `repeat/`, `small_eps/`: diagnostics at L = 4, β = 1 made after the first analysis; not part of
  the headline. (`small_eps` has two step sizes, so its "eps → 0" is the line through two points.)
- `data/`: configurations (5.5 GB), side-run histories; not in git.

## Status (2026-12-08)

Ensembles generated with B's code at 4860c31 (seeds 11-18, 21-28, 31-38, 41-48). Side runs with code 3c7b4f4;
diagnostics with 469c270 and b71ada1. Summary and known limits in `ledger/C.md`. Pass or fail is the lead's call.
