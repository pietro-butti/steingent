#!/bin/sh
# G1b extra check 5a (Agent C): plaquette histories with one measurement per trajectory, to see how the error of the
# standard estimator depends on the spacing of the configurations. B's driver src/mc/u1_hmc.jl with B's G0 production
# set-up (HMC, accept/reject, OMF2, n_md = 6, trajectory length 1, instanton update), 4 seeds x 1e6 trajectories per
# point. These are new measurement runs; the stored ensembles of G1 are not touched and no configuration is stored
# (except the last one, written by the driver). From the repository root:
#     sh results/G1b/run_baseline.sh [parallel jobs, default 4]
#     julia --project=. src/est/g1b_baseline.jl results/G1b/data/baseline results/G1b
# Seeds: L=4 beta=1: 51-54; L=4 beta=2: 61-64; L=8 beta=1: 71-74; L=8 beta=2: 81-84.
JOBS=${1:-4}
{
  k=4
  for L in 4 8; do
    for beta in 1.0 2.0; do
      k=$((k + 1))
      for r in 1 2 3 4; do
        echo "L=$L beta=$beta seed=$((10 * k + r)) n_therm=10000 n_traj=1000000 n_md=6 instanton=1 outdir=results/G1b/data/baseline/L${L}_b${beta}"
      done
    done
  done
} | xargs -P "$JOBS" -L 1 julia --project=. src/mc/u1_hmc.jl
