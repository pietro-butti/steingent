#!/bin/sh
# G0 production runs. From the repository root:   sh src/mc/g0/run_g0.sh [parallel jobs, default 4]
# Then:   julia --project=. src/mc/u1_g0_analysis.jl src/mc/data/g0 src/mc/g0/g0_table.md
#
# For every L in {4, 8} and beta in {0.5, 1, 2, 4, 8}: 4 seeds x 1,000,000 HMC trajectories of length 1
# (OMF2, n_md = 6, or 8 at beta = 8), each followed by one instanton update, after 10,000 thermalisation
# trajectories. Controls without the instanton update at beta = 4 and 8.
JOBS=${1:-4}
OUT=src/mc/data/g0
{
  for L in 4 8; do
    for beta in 0.5 1.0 2.0 4.0 8.0; do
      n_md=6; [ "$beta" = "8.0" ] && n_md=8
      for seed in 1 2 3 4; do
        echo "L=$L beta=$beta seed=$seed n_therm=10000 n_traj=1000000 n_md=$n_md instanton=1 outdir=$OUT"
      done
    done
    for beta in 4.0 8.0; do
      n_md=6; [ "$beta" = "8.0" ] && n_md=8
      for seed in 101 102 103 104; do
        echo "L=$L beta=$beta seed=$seed n_therm=10000 n_traj=1000000 n_md=$n_md instanton=0 outdir=$OUT"
      done
    done
  done
} | xargs -P "$JOBS" -L 1 julia --project=. src/mc/u1_hmc.jl
