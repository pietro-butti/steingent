#!/bin/sh
# G1 on HMC ensembles (Agent C): generation of the production ensembles with B's program src/mc/u1_main.jl.
# From the repository root:
#     sh results/G1/hmc/run_ensembles.sh [parallel jobs, default 4]
# B's G0 production set-up: HMC with accept/reject, OMF2, trajectory length 1 (n_md = 6, eps = 1/6), one global
# instanton update after every trajectory, cold start, 10000 thermalisation trajectories.
# Per (L, beta): 8 seeds x 12500 configurations, one configuration every 10 trajectories.
# Seeds: L=4 beta=1: 11-18; L=4 beta=2: 21-28; L=8 beta=1: 31-38; L=8 beta=2: 41-48.
# Output: results/G1/hmc/data/ens/L<L>_b<beta>/ (one file per configuration and one ensemble file per seed; not in git).
JOBS=${1:-4}
OUT=results/G1/hmc/data/ens
{
  k=0
  for L in 4 8; do
    for beta in 1.0 2.0; do
      k=$((k + 1))
      for r in 1 2 3 4 5 6 7 8; do
        echo "--L $L --B $L --beta $beta --seed $((10 * k + r)) --algorithm hmc --integrator omf2 --eps 0.16666666666666666 --n-md 6 --accept-reject true --instanton true --start cold --n-therm 10000 --n-conf 12500 --n-skip 10 --outdir $OUT/L${L}_b${beta} --verbose false"
      done
    done
  done
} | xargs -P "$JOBS" -L 1 julia --project=. src/mc/u1_main.jl
