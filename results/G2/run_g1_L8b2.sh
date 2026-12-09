#!/bin/sh
# G2 pilot (Agent C): the stored G1 ensemble at L = 8, beta = 2 is not in this workspace (data is not in git and the
# workspace is new), so it is generated again with B's program and exactly the flags and seeds of
# results/G1/hmc/run_ensembles.sh (seeds 41-48; B's ledger: same flags and seed give identical files).
# From the repository root:   sh results/G2/run_g1_L8b2.sh [parallel jobs, default 2]
# HMC with accept/reject, OMF2, trajectory length 1 (n_md = 6), one instanton update per trajectory, cold start,
# 10000 thermalisation trajectories, 8 seeds x 12500 configurations, one every 10 trajectories.
# Output: results/G2/data/ens_g1/L8_b2.0/ (not in git).
JOBS=${1:-2}
OUT=results/G2/data/ens_g1
for r in 1 2 3 4 5 6 7 8; do
  echo "--L 8 --B 8 --beta 2.0 --seed $((40 + r)) --algorithm hmc --integrator omf2 --eps 0.16666666666666666 --n-md 6 --accept-reject true --instanton true --start cold --n-therm 10000 --n-conf 12500 --n-skip 10 --outdir $OUT/L8_b2.0 --verbose false"
done | xargs -P "$JOBS" -L 1 julia --project=. src/mc/u1_main.jl
