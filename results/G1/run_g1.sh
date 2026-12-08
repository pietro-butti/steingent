#!/bin/sh
# G1 production runs (Agent C). From the repository root:
#     sh results/G1/run_g1.sh [threads]
# 12 points: L in {4, 8}, beta in {1, 2}, eps*beta in {0.0025, 0.005, 0.01}. Per point 8 replicas (seeds below)
# of 12500 segments; each segment has 8 horizons T = j * 0.25/beta, j = 1..8 (beta*T = 0.25 .. 2), the tangent
# is reset at the start of each segment, 4 side walkers per segment for the walker-average residual.
# Thermalisation: 50 time units from a hot start. Data go to results/G1/data (not in git).
# Every point uses its own seeds, so the three step sizes of one (L, beta) are statistically independent.
set -e
NT=${1:-4}
OUT=results/G1/data
run() {  # L beta eps t_stride first_seed
    julia -t "$NT" --project=. src/est/g1_run.jl --L "$1" --beta "$2" --eps "$3" --seeds "$5:$(($5 + 7))" --t-therm 50 \
          --n-seg 12500 --t-stride "$4" --n-hor 8 --n-walkers 4 --shortcut false --outdir "$OUT"
}
run 4 1.0 0.0025  0.25  101
run 4 1.0 0.005   0.25  201
run 4 1.0 0.01    0.25  301
run 4 2.0 0.00125 0.125 401
run 4 2.0 0.0025  0.125 501
run 4 2.0 0.005   0.125 601
run 8 1.0 0.0025  0.25  701
run 8 1.0 0.005   0.25  801
run 8 1.0 0.01    0.25  901
run 8 2.0 0.00125 0.125 1001
run 8 2.0 0.0025  0.125 1101
run 8 2.0 0.005   0.125 1201
