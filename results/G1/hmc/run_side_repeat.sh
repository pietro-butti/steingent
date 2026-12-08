#!/bin/sh
# G1 on HMC ensembles (Agent C): DIAGNOSTIC side runs at L = 4, beta = 1 on the same configurations with independent noise.
# Made after the first analysis, because the lagged-product value of this point was 2.3 sigma below exact at the headline
# horizon; they are not part of the headline result. From the repository root:
#     sh results/G1/hmc/run_side_repeat.sh [threads, default 4]
#     julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side_repeat results/G1/hmc/repeat
#     julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side_small_eps results/G1/hmc/small_eps
# 1. repeat: the same three step sizes, noise offset 1.
# 2. small_eps: step sizes 0.00125 (half the smallest of the production) and 0.0025, noise offset 2.
set -e
NT=${1:-4}
run() {  # eps-list  noise-offset  outdir
    julia -t "$NT" --project=. src/est/g1h_run.jl --ensdir results/G1/hmc/data/ens/L4_b1.0 --eps "$1" --t-stride 0.25 \
          --n-hor 8 --n-walkers 4 --shortcut false --noise-offset "$2" --outdir "$3"
}
[ -d results/G1/hmc/data/side_repeat/L4_b1.0 ] || run 0.0025,0.005,0.01 1 results/G1/hmc/data/side_repeat
[ -d results/G1/hmc/data/side_small_eps/L4_b1.0 ] || run 0.00125,0.0025 2 results/G1/hmc/data/side_small_eps
