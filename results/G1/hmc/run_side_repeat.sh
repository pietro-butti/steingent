#!/bin/sh
# G1 on HMC ensembles (Agent C): DIAGNOSTIC repeat of the side runs at L = 4, beta = 1 on the same configurations with
# independent noise (--noise-offset 1). Made after the first analysis, because the lagged-product value of this point was
# 2.3 sigma below exact at the headline horizon; it is not part of the headline result. From the repository root:
#     sh results/G1/hmc/run_side_repeat.sh [threads, default 4]
#     julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side_repeat results/G1/hmc/repeat
set -e
NT=${1:-4}
julia -t "$NT" --project=. src/est/g1h_run.jl --ensdir results/G1/hmc/data/ens/L4_b1.0 --eps 0.0025,0.005,0.01 --t-stride 0.25 \
      --n-hor 8 --n-walkers 4 --shortcut false --noise-offset 1 --outdir results/G1/hmc/data/side_repeat
