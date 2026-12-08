#!/bin/sh
# G1 on HMC ensembles (Agent C): tangent side runs on the stored configurations. From the repository root:
#     sh results/G1/hmc/run_side.sh [threads, default 4]
# after  sh results/G1/hmc/run_ensembles.sh . For every configuration and every step size eps*beta in
# {0.0025, 0.005, 0.01}: one tangent walker and 4 plain walkers from the configuration, horizons beta*T = 0.25 .. 2.
# The seeds of the side runs follow from the seed of the ensemble (see src/est/g1h_run.jl).
# Output: results/G1/hmc/data/side/L<L>_b<beta>/ (not in git).
# (The data of 2026-12-08 were made with code 3c7b4f4, before the flag --noise-offset existed; same seeds as --noise-offset 0.)
set -e
NT=${1:-4}
ENS=results/G1/hmc/data/ens
OUT=results/G1/hmc/data/side
run() {  # point  eps-list  t_stride
    julia -t "$NT" --project=. src/est/g1h_run.jl --ensdir "$ENS/$1" --eps "$2" --t-stride "$3" --n-hor 8 --n-walkers 4 \
          --shortcut false --noise-offset 0 --outdir "$OUT"
}
run L4_b1.0 0.0025,0.005,0.01     0.25
run L4_b2.0 0.00125,0.0025,0.005  0.125
run L8_b1.0 0.0025,0.005,0.01     0.25
run L8_b2.0 0.00125,0.0025,0.005  0.125
