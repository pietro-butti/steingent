#!/bin/sh
# G1b pilot (Agent C): molecular-dynamics side runs at L = 8, beta = 2 on the stored HMC configurations.
# From the repository root:
#     sh results/G1b/run_pilot.sh [threads, default 4]
#     julia --project=. src/est/g1b_analysis.jl results/G1b/data/pilot results/G1b pilot
# Scan: HMC-like walker with tau*sqrt(beta) in {0.5, 1, 2}; SMD walker with gamma/sqrt(beta) in {0.5, 1, 2};
# leapfrog and OMF2; horizons T*sqrt(beta) = 0.5, 1, ..., 8; 4 plain walkers; all 8 x 12500 configurations.
# One step size per integrator, with a whole number of steps per horizon stride of 0.5/sqrt(beta):
#   leapfrog 3 steps (eps*sqrt(beta) = 0.1667, eps/eps_max = 0.236), OMF2 2 steps (0.25, 0.277).
# Output: results/G1b/data/pilot/L8_b2.0/<walker>_<integrator>/ (not in git). Noise offset 0.
set -e
NT=${1:-4}
ENS=results/G1/hmc/data/ens/L8_b2.0
run() {  # walker integrator steps-per-unit
    julia -t "$NT" --project=. src/est/g1b_run.jl --ensdir "$ENS" --walker "$1" --integrator "$2" --params 0.5,1,2 --unit 0.5 \
          --steps-per-unit "$3" --n-hor 16 --n-walkers 4 --n-conf all --noise-offset 0 --outdir results/G1b/data --tag pilot
}
run hmc leapfrog 3
run hmc omf2 2
run smd leapfrog 3
run smd omf2 2
