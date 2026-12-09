#!/bin/sh
# G2 pilot (Agent C): unforced tangent at L = 8, beta = 2 on the stored G1 configurations (run_g1_L8b2.sh).
# From the repository root:
#     sh results/G2/run_pilot.sh [threads, default 2]
#     julia --project=. src/est/g2a_analysis.jl results/G2/data/pilot/L8_b2.0 results/G2 pilot_L8_b2 [T1,T2]
# SMD gamma/sqrt(beta) in {0.5, 1, 2} and HMC-like tau*sqrt(beta) = 1; OMF2 at eps*sqrt(beta) = 1/4 and 1/3
# (eps/eps_max = 0.277 and 0.370; whole numbers of steps per horizon stride and per trajectory, as in G1b);
# horizons T*sqrt(beta) = 1, 2, ..., 20; 20000 walkers per setting: 8 seeds x 2500, every 5th stored configuration
# (50 trajectories apart). Two tangents per walker on the same path: unforced, and H+ (diagnostic). Noise offset 0.
# Output: results/G2/data/pilot/L8_b2.0/<walker>_omf2/ (not in git).
set -e
NT=${1:-2}
ENS=results/G2/data/ens_g1/L8_b2.0
run() {  # walker params
    julia -t "$NT" --project=. src/est/g2a_run.jl --ensdir "$ENS" --walker "$1" --params "$2" --unit 1 --steps-per-unit 4,3 \
          --n-hor 20 --n-conf 2500 --conf-stride 5 --walkers-per-conf 1 --noise-offset 0 --outdir results/G2/data --tag pilot
}
run smd 0.5,1,2
run hmc 1
