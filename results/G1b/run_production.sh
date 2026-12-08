#!/bin/sh
# G1b production (Agent C): molecular-dynamics side runs on the stored HMC configurations, settings fixed by the lead
# on 2026-12-09: HMC-like with tau*sqrt(beta) = 1, SMD with gamma/sqrt(beta) = 2, headline horizon T*sqrt(beta) = 2,
# N_w = 4, steps per T*sqrt(beta) = 2: leapfrog 24, 14, 10; OMF2 12, 8, 6; OMF4 10, 6, 4 (HMC-like, L = 8 only).
# From the repository root:
#     sh results/G1b/run_production.sh [threads, default 4]
#     julia --project=. src/est/g1b_analysis.jl results/G1b/data/prod results/G1b prod
# Horizons T*sqrt(beta) = 1, 2, ..., 8 (unit 1, so the steps per unit are half the numbers above); all 8 x 12500
# configurations of each point; noise offset 1, i.e. momentum draws independent of the pilot. At L = 8, beta = 2 the
# configurations are the ones the pilot used.
# Output: results/G1b/data/prod/<point>/<walker>_<integrator>/ (not in git).
set -e
NT=${1:-4}
run() {  # point walker integrator param steps-per-unit
    julia -t "$NT" --project=. src/est/g1b_run.jl --ensdir "results/G1/hmc/data/ens/$1" --walker "$2" --integrator "$3" --params "$4" --unit 1 \
          --steps-per-unit "$5" --n-hor 8 --n-walkers 4 --n-conf all --noise-offset 1 --outdir results/G1b/data --tag prod
}
for P in L4_b1.0 L4_b2.0 L8_b1.0 L8_b2.0; do
    run "$P" hmc leapfrog 1 12,7,5
    run "$P" hmc omf2     1 6,4,3
    run "$P" smd leapfrog 2 12,7,5
    run "$P" smd omf2     2 6,4,3
done
for P in L8_b1.0 L8_b2.0; do
    run "$P" hmc omf4 1 5,3,2
done
