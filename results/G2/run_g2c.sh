#!/bin/sh
# G2c (Agent C): forced tangent and plain walkers at every G2 point, horizons T*sqrt(beta) = 1, 2, 3, 4, 6.
# From the repository root:
#     sh results/G2/run_g2c.sh [threads, default 4]
#     julia --project=. src/est/g2c_cost.jl results/G2/data/ens results/G2            (idle machine)
#     julia --project=. src/est/g2c_analysis.jl results/G2/data/g2c results/G2/data/ens results/G2 g2c
# One tangent walker and 4 plain walkers from every stored configuration (8 seeds x 5000; L = 64: 8 x 2500),
# OMF2 at eps*sqrt(beta) = 1/4 (eps/eps_max = 0.277), SMD gamma/sqrt(beta) = 1 and HMC-like tau*sqrt(beta) = 1.
# Noise offset 1 (draws independent of the bias check).
# Output: results/G2/data/g2c/L<L>_b<beta>/<walker>_omf2/ (not in git).
set -e
NT=${1:-4}
for P in L12_b2.0 L16_b4.0 L24_b8.0 L32_b16.0 L8_b4.0 L32_b4.0 L64_b4.0; do
    for W in smd hmc; do
        julia -t "$NT" --project=. src/est/g2c_run.jl --ensdir results/G2/data/ens/$P --walker $W --params 1 --unit 1 --steps-per-unit 4 \
              --horizons 1,2,3,4,6 --n-walkers 4 --n-conf all --conf-stride 1 --noise-offset 1 --outdir results/G2/data --tag g2c
    done
done
