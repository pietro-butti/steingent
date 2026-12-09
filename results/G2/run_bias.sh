#!/bin/sh
# G2, check 3.0 (Agent C): bias of the walker average at every G2 point before the tangent is used there.
# From the repository root:
#     sh results/G2/run_bias.sh [threads, default 4]
#     julia --project=. src/est/g2c_analysis.jl results/G2/data/bias results/G2/data/ens results/G2 bias
# Forced tangent and 4 plain walkers from every stored configuration (8 seeds x 5000; L = 64: 8 x 2500), horizon
# T*sqrt(beta) = 2, OMF2 at eps*sqrt(beta) = 1/4 and 1/3 (eps/eps_max = 0.277, 0.370), the two walkers of G2c:
# SMD gamma/sqrt(beta) = 1 and HMC-like tau*sqrt(beta) = 1. Noise offset 0.
# Output: results/G2/data/bias/L<L>_b<beta>/<walker>_omf2/ (not in git).
set -e
NT=${1:-4}
for P in L12_b2.0 L16_b4.0 L24_b8.0 L32_b16.0 L8_b4.0 L32_b4.0 L64_b4.0; do
    for W in smd hmc; do
        julia -t "$NT" --project=. src/est/g2c_run.jl --ensdir results/G2/data/ens/$P --walker $W --params 1 --unit 1 --steps-per-unit 4,3 \
              --horizons 2 --n-walkers 4 --n-conf all --conf-stride 1 --noise-offset 0 --outdir results/G2/data --tag bias
    done
done
