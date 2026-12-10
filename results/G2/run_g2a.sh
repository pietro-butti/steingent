#!/bin/sh
# G2a / G2b production (Agent C): unforced tangent at the four points of fixed physical size. NOT run before the lead's go.
# From the repository root:
#     sh results/G2/run_g2a.sh [threads, default 4]
#     julia --project=. src/est/g2a_analysis.jl results/G2/data/g2a/<point> results/G2 g2a_<point> "3,6;12,20"   (per point)
# Settings fixed by the lead (2026-12-09): N = 80000 walkers per setting (2 per stored configuration, 8 seeds x 5000
# configurations), SMD gamma/sqrt(beta) in {0.5, 1, 2} and HMC-like tau*sqrt(beta) = 1, OMF2 at eps/eps_max = 0.277 and, as
# the step-size check at the one point of each beta, 0.370 (eps*sqrt(beta) = 1/4, 1/3); horizons t = 1..20. Noise offset 0.
# Two tangents per walker on the same path: unforced, and H+ (diagnostic intervention of G2b).
# Output: results/G2/data/g2a/L<L>_b<beta>/<walker>_omf2/ (not in git).
set -e
NT=${1:-4}
for P in L12_b2.0 L16_b4.0 L24_b8.0 L32_b16.0; do
    julia -t "$NT" --project=. src/est/g2a_run.jl --ensdir results/G2/data/ens/$P --walker smd --params 0.5,1,2 --unit 1 --steps-per-unit 4,3 \
          --n-hor 20 --n-conf 5000 --conf-stride 1 --walkers-per-conf 2 --noise-offset 0 --outdir results/G2/data --tag g2a
    julia -t "$NT" --project=. src/est/g2a_run.jl --ensdir results/G2/data/ens/$P --walker hmc --params 1 --unit 1 --steps-per-unit 4,3 \
          --n-hor 20 --n-conf 5000 --conf-stride 1 --walkers-per-conf 2 --noise-offset 0 --outdir results/G2/data --tag g2a
done
