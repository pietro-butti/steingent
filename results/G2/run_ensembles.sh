#!/bin/sh
# G2, Part 0 (Agent C doing B's job): generation of the G2 ensembles with B's driver src/mc/u1_hmc.jl (unchanged).
# From the repository root:
#     sh results/G2/run_ensembles.sh <point> [parallel jobs, default 2]       point = 1..7, or "all"
# HMC with accept/reject, OMF2, one instanton update after every trajectory, cold start, 2000 thermalisation trajectories.
# Every trajectory is measured by the driver (mean plaquette, W(1x2), W(2x2), Q, dH, acceptance); a configuration is
# stored every 2 trajectories (n_save = 2). Per point 8 seeds x 10000 trajectories = 5000 configurations each
# (L = 64: 5000 trajectories = 2500 configurations).
# Step size and trajectory length: n_md = 2 steps, eps interpolated to acceptance 0.90 from the step-size iterations of
# the second tuning scan (g2_tune2.md), tau = 2 eps (tau*sqrt(beta) = 0.84 to 1.28):
#   point  beta  L   eps    tau     seeds
#   1      2     12  0.386  0.772   101-108
#   2      4     16  0.283  0.566   201-208
#   3      8     24  0.197  0.394   301-308
#   4      16    32  0.138  0.276   401-408
#   5      4     8   0.320  0.640   501-508
#   6      4     32  0.251  0.502   601-608
#   7      4     64  0.210  0.420   701-708
# Output: results/G2/data/ens/L<L>_b<beta>/ (not in git): per seed the ensemble file (metadata, histories), the stored
# configurations u1_L<L>x<L>_b<beta>_s<seed>_<trajectory>.jld2 and the last configuration.
POINT=${1:?point 1..7 or all}
JOBS=${2:-2}
OUT=results/G2/data/ens
line() {  # point beta L tau n_traj
    for r in 1 2 3 4 5 6 7 8; do
        echo "L=$3 beta=$2 seed=$((100 * $1 + r)) n_therm=2000 n_traj=$5 n_md=2 tau=$4 integrator=omf2 instanton=1 start=cold outdir=$OUT/L$3_b$2 n_save=2"
    done
}
{
    [ "$POINT" = 1 ] || [ "$POINT" = all ] && line 1 2.0 12 0.772 10000
    [ "$POINT" = 2 ] || [ "$POINT" = all ] && line 2 4.0 16 0.566 10000
    [ "$POINT" = 3 ] || [ "$POINT" = all ] && line 3 8.0 24 0.394 10000
    [ "$POINT" = 4 ] || [ "$POINT" = all ] && line 4 16.0 32 0.276 10000
    [ "$POINT" = 5 ] || [ "$POINT" = all ] && line 5 4.0 8 0.640 10000
    [ "$POINT" = 6 ] || [ "$POINT" = all ] && line 6 4.0 32 0.502 10000
    [ "$POINT" = 7 ] || [ "$POINT" = all ] && line 7 4.0 64 0.420 5000
} | xargs -P "$JOBS" -L 1 julia --project=. src/mc/u1_hmc.jl
