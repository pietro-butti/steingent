# G1 production: Langevin chains with tangent for one (L, beta, eps), one replica per seed.
#
# Run from the repository root, for example:
#     julia -t 4 --project=. src/est/g1_run.jl --L 8 --beta 2.0 --eps 0.01 --seeds 1:8 --t-therm 50 \
#           --n-seg 12500 --t-stride 0.25 --n-hor 8 --n-walkers 4 --shortcut false --outdir results/G1/data
#
# All flags are required (no hidden defaults). Times are in Langevin time units; `--t-therm` and
# `--t-stride` must be integer multiples of `--eps`. One ensemble file per seed is written with B's
# `save_ensemble` to <outdir>/L<L>_b<beta>_eps<eps>/ ; an existing file is never overwritten.
# The replicas (seeds) run on the available threads; each has its own random number generators,
# so the result does not depend on the number of threads.

using Lattice, Printf
include(joinpath(@__DIR__, "LangevinTangent.jl"))
using .LangevinTangent

const FLAGS = ("L", "beta", "eps", "seeds", "t-therm", "n-seg", "t-stride", "n-hor", "n-walkers", "shortcut", "outdir")

function parse_args(args)
    d = Dict{String,String}()
    i = 1
    while i <= length(args)
        startswith(args[i], "--") && i < length(args) || error("bad argument list at '$(args[i])'; flags: --" * join(FLAGS, " --"))
        d[args[i][3:end]] = args[i+1]
        i += 2
    end
    for f in FLAGS
        haskey(d, f) || error("missing flag --$f; all of --" * join(FLAGS, " --") * " are required")
    end
    for k in keys(d)
        k in FLAGS || error("unknown flag --$k")
    end
    return d
end

function steps(t, eps, name)
    n = round(Int, t / eps)
    abs(n * eps - t) < 1e-9 * max(1.0, abs(t)) || error("--$name = $t is not an integer multiple of --eps = $eps")
    return n
end

function code_version()
    root = normpath(joinpath(@__DIR__, "..", ".."))
    try
        h = readchomp(`git -C $root rev-parse --short HEAD`)
        dirty = !isempty(readchomp(`git -C $root status --porcelain -- src`))
        return dirty ? h * "+dirty" : String(h)
    catch
        return "unknown"
    end
end

function main(args)
    a = parse_args(args)
    L = parse(Int, a["L"]); beta = parse(Float64, a["beta"]); eps = parse(Float64, a["eps"])
    r = split(a["seeds"], ":")
    seeds = length(r) == 2 ? collect(parse(Int, r[1]):parse(Int, r[2])) : parse.(Int, split(a["seeds"], ","))
    n_therm  = steps(parse(Float64, a["t-therm"]), eps, "t-therm")
    n_stride = steps(parse(Float64, a["t-stride"]), eps, "t-stride")
    n_seg = parse(Int, a["n-seg"]); n_hor = parse(Int, a["n-hor"]); n_walkers = parse(Int, a["n-walkers"])
    shortcut = parse(Bool, a["shortcut"])
    dir = joinpath(a["outdir"], @sprintf("L%d_b%s_eps%s", L, a["beta"], a["eps"]))
    ver = code_version()
    cmd = "julia -t $(Threads.nthreads()) --project=. src/est/g1_run.jl " * join(args, " ")

    for seed in seeds
        meta = Dict("L1" => L, "L2" => L, "beta" => beta, "seed" => seed)
        isfile(joinpath(dir, config_name(meta, "ens"))) && error("ensemble file for seed $seed exists in $dir; not overwritten")
    end
    t0 = time()
    Threads.@threads for seed in seeds
        meta, obs = run_langevin(; L = L, beta = beta, eps = eps, seed = seed, n_therm = n_therm, n_seg = n_seg,
                                 n_stride = n_stride, n_hor = n_hor, n_walkers = n_walkers, tangent = true,
                                 shortcut = shortcut, start = "hot", code_version = ver, command = cmd)
        save_ensemble(dir, meta, obs)
    end
    @printf("L=%d beta=%s eps=%s: %d replicas x %d segments of %d x %d steps, code %s, %.1f s -> %s\n",
            L, a["beta"], a["eps"], length(seeds), n_seg, n_hor, n_stride, ver, time() - t0, dir)
end

main(ARGS)
