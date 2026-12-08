# G1 on HMC ensembles: tangent side runs started from stored configurations (one replica = one seed).
#
# Run from the repository root, for example:
#     julia -t 4 --project=. src/est/g1h_run.jl --ensdir results/G1/hmc/data/ens/L8_b2.0 --eps 0.00125,0.0025,0.005 \
#           --t-stride 0.125 --n-hor 8 --n-walkers 4 --shortcut false --noise-offset 0 --outdir results/G1/hmc/data/side
#
# The configurations were generated beforehand by B's program (src/mc/u1_main.jl; HMC with accept/reject).
# For every configuration Z_0 of every seed found in --ensdir and every step size in --eps, one side run
# (`side_run!` of LangevinTangent.jl): a tangent walker with ζ_0 = 0 and --n-walkers plain walkers, all starting
# at Z_0, Euler-Maruyama Langevin without accept/reject, horizons T_j = j * t-stride, j = 1..n-hor.
# The same configurations are used for all step sizes (the noise of the side runs is independent).
# One file per seed is written with B's `save_ensemble` to <outdir>/<name of ensdir>/ ; never overwritten.
# All flags are required. Random numbers of the side runs of seed s and step size number e (1, 2, ...), with
# n = --noise-offset (0 for the first set of side runs; 1, 2, ... for independent repeats on the same configurations):
# tangent walker Xoshiro(1000000 + 10000000 n + 1000 s + e), plain walkers Xoshiro(2000000 + 10000000 n + 1000 s + e).
# (The first production data were made before this flag existed, with the seeds of n = 0.)

using Lattice, Printf, Random
include(joinpath(@__DIR__, "LangevinTangent.jl"))
using .LangevinTangent

const FLAGS = ("ensdir", "eps", "t-stride", "n-hor", "n-walkers", "shortcut", "noise-offset", "outdir")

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

function one_replica(ensfile, epss, t_stride, n_hor, n_walkers, shortcut, noff, outdir, ver, cmd)
    emeta, eobs = load_ensemble(ensfile)
    L = emeta["L1"]; beta = emeta["beta"]; seed = emeta["seed"]; n_conf = emeta["n_conf"]; V = L^2
    emeta["L1"] == emeta["L2"] && emeta["B1"] == L && emeta["B2"] == L || error("need a square lattice with B = L")
    emeta["accept_reject"] || error("$ensfile: the ensemble was generated without accept/reject")
    lat = Grid{2}((L, L), (L, L))
    dir = dirname(ensfile)
    ne = length(epss)
    n_stride = [round(Int, t_stride / e) for e in epss]
    all(abs(n_stride[k] * epss[k] - t_stride) < 1e-9 for k in 1:ne) || error("--t-stride is not a multiple of every --eps")

    θ  = Field{Float64,2,2}(lat); ζ = Field{Float64,2,2}(lat)
    θw = [Field{Float64,2,2}(lat) for _ in 1:n_walkers]
    ws  = [LangevinWorkspace(Float64, lat) for _ in 1:ne]
    wsw = [LangevinWorkspace(Float64, lat) for _ in 1:ne]
    st = [1_000_000 + 10_000_000 * noff + 1000 * seed + k for k in 1:ne]
    sw = [2_000_000 + 10_000_000 * noff + 1000 * seed + k for k in 1:ne]
    rng  = [Xoshiro(x) for x in st]
    rngw = [Xoshiro(x) for x in sw]
    O0 = zeros(n_conf)
    O  = [zeros(n_conf, n_hor) for _ in 1:ne]; D = [zeros(n_conf, n_hor) for _ in 1:ne]
    Z2 = [zeros(n_conf, n_hor) for _ in 1:ne]; W = [zeros(n_conf, n_hor) for _ in 1:ne]
    secs = zeros(ne); t_load = 0.0
    for i in 1:n_conf
        t0 = time_ns()
        θ0, cmeta = load_config(joinpath(dir, config_name(emeta, lpad(i, 6, '0'))), lat)
        cmeta["index"] == i && cmeta["seed"] == seed || error("configuration $i of seed $seed: wrong metadata")
        O0[i] = source(θ0, lat)
        abs(O0[i] / V - eobs["plaq"][i]) < 1e-12 || error("configuration $i of seed $seed: plaquette differs from the ensemble file")
        t_load += (time_ns() - t0) / 1e9
        for k in 1:ne
            t0 = time_ns()
            side_run!(O[k], D[k], Z2[k], W[k], i, θ0, θ, ζ, θw, epss[k], beta, rng[k], rngw[k], lat, ws[k], wsw[k],
                      n_stride[k], n_hor; shortcut = shortcut)
            secs[k] += (time_ns() - t0) / 1e9
        end
    end
    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L, "L2" => L, "B1" => L, "B2" => L, "bc" => "periodic", "seed" => seed,
        "algorithm" => "langevin side runs on " * emeta["algorithm"] * " configurations", "integrator" => "euler-maruyama",
        "accept_reject" => false, "eps_list" => collect(epss), "n_stride_list" => n_stride, "n_hor" => n_hor,
        "t_stride" => t_stride, "n_walkers" => n_walkers, "shortcut" => shortcut, "n_conf" => n_conf,
        "ensemble_file" => ensfile, "ensemble_code_version" => emeta["code_version"], "ensemble_command" => emeta["command"],
        "ensemble_n_skip" => emeta["n_skip"], "code_version" => ver, "command" => cmd, "rng" => "Xoshiro",
        "seed_tangent" => st, "seed_walkers" => sw, "noise_offset" => noff,
        "seconds_side" => secs, "seconds_load" => t_load,
        "ngrad_tangent" => [w.ngrad[] for w in ws], "nhvp_tangent" => [w.nhvp[] for w in ws],
        "ngsrc_tangent" => [w.ngsrc[] for w in ws], "ngrad_walkers" => [w.ngrad[] for w in wsw])
    obs = Dict{String,Any}("O0" => O0)
    for k in 1:ne
        obs["O_$k"] = O[k]; obs["D_$k"] = D[k]; obs["Z2_$k"] = Z2[k]; obs["W_$k"] = W[k]
    end
    save_ensemble(outdir, meta, obs)
    return sum(secs), t_load
end

function main(args)
    a = parse_args(args)
    ensdir = rstrip(a["ensdir"], '/')
    epss = parse.(Float64, split(a["eps"], ","))
    t_stride = parse(Float64, a["t-stride"]); n_hor = parse(Int, a["n-hor"]); n_walkers = parse(Int, a["n-walkers"])
    shortcut = parse(Bool, a["shortcut"]); noff = parse(Int, a["noise-offset"])
    noff >= 0 || error("--noise-offset must be 0, 1, 2, ...")
    outdir = joinpath(a["outdir"], basename(ensdir))
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(ensdir; join = true)))
    isempty(files) && error("no ensemble files in $ensdir")
    for f in files
        isfile(joinpath(outdir, basename(f))) && error("$(joinpath(outdir, basename(f))) exists; not overwritten")
    end
    ver = code_version()
    cmd = "julia -t $(Threads.nthreads()) --project=. src/est/g1h_run.jl " * join(args, " ")
    t0 = time(); tot = zeros(length(files)); tl = zeros(length(files))
    Threads.@threads for k in eachindex(files)
        tot[k], tl[k] = one_replica(files[k], epss, t_stride, n_hor, n_walkers, shortcut, noff, outdir, ver, cmd)
    end
    @printf("%s: %d replicas, eps = %s, code %s, wall %.1f s, side runs %.1f core s, loading %.1f core s -> %s\n",
            basename(ensdir), length(files), a["eps"], ver, time() - t0, sum(tot), sum(tl), outdir)
end

main(ARGS)
