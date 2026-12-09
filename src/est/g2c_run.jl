# G2c and the bias check 3.0: forced tangent (the tangent of G1b, ζ = ∂θ/∂β at fixed momentum draws) along molecular-dynamics
# walkers (HMC-like or SMD, OMF2, no accept/reject) from stored HMC configurations, with plain walkers for the walker average.
# Observables: mean plaquette, W(1x2), W(2x2).
#
# Run from the repository root, for example (bias check: two step sizes, horizon T sqrt(β) = 2):
#     julia -t 4 --project=. src/est/g2c_run.jl --ensdir results/G2/data/ens/L12_b2.0 --walker smd --params 1 --unit 1 \
#           --steps-per-unit 4,3 --horizons 2 --n-walkers 4 --n-conf all --conf-stride 1 --noise-offset 0 --outdir results/G2/data --tag bias
#
# Times in units of 1/sqrt(β), as in g2a_run.jl:
#   --unit u, --steps-per-unit n (list)   eps = u / (n sqrt(β));
#   --horizons h (list of integers)       T = h u / sqrt(β);
#   --params p (list)                     HMC-like: τ = p / sqrt(β) (full refresh at the start of every trajectory);
#                                         SMD: γ = p sqrt(β), refresh with c1 = exp(-γ eps) before every step;
#   --n-walkers                           plain walkers per configuration (walker average);
#   --n-conf, --conf-stride               per seed the stored configurations number stride, 2 stride, ... (`all`: as many as there are).
# Every (p, n) pair is one setting. Per configuration and setting one side run `g2c_side_run!` (G2Tangent.jl). Recorded:
#   per configuration: O0 = Σ_P cos θ_P, W12_0, W22_0 of the stored configuration;
#   per setting q and horizon: O_q, DP_q = ∇P·ζ, W12_q, DW12_q = ∇W(1x2)·ζ, W22_q, DW22_q, Z2_q = |ζ_θ|² on the tangent walker,
#   WO_q[configuration, horizon, walker] = O on each plain walker.
# One file per seed (B's `save_ensemble`) in <outdir>/<tag>/<name of ensdir>/<walker>_omf2/ ; never overwritten.
# Random numbers of seed s (< 1000), setting q, noise offset o: tangent walker Xoshiro(1000000000 o + 10000000 v + 10000 s + q)
# with v = 9 (HMC-like), 10 (SMD); plain walkers the same with v = 11, 12.

using Lattice, Printf, Random
include(joinpath(@__DIR__, "SMDTangent.jl"))
include(joinpath(@__DIR__, "G2Tangent.jl"))
using .SMDTangent, .G2Tangent

const FLAGS = ("ensdir", "walker", "params", "unit", "steps-per-unit", "horizons", "n-walkers", "n-conf", "conf-stride", "noise-offset", "outdir", "tag")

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
        h = String(readchomp(`git -C $root rev-parse --short HEAD`))
        dirty = !isempty(readchomp(`git -C $root status --porcelain -- src`))
        return dirty ? h * "+dirty" : h
    catch
        return "unknown"
    end
end

"Configuration files of one ensemble file, in the order they were written (the index is the part after the last underscore)."
function config_files(ensfile)
    dir = dirname(ensfile); stem = replace(basename(ensfile), "_ens.jld2" => "_")
    fs = filter(f -> startswith(f, stem) && endswith(f, ".jld2") && all(isdigit, f[length(stem)+1:end-5]), readdir(dir))
    sort!(fs, by = f -> parse(Int, f[length(stem)+1:end-5]))
    return [joinpath(dir, f) for f in fs]
end

function one_replica(ensfile, walker, params, unit, ns, hor, n_walkers, nconf_arg, stride, noff, outdir, ver, cmd)
    emeta, _ = load_ensemble(ensfile)
    L = emeta["L1"]; beta = emeta["beta"]; seed = emeta["seed"]; V = L^2
    emeta["L1"] == emeta["L2"] && emeta["B1"] == L && emeta["B2"] == L || error("need a square lattice with B = L")
    get(emeta, "accept_reject", true) || error("$ensfile: the ensemble was generated without accept/reject")
    seed < 1000 || error("seed must be below 1000")
    files = config_files(ensfile)
    n_conf = nconf_arg == "all" ? length(files) ÷ stride : parse(Int, nconf_arg)
    length(files) >= n_conf * stride || error("$ensfile: $(length(files)) configurations, need $(n_conf * stride)")
    lat = Grid{2}((L, L), (L, L))
    integ = md_integrator("omf2"); sq = sqrt(beta)
    vt = walker == "hmc" ? 9 : 10; vw = vt + 2
    set = NamedTuple[]
    for p in params, n in ns
        eps = unit / (n * sq)
        if walker == "hmc"
            nref = p * n / unit
            abs(nref - round(nref)) < 1e-9 && round(Int, nref) >= 1 || error("τ sqrt(β) = $p is not a whole number of steps for n = $n per unit $unit")
            push!(set, (p = p, n = n, eps = eps, c1 = 0.0, n_refresh = round(Int, nref)))
        else
            push!(set, (p = p, n = n, eps = eps, c1 = exp(-p * sq * eps), n_refresh = 1))
        end
    end
    nq = length(set); nh = length(hor)
    st = [1_000_000_000 * noff + 10_000_000 * vt + 10_000 * seed + q for q in 1:nq]
    sw = [1_000_000_000 * noff + 10_000_000 * vw + 10_000 * seed + q for q in 1:nq]
    rng = [Xoshiro(x) for x in st]; rngw = [Xoshiro(x) for x in sw]
    wt = G2Walker(lat, [:forced]); ww = [G2Walker(lat, Symbol[]) for _ in 1:n_walkers]
    mk() = (O = zeros(n_conf, nh), DP = zeros(n_conf, nh), W12 = zeros(n_conf, nh), DW12 = zeros(n_conf, nh), W22 = zeros(n_conf, nh),
            DW22 = zeros(n_conf, nh), Z2 = zeros(n_conf, nh), WO = zeros(n_conf, nh, n_walkers))
    out = [mk() for _ in 1:nq]
    O0 = zeros(n_conf); W12_0 = zeros(n_conf); W22_0 = zeros(n_conf); idx = zeros(Int, n_conf)
    sp = Field{Float64,2,1}(lat)
    secs = zeros(nq); nft = zeros(Int, nq); nfw = zeros(Int, nq); t_load = 0.0
    for i in 1:n_conf
        t0 = time_ns()
        f = files[i * stride]
        θ0, cmeta = load_config(f, lat)
        cmeta["seed"] == seed && cmeta["beta"] == beta || error("$f: wrong metadata")
        idx[i] = parse(Int, split(basename(f)[1:end-5], "_")[end])
        O0[i] = source(θ0, lat); W12_0[i] = wilson_loop(θ0, 1, 2, lat; scratch = sp); W22_0[i] = wilson_loop(θ0, 2, 2, lat; scratch = sp)
        t_load += (time_ns() - t0) / 1e9
        for q in 1:nq
            t0 = time_ns(); s = set[q]
            a = wt.nforce; b = sum(w.nforce for w in ww; init = 0)
            g2c_side_run!(out[q], i, θ0, wt, ww, integ, s.eps, s.c1, s.n_refresh, beta, rng[q], rngw[q], lat, [h * s.n for h in hor])
            nft[q] += wt.nforce - a; nfw[q] += sum(w.nforce for w in ww; init = 0) - b
            secs[q] += (time_ns() - t0) / 1e9
        end
    end
    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L, "L2" => L, "B1" => L, "B2" => L, "bc" => "periodic", "seed" => seed,
        "algorithm" => "$walker side runs (forced tangent, plain walkers) on " * emeta["algorithm"] * " configurations", "walker" => walker,
        "integrator" => "omf2", "accept_reject" => false, "unit" => unit, "horizons" => hor, "n_walkers" => n_walkers, "n_conf" => n_conf,
        "conf_stride" => stride, "param_list" => [s.p for s in set], "n_per_unit_list" => [s.n for s in set],
        "eps_list" => [s.eps for s in set], "c1_list" => [s.c1 for s in set], "n_refresh_list" => [s.n_refresh for s in set],
        "eps_over_eps_max_list" => [s.eps / eps_max(integ, beta) for s in set],
        "nforce_tangent_list" => nft, "nforce_walkers_list" => nfw,
        "ensemble_file" => ensfile, "ensemble_code_version" => emeta["code_version"], "ensemble_command" => emeta["command"],
        "ensemble_n_traj" => get(emeta, "n_traj", 0), "code_version" => ver, "command" => cmd, "rng" => "Xoshiro", "noise_offset" => noff,
        "seed_tangent" => st, "seed_walkers" => sw, "seconds_side" => secs, "seconds_load" => t_load)
    obs = Dict{String,Any}("O0" => O0, "W12_0" => W12_0, "W22_0" => W22_0, "conf_index" => idx)
    for q in 1:nq, k in keys(out[q])
        obs["$(k)_$q"] = getfield(out[q], k)
    end
    save_ensemble(outdir, meta, obs)
    return sum(secs), t_load
end

function main(args)
    a = parse_args(args)
    ensdir = rstrip(a["ensdir"], '/')
    walker = a["walker"]; walker in ("hmc", "smd") || error("--walker must be hmc or smd")
    params = parse.(Float64, split(a["params"], ",")); unit = parse(Float64, a["unit"])
    ns = parse.(Int, split(a["steps-per-unit"], ",")); hor = parse.(Int, split(a["horizons"], ","))
    issorted(hor) && hor[1] >= 1 || error("--horizons must be increasing positive integers")
    n_walkers = parse(Int, a["n-walkers"]); stride = parse(Int, a["conf-stride"]); noff = parse(Int, a["noise-offset"])
    noff >= 0 || error("--noise-offset must be 0, 1, 2, ...")
    outdir = joinpath(a["outdir"], a["tag"], basename(ensdir), walker * "_omf2")
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(ensdir; join = true)))
    isempty(files) && error("no ensemble files in $ensdir")
    for f in files
        isfile(joinpath(outdir, basename(f))) && error("$(joinpath(outdir, basename(f))) exists; not overwritten")
    end
    ver = code_version()
    cmd = "julia -t $(Threads.nthreads()) --project=. src/est/g2c_run.jl " * join(args, " ")
    t0 = time(); tot = zeros(length(files)); tl = zeros(length(files))
    Threads.@threads for k in eachindex(files)
        tot[k], tl[k] = one_replica(files[k], walker, params, unit, ns, hor, n_walkers, a["n-conf"], stride, noff, outdir, ver, cmd)
    end
    @printf("%s %s_omf2 [%s]: %d seeds, params %s, steps per unit %s, horizons %s, %d plain walkers, code %s, wall %.1f s, side runs %.1f core s, loading %.1f core s -> %s\n",
            basename(ensdir), walker, a["tag"], length(files), a["params"], a["steps-per-unit"], a["horizons"], n_walkers, ver, time() - t0, sum(tot), sum(tl), outdir)
end

main(ARGS)
