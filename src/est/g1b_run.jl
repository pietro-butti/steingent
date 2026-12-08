# G1b: tangent side runs with molecular-dynamics walkers (HMC-like or SMD) on stored HMC configurations.
#
# Run from the repository root, for example (pilot, SMD with leapfrog, three frictions, one step size):
#     julia -t 4 --project=. src/est/g1b_run.jl --ensdir results/G1/hmc/data/ens/L8_b2.0 --walker smd --integrator leapfrog \
#           --params 0.5,1,2 --unit 0.5 --steps-per-unit 3 --n-hor 16 --n-walkers 4 --n-conf all --noise-offset 0 \
#           --outdir results/G1b/data --tag pilot
#
# The configurations were generated beforehand by B's program (HMC with accept/reject). Times are in units of
# 1/sqrt(β):
#   --unit u            horizon stride: the horizons are T_j = j u / sqrt(β), j = 1..n-hor;
#   --steps-per-unit    list of n: step size eps = u / (n sqrt(β)), so that every horizon is a whole number of steps;
#   --params            list of p. HMC-like walker: trajectory length τ = p / sqrt(β) (full refresh, c1 = 0, at the
#                       start of every trajectory; p n / u must be a whole number of steps).
#                       SMD walker: friction γ = p sqrt(β), refresh with c1 = exp(-γ eps) before every step.
# Every (p, n) pair is one setting; all settings are run on every configuration in one pass (`md_side_run!` of
# SMDTangent.jl): a tangent walker from the stored θ_0 with a fresh momentum and ζ = 0, and --n-walkers plain
# walkers from the same θ_0 with independent momenta. No accept/reject.
# --n-conf: configurations per seed (the first ones), or `all`.
# One file per seed is written with B's `save_ensemble` to <outdir>/<tag>/<name of ensdir>/<walker>_<integrator>/ ;
# never overwritten. All flags are required.
# Random numbers of seed s, setting number q (1, 2, ..., in the order p outer, n inner), noise offset o, with
# v = 1, 2, 3 for HMC-like leapfrog, omf2, omf4 and 4, 5, 6 for SMD:
#   tangent walker Xoshiro(1000000000 o + 10000000 v + 10000 s + q), plain walkers the same + 5000000.

using Lattice, Printf, Random
include(joinpath(@__DIR__, "SMDTangent.jl"))
using .SMDTangent

const FLAGS = ("ensdir", "walker", "integrator", "params", "unit", "steps-per-unit", "n-hor", "n-walkers", "n-conf", "noise-offset", "outdir", "tag")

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

function one_replica(ensfile, walker, iname, params, unit, ns, n_hor, n_walkers, nconf_arg, noff, outdir, ver, cmd)
    emeta, eobs = load_ensemble(ensfile)
    L = emeta["L1"]; beta = emeta["beta"]; seed = emeta["seed"]; V = L^2
    emeta["L1"] == emeta["L2"] && emeta["B1"] == L && emeta["B2"] == L || error("need a square lattice with B = L")
    emeta["accept_reject"] || error("$ensfile: the ensemble was generated without accept/reject")
    n_conf = nconf_arg == "all" ? emeta["n_conf"] : min(parse(Int, nconf_arg), emeta["n_conf"])
    lat = Grid{2}((L, L), (L, L)); dir = dirname(ensfile)
    integ = md_integrator(iname)
    vcode = (walker == "hmc" ? 0 : 3) + findfirst(==(iname), ("leapfrog", "omf2", "omf4"))
    sq = sqrt(beta)
    # settings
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
    nq = length(set)
    st = [1_000_000_000 * noff + 10_000_000 * vcode + 10_000 * seed + q for q in 1:nq]
    rng = [Xoshiro(x) for x in st]; rngw = [Xoshiro(x + 5_000_000) for x in st]
    wt = [MDWalker(Float64, lat) for _ in 1:nq]; ww = [[MDWalker(Float64, lat) for _ in 1:n_walkers] for _ in 1:nq]
    O0 = zeros(n_conf)
    O = [zeros(n_conf, n_hor) for _ in 1:nq]; D = [zeros(n_conf, n_hor) for _ in 1:nq]
    Z2 = [zeros(n_conf, n_hor) for _ in 1:nq]; W = [zeros(n_conf, n_hor) for _ in 1:nq]
    secs = zeros(nq); t_load = 0.0
    for i in 1:n_conf
        t0 = time_ns()
        θ0, cmeta = load_config(joinpath(dir, config_name(emeta, lpad(i, 6, '0'))), lat)
        cmeta["index"] == i && cmeta["seed"] == seed || error("configuration $i of seed $seed: wrong metadata")
        O0[i] = source(θ0, lat)
        abs(O0[i] / V - eobs["plaq"][i]) < 1e-12 || error("configuration $i of seed $seed: plaquette differs from the ensemble file")
        t_load += (time_ns() - t0) / 1e9
        for q in 1:nq
            t0 = time_ns()
            md_side_run!(O[q], D[q], Z2[q], W[q], i, θ0, wt[q], ww[q], integ, set[q].eps, set[q].c1, set[q].n_refresh, beta,
                         rng[q], rngw[q], lat, set[q].n, n_hor)
            secs[q] += (time_ns() - t0) / 1e9
        end
    end
    # force-evaluation counters are totals over all configurations of this seed
    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L, "L2" => L, "B1" => L, "B2" => L, "bc" => "periodic", "seed" => seed,
        "algorithm" => "$walker side runs on " * emeta["algorithm"] * " configurations", "walker" => walker, "integrator" => iname,
        "accept_reject" => false, "unit" => unit, "n_hor" => n_hor, "n_walkers" => n_walkers, "n_conf" => n_conf,
        "param_list" => [s.p for s in set], "n_per_unit_list" => [s.n for s in set], "eps_list" => [s.eps for s in set],
        "c1_list" => [s.c1 for s in set], "n_refresh_list" => [s.n_refresh for s in set],
        "eps_over_eps_max_list" => [s.eps / eps_max(integ, beta) for s in set],
        "nforce_tangent_list" => [w.nforce for w in wt], "nforce_walkers_list" => [sum(w.nforce for w in v; init = 0) for v in ww],
        "ensemble_file" => ensfile, "ensemble_code_version" => emeta["code_version"], "ensemble_n_skip" => emeta["n_skip"],
        "ensemble_n_md" => emeta["n_md"], "code_version" => ver, "command" => cmd, "rng" => "Xoshiro", "noise_offset" => noff,
        "seed_tangent" => st, "seed_walkers" => st .+ 5_000_000, "seconds_side" => secs, "seconds_load" => t_load)
    obs = Dict{String,Any}("O0" => O0)
    for q in 1:nq
        obs["O_$q"] = O[q]; obs["D_$q"] = D[q]; obs["Z2_$q"] = Z2[q]; obs["W_$q"] = W[q]
    end
    save_ensemble(outdir, meta, obs)
    return sum(secs), t_load
end

function main(args)
    a = parse_args(args)
    ensdir = rstrip(a["ensdir"], '/')
    walker = a["walker"]; walker in ("hmc", "smd") || error("--walker must be hmc or smd")
    iname = a["integrator"]
    params = parse.(Float64, split(a["params"], ",")); unit = parse(Float64, a["unit"])
    ns = parse.(Int, split(a["steps-per-unit"], ","))
    n_hor = parse(Int, a["n-hor"]); n_walkers = parse(Int, a["n-walkers"]); noff = parse(Int, a["noise-offset"])
    noff >= 0 || error("--noise-offset must be 0, 1, 2, ...")
    outdir = joinpath(a["outdir"], a["tag"], basename(ensdir), walker * "_" * iname)
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(ensdir; join = true)))
    isempty(files) && error("no ensemble files in $ensdir")
    for f in files
        isfile(joinpath(outdir, basename(f))) && error("$(joinpath(outdir, basename(f))) exists; not overwritten")
    end
    ver = code_version()
    cmd = "julia -t $(Threads.nthreads()) --project=. src/est/g1b_run.jl " * join(args, " ")
    t0 = time(); tot = zeros(length(files)); tl = zeros(length(files))
    Threads.@threads for k in eachindex(files)
        tot[k], tl[k] = one_replica(files[k], walker, iname, params, unit, ns, n_hor, n_walkers, a["n-conf"], noff, outdir, ver, cmd)
    end
    @printf("%s %s_%s: %d seeds, params %s, steps per unit %s, code %s, wall %.1f s, side runs %.1f core s, loading %.1f core s -> %s\n",
            basename(ensdir), walker, iname, length(files), a["params"], a["steps-per-unit"], ver, time() - t0, sum(tot), sum(tl), outdir)
end

main(ARGS)
