# G2a / G2b: unforced tangent along molecular-dynamics walkers (HMC-like or SMD, OMF2, no accept/reject) started from
# stored HMC configurations. Growth of |ζ|², curvature diagnostics, and the H+ intervention on the same paths.
#
# Run from the repository root, for example (pilot):
#     julia -t 2 --project=. src/est/g2a_run.jl --ensdir results/G2/data/ens_g1/L8_b2.0 --walker smd --params 0.5,1,2 --unit 1 \
#           --steps-per-unit 4,3 --n-hor 20 --n-conf 2500 --conf-stride 5 --walkers-per-conf 1 --noise-offset 0 --outdir results/G2/data --tag pilot
#
# Times are in units of 1/sqrt(β), as in g1b_run.jl:
#   --unit u            horizon stride: T_j = j u / sqrt(β), j = 1..n-hor;
#   --steps-per-unit    list of n: eps = u / (n sqrt(β));
#   --params            list of p. HMC-like: trajectory length τ = p / sqrt(β) (full refresh, ζ_π → 0, at the start of every
#                       trajectory). SMD: friction γ = p sqrt(β), refresh with c1 = exp(-γ eps) before every step.
#   --n-conf, --conf-stride   per seed the configurations number stride, 2 stride, ..., n-conf × stride of the stored ones;
#   --walkers-per-conf m      m walkers per configuration with independent momenta and start tangents (rows (i-1) m + 1 .. i m of
#                             the output belong to configuration i; the analysis averages them before the Γ-method).
# Every (p, n) pair is one setting; each walker (G2Tangent.jl) carries two tangents on the same
# path, both started at ζ_θ = Bᵀw/|Bᵀw| (w ~ N(0,1) per plaquette), ζ_π = 0:
#   tangent 1 (unforced):  ζ'' + γ ζ' + Hζ = 0 with H = Bᵀ diag(β cos θ_P) B;
#   tangent 2 (H+, diagnostic intervention): the same with D = β max(cos θ_P, 0).
# Recorded per walker at every horizon: |ζ_θ|², |ζ_π|² of both tangents; the minimum of min_P cos θ_P over the path so far;
# the number of plaquettes with cos θ_P < 0 averaged over the force evaluations so far, and its maximum; Q. Also Q at the start,
# and at the last horizon the gauge and holonomy components of ζ_θ, ζ_π of each tangent (largest over the walkers; absolute, i.e. in
# units of |ζ_θ(0)| = 1, and relative to the norm at that time).
# One file per seed (B's `save_ensemble`) in <outdir>/<tag>/<name of ensdir>/<walker>_omf2/ ; never overwritten.
# Random numbers of seed s (< 1000), setting q, noise offset o: Xoshiro(1000000000 o + 10000000 v + 10000 s + q), v = 7 (HMC-like),
# 8 (SMD) (the G1b runs use v = 1..6).

using Lattice, Printf, Random
include(joinpath(@__DIR__, "SMDTangent.jl"))
include(joinpath(@__DIR__, "G2Tangent.jl"))
using .SMDTangent, .G2Tangent

const FLAGS = ("ensdir", "walker", "params", "unit", "steps-per-unit", "n-hor", "n-conf", "conf-stride", "walkers-per-conf", "noise-offset", "outdir", "tag")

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

function one_replica(ensfile, walker, params, unit, ns, n_hor, n_conf, stride, nrep, noff, outdir, ver, cmd)
    emeta, _ = load_ensemble(ensfile)
    L = emeta["L1"]; beta = emeta["beta"]; seed = emeta["seed"]; V = L^2
    emeta["L1"] == emeta["L2"] && emeta["B1"] == L && emeta["B2"] == L || error("need a square lattice with B = L")
    get(emeta, "accept_reject", true) || error("$ensfile: the ensemble was generated without accept/reject")
    seed < 1000 || error("seed must be below 1000")
    files = config_files(ensfile)
    length(files) >= n_conf * stride || error("$ensfile: $(length(files)) configurations, need $(n_conf * stride)")
    lat = Grid{2}((L, L), (L, L))
    integ = md_integrator("omf2"); sq = sqrt(beta)
    vcode = walker == "hmc" ? 7 : 8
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
    rng = [Xoshiro(x) for x in st]
    w = G2Walker(lat, [:unforced, :hplus])
    A() = [zeros(n_conf * nrep, n_hor) for _ in 1:nq]
    Z2 = A(); ZP2 = A(); Y2 = A(); YP2 = A(); MC = A(); NA = A(); NM = A(); QT = A()
    Q0 = zeros(n_conf); P0 = zeros(n_conf); idx = zeros(Int, n_conf)
    gauge = zeros(nq, 2); hol = zeros(nq, 2); gabs = zeros(nq, 2); habs = zeros(nq, 2)      # [setting, tangent]
    secs = zeros(nq); nforce = zeros(Int, nq); t_load = 0.0
    for i in 1:n_conf
        t0 = time_ns()
        f = files[i * stride]
        θ0, cmeta = load_config(f, lat)
        cmeta["seed"] == seed && cmeta["beta"] == beta || error("$f: wrong metadata")
        idx[i] = parse(Int, split(basename(f)[1:end-5], "_")[end])
        Q0[i] = round(topological_charge(θ0, lat)); P0[i] = plaquette(θ0, lat)
        t_load += (time_ns() - t0) / 1e9
        for q in 1:nq, m in 1:nrep
            t0 = time_ns(); s = set[q]; c2 = sqrt(1 - s.c1^2); row = (i - 1) * nrep + m
            g2_start!(w, θ0, rng[q], lat); nf0 = w.nforce
            for j in 1:n_hor
                for _ in 1:s.n
                    w.nstep % s.n_refresh == 0 && g2_refresh!(w, s.c1, c2, rng[q])
                    g2_step!(w, integ, s.eps, beta, lat)
                end
                g2_kernel!(w, beta, lat)                 # the end point enters the diagnostics (reused by the next step)
                Z2[q][row, j] = sum(abs2, w.ζθ[1].conf); ZP2[q][row, j] = sum(abs2, w.ζπ[1].conf)
                Y2[q][row, j] = sum(abs2, w.ζθ[2].conf); YP2[q][row, j] = sum(abs2, w.ζπ[2].conf)
                MC[q][row, j] = w.mincos; NA[q][row, j] = w.negsum / w.neval; NM[q][row, j] = w.negmax
                QT[q][row, j] = round(topological_charge(w.θ, lat))
            end
            for k in 1:2
                nθ = sqrt(sum(abs2, w.ζθ[k].conf)); nπ = sqrt(sum(abs2, w.ζπ[k].conf) + beta * nθ^2)
                g1, h1 = gauge_holonomy_components(w.ζθ[k], lat); g2, h2 = gauge_holonomy_components(w.ζπ[k], lat)
                gauge[q, k] = max(gauge[q, k], g1 / nθ, g2 / nπ); hol[q, k] = max(hol[q, k], h1 / nθ, h2 / nπ)
                gabs[q, k] = max(gabs[q, k], g1, g2); habs[q, k] = max(habs[q, k], h1, h2)
            end
            nforce[q] += w.nforce - nf0
            secs[q] += (time_ns() - t0) / 1e9
        end
    end
    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L, "L2" => L, "B1" => L, "B2" => L, "bc" => "periodic", "seed" => seed,
        "algorithm" => "$walker walkers with unforced tangent on " * emeta["algorithm"] * " configurations", "walker" => walker,
        "integrator" => "omf2", "accept_reject" => false, "unit" => unit, "n_hor" => n_hor, "n_conf" => n_conf, "conf_stride" => stride,
        "walkers_per_conf" => nrep,
        "tangents" => ["unforced", "hplus"], "param_list" => [s.p for s in set], "n_per_unit_list" => [s.n for s in set],
        "eps_list" => [s.eps for s in set], "c1_list" => [s.c1 for s in set], "n_refresh_list" => [s.n_refresh for s in set],
        "eps_over_eps_max_list" => [s.eps / eps_max(integ, beta) for s in set], "nforce_list" => nforce,
        "gauge_rel" => gauge, "holonomy_rel" => hol, "gauge_abs" => gabs, "holonomy_abs" => habs,
        "ensemble_file" => ensfile, "ensemble_code_version" => emeta["code_version"], "ensemble_command" => emeta["command"],
        "code_version" => ver, "command" => cmd, "rng" => "Xoshiro", "noise_offset" => noff, "seed_walkers" => st,
        "seconds_side" => secs, "seconds_load" => t_load)
    obs = Dict{String,Any}("Q0" => Q0, "P0" => P0, "conf_index" => idx)
    for q in 1:nq
        obs["Z2_$q"] = Z2[q]; obs["ZP2_$q"] = ZP2[q]; obs["Y2_$q"] = Y2[q]; obs["YP2_$q"] = YP2[q]
        obs["mincos_$q"] = MC[q]; obs["negavg_$q"] = NA[q]; obs["negmax_$q"] = NM[q]; obs["Q_$q"] = QT[q]
    end
    save_ensemble(outdir, meta, obs)
    return sum(secs), t_load, maximum(gauge[:, 1]), maximum(hol[:, 1])
end

function main(args)
    a = parse_args(args)
    ensdir = rstrip(a["ensdir"], '/')
    walker = a["walker"]; walker in ("hmc", "smd") || error("--walker must be hmc or smd")
    params = parse.(Float64, split(a["params"], ",")); unit = parse(Float64, a["unit"])
    ns = parse.(Int, split(a["steps-per-unit"], ","))
    n_hor = parse(Int, a["n-hor"]); n_conf = parse(Int, a["n-conf"]); stride = parse(Int, a["conf-stride"]); noff = parse(Int, a["noise-offset"])
    nrep = parse(Int, a["walkers-per-conf"]); nrep >= 1 || error("--walkers-per-conf must be at least 1")
    noff >= 0 || error("--noise-offset must be 0, 1, 2, ...")
    outdir = joinpath(a["outdir"], a["tag"], basename(ensdir), walker * "_omf2")
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(ensdir; join = true)))
    isempty(files) && error("no ensemble files in $ensdir")
    for f in files
        isfile(joinpath(outdir, basename(f))) && error("$(joinpath(outdir, basename(f))) exists; not overwritten")
    end
    ver = code_version()
    cmd = "julia -t $(Threads.nthreads()) --project=. src/est/g2a_run.jl " * join(args, " ")
    t0 = time(); tot = zeros(length(files)); tl = zeros(length(files)); gm = zeros(length(files)); hm = zeros(length(files))
    Threads.@threads for k in eachindex(files)
        tot[k], tl[k], gm[k], hm[k] = one_replica(files[k], walker, params, unit, ns, n_hor, n_conf, stride, nrep, noff, outdir, ver, cmd)
    end
    @printf("%s %s_omf2: %d seeds x %d configurations x %d walkers, params %s, steps per unit %s, code %s, wall %.1f s, walkers %.1f core s, loading %.1f core s, unforced tangent: gauge %.1e, holonomy %.1e (relative) -> %s\n",
            basename(ensdir), walker, length(files), n_conf, nrep, a["params"], a["steps-per-unit"], ver, time() - t0, sum(tot), sum(tl), maximum(gm), maximum(hm), outdir)
end

main(ARGS)
