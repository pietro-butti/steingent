# G1 on HMC ensembles: check of the production ensembles generated with B's program (src/mc/u1_main.jl).
# Observables against the exact torus values, autocorrelations, acceptance, generation cost, MC history.
#
# Run from the repository root:
#     julia -t 4 --project=. src/est/g1h_ensembles.jl results/G1/hmc/data/ens results/G1/hmc
#
# Per (L, β) directory of the ensemble directory: all seeds are read (ensemble files and every configuration
# file). Plaquette and topological charge are recomputed from the configurations and compared with the values
# stored by the generator; the Wilson loops W(1x2), W(2x2) are measured (cached in <ensdir>/../meas, not in git).
# Errors: Γ-method (ADerrors.jl), every seed a separate ensemble ID; τ_int in units of stored configurations.
# One Julia process per (L, β) (`--point` mode), because ADerrors keeps all data for the lifetime of the process.

using Lattice, ADerrors, Printf, Statistics, Serialization

# ---------------------------------------------------------------- measurements on the stored configurations
function measure_point(dir, cache)
    isfile(cache) && return deserialize(cache)
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    out = Vector{Any}(undef, length(files))
    Threads.@threads for k in eachindex(files)
        meta, obs = load_ensemble(files[k])
        L = meta["L1"]; lat = Grid{2}((L, L), (meta["B1"], meta["B2"])); n = meta["n_conf"]
        sp = Field{Float64,2,1}(lat)
        W12 = zeros(n); W22 = zeros(n); dev_p = 0.0; dev_q = 0.0
        for i in 1:n
            θ, _ = load_config(joinpath(dir, config_name(meta, lpad(i, 6, '0'))), lat)
            dev_p = max(dev_p, abs(plaquette(θ, lat) - obs["plaq"][i]))
            dev_q = max(dev_q, abs(round(topological_charge(θ, lat)) - obs["Q"][i]))
            W12[i] = wilson_loop(θ, 1, 2, lat; scratch = sp)
            W22[i] = wilson_loop(θ, 2, 2, lat; scratch = sp)
        end
        out[k] = (seed = meta["seed"], W12 = W12, W22 = W22, dev_p = dev_p, dev_q = dev_q)
    end
    mkpath(dirname(cache)); serialize(cache, out)
    return out
end

function analyse_point(dir, cache, exact)
    meas = Dict(m.seed => m for m in measure_point(dir, cache))
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    reps = [load_ensemble(f) for f in files]
    sort!(reps, by = r -> r[1]["seed"])
    m = reps[1][1]; L = m["L1"]; β = m["beta"]; V = L^2; R = length(reps)
    ex = exact[(L, β)]
    tag = "ens_L$(L)_b$(β)"
    ids = [string(tag, "_s", mm["seed"]) for (mm, _) in reps]
    idu = [string(tag, "_upd_s", mm["seed"]) for (mm, _) in reps]
    avg(f, idv) = sum(uwreal(collect(Float64, f(mm, o)), idv[r]) for (r, (mm, o)) in enumerate(reps)) / R
    pm = mean(mean(o["plaq"]) for (_, o) in reps)

    P   = avg((mm, o) -> o["plaq"] .- pm, ids)
    P2  = avg((mm, o) -> (o["plaq"] .- pm) .^ 2, ids)
    Q2  = avg((mm, o) -> o["Q"] .^ 2 ./ V, ids)
    Qm  = avg((mm, o) -> o["Q"], ids)
    W12 = avg((mm, o) -> meas[mm["seed"]].W12, ids)
    W22 = avg((mm, o) -> meas[mm["seed"]].W22, ids)
    EdH = avg((mm, o) -> exp.(-o["dH"]), idu)
    Acc = avg((mm, o) -> o["acc"], idu)
    quantities = [("plaquette", P + pm, ex.plaq, ids), ("du/dbeta", V * (P2 - P * P), ex.dplaq, ids),
                  ("W(A=2)", W12, ex.W2, ids), ("W(A=4)", W22, ex.W4, ids), ("chi_t", Q2, ex.chi, ids),
                  ("<Q>", Qm, 0.0, ids), ("<exp(-dH)>", EdH, 1.0, idu), ("acceptance", Acc, NaN, idu)]
    plain = Dict(
        "plaquette" => [mean(o["plaq"]) for (_, o) in reps], "du/dbeta" => [V * var(o["plaq"]; corrected = false) for (_, o) in reps],
        "W(A=2)" => [mean(meas[mm["seed"]].W12) for (mm, _) in reps], "W(A=4)" => [mean(meas[mm["seed"]].W22) for (mm, _) in reps],
        "chi_t" => [mean(o["Q"] .^ 2) / V for (_, o) in reps], "<Q>" => [mean(o["Q"]) for (_, o) in reps],
        "<exp(-dH)>" => [mean(exp.(-o["dH"])) for (_, o) in reps], "acceptance" => [mean(o["acc"]) for (_, o) in reps])
    rows = NamedTuple[]
    for (name, u, exv, idv) in quantities
        uwerr(u)
        τ = mean(taui(u, id) for id in idv); dτ = mean(dtaui(u, id) for id in idv) / sqrt(R)
        sc = plain[name]
        push!(rows, (L = L, beta = β, name = name, val = value(u), err = ADerrors.err(u), exact = exv,
                     pull = (value(u) - exv) / ADerrors.err(u), tau = τ, dtau = dτ, err_scatter = std(sc) / sqrt(R),
                     unit = idv === ids ? "configurations" : "trajectories"))
    end
    # normalised autocorrelation function of the plaquette (first replica), lags in stored configurations
    uP = P + pm; uwerr(uP)
    ρ = rho(uP, ids[1]); dρ = drho(uP, ids[1])
    acf = [(L = L, beta = β, lag = t - 1, rho = ρ[t], drho = dρ[t]) for t in 1:min(11, length(ρ))]
    # MC history: first replica, first 400 configurations
    (m1, o1) = reps[1]
    hist = [(L = L, beta = β, seed = m1["seed"], index = i, traj = i * m1["n_skip"], plaq = o1["plaq"][i], Q = o1["Q"][i]) for i in 1:400]
    nconf = sum(mm["n_conf"] for (mm, _) in reps)
    info = (L = L, beta = β, nrep = R, n_conf = m["n_conf"], n_skip = m["n_skip"], n_therm = m["n_therm"], n_md = m["n_md"],
            eps = m["eps"], integrator = m["integrator"], algorithm = m["algorithm"], code = m["code_version"],
            seeds = [mm["seed"] for (mm, _) in reps], command = m["command"],
            seconds = sum(mm["seconds"] for (mm, _) in reps), grad_per_update = mean(mm["grad_evals_per_update"] for (mm, _) in reps),
            acceptance = mean(mm["acceptance"] for (mm, _) in reps),
            q_changes = sum(count(!iszero, diff(o["Q"])) for (_, o) in reps) / (nconf - R),
            dev_p = maximum(x.dev_p for x in values(meas)), dev_q = maximum(x.dev_q for x in values(meas)),
            bytes = sum(filesize(joinpath(dir, f)) for f in readdir(dir)), nfiles = length(readdir(dir)))
    return (rows = rows, acf = acf, hist = hist, info = info)
end

function read_exact(path)
    exact = Dict{Tuple{Int,Float64},NamedTuple}(); L = 0
    for line in eachline(path)
        mm = match(r"^## Torus L = (\d+)", line)
        mm !== nothing && (L = parse(Int, mm[1]))
        if L > 0 && startswith(line, "| ") && isdigit(line[3])
            r = parse.(Float64, strip.(split(strip(line, ['|', ' ']), "|")))
            exact[(L, r[1])] = (plaq = r[2], dplaq = r[3], W2 = r[5], W4 = r[6], chi = r[7])
        end
    end
    return exact
end
root  = normpath(joinpath(@__DIR__, "..", ".."))
exact = read_exact(joinpath(root, "reference", "u1_exact.md"))

if length(ARGS) >= 1 && ARGS[1] == "--point"
    serialize(ARGS[2], analyse_point(ARGS[3], ARGS[4], exact))
    exit(0)
end

ensdir = length(ARGS) >= 1 ? rstrip(ARGS[1], '/') : "results/G1/hmc/data/ens"
outdir = length(ARGS) >= 2 ? ARGS[2] : "results/G1/hmc"
dirs = sort(filter(isdir, readdir(ensdir; join = true)))
isempty(dirs) && error("no ensembles in $ensdir")
results = map(dirs) do dir                       # one after the other: each uses all threads for the measurements
    tmp = tempname()
    cache = joinpath(dirname(ensdir), "meas", basename(dir) * ".bin")
    run(`$(Base.julia_cmd()) -t $(Threads.nthreads()) --project=$(Base.active_project()) $(@__FILE__) --point $tmp $dir $cache`)
    r = deserialize(tmp); rm(tmp)
    r
end

function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.6g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end
function write_csv(name, tab)
    open(joinpath(outdir, name), "w") do io
        ks = keys(tab[1])
        println(io, join(ks, ","))
        for r in tab
            println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x) for x in values(r)), ","))
        end
    end
end
mkpath(outdir)
rows = reduce(vcat, [r.rows for r in results])
write_csv("ens_obs.csv", rows)
write_csv("ens_acf.csv", reduce(vcat, [r.acf for r in results]))
write_csv("ens_history.csv", reduce(vcat, [r.hist for r in results]))
write_csv("ens_runs.csv", [(L = i.L, beta = i.beta, nrep = i.nrep, n_conf = i.n_conf, n_skip = i.n_skip, n_therm = i.n_therm, n_md = i.n_md,
                            eps = i.eps, acceptance = i.acceptance, grad_per_update = i.grad_per_update, seconds = i.seconds,
                            q_changes = i.q_changes, bytes = i.bytes, nfiles = i.nfiles) for i in (r.info for r in results)])

io = IOBuffer()
println(io, "# G1 on HMC ensembles: the production ensembles\n")
println(io, "Generated by `julia -t 4 --project=. src/est/g1h_ensembles.jl ", ensdir, " ", outdir, "`. Ensembles made with B's program")
println(io, "`src/mc/u1_main.jl` (commands in `results/G1/hmc/run_ensembles.sh`; the full command is stored in every file).")
println(io, "Exact values: `reference/u1_exact.md`, torus table for the same L. Errors: Γ-method (ADerrors.jl), every seed a separate")
println(io, "ensemble ID. pull = (value - exact)/error. τ_int in units of stored configurations (per-configuration quantities) or of")
println(io, "trajectories (ΔH, acceptance).\n")
println(io, "## Runs and cost\n")
println(io, "| L | beta | algorithm | integrator, n_md, eps | seeds | configurations | trajectories between configurations | thermalisation | acceptance | gradient evaluations per configuration | core seconds (with file output) | files, size | Q changes between consecutive configurations |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in results
    i = r.info
    @printf(io, "| %d | %g | %s | %s, %d, %.4f | %d-%d | %d x %d | %d | %d | %.4f | %.0f | %.0f | %d, %.2f GB | %.3f |\n", i.L, i.beta, i.algorithm,
            i.integrator, i.n_md, i.eps, minimum(i.seeds), maximum(i.seeds), i.nrep, i.n_conf, i.n_skip, i.n_therm, i.acceptance,
            i.grad_per_update * i.n_skip, i.seconds, i.nfiles, i.bytes / 1e9, i.q_changes)
end
println(io, "\nCode version of the generator: ", join(unique(r.info.code for r in results), ", "), ". The seconds are dominated by writing one file per configuration;")
println(io, "the time of the updates alone is in `g1h_cost.md`. Stored and recomputed plaquette agree to ",
        @sprintf("%.1e", maximum(r.info.dev_p for r in results)), ", stored and recomputed Q to ", @sprintf("%.0f", maximum(r.info.dev_q for r in results)), ".\n")
println(io, "## Observables against the exact torus values\n")
println(io, "| L | beta | quantity | value | exact | pull | tau_int | Γ-method error | scatter of the seeds / sqrt(R) |")
println(io, "|---|---|---|---|---|---|---|---|---|")
for r in rows
    @printf(io, "| %d | %g | %s | %s | %s | %s | %s %s | %.2e | %.2e |\n", r.L, r.beta, r.name, fmt(r.val, r.err),
            isnan(r.exact) ? "-" : @sprintf("%.10g", r.exact), isnan(r.pull) ? "-" : @sprintf("%+.2f", r.pull), fmt(r.tau, r.dtau), r.unit, r.err, r.err_scatter)
end
phys = filter(r -> r.name in ("plaquette", "du/dbeta", "W(A=2)", "W(A=4)", "chi_t"), rows)
@printf(io, "\nPlaquette, du/dbeta, W(A=2), W(A=4), chi_t: chi2 against exact = %.1f for %d values, largest |pull| = %.2f.\n",
        sum(r.pull^2 for r in phys), length(phys), maximum(abs(r.pull) for r in phys))
write(joinpath(outdir, "ens_table.md"), String(take!(io)))
println("wrote ", joinpath(outdir, "ens_table.md"), " and ens_*.csv")
