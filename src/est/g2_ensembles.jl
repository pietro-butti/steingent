# G2, Part 0: checks of the G2 ensembles (generated with B's driver src/mc/u1_hmc.jl, results/G2/run_ensembles.sh).
#
# Run from the repository root:
#     julia --project=. src/est/g2_ensembles.jl results/G2/data/ens results/G2
#
# Per point (directory L<L>_b<beta>): all seeds are replicas (ADerrors ensemble IDs); the series are the per-trajectory histories
# written by the generator (every trajectory is measured). Γ-method errors, tau_int in trajectories.
#   plaquette, W(1x2), W(2x2), chi_t = <Q²>/V against the exact torus values of results/G2/u1_exact_g2.md;
#   standard (covariance) estimators on every trajectory: d<P>/dβ = V(<P²> - <P>²), dW/dβ = V(<W P> - <W><P>), against exact;
#   <Q>, <exp(-ΔH)> (must be 0 and 1), acceptance, instanton acceptance;
#   thermalisation: mean of the first 10 % of the trajectories minus the mean of the rest (control: the same for the last 10 %);
#   force evaluations per trajectory (counted by the generator; the instanton update, two action sums, is not included) and per
#   independent configuration, 2 tau_int × that, for every quantity;
#   stored configurations: every 200th file is read back and its plaquette and Q compared with the history at that trajectory.
# One Julia process per point (`--point` mode): ADerrors keeps all data for the lifetime of the process.
# Writes g2_ensembles.md, g2_ensembles.csv (all quantities), g2_ens_cost.csv (cost of an independent configuration per point).

using Lattice, ADerrors, Printf, Statistics, Serialization

function read_exact(path)
    ex = Dict{Tuple{Float64,Int},NamedTuple}()
    for line in eachline(path)
        (startswith(line, "| ") && isdigit(line[3])) || continue
        r = parse.(Float64, strip.(split(strip(line, ['|', ' ']), "|")))
        ex[(r[1], Int(r[2]))] = (plaq = r[3], dplaq = r[4], W2 = r[5], W4 = r[6], chi = r[7], dW2 = r[8], dW4 = r[9])
    end
    return ex
end

function safe_uwerr!(u, ids)
    try
        uwerr(u); return 0
    catch
        uwerr(u, Dict{String,Vector{Float64}}(id => [1.0, -1.0, -1.0, -1.0] for id in ids)); return 1
    end
end

function analyse_point(dir, exact)
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    reps = [load_ensemble(f) for f in files]; sort!(reps, by = r -> r[1]["seed"])
    m = reps[1][1]; L = m["L1"]; β = m["beta"]; V = L^2; R = length(reps); n = m["n_traj"]
    ex = exact[(β, L)]
    ids = [string("g2ens_L", L, "_b", β, "_s", mm["seed"]) for (mm, _) in reps]
    avg(f) = sum(uwreal(collect(Float64, f(o)), ids[r]) for (r, (_, o)) in enumerate(reps)) / R
    pm = mean(mean(o["plaq"]) for (_, o) in reps)
    P = avg(o -> o["plaq"] .- pm); P2 = avg(o -> (o["plaq"] .- pm) .^ 2)
    W12 = avg(o -> o["W12"]); W22 = avg(o -> o["W22"])
    W12P = avg(o -> o["W12"] .* (o["plaq"] .- pm)); W22P = avg(o -> o["W22"] .* (o["plaq"] .- pm))
    Q2 = avg(o -> round.(o["Q"]) .^ 2 ./ V); Qm = avg(o -> round.(o["Q"]))
    EdH = avg(o -> exp.(-o["dH"])); Acc = avg(o -> o["acc"]); Inst = avg(o -> abs.(o["inst"]))
    quantities = [("plaquette", P + pm, ex.plaq), ("W(1x2)", W12, ex.W2), ("W(2x2)", W22, ex.W4), ("chi_t", Q2, ex.chi),
                  ("d<P>/dbeta (standard)", V * (P2 - P * P), ex.dplaq), ("dW(1x2)/dbeta (standard)", V * (W12P - W12 * P), ex.dW2),
                  ("dW(2x2)/dbeta (standard)", V * (W22P - W22 * P), ex.dW4),
                  ("<Q>", Qm, 0.0), ("<exp(-dH)>", EdH, 1.0), ("acceptance", Acc, NaN), ("instanton acceptance", Inst, NaN)]
    scatter = Dict(
        "plaquette" => [mean(o["plaq"]) for (_, o) in reps], "W(1x2)" => [mean(o["W12"]) for (_, o) in reps], "W(2x2)" => [mean(o["W22"]) for (_, o) in reps],
        "chi_t" => [mean(round.(o["Q"]) .^ 2) / V for (_, o) in reps], "d<P>/dbeta (standard)" => [V * var(o["plaq"]; corrected = false) for (_, o) in reps],
        "dW(1x2)/dbeta (standard)" => [V * Statistics.cov(o["W12"], o["plaq"]; corrected = false) for (_, o) in reps],
        "dW(2x2)/dbeta (standard)" => [V * Statistics.cov(o["W22"], o["plaq"]; corrected = false) for (_, o) in reps],
        "<Q>" => [mean(round.(o["Q"])) for (_, o) in reps], "<exp(-dH)>" => [mean(exp.(-o["dH"])) for (_, o) in reps],
        "acceptance" => [mean(o["acc"]) for (_, o) in reps], "instanton acceptance" => [mean(abs.(o["inst"])) for (_, o) in reps])
    nf = mean(mm["grad_evals_per_traj"] for (mm, _) in reps)
    rows = NamedTuple[]; nfb = 0
    for (name, u, exv) in quantities
        nfb += safe_uwerr!(u, ids)
        τ = mean(taui(u, id) for id in ids); dτ = mean(dtaui(u, id) for id in ids) / sqrt(R)
        push!(rows, (L = L, beta = β, name = name, val = value(u), err = ADerrors.err(u), exact = exv, pull = (value(u) - exv) / ADerrors.err(u),
                     tau = τ, dtau = dτ, indep_traj = 2τ, indep_forces = 2τ * nf, err_scatter = std(scatter[name]) / sqrt(R)))
    end
    # thermalisation: first 10 % against the rest, per replica, combined
    therm = NamedTuple[]
    n1 = n ÷ 10
    for (key, f, sc) in (("plaq", identity, 1.0), ("W22", identity, 1.0), ("Q2", x -> round(x)^2, 1.0 / V))
        d = [mean(f.(o[key == "Q2" ? "Q" : key][1:n1])) - mean(f.(o[key == "Q2" ? "Q" : key][n1+1:end])) for (_, o) in reps] .* sc
        c = [mean(f.(o[key == "Q2" ? "Q" : key][end-n1+1:end])) - mean(f.(o[key == "Q2" ? "Q" : key][1:end-n1])) for (_, o) in reps] .* sc   # control: last 10 %
        push!(therm, (name = key, diff = mean(d), err = std(d) / sqrt(R), ctrl = mean(c), ctrl_err = std(c) / sqrt(R)))
    end
    # stored configurations read back
    lat = Grid{2}((L, L), (m["B1"], m["B2"])); dev_p = 0.0; dev_q = 0.0; nread = 0; nconf = 0
    for (mm, o) in reps
        stem = replace(config_name(mm, "ens"), "_ens.jld2" => "_")
        fs = filter(f -> startswith(f, stem) && all(isdigit, f[length(stem)+1:end-5]), readdir(dir))
        nconf += length(fs)
        for f in sort(fs)[200:200:end]
            i = parse(Int, f[length(stem)+1:end-5])
            θ, _ = load_config(joinpath(dir, f), lat)
            dev_p = max(dev_p, abs(plaquette(θ, lat) - o["plaq"][i])); dev_q = max(dev_q, abs(round(topological_charge(θ, lat)) - round(o["Q"][i])))
            nread += 1
        end
    end
    info = (L = L, beta = β, nrep = R, n_traj = n, n_therm = m["n_therm"], n_md = m["n_md"], eps = m["eps"], tau = m["tau"], integrator = m["integrator"],
            algorithm = m["algorithm"], code = m["code_version"], seeds = [mm["seed"] for (mm, _) in reps], command = m["command"],
            seconds = sum(mm["seconds"] for (mm, _) in reps), forces = nf, nconf = nconf, nread = nread, dev_p = dev_p, dev_q = dev_q,
            bytes = sum(filesize(joinpath(dir, f)) for f in readdir(dir)), nfiles = length(readdir(dir)), fallback = nfb,
            q_changes = mean(count(!iszero, diff(round.(o["Q"]))) / (n - 1) for (_, o) in reps))
    return (rows = rows, therm = therm, info = info)
end

root  = normpath(joinpath(@__DIR__, "..", ".."))
exact = read_exact(joinpath(root, "results", "G2", "u1_exact_g2.md"))
if length(ARGS) >= 1 && ARGS[1] == "--point"
    serialize(ARGS[2], analyse_point(ARGS[3], exact)); exit(0)
end
ensdir = rstrip(ARGS[1], '/'); outdir = ARGS[2]
dirs = sort(filter(isdir, readdir(ensdir; join = true)), by = d -> (parse(Float64, split(basename(d), "_b")[2]), parse(Int, split(basename(d), "_b")[1][2:end])))
results = map(dirs) do dir
    tmp = tempname()
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --point $tmp $dir`)
    r = deserialize(tmp); rm(tmp); r
end
function code_version()
    try
        h = String(readchomp(`git -C $root rev-parse --short HEAD`))
        dirty = !isempty(readchomp(`git -C $root status --porcelain -- src`))
        return dirty ? h * "+dirty" : h
    catch
        return "unknown"
    end
end
function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.6g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end
io = IOBuffer()
println(io, "# G2, Part 0: the G2 ensembles\n")
println(io, "Generated by `julia --project=. src/est/g2_ensembles.jl ", join(ARGS, " "), "`, analysis code ", code_version(), ".")
println(io, "Ensembles: B's driver `src/mc/u1_hmc.jl` (unchanged), HMC with accept/reject, OMF2, one instanton update per trajectory, cold start;")
println(io, "commands in `results/G2/run_ensembles.sh`, tuning in `g2_tune.md`, `g2_tune2.md`. Every trajectory is measured; a configuration is stored every 2 trajectories.\n")
println(io, "## Runs\n")
println(io, "| beta | L | seeds | trajectories per seed | thermalisation | n_md | eps | tau | tau sqrt(beta) | acceptance | instanton acc. | Q changes per traj. | forces per traj. | stored conf. | core s | disk [MB] | files | generator code |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
qrow(r, name) = only(filter(x -> x.name == name, r.rows))
for r in results
    i = r.info
    @printf(io, "| %g | %d | %d-%d | %d | %d | %d | %.4g | %.4g | %.3f | %s | %s | %.3f | %.0f | %d | %.0f | %.0f | %d | %s |\n", i.beta, i.L, minimum(i.seeds), maximum(i.seeds), i.n_traj,
            i.n_therm, i.n_md, i.eps, i.tau, i.tau * sqrt(i.beta), fmt(qrow(r, "acceptance").val, qrow(r, "acceptance").err),
            fmt(qrow(r, "instanton acceptance").val, qrow(r, "instanton acceptance").err), i.q_changes, i.forces, i.nconf, i.seconds, i.bytes / 1e6, i.nfiles, i.code)
end
println(io, "\nFirst command of each point:\n")
for r in results
    println(io, "    ", r.info.command)
end
println(io, "\nStored configurations read back (every 200th file): largest deviation of the plaquette / of Q from the history at that trajectory: ",
        join((@sprintf("%.1e / %.0f (%d files)", r.info.dev_p, r.info.dev_q, r.info.nread) for r in results), ", "), ".")
println(io, "Automatic Γ-method window failed (fixed to one lag) in ", sum(r.info.fallback for r in results), " of ", sum(length(r.rows) for r in results), " analyses.\n")
println(io, "## Observables against exact (`results/G2/u1_exact_g2.md`)\n")
println(io, "`standard`: covariance estimator on every trajectory. `Γ/scatter`: Γ-method error over the scatter of the 8 seed means.\n")
println(io, "| beta | L | quantity | value | exact | pull | tau_int [trajectories] | independent conf.: trajectories | force evaluations | Γ/scatter |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for r in results, x in r.rows
    @printf(io, "| %g | %d | %s | %s | %s | %s | %s | %.2f | %.1f | %.2f |\n", x.beta, x.L, x.name, fmt(x.val, x.err), isnan(x.exact) ? "-" : @sprintf("%.10g", x.exact),
            isnan(x.exact) ? "-" : @sprintf("%+.2f", x.pull), fmt(x.tau, x.dtau), x.indep_traj, x.indep_forces, x.err / x.err_scatter)
end
pulls = [x.pull for r in results for x in r.rows if !isnan(x.exact) && x.name in ("plaquette", "W(1x2)", "W(2x2)", "chi_t")]
pulls2 = [x.pull for r in results for x in r.rows if !isnan(x.exact) && occursin("standard", x.name)]
@printf(io, "\nPlaquette, W(1x2), W(2x2), chi_t: chi2 = %.1f for %d values, largest |pull| %.2f. Standard estimators of the derivatives: chi2 = %.1f for %d values, largest |pull| %.2f.\n",
        sum(abs2, pulls), length(pulls), maximum(abs, pulls), sum(abs2, pulls2), length(pulls2), maximum(abs, pulls2))
println(io, "(Values of one point are correlated: same trajectories.)\n")
println(io, "## Thermalisation\n")
println(io, "Mean over the first 10 % of the measured trajectories minus the mean over the rest (error: scatter of the 8 seeds); as a control the same")
println(io, "for the last 10 %. In brackets: difference over its error.\n")
println(io, "| beta | L | plaquette: first 10 % | last 10 % | W(2x2): first 10 % | last 10 % | Q²/V: first 10 % | last 10 % |")
println(io, "|---|---|---|---|---|---|---|---|")
for r in results
    t = r.therm
    @printf(io, "| %g | %d | %s |\n", r.info.beta, r.info.L, join((@sprintf("%s [%+.1f] | %s [%+.1f]", fmt(x.diff, x.err), x.diff / x.err, fmt(x.ctrl, x.ctrl_err), x.ctrl / x.ctrl_err) for x in t), " | "))
end
println(io, "\n## Cost of an independent configuration\n")
println(io, "2 tau_int trajectories × force evaluations per trajectory, for the standard estimators (baseline of G2c) and the observables themselves.\n")
println(io, "| beta | L | forces per traj. | d<P>/dβ | dW(1x2)/dβ | dW(2x2)/dβ | plaquette | W(1x2) | W(2x2) | chi_t |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
qnames = ("d<P>/dbeta (standard)", "dW(1x2)/dbeta (standard)", "dW(2x2)/dbeta (standard)", "plaquette", "W(1x2)", "W(2x2)", "chi_t")
for r in results
    @printf(io, "| %g | %d | %.0f | %s |\n", r.info.beta, r.info.L, r.info.forces, join((@sprintf("%.1f", qrow(r, n).indep_forces) for n in qnames), " | "))
end
s = String(take!(io)); print(s)
write(joinpath(outdir, "g2_ensembles.md"), s)
open(joinpath(outdir, "g2_ensembles.csv"), "w") do f
    println(f, "beta,L,quantity,value,error,exact,pull,tau_int,dtau_int,indep_traj,indep_forces,err_scatter")
    for r in results, x in r.rows
        @printf(f, "%g,%d,%s,%.10g,%.4g,%.10g,%.3f,%.4f,%.4f,%.4f,%.3f,%.4g\n", x.beta, x.L, x.name, x.val, x.err, x.exact, x.pull, x.tau, x.dtau, x.indep_traj, x.indep_forces, x.err_scatter)
    end
end
open(joinpath(outdir, "g2_ens_cost.csv"), "w") do f
    println(f, "beta,L,forces_per_traj,tau_dP,tau_dW12,tau_dW22,indep_forces_dP,indep_forces_dW12,indep_forces_dW22,err_dP,err_dW12,err_dW22,n_traj_total")
    for r in results
        a = [qrow(r, n) for n in qnames[1:3]]
        @printf(f, "%g,%d,%.3f,%.4f,%.4f,%.4f,%.3f,%.3f,%.3f,%.6g,%.6g,%.6g,%d\n", r.info.beta, r.info.L, r.info.forces, a[1].tau, a[2].tau, a[3].tau,
                a[1].indep_forces, a[2].indep_forces, a[3].indep_forces, a[1].err, a[2].err, a[3].err, r.info.nrep * r.info.n_traj)
    end
end
