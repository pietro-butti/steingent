# G2c and bias check 3.0: analysis of the side runs of g2c_run.jl.
#
# Run from the repository root:
#     julia --project=. src/est/g2c_analysis.jl results/G2/data/bias results/G2/data/ens results/G2 bias
#     julia --project=. src/est/g2c_analysis.jl results/G2/data/g2c  results/G2/data/ens results/G2 g2c
# (side-run directory of one tag, ensemble directory, output directory, tag = prefix of the output files).
#
# Observables g: mean plaquette P = O/V, W(1x2), W(2x2); O = Σ_P cos θ_P; θ_0 the stored configuration, θ_T the tangent walker
# at the horizon t = T sqrt(β), ζ its forced tangent, θ'_T the plain walkers started at the same θ_0. Estimators of d<g>/dβ:
#   standard       <g O> - <g><O> on every trajectory of the ensemble (the baseline); also on the stored configurations used;
#   dropped        <∇g(θ_T)·ζ_T>                                         (biased by -<g ρ_T>, which decays with T);
#   walker (N_w)   dropped + <g(θ_0) W_T> - <g(θ_0)><W_T>,  W_T = mean of O(θ'_T) over the first N_w plain walkers
#                  (the residual term <g ρ_T> of docs/summary.md §4.4 with ρ_T estimated by the walkers).
# Errors: Γ-method (ADerrors) on per-configuration (per-trajectory for the baseline) series, every seed a separate ensemble ID.
# Variance per independent sample: s² = error² × N / (2 tau_int) (the variance of the linearised estimator at lag 0).
#   variance ratio = s²(standard, every trajectory) / s²(estimator);
#   merit = variance ratio × c_ind / (c_ind + c_side): c_ind = 2 tau_int(standard) trajectories, the cost of an independent
#           configuration (Part 0); c_side = cost of the side run to that horizon (g2c_cost.csv, measured times);
#   merit as run = [error²(standard) × N_traj × trajectory] / [error²(estimator) × N_conf × (k trajectories + c_side)], k = spacing of
#           the stored configurations used: the same comparison without the assumption that the side runs sit on independent
#           configurations costing c_ind each;
#   merit in counted forces = the merit with c_ind = 2 tau_int × (2 n_md + 1) force evaluations (the unit of Part 0) and c_side =
#           (2n + 1) force passes of the tangent walker × (measured time ratio tangent step / plain step) + N_w (2n + 1), n steps:
#           the overheads of a trajectory (momentum draw, two Hamiltonians, accept/reject, instanton update) are then not counted.
# The error of a ratio or merit is the scatter of the 8 values obtained from the seeds one by one, divided by sqrt(8).
# Exact values: reference/u1_exact_g2.md if it exists, otherwise results/G2/u1_exact_g2.md (stated in the output).
# One Julia process per point (`--point` mode). Writes <prefix>_table.md, <prefix>_points.csv in the output directory
# (prefix g2_bias for the tag bias, otherwise the tag).

using Lattice, ADerrors, Printf, Statistics, Serialization

const OBS = ("P", "W12", "W22")

function exact_file(root)
    f = joinpath(root, "reference", "u1_exact_g2.md")
    return isfile(f) ? f : joinpath(root, "results", "G2", "u1_exact_g2.md")
end
function read_exact(path)
    ex = Dict{Tuple{Float64,Int},NamedTuple}()
    for line in eachline(path)
        (startswith(line, "| ") && isdigit(line[3])) || continue
        r = parse.(Float64, strip.(split(strip(line, ['|', ' ']), "|")))
        ex[(r[1], Int(r[2]))] = (P = r[4], W12 = r[8], W22 = r[9])          # d/dβ of plaquette, W(1x2), W(2x2)
    end
    return ex
end
function read_cost(path)
    c = Dict{Tuple{Float64,Int,String},NamedTuple}()
    isfile(path) || return c
    ls = readlines(path); h = Symbol.(split(ls[1], ","))
    for l in ls[2:end]
        v = split(l, ",")
        nt = NamedTuple{Tuple(h)}(Tuple(k == :walker ? String(x) : parse(Float64, x) for (k, x) in zip(h, v)))
        c[(nt.beta, Int(nt.L), nt.walker)] = nt
    end
    return c
end

const N_FALLBACK = Ref(0)
function ue(u, ids)                                # value, error, tau_int (mean over the IDs present)
    try
        uwerr(u)
    catch
        N_FALLBACK[] += 1
        uwerr(u, Dict{String,Vector{Float64}}(id => [1.0, -1.0, -1.0, -1.0] for id in ids))
    end
    return (val = value(u), err = ADerrors.err(u), tau = mean(taui(u, id) for id in ids))
end

function analyse_point(sidedir, ensdir, exact, cost)
    rows = NamedTuple[]; cmds = String[]
    # ---- baseline: standard estimator on every trajectory
    efiles = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(ensdir; join = true)))
    ereps = [load_ensemble(f) for f in efiles]; sort!(ereps, by = r -> r[1]["seed"])
    m = ereps[1][1]; L = m["L1"]; β = m["beta"]; V = L^2; R = length(ereps); ntraj = m["n_traj"]
    ex = exact[(β, L)]
    seeds = [mm["seed"] for (mm, _) in ereps]
    idt = [string("g2c_traj_L", L, "_b", β, "_s", s) for s in seeds]
    hist(o, g) = g == "P" ? o["plaq"] : o[g]
    mO = V * mean(mean(o["plaq"]) for (_, o) in ereps)
    mg = Dict(g => mean(mean(hist(o, g)) for (_, o) in ereps) for g in OBS)
    std_base = Dict{String,Any}()
    for g in OBS
        prim = [(a = uwreal(collect(Float64, hist(o, g) .- mg[g]), idt[r]), b = uwreal(collect(Float64, V .* o["plaq"] .- mO), idt[r]),
                 ab = uwreal(collect(Float64, (hist(o, g) .- mg[g]) .* (V .* o["plaq"] .- mO)), idt[r])) for (r, (_, o)) in enumerate(ereps)]
        est(ps) = (a = sum(p.a for p in ps) / length(ps); b = sum(p.b for p in ps) / length(ps); ab = sum(p.ab for p in ps) / length(ps); ab - a * b)
        pooled = ue(est(prim), idt)
        per = [ue(est([prim[r]]), [idt[r]]) for r in 1:R]
        std_base[g] = (pooled = pooled, per = per, s2 = pooled.err^2 * R * ntraj / (2 * pooled.tau), s2r = [p.err^2 * ntraj / (2 * p.tau) for p in per])
        push!(rows, (beta = β, L = L, walker = "-", p = NaN, eps_ratio = NaN, t = 0, obs = g, est = "standard, every trajectory", nw = 0, val = pooled.val,
                     err = pooled.err, exact = getfield(ex, Symbol(g)), tau = pooled.tau, n = R * ntraj, vr = 1.0, dvr = 0.0, merit = 1.0, dmerit = 0.0,
                     merit_run = 1.0, dmerit_run = 0.0, side_over_ind = 0.0, merit_forces = 1.0, dmerit_forces = 0.0, z2_mean = NaN, z2_neff = NaN, code = m["code_version"], seed_first = seeds[1]))
    end
    # ---- side runs
    for wdir in sort(filter(isdir, readdir(sidedir; join = true)))
        files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(wdir; join = true)))
        reps = [load_ensemble(f) for f in files]; sort!(reps, by = r -> r[1]["seed"])
        sm = reps[1][1]; walker = sm["walker"]; hor = sm["horizons"]; nc = sm["n_conf"]; nwmax = sm["n_walkers"]
        [mm["seed"] for (mm, _) in reps] == seeds || error("$wdir: seeds differ from the ensemble")
        push!(cmds, sm["command"])
        ids = [string("g2c_conf_L", L, "_b", β, "_s", s) for s in seeds]
        k_traj = reps[1][2]["conf_index"][2] - reps[1][2]["conf_index"][1]          # spacing of the configurations in trajectories
        g0(o, g) = g == "P" ? o["O0"] ./ V : o["$(g)_0"]
        cm = Dict(g => mean(mean(g0(o, g)) for (_, o) in reps) for g in OBS); cO = mean(mean(o["O0"]) for (_, o) in reps)
        ck = get(cost, (β, L, walker), nothing)
        # standard estimator on the stored configurations used
        for g in OBS
            prim = [(a = uwreal(collect(Float64, g0(o, g) .- cm[g]), ids[r]), b = uwreal(collect(Float64, o["O0"] .- cO), ids[r]),
                     ab = uwreal(collect(Float64, (g0(o, g) .- cm[g]) .* (o["O0"] .- cO)), ids[r])) for (r, (_, o)) in enumerate(reps)]
            u = sum(p.ab for p in prim) / R - (sum(p.a for p in prim) / R) * (sum(p.b for p in prim) / R)
            x = ue(u, ids)
            push!(rows, (beta = β, L = L, walker = walker, p = NaN, eps_ratio = NaN, t = 0, obs = g, est = "standard, stored configurations", nw = 0, val = x.val,
                         err = x.err, exact = getfield(ex, Symbol(g)), tau = x.tau, n = R * nc, vr = std_base[g].s2 / (x.err^2 * R * nc / (2 * x.tau)), dvr = NaN,
                         merit = NaN, dmerit = NaN, merit_run = NaN, dmerit_run = NaN, side_over_ind = 0.0, merit_forces = NaN, dmerit_forces = NaN, z2_mean = NaN, z2_neff = NaN,
                         code = sm["code_version"], seed_first = seeds[1]))
        end
        for q in eachindex(sm["param_list"]), (j, h) in enumerate(hor)
            p = sm["param_list"][q]; er = sm["eps_over_eps_max_list"][q]; nstep = h * sm["n_per_unit_list"][q]
            z2 = reduce(vcat, [o["Z2_$q"][:, j] for (_, o) in reps])
            for g in OBS
                dkey = g == "P" ? "DP_$q" : "D$(g)_$q"
                D = [uwreal(collect(Float64, o[dkey][:, j]), ids[r]) for (r, (_, o)) in enumerate(reps)]
                sb = std_base[g]
                for nw in vcat(0, [n for n in (1, 2, 4, 8) if n <= nwmax])
                    if nw == 0
                        est = ps -> sum(ps) / length(ps)
                        prim = D
                    else
                        wbar = o -> vec(sum(o["WO_$q"][:, j, 1:nw]; dims = 2)) ./ nw .- cO
                        prim = [(d = D[r], a = uwreal(collect(Float64, g0(o, g) .- cm[g]), ids[r]), b = uwreal(collect(Float64, wbar(o)), ids[r]),
                                 ab = uwreal(collect(Float64, (g0(o, g) .- cm[g]) .* wbar(o)), ids[r])) for (r, (_, o)) in enumerate(reps)]
                        est = ps -> (n = length(ps); sum(x.d for x in ps) / n + sum(x.ab for x in ps) / n - (sum(x.a for x in ps) / n) * (sum(x.b for x in ps) / n))
                    end
                    x = ue(est(prim), ids)
                    per = [ue(est([prim[r]]), [ids[r]]) for r in 1:R]
                    s2 = x.err^2 * R * nc / (2 * x.tau); s2r = [y.err^2 * nc / (2 * y.tau) for y in per]
                    vr = sb.s2 / s2; vrr = sb.s2r ./ s2r
                    merit = NaN; dmerit = NaN; mrun = NaN; dmrun = NaN; soi = NaN; mfc = NaN; dmfc = NaN
                    if ck !== nothing
                        side = ck.t_start + nstep * ck.t_tan + ck.t_meas + nw * (ck.t_start + nstep * ck.t_plain + ck.t_O)
                        cind = 2 * sb.pooled.tau * ck.t_traj; soi = side / cind
                        merit = vr * cind / (cind + side)
                        mr = [vrr[r] * (2 * sb.per[r].tau * ck.t_traj) / (2 * sb.per[r].tau * ck.t_traj + side) for r in 1:R]
                        dmerit = std(mr) / sqrt(R)
                        mrun = sb.pooled.err^2 * R * ntraj * ck.t_traj / (x.err^2 * R * nc * (k_traj * ck.t_traj + side))
                        rr = [sb.per[r].err^2 * ntraj * ck.t_traj / (per[r].err^2 * nc * (k_traj * ck.t_traj + side)) for r in 1:R]
                        dmrun = std(rr) / sqrt(R)
                        sidef = (2 * nstep + 1) * ck.t_tan / ck.t_plain + nw * (2 * nstep + 1); fpt = ck.forces_per_traj
                        mfc = vr * (2 * sb.pooled.tau * fpt) / (2 * sb.pooled.tau * fpt + sidef)
                        dmfc = std([vrr[r] * (2 * sb.per[r].tau * fpt) / (2 * sb.per[r].tau * fpt + sidef) for r in 1:R]) / sqrt(R)
                    end
                    push!(rows, (beta = β, L = L, walker = walker, p = p, eps_ratio = er, t = h, obs = g, est = nw == 0 ? "dropped" : "walker", nw = nw,
                                 val = x.val, err = x.err, exact = getfield(ex, Symbol(g)), tau = x.tau, n = R * nc, vr = vr, dvr = std(vrr) / sqrt(R),
                                 merit = merit, dmerit = dmerit, merit_run = mrun, dmerit_run = dmrun, side_over_ind = soi, merit_forces = mfc, dmerit_forces = dmfc,
                                 z2_mean = mean(z2), z2_neff = sum(z2)^2 / sum(abs2, z2), code = sm["code_version"], seed_first = sm["seed_tangent"][q]))
                end
            end
        end
    end
    info = (beta = β, L = L, fallback = N_FALLBACK[], commands = cmds)
    return (rows = rows, info = info)
end

root = normpath(joinpath(@__DIR__, "..", ".."))
if length(ARGS) >= 1 && ARGS[1] == "--point"
    serialize(ARGS[2], analyse_point(ARGS[3], ARGS[4], read_exact(exact_file(root)), read_cost(ARGS[5]))); exit(0)
end
sidedir = rstrip(ARGS[1], '/'); ensdir = rstrip(ARGS[2], '/'); outdir = ARGS[3]; tag = ARGS[4]
key(d) = (parse(Float64, split(basename(d), "_b")[2]), parse(Int, split(basename(d), "_b")[1][2:end]))
dirs = sort(filter(isdir, readdir(sidedir; join = true)), by = key)
results = map(dirs) do dir
    tmp = tempname()
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --point $tmp $dir $(joinpath(ensdir, basename(dir))) $(joinpath(outdir, "g2c_cost.csv"))`)
    r = deserialize(tmp); rm(tmp); r
end
rows = reduce(vcat, [r.rows for r in results])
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
    (isfinite(e) && e > 0) || return @sprintf("%.4g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end
prefix = tag == "bias" ? "g2_bias" : tag
open(joinpath(outdir, "$(prefix)_points.csv"), "w") do f
    println(f, join(keys(rows[1]), ","))
    for r in rows
        println(f, join((x isa AbstractFloat ? @sprintf("%.8g", x) : string(x) for x in values(r)), ","))
    end
end
sel(tab; kw...) = filter(r -> all(getfield(r, k) == v for (k, v) in kw), tab)
wname(w) = w == "hmc" ? "HMC-like τ sqrt(β) = 1" : "SMD γ/sqrt(β) = 1"
oname = Dict("P" => "mean plaquette", "W12" => "W(1x2)", "W22" => "W(2x2)")
side = filter(r -> r.est in ("dropped", "walker"), rows)
nwmax = maximum(r.nw for r in side)
io = IOBuffer()
println(io, "# ", tag == "bias" ? "G2, check 3.0: bias of the walker average at the G2 points" : "G2c: variance ratio and merit of the tangent estimators against the volume", "\n")
println(io, "Generated by `julia --project=. src/est/g2c_analysis.jl ", join(ARGS, " "), "`, analysis code ", code_version(), "; side-run code ",
        join(unique(r.code for r in side), ", "), ".")
println(io, "Exact values: `", relpath(exact_file(root), root), "`. Definitions: header of `src/est/g2c_analysis.jl`. OMF2, no accept/reject in the side runs;")
println(io, "t = T sqrt(β); N_w plain walkers; pull = (value - exact)/error; errors: Γ-method, seeds as replicas.")
println(io, "Automatic Γ-method window failed (fixed to one lag) in ", sum(r.info.fallback for r in results), " error analyses (the per-seed analyses included).\n")
println(io, "Commands (first seed's record per point and walker):\n")
for r in results, c in r.info.commands
    println(io, "    ", c)
end
println(io)
if tag == "bias"
    println(io, "## Walker average (N_w = ", nwmax, ") of d<P>/dβ at t = 2 against exact\n")
    println(io, "| beta | L | walker | eps/eps_max | value | exact | pull | tau_int [configurations] | configurations | first walker seed |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|")
    b = sel(side; obs = "P", est = "walker", nw = nwmax, t = 2)
    for r in b
        @printf(io, "| %g | %d | %s | %.3f | %s | %.6g | %+.2f | %.2f | %d | %d |\n", r.beta, r.L, wname(r.walker), r.eps_ratio, fmt(r.val, r.err), r.exact, (r.val - r.exact) / r.err, r.tau, r.n, r.seed_first)
    end
    pulls = [(r.val - r.exact) / r.err for r in b]
    @printf(io, "\n%d values: chi2 = %.1f, %d beyond 2 sigma, largest |pull| %.2f. (The two step sizes of a point share the configurations.)\n\n", length(pulls), sum(abs2, pulls), count(>(2), abs.(pulls)), maximum(abs, pulls))
    println(io, "## The same for W(1x2), W(2x2), and the standard estimator (for information)\n")
    println(io, "| beta | L | walker | eps/eps_max | dW(1x2)/dβ walker [pull] | dW(2x2)/dβ walker [pull] | d<P>/dβ standard, every trajectory [pull] | dropped d<P>/dβ: (value - exact)/exact |")
    println(io, "|---|---|---|---|---|---|---|---|")
    for r in b
        w12 = only(sel(side; beta = r.beta, L = r.L, walker = r.walker, eps_ratio = r.eps_ratio, obs = "W12", est = "walker", nw = nwmax, t = 2))
        w22 = only(sel(side; beta = r.beta, L = r.L, walker = r.walker, eps_ratio = r.eps_ratio, obs = "W22", est = "walker", nw = nwmax, t = 2))
        st = only(sel(rows; beta = r.beta, L = r.L, obs = "P", est = "standard, every trajectory"))
        dr = only(sel(side; beta = r.beta, L = r.L, walker = r.walker, eps_ratio = r.eps_ratio, obs = "P", est = "dropped", t = 2))
        @printf(io, "| %g | %d | %s | %.3f | %s [%+.2f] | %s [%+.2f] | %s [%+.2f] | %s |\n", r.beta, r.L, wname(r.walker), r.eps_ratio, fmt(w12.val, w12.err), (w12.val - w12.exact) / w12.err,
                fmt(w22.val, w22.err), (w22.val - w22.exact) / w22.err, fmt(st.val, st.err), (st.val - st.exact) / st.err, fmt((dr.val - dr.exact) / dr.exact, dr.err / abs(dr.exact)))
    end
else
    println(io, "## Baseline: standard estimator on every trajectory\n")
    println(io, "| beta | L | observable | value | exact | pull | tau_int [trajectories] | trajectories |")
    println(io, "|---|---|---|---|---|---|---|---|")
    for r in sel(rows; est = "standard, every trajectory")
        @printf(io, "| %g | %d | %s | %s | %.6g | %+.2f | %.2f | %d |\n", r.beta, r.L, oname[r.obs], fmt(r.val, r.err), r.exact, (r.val - r.exact) / r.err, r.tau, r.n)
    end
    for g in OBS, w in unique(r.walker for r in side)
        println(io, "\n## ", oname[g], ", ", wname(w), "\n")
        println(io, "`VR` = variance ratio per independent sample (standard on every trajectory over the estimator); `merit` with the independent-configuration cost;")
        println(io, "`as run` = merit with the configurations as stored; `forces` = merit in counted force evaluations; `side/ind` = time of the side run over the time of an")
        println(io, "independent configuration (walker average).\n")
        println(io, "| beta | L | t | walker average (N_w = ", nwmax, ") [pull] | VR | merit | as run | forces | side/ind | dropped: (value - exact)/exact | VR | merit | as run | forces | <|ζ|²> | N_eff |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in sel(side; obs = g, walker = w, est = "walker", nw = nwmax)
            d = only(sel(side; beta = r.beta, L = r.L, walker = w, eps_ratio = r.eps_ratio, obs = g, est = "dropped", t = r.t))
            @printf(io, "| %g | %d | %d | %s [%+.2f] | %s | %s | %s | %s | %.2f | %s | %s | %s | %s | %s | %.3g | %.0f |\n", r.beta, r.L, r.t, fmt(r.val, r.err), (r.val - r.exact) / r.err,
                    fmt(r.vr, r.dvr), fmt(r.merit, r.dmerit), fmt(r.merit_run, r.dmerit_run), fmt(r.merit_forces, r.dmerit_forces), r.side_over_ind,
                    fmt((d.val - d.exact) / d.exact, d.err / abs(d.exact)), fmt(d.vr, d.dvr), fmt(d.merit, d.dmerit), fmt(d.merit_run, d.dmerit_run),
                    fmt(d.merit_forces, d.dmerit_forces), r.z2_mean, r.z2_neff)
        end
    end
    wa = sel(side; est = "walker", nw = nwmax)
    pulls = [(r.val - r.exact) / r.err for r in wa]
    @printf(io, "\nWalker average against exact, all points, observables, walkers and horizons: chi2 = %.1f for %d values, %d beyond 2 sigma, largest |pull| %.2f (horizons of a run are correlated).\n",
            sum(abs2, pulls), length(pulls), count(>(2), abs.(pulls)), maximum(abs, pulls))
    println(io, "\n## Walker average against the number of plain walkers (variance ratio / merit)\n")
    println(io, "| beta | L | walker | observable | t | ", join(("N_w = $n" for n in (1, 2, 4, 8) if n <= nwmax), " | "), " |")
    println(io, "|---|---|---|---|---|", join(("---" for n in (1, 2, 4, 8) if n <= nwmax), "|"), "|")
    for r in sel(side; est = "walker", nw = nwmax)
        r.t in (2, 4) || continue
        cells = [(x = only(sel(side; beta = r.beta, L = r.L, walker = r.walker, eps_ratio = r.eps_ratio, obs = r.obs, est = "walker", nw = n, t = r.t)); fmt(x.vr, x.dvr) * " / " * fmt(x.merit, x.dmerit))
                 for n in (1, 2, 4, 8) if n <= nwmax]
        @printf(io, "| %g | %d | %s | %s | %d | %s |\n", r.beta, r.L, r.walker == "hmc" ? "HMC-like" : "SMD", oname[r.obs], r.t, join(cells, " | "))
    end
end
s = String(take!(io))
write(joinpath(outdir, "$(prefix)_table.md"), s)
println("wrote ", joinpath(outdir, "$(prefix)_table.md"), " (", length(rows), " rows)")
