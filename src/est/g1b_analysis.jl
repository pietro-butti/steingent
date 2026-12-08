# G1b: analysis of the molecular-dynamics side runs of g1b_run.jl (pilot and production).
#
# Run from the repository root:
#     julia --project=. src/est/g1b_analysis.jl results/G1b/data/pilot results/G1b pilot
# (data directory of one tag, output directory, prefix of the output files).
#
# Per (L, β) and variant (walker × integrator) directory, per setting (parameter p, n steps per unit) and
# horizon T_j: with V = L², g = O/V, O = Σ_x cos θ_P, θ_0 the stored configuration, θ_T the tangent walker,
#   standard   (⟨O(θ_0)²⟩ - ⟨O(θ_0)⟩²)/V                           the configurations only
#   dropped    ⟨∇O(θ_T)·ζ_θ(T)⟩/V
#   lagged     dropped + (⟨O(θ_0) O(θ_T)⟩ - ⟨O(θ_0)⟩⟨O(θ_T)⟩)/V
#   walker     dropped + (⟨O(θ_0) W_T⟩ - ⟨O(θ_0)⟩⟨W_T⟩)/V           W_T = mean of O over the plain walkers
# Errors: Γ-method (ADerrors.jl) on per-configuration series, every seed a separate ensemble ID.
# Step size (when a parameter has several step sizes): generalised least-squares fits with the covariance of the
# step sizes (same configurations), value a at eps = 0, for the forms a + b eps², a + b eps⁴, a constant, and
# a + b eps² + c eps⁴ through three points. Headline form: a + b eps² for leapfrog and OMF2, a + b eps⁴ for OMF4
# (decision of the lead, 2026-12-09). Variance ratio = (error of standard / error of the estimator)² on the same
# configurations. A second pass per (L, β) (`--headline` mode) holds all variants in one process at the headline
# horizon, so that differences between variants at eps → 0 carry the correlation through the shared configurations.
# Cost (needs g1b_cost.csv in the output directory): a side run to horizon T_j takes j n steps;
#   side/generation = j n (tangent step + N_w plain steps for the walker average) / generation of a configuration,
#   merit = variance ratio × generation / (generation + side run).
# One Julia process per variant directory (`--variant` mode): ADerrors keeps all data for its lifetime.

using Lattice, ADerrors, Printf, Statistics, Serialization, LinearAlgebra

const TREATMENTS = ("dropped", "lagged", "walker")
const HEADLINE_TSB = 2.0                       # headline horizon T sqrt(β) (decision of the lead, 2026-12-09)
headline_form(integrator) = integrator == "omf4" ? "eps4" : "eps2"

function primaries(reps, ids, n, qs, js, μ)
    R = length(reps)
    avg(f) = sum(uwreal(collect(Float64, f(o)), ids[r]) for (r, (_, o)) in enumerate(reps)) / R
    P = Dict{String,uwreal}()
    P["O0"]  = avg(o -> o["O0"][1:n] .- μ)
    P["O0s"] = avg(o -> (o["O0"][1:n] .- μ) .^ 2)
    for q in qs, j in js
        P["O_$(q)_$j"]  = avg(o -> o["O_$q"][1:n, j] .- μ)
        P["D_$(q)_$j"]  = avg(o -> o["D_$q"][1:n, j])
        P["OO_$(q)_$j"] = avg(o -> (o["O0"][1:n] .- μ) .* (o["O_$q"][1:n, j] .- μ))
        P["W_$(q)_$j"]  = avg(o -> o["W_$q"][1:n, j] .- μ)
        P["OW_$(q)_$j"] = avg(o -> (o["O0"][1:n] .- μ) .* (o["W_$q"][1:n, j] .- μ))
    end
    return P
end

function derived(P, qs, js, V, μ)
    d = Dict{String,uwreal}()
    d["plaq"] = (P["O0"] + μ) / V
    d["standard"] = (P["O0s"] - P["O0"] * P["O0"]) / V
    for q in qs, j in js
        dr = P["D_$(q)_$j"] / V
        rl = (P["OO_$(q)_$j"] - P["O0"] * P["O_$(q)_$j"]) / V
        rw = (P["OW_$(q)_$j"] - P["O0"] * P["W_$(q)_$j"]) / V
        d["dropped_$(q)_$j"] = dr; d["reslag_$(q)_$j"] = rl; d["reswalk_$(q)_$j"] = rw
        d["lagged_$(q)_$j"] = dr + rl; d["walker_$(q)_$j"] = dr + rw
        d["plaqT_$(q)_$j"] = (P["O_$(q)_$j"] + μ) / V
    end
    return d
end

function plain(o, qs, js, V, μ)
    d = Dict{String,Float64}()
    O0 = o["O0"] .- μ
    d["plaq"] = (mean(O0) + μ) / V; d["standard"] = (mean(O0 .^ 2) - mean(O0)^2) / V
    for q in qs, j in js
        O = o["O_$q"][:, j] .- μ; W = o["W_$q"][:, j] .- μ
        dr = mean(o["D_$q"][:, j]) / V
        rl = (mean(O0 .* O) - mean(O0) * mean(O)) / V; rw = (mean(O0 .* W) - mean(O0) * mean(W)) / V
        d["dropped_$(q)_$j"] = dr; d["reslag_$(q)_$j"] = rl; d["reswalk_$(q)_$j"] = rw
        d["lagged_$(q)_$j"] = dr + rl; d["walker_$(q)_$j"] = dr + rw; d["plaqT_$(q)_$j"] = (mean(O) + μ) / V
    end
    return d
end

# generalised least squares y = X c with covariance C: the rows of M give the parameters as linear combinations of y
function gls(X, C)
    Wm = inv(Symmetric(C))
    return inv(X' * Wm * X) * X' * Wm, Wm
end
lagrange0(x) = [prod(-x[k] / (x[i] - x[k]) for k in eachindex(x) if k != i) for i in eachindex(x)]

# all forms of the step-size extrapolation for the values y (uwreal, smallest step first) at step sizes eps
function extrapolations(y, eps)
    C = ADerrors.cov(y); v = value.(y); n = length(y)
    out = Dict{String,NamedTuple}()
    for (name, X) in (("eps2", hcat(ones(n), eps .^ 2)), ("eps4", hcat(ones(n), eps .^ 4)), ("const", reshape(ones(n), n, 1)))
        M, Wm = gls(X, C)
        a = sum(M[1, k] * y[k] for k in 1:n); uwerr(a)
        r = v .- X * (M * v)
        out[name] = (u = a, val = value(a), err = ADerrors.err(a), slope = size(X, 2) == 2 ? (M*v)[2] : 0.0, chi2 = r' * Wm * r, dof = n - size(X, 2))
    end
    if n >= 3
        l = lagrange0(eps .^ 2); q = sum(l[k] * y[k] for k in 1:n); uwerr(q)
        out["quad"] = (u = q, val = value(q), err = ADerrors.err(q), slope = 0.0, chi2 = 0.0, dof = n - 3)
    end
    corr = maximum(abs(C[i, k]) / sqrt(C[i, i] * C[k, k]) for i in 1:n for k in 1:n if i != k)
    shift = maximum(abs(v[k] - out["const"].val) / sqrt(C[k, k]) for k in 1:n)      # largest shift from the constant, in units of the error
    return out, corr, shift
end

function analyse_variant(dir)
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    reps = [load_ensemble(f) for f in files]
    sort!(reps, by = r -> r[1]["seed"])
    m = reps[1][1]
    L = m["L1"]; β = m["beta"]; V = L^2; J = m["n_hor"]; R = length(reps); nconf = m["n_conf"]; nw = m["n_walkers"]
    walker = m["walker"]; iname = m["integrator"]; unit = m["unit"]
    ps = Float64.(m["param_list"]); ns = Int.(m["n_per_unit_list"]); epss = Float64.(m["eps_list"]); xs = Float64.(m["eps_over_eps_max_list"])
    nq = length(ps)
    for (mm, _) in reps
        all(mm[k] == m[k] for k in ("L1", "beta", "param_list", "n_per_unit_list", "n_hor", "unit", "n_conf", "n_walkers", "code_version")) ||
            error("replicas in $dir do not share the same parameters")
    end
    qs = 1:nq; js = 1:J
    tag = "g1b_L$(L)_b$(β)_$(walker)_$(iname)"
    ids = [string(tag, "_s", mm["seed"]) for (mm, _) in reps]
    μ = mean(mean(o["O0"]) for (_, o) in reps)
    d = derived(primaries(reps, ids, nconf, qs, js, μ), qs, js, V, μ)
    pl = [plain(o, qs, js, V, μ) for (_, o) in reps]
    rows = NamedTuple[]
    for (name, u) in d
        uwerr(u)
        parts = split(name, "_")
        q = length(parts) == 3 ? parse(Int, parts[2]) : 0; j = length(parts) == 3 ? parse(Int, parts[3]) : 0
        sc = [p[name] for p in pl]
        push!(rows, (L = L, beta = β, walker = walker, integrator = iname, est = String(parts[1]), q = q, p = q == 0 ? 0.0 : ps[q], n = q == 0 ? 0 : ns[q],
                     eps = q == 0 ? 0.0 : epss[q], x = q == 0 ? 0.0 : xs[q], j = j, Tsb = j * unit,
                     val = value(u), err = ADerrors.err(u), tau = mean(taui(u, id) for id in ids), err_scatter = std(sc) / sqrt(R)))
    end

    # --- eps → 0 for every parameter with at least two step sizes
    ext = NamedTuple[]
    for p in unique(ps)
        q_p = sort([q for q in qs if ps[q] == p], by = q -> epss[q])
        length(q_p) >= 2 || continue
        for est in ("dropped", "reslag", "reswalk", "lagged", "walker", "plaqT"), j in js
            y = [d["$(est)_$(q)_$j"] for q in q_p]
            f, corr, shift = extrapolations(y, epss[q_p])
            h = f[headline_form(iname)]; qd = get(f, "quad", f["eps2"])
            push!(ext, (L = L, beta = β, walker = walker, integrator = iname, est = est, p = p, j = j, Tsb = j * unit, neps = length(q_p),
                        form = headline_form(iname), val = h.val, err = h.err, chi2 = h.chi2, tau = mean(taui(h.u, id) for id in ids),
                        val2 = f["eps2"].val, err2 = f["eps2"].err, chi2_2 = f["eps2"].chi2, slope2 = f["eps2"].slope,
                        val4 = f["eps4"].val, err4 = f["eps4"].err, chi2_4 = f["eps4"].chi2, slope4 = f["eps4"].slope,
                        valc = f["const"].val, errc = f["const"].err, chi2_c = f["const"].chi2, quad = qd.val, quad_err = qd.err,
                        corr_max = corr, shift_max = shift))
        end
    end

    # --- diagnostics of the tangent (pooled over seeds, plain statistics)
    diag = NamedTuple[]
    O0 = reduce(vcat, [o["O0"] .- μ for (_, o) in reps])
    for q in qs, j in js
        dd = reduce(vcat, [o["D_$q"][:, j] ./ V for (_, o) in reps])
        z2 = reduce(vcat, [o["Z2_$q"][:, j] for (_, o) in reps])
        Oj = reduce(vcat, [o["O_$q"][:, j] .- μ for (_, o) in reps]); Wj = reduce(vcat, [o["W_$q"][:, j] .- μ for (_, o) in reps])
        rl = (O0 .- mean(O0)) .* (Oj .- mean(Oj)) ./ V; rw = (O0 .- mean(O0)) .* (Wj .- mean(Wj)) ./ V
        push!(diag, (L = L, beta = β, walker = walker, integrator = iname, q = q, p = ps[q], n = ns[q], eps = epss[q], j = j, Tsb = j * unit,
                     mean_z2 = mean(z2), median_z2 = median(z2), var_dropped = var(dd), var_lagged = var(dd .+ rl), var_walker = var(dd .+ rw),
                     var_reslag = var(rl), var_reswalk = var(rw), kurt_dropped = mean((dd .- mean(dd)) .^ 4) / var(dd)^2, max_abs_d = maximum(abs, dd),
                     rho = cor(O0, Oj)))
    end
    var_std = var(O0 .^ 2 ./ V .- mean(O0) .* 2 .* O0 ./ V)
    nf = Dict("leapfrog" => 1, "omf2" => 2, "omf4" => 5)[iname]
    info = (L = L, beta = β, walker = walker, integrator = iname, nrep = R, nconf = nconf, n_walkers = nw, n_hor = J, unit = unit, nforce_per_step = nf,
            ps = ps, ns = ns, epss = epss, xs = xs, n_refresh = Int.(m["n_refresh_list"]), seeds = [mm["seed"] for (mm, _) in reps],
            code = m["code_version"], command = m["command"], noise_offset = m["noise_offset"],
            seconds_side = sum(mm["seconds_side"] for (mm, _) in reps), seconds_load = sum(mm["seconds_load"] for (mm, _) in reps),
            nforce_tangent = sum(mm["nforce_tangent_list"] for (mm, _) in reps) ./ (R * nconf),
            nforce_walkers = sum(mm["nforce_walkers_list"] for (mm, _) in reps) ./ (R * nconf), var_std_single = var_std)
    return (rows = rows, ext = ext, diag = diag, info = info)
end

# all variants of one (L, β) at the headline horizon in one process: values at eps → 0 and their differences
function analyse_headline(pointdir)
    vals = Dict{Tuple{String,String,String},uwreal}(); meta = Dict{Tuple{String,String},Any}(); allids = String[]
    L = 0; β = 0.0
    for vd in sort(filter(isdir, readdir(pointdir; join = true)))
        files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(vd; join = true)))
        reps = [load_ensemble(f) for f in files]; sort!(reps, by = r -> r[1]["seed"])
        m = reps[1][1]; L = m["L1"]; β = m["beta"]; V = L^2
        ps = Float64.(m["param_list"]); epss = Float64.(m["eps_list"]); nq = length(ps)
        length(unique(ps)) == 1 && nq >= 2 || continue
        jh = round(Int, HEADLINE_TSB / m["unit"])
        ids = [string("g1b_L", L, "_b", β, "_s", mm["seed"]) for (mm, _) in reps]          # shared by all variants: same configurations
        allids = ids
        μ = mean(mean(o["O0"]) for (_, o) in reps)
        d = derived(primaries(reps, ids, m["n_conf"], 1:nq, jh:jh, μ), 1:nq, jh:jh, V, μ)
        q_p = sort(collect(1:nq), by = q -> epss[q])
        for est in ("lagged", "walker")
            y = [d["$(est)_$(q)_$jh"] for q in q_p]
            for u in y
                uwerr(u)
            end
            f, _, _ = extrapolations(y, epss[q_p])
            vals[(m["walker"], m["integrator"], est)] = f[headline_form(m["integrator"])].u
        end
        meta[(m["walker"], m["integrator"])] = m
    end
    pairs = [(("hmc", "leapfrog"), ("hmc", "omf2")), (("smd", "leapfrog"), ("smd", "omf2")), (("hmc", "omf2"), ("smd", "omf2")),
             (("hmc", "leapfrog"), ("smd", "leapfrog")), (("hmc", "omf4"), ("hmc", "omf2"))]
    out = NamedTuple[]
    for est in ("lagged", "walker"), (a, b) in pairs
        haskey(vals, (a..., est)) && haskey(vals, (b..., est)) || continue
        ua = vals[(a..., est)]; ub = vals[(b..., est)]
        df = ua - ub; uwerr(df); uwerr(ua); uwerr(ub)
        C = ADerrors.cov([ua, ub])
        push!(out, (L = L, beta = β, est = est, a = a[1] * "_" * a[2], b = b[1] * "_" * b[2], val_a = value(ua), err_a = ADerrors.err(ua),
                    val_b = value(ub), err_b = ADerrors.err(ub), diff = value(df), err = ADerrors.err(df), pull = value(df) / ADerrors.err(df),
                    corr = C[1, 2] / sqrt(C[1, 1] * C[2, 2])))
    end
    # average over the variants (leapfrog and OMF2, both walkers) with equal weights, for information
    for est in ("lagged", "walker")
        ks = [k for k in keys(vals) if k[3] == est && k[2] != "omf4"]
        length(ks) >= 2 || continue
        av = sum(vals[k] for k in ks) / length(ks); uwerr(av)
        push!(out, (L = L, beta = β, est = est, a = "mean", b = string(length(ks), " variants"), val_a = value(av), err_a = ADerrors.err(av),
                    val_b = NaN, err_b = NaN, diff = NaN, err = NaN, pull = NaN, corr = NaN))
    end
    return out
end

if length(ARGS) >= 1 && ARGS[1] == "--variant"
    serialize(ARGS[2], analyse_variant(ARGS[3]))
    exit(0)
elseif length(ARGS) >= 1 && ARGS[1] == "--headline"
    serialize(ARGS[2], analyse_headline(ARGS[3]))
    exit(0)
end

# ---------------------------------------------------------------- main process
datadir = ARGS[1]; outdir = ARGS[2]; prefix = ARGS[3]
root = normpath(joinpath(@__DIR__, "..", ".."))
function read_exact(path)
    exact = Dict{Tuple{Int,Float64},NamedTuple}(); L = 0
    for line in eachline(path)
        mm = match(r"^## Torus L = (\d+)", line)
        mm !== nothing && (L = parse(Int, mm[1]))
        if L > 0 && startswith(line, "| ") && isdigit(line[3])
            r = parse.(Float64, strip.(split(strip(line, ['|', ' ']), "|")))
            exact[(L, r[1])] = (plaq = r[2], dplaq = r[3])
        end
    end
    return exact
end
exact = read_exact(joinpath(root, "reference", "u1_exact.md"))

dirs = String[]
for pd in sort(filter(isdir, readdir(datadir; join = true))), vd in sort(filter(isdir, readdir(pd; join = true)))
    push!(dirs, vd)
end
isempty(dirs) && error("no variant directories in $datadir")
results = asyncmap(dirs; ntasks = 2) do dir
    tmp = tempname()
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --variant $tmp $dir`)
    r = deserialize(tmp); rm(tmp)
    r
end
rows0 = reduce(vcat, [r.rows for r in results]); ext0 = reduce(vcat, [r.ext for r in results]; init = NamedTuple[])
diag = reduce(vcat, [r.diag for r in results]); infos = [r.info for r in results]
exv(L, β, est) = est in ("plaq", "plaqT") ? exact[(L, β)].plaq : est in ("reslag", "reswalk") ? NaN : exact[(L, β)].dplaq

# cost per step (g1b_cost.csv)
cost = Dict{Tuple{Int,Float64,String,String},NamedTuple}()
costfile = joinpath(outdir, "g1b_cost.csv")
if isfile(costfile)
    lines = readlines(costfile); hdr = Symbol.(split(lines[1], ","))
    for l in lines[2:end]
        c = split(l, ",")
        cost[(parse(Int, c[1]), parse(Float64, c[2]), String(c[3]), String(c[4]))] =
            NamedTuple{Tuple(hdr[5:end])}(Tuple(parse.(Float64, c[5:end])))
    end
end
infod = Dict((i.L, i.beta, i.walker, i.integrator) => i for i in infos)
stdd = Dict((r.L, r.beta, r.walker, r.integrator) => r for r in rows0 if r.est == "standard")

# add exact value, pull, variance ratio and cost to a row with n steps per unit and horizon index j
function enrich(r, n)
    key = (r.L, r.beta, r.walker, r.integrator); inf = infod[key]; sd = stdd[key]
    ex = exv(r.L, r.beta, r.est)
    steps = r.j * n
    c = get(cost, key, nothing)
    side_t = c === nothing ? NaN : steps * c.tangent_us_per_step / 1e3 / c.gen_ms                       # tangent walker / generation
    side_w = c === nothing ? NaN : steps * inf.n_walkers * c.plain_us_per_step / 1e3 / c.gen_ms         # plain walkers / generation
    side = r.est == "walker" ? side_t + side_w : side_t
    vr = (sd.err / r.err)^2
    return merge(r, (exact = ex, pull = (r.val - ex) / r.err, var_ratio = vr, steps = steps,
                     nforce_tangent = steps * inf.nforce_per_step + 1, nforce_walkers = inf.n_walkers * (steps * inf.nforce_per_step + 1),
                     side_over_gen = side, side_ms = c === nothing ? NaN : side * c.gen_ms, merit = vr / (1 + side)))
end
rows = [r.q == 0 ? merge(r, (exact = exv(r.L, r.beta, r.est), pull = (r.val - exv(r.L, r.beta, r.est)) / r.err, var_ratio = 1.0, steps = 0,
                              nforce_tangent = 0, nforce_walkers = 0, side_over_gen = 0.0, side_ms = 0.0, merit = 1.0)) : enrich(r, r.n) for r in rows0]
# cost of a value at eps → 0: the side runs at all step sizes of that parameter
ext = map(ext0) do r
    key = (r.L, r.beta, r.walker, r.integrator); inf = infod[key]; sd = stdd[key]
    ex = exv(r.L, r.beta, r.est); c = get(cost, key, nothing)
    nsum = sum(inf.ns[q] for q in eachindex(inf.ps) if inf.ps[q] == r.p)
    side_t = c === nothing ? NaN : r.j * nsum * c.tangent_us_per_step / 1e3 / c.gen_ms
    side_w = c === nothing ? NaN : r.j * nsum * inf.n_walkers * c.plain_us_per_step / 1e3 / c.gen_ms
    side = r.est == "walker" ? side_t + side_w : side_t
    vr = (sd.err / r.err)^2
    merge(r, (exact = ex, pull = (r.val - ex) / r.err, pull2 = (r.val2 - ex) / r.err2, pull4 = (r.val4 - ex) / r.err4, pullc = (r.valc - ex) / r.errc,
              pull_quad = (r.quad - ex) / r.quad_err, var_ratio = vr, nforce_tangent = r.j * nsum * inf.nforce_per_step + r.neps,
              nforce_walkers = inf.n_walkers * (r.j * nsum * inf.nforce_per_step + r.neps), side_over_gen = side,
              side_ms = c === nothing ? NaN : side * c.gen_ms, gen_ms = c === nothing ? NaN : c.gen_ms, merit = vr / (1 + side)))
end
# differences between variants at eps → 0 (headline horizon), when there are step sizes to extrapolate
cross = NamedTuple[]
if !isempty(ext)
    for pd in sort(filter(isdir, readdir(datadir; join = true)))
        tmp = tempname()
        run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --headline $tmp $pd`)
        append!(cross, deserialize(tmp)); rm(tmp)
    end
end
# cost of one independent configuration (extra check 5a), if g1b_baseline.csv is there
base = Dict{Tuple{Int,Float64},NamedTuple}()
if isfile(joinpath(outdir, "g1b_baseline.csv"))
    lines = readlines(joinpath(outdir, "g1b_baseline.csv")); hdr = Symbol.(split(lines[1], ","))
    for l in lines[2:end]
        c = parse.(Float64, split(l, ","))
        base[(Int(c[1]), c[2])] = NamedTuple{Tuple(hdr[3:end])}(Tuple(c[3:end]))
    end
end

function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.6g", v)
    dg = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", dg, v, round(Int, e * 10.0^dg))
end
mkpath(outdir)
function write_csv(name, tab)
    isempty(tab) && return
    open(joinpath(outdir, name), "w") do io
        println(io, join(keys(tab[1]), ","))
        for r in tab
            println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x) for x in values(r)), ","))
        end
    end
end
skey(r) = (r.L, r.beta, r.walker, r.integrator, r.p, r.eps, r.est, r.j)
write_csv("g1b_$(prefix)_points.csv", sort(rows, by = skey))
write_csv("g1b_$(prefix)_extrap.csv", sort(ext, by = r -> (r.L, r.beta, r.walker, r.integrator, r.p, r.est, r.j)))
write_csv("g1b_$(prefix)_cross.csv", cross)
write_csv("g1b_$(prefix)_diag.csv", sort(diag, by = r -> (r.L, r.beta, r.walker, r.integrator, r.p, r.eps, r.j)))
include(joinpath(@__DIR__, "g1b_tables.jl"))          # markdown tables
write_tables(rows, ext, diag, infos, cross, base, exact, datadir, outdir, prefix)
