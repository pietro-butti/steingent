# G1 on HMC ensembles: analysis of the tangent side runs of g1h_run.jl.
#
# Run from the repository root:
#     julia --project=. src/est/g1h_analysis.jl results/G1/hmc/data/side results/G1/hmc
#
# The configurations Z_0 come from an exact HMC ensemble (B's program), so O(Z_0) is distributed with the
# exact weight. Per configuration and step size eps, one side run Z_0 → Z_T with ζ_0 = 0 (see `side_run!`).
# Estimators (V = L², g = O/V, O = Σ_x cos θ_P):
#   standard   (⟨O(Z_0)²⟩ - ⟨O(Z_0)⟩²)/V                           ensemble only, no step size
#   dropped    ⟨∇O(Z_T)·ζ_T⟩/V
#   lagged     dropped + (⟨O(Z_0) O(Z_T)⟩ - ⟨O(Z_0)⟩⟨O(Z_T)⟩)/V     Z_T of the tangent walker
#   walker     dropped + (⟨O(Z_0) W_T⟩ - ⟨O(Z_0)⟩⟨W_T⟩)/V           W_T = mean of O over N_w plain walkers from Z_0
# Errors: Γ-method (ADerrors.jl) on per-configuration series, every seed a separate ensemble ID.
# Step size: the same configurations are used for all step sizes, so the three values are correlated. The value
# at eps = 0 is a generalised least-squares linear fit with the 3×3 covariance matrix from ADerrors; its error
# is propagated by ADerrors (the fit coefficients are a fixed linear combination of the three values).
# The parabola through the three points is quoted as a check.
# One Julia process per (L, β) (`--point` mode): ADerrors keeps all data for the lifetime of the process.

using Lattice, ADerrors, Printf, Statistics, Serialization, LinearAlgebra

const SCALING_FRACTIONS = (64, 16, 4)
const J_HEAD_BETA_T = 1.0                     # headline horizon β T = 1, as in the first G1 run
const TREATMENTS = ("dropped", "lagged", "walker")

function safe_uwerr!(u, ids)                  # see g1_analysis.jl
    try
        uwerr(u); return 0
    catch
        uwerr(u, Dict{String,Vector{Float64}}(id => [1.0, -1.0, -1.0, -1.0] for id in ids)); return 1
    end
end

function primaries(reps, ids, n, ks, js, μ)
    R = length(reps)
    avg(f) = sum(uwreal(collect(Float64, f(o)), ids[r]) for (r, (_, o)) in enumerate(reps)) / R
    P = Dict{String,uwreal}()
    P["O0"]  = avg(o -> o["O0"][1:n] .- μ)
    P["O0s"] = avg(o -> (o["O0"][1:n] .- μ) .^ 2)
    for k in ks, j in js
        P["O_$(k)_$j"]  = avg(o -> o["O_$k"][1:n, j] .- μ)
        P["D_$(k)_$j"]  = avg(o -> o["D_$k"][1:n, j])
        P["OO_$(k)_$j"] = avg(o -> (o["O0"][1:n] .- μ) .* (o["O_$k"][1:n, j] .- μ))
        P["W_$(k)_$j"]  = avg(o -> o["W_$k"][1:n, j] .- μ)
        P["OW_$(k)_$j"] = avg(o -> (o["O0"][1:n] .- μ) .* (o["W_$k"][1:n, j] .- μ))
    end
    return P
end

function derived(P, ks, js, V, μ)
    q = Dict{String,uwreal}()
    q["plaq"] = (P["O0"] + μ) / V
    q["standard"] = (P["O0s"] - P["O0"] * P["O0"]) / V
    for k in ks, j in js
        d = P["D_$(k)_$j"] / V
        rl = (P["OO_$(k)_$j"] - P["O0"] * P["O_$(k)_$j"]) / V
        rw = (P["OW_$(k)_$j"] - P["O0"] * P["W_$(k)_$j"]) / V
        q["dropped_$(k)_$j"] = d; q["reslag_$(k)_$j"] = rl; q["reswalk_$(k)_$j"] = rw
        q["lagged_$(k)_$j"] = d + rl; q["walker_$(k)_$j"] = d + rw
    end
    return q
end

function plain(o, ks, js, V, μ)
    q = Dict{String,Float64}()
    O0 = o["O0"] .- μ
    q["plaq"] = (mean(O0) + μ) / V
    q["standard"] = (mean(O0 .^ 2) - mean(O0)^2) / V
    for k in ks, j in js
        O = o["O_$k"][:, j] .- μ; W = o["W_$k"][:, j] .- μ
        d = mean(o["D_$k"][:, j]) / V
        rl = (mean(O0 .* O) - mean(O0) * mean(O)) / V; rw = (mean(O0 .* W) - mean(O0) * mean(W)) / V
        q["dropped_$(k)_$j"] = d; q["reslag_$(k)_$j"] = rl; q["reswalk_$(k)_$j"] = rw
        q["lagged_$(k)_$j"] = d + rl; q["walker_$(k)_$j"] = d + rw
    end
    return q
end

# generalised least squares y = a + b eps with covariance C: coefficients of a and b as linear combinations of y
function gls_coefficients(epss, C)
    X = hcat(ones(length(epss)), epss)
    Wm = inv(Symmetric(C))
    M = inv(X' * Wm * X) * X' * Wm
    return M[1, :], M[2, :], Wm, X
end
lagrange0(x) = [prod(-x[k] / (x[i] - x[k]) for k in eachindex(x) if k != i) for i in eachindex(x)]

function analyse_point(dir)
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    reps = [load_ensemble(f) for f in files]
    sort!(reps, by = r -> r[1]["seed"])
    m = reps[1][1]
    L = m["L1"]; β = m["beta"]; V = L^2; J = m["n_hor"]; epss = Float64.(m["eps_list"]); ne = length(epss)
    nconf = m["n_conf"]; nw = m["n_walkers"]; R = length(reps)
    for (mm, _) in reps
        all(mm[k] == m[k] for k in ("L1", "beta", "eps_list", "n_hor", "t_stride", "n_conf", "n_walkers", "code_version", "shortcut")) ||
            error("replicas in $dir do not share the same parameters")
    end
    ks = 1:ne; js = 1:J
    T(j) = j * m["t_stride"]
    tag = "side_L$(L)_b$(β)"
    ids = [string(tag, "_s", mm["seed"]) for (mm, _) in reps]
    μ = mean(mean(o["O0"]) for (_, o) in reps)

    q = derived(primaries(reps, ids, nconf, ks, js, μ), ks, js, V, μ)
    pl = [plain(o, ks, js, V, μ) for (_, o) in reps]
    rows = NamedTuple[]
    for (name, u) in q
        uwerr(u)
        parts = split(name, "_")
        k = length(parts) == 3 ? parse(Int, parts[2]) : 0; j = length(parts) == 3 ? parse(Int, parts[3]) : 0
        sc = [p[name] for p in pl]
        push!(rows, (L = L, beta = β, est = String(parts[1]), eps = k == 0 ? 0.0 : epss[k], k = k, j = j, T = j == 0 ? 0.0 : T(j),
                     val = value(u), err = ADerrors.err(u), tau = mean(taui(u, id) for id in ids), err_scatter = std(sc) / sqrt(R)))
    end

    # --- eps → 0 with the correlations between the step sizes
    ext = NamedTuple[]; coef = Dict{Tuple{String,Int},Vector{Float64}}()
    for est in ("dropped", "reslag", "reswalk", "lagged", "walker"), j in js
        y = [q["$(est)_$(k)_$j"] for k in ks]
        C = ADerrors.cov(y)
        ca, cb, Wm, X = gls_coefficients(epss, C)
        a = sum(ca[k] * y[k] for k in ks); uwerr(a)
        b = sum(cb[k] * value(y[k]) for k in ks)
        r = value.(y) .- (value(a) .+ b .* epss)
        l = lagrange0(epss); qa = sum(l[k] * y[k] for k in ks); uwerr(qa)
        cr(a1, a2) = max(a1, a2) <= ne ? C[a1, a2] / sqrt(C[a1, a1] * C[a2, a2]) : NaN
        ρ = [cr(1, 2), cr(1, ne), cr(2, 3)]                              # (smallest, next), (smallest, largest), (2nd, 3rd)
        coef[(est, j)] = ca
        push!(ext, (L = L, beta = β, est = est, j = j, T = T(j), betaT = β * T(j), val = value(a), err = ADerrors.err(a), slope = b,
                    chi2 = r' * Wm * r, quad = value(qa), quad_err = ADerrors.err(qa), corr12 = ρ[1], corr13 = ρ[2], corr23 = ρ[3],
                    tau = mean(taui(a, id) for id in ids)))
    end

    # --- error against the number of configurations (headline horizon)
    jh = round(Int, J_HEAD_BETA_T / (β * m["t_stride"]))
    1 <= jh <= J && abs(β * T(jh) - J_HEAD_BETA_T) < 1e-9 || error("no horizon with β T = $J_HEAD_BETA_T in $dir")
    scal = NamedTuple[]
    function scal_rows!(qn, idn, n)
        fb = 0
        push_row(est, eps, u) = (fb = safe_uwerr!(u, idn); push!(scal, (L = L, beta = β, est = est, eps = eps, n_total = n * R, val = value(u), err = ADerrors.err(u), fallback = fb)))
        push_row("standard", 0.0, qn["standard"])
        for est in TREATMENTS
            for k in ks
                push_row(est, epss[k], qn["$(est)_$(k)_$jh"])
            end
            push_row(est * "_ext", 0.0, sum(coef[(est, jh)][k] * qn["$(est)_$(k)_$jh"] for k in ks))   # weights of the full analysis
        end
    end
    for frac in SCALING_FRACTIONS
        n = div(nconf, frac)
        idn = [string(tag, "_n", n, "_s", mm["seed"]) for (mm, _) in reps]
        scal_rows!(derived(primaries(reps, idn, n, ks, jh:jh, μ), ks, jh:jh, V, μ), idn, n)
    end
    scal_rows!(q, ids, nconf)

    # --- diagnostics of the tangent (pooled over replicas, plain statistics)
    diag = NamedTuple[]; tails = NamedTuple[]
    O0 = reduce(vcat, [o["O0"] .- μ for (_, o) in reps])
    for k in ks, j in js
        d  = reduce(vcat, [o["D_$k"][:, j] ./ V for (_, o) in reps])
        z2 = reduce(vcat, [o["Z2_$k"][:, j] for (_, o) in reps])
        Oj = reduce(vcat, [o["O_$k"][:, j] .- μ for (_, o) in reps]); Wj = reduce(vcat, [o["W_$k"][:, j] .- μ for (_, o) in reps])
        rl = (O0 .- mean(O0)) .* (Oj .- mean(Oj)) ./ V; rw = (O0 .- mean(O0)) .* (Wj .- mean(Wj)) ./ V
        a = sort(abs.(d))
        push!(diag, (L = L, beta = β, eps = epss[k], j = j, T = T(j), mean_z2 = mean(z2), median_z2 = median(z2),
                     var_dropped = var(d), var_lagged = var(d .+ rl), var_walker = var(d .+ rw),
                     kurt_dropped = mean((d .- mean(d)) .^ 4) / var(d)^2, max_abs_d = a[end], plaq_T = (mean(Oj) + μ) / V))
        if k == 1
            for x in exp10.(range(log10(max(a[div(end, 10)], 1e-12)), log10(a[end]), length = 60))
                push!(tails, (L = L, beta = β, eps = epss[k], j = j, T = T(j), x = x, ccdf = (length(a) - searchsortedfirst(a, x) + 1) / length(a)))
            end
        end
    end
    var_std = var(O0 .^ 2 ./ V .- mean(O0) .* 2 .* O0 ./ V)

    info = (L = L, beta = β, nrep = R, nconf = nconf, epss = epss, n_stride = Int.(m["n_stride_list"]), n_hor = J, n_walkers = nw, jh = jh,
            seeds = [mm["seed"] for (mm, _) in reps], code = m["code_version"], command = m["command"], ens_code = m["ensemble_code_version"],
            ens_n_skip = m["ensemble_n_skip"], seconds_side = sum(mm["seconds_side"] for (mm, _) in reps),
            seconds_load = sum(mm["seconds_load"] for (mm, _) in reps), var_std_single = var_std,
            ngrad_tangent = sum(mm["ngrad_tangent"] for (mm, _) in reps), ngrad_walkers = sum(mm["ngrad_walkers"] for (mm, _) in reps))
    return (rows = rows, ext = ext, scal = scal, diag = diag, tails = tails, info = info)
end

if length(ARGS) >= 1 && ARGS[1] == "--point"
    serialize(ARGS[2], analyse_point(ARGS[3]))
    exit(0)
end

# ---------------------------------------------------------------- main process
datadir = length(ARGS) >= 1 ? ARGS[1] : "results/G1/hmc/data/side"
outdir  = length(ARGS) >= 2 ? ARGS[2] : "results/G1/hmc"
root    = normpath(joinpath(@__DIR__, "..", ".."))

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

dirs = sort(filter(isdir, readdir(datadir; join = true)))
isempty(dirs) && error("no point directories in $datadir")
results = asyncmap(dirs; ntasks = 2) do dir
    tmp = tempname()
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --point $tmp $dir`)
    r = deserialize(tmp); rm(tmp)
    r
end
rows = reduce(vcat, [r.rows for r in results]); ext0 = reduce(vcat, [r.ext for r in results])
scal = reduce(vcat, [r.scal for r in results]); diag = reduce(vcat, [r.diag for r in results])
tails = reduce(vcat, [r.tails for r in results]); infos = [r.info for r in results]
points = [(i.L, i.beta) for i in infos]
exv(L, β, est) = est == "plaq" ? exact[(L, β)].plaq : est in ("reslag", "reswalk") ? NaN : exact[(L, β)].dplaq
ext = [merge(r, (exact = exv(r.L, r.beta, r.est), pull = (r.val - exv(r.L, r.beta, r.est)) / r.err,
                 pull_quad = (r.quad - exv(r.L, r.beta, r.est)) / r.quad_err)) for r in ext0]

function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.6g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end
mkpath(outdir)
function write_csv(name, tab)
    open(joinpath(outdir, name), "w") do io
        println(io, join(keys(tab[1]), ","))
        for r in tab
            println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x) for x in values(r)), ","))
        end
    end
end
write_csv("g1h_points.csv", sort(rows, by = r -> (r.L, r.beta, r.est, r.k, r.j)))
write_csv("g1h_extrap.csv", sort(ext, by = r -> (r.L, r.beta, r.est, r.j)))
write_csv("g1h_scaling.csv", sort(scal, by = r -> (r.L, r.beta, r.est, r.eps, r.n_total)))
write_csv("g1h_diag.csv", sort(diag, by = r -> (r.L, r.beta, r.eps, r.j)))
write_csv("g1h_tails.csv", sort(tails, by = r -> (r.L, r.beta, r.j, r.x)))

slopes = NamedTuple[]
for (L, β) in points, key in unique((r.est, r.eps) for r in scal if r.L == L && r.beta == β)
    s = sort(filter(r -> r.L == L && r.beta == β && (r.est, r.eps) == key, scal), by = r -> r.n_total)
    x = log.([r.n_total for r in s]); y = log.([r.err for r in s])
    push!(slopes, (L = L, beta = β, est = key[1], eps = key[2], slope = sum((x .- mean(x)) .* (y .- mean(y))) / sum((x .- mean(x)) .^ 2),
                   ratio = s[1].err / s[end].err))
end
write_csv("g1h_scaling_slopes.csv", slopes)

# --- variance per configuration and cost (needs g1h_cost.csv from g1h_cost.jl)
cost = Dict{Tuple{Int,Float64,Float64},NamedTuple}()
costfile = joinpath(outdir, "g1h_cost.csv")
if isfile(costfile)
    lines = readlines(costfile); hdr = Symbol.(split(lines[1], ","))
    for l in lines[2:end]
        r = NamedTuple{Tuple(hdr)}(Tuple(parse.(Float64, split(l, ","))))
        cost[(Int(r.L), r.beta, r.eps)] = r
    end
end
merit = NamedTuple[]
for inf in infos, est in ("lagged", "walker")
    L = inf.L; β = inf.beta
    std = only(filter(r -> r.L == L && r.beta == β && r.est == "standard", rows))
    walk = est == "walker"
    cst(eps) = haskey(cost, (L, β, eps)) ? cost[(L, β, eps)] : nothing
    e = only(filter(r -> r.L == L && r.beta == β && r.est == est && r.j == inf.jh, ext))
    cs = [cst(x) for x in inf.epss]
    side = any(isnothing, cs) ? NaN : sum(c.tangent_ms + (walk ? c.walkers_ms : 0.0) for c in cs)
    gen = any(isnothing, cs) ? NaN : cs[1].gen_ms
    push!(merit, (L = L, beta = β, est = est, steps = "eps → 0 (all three)", eps = 0.0, val = e.val, err = e.err, pull = e.pull,
                  var_ratio = (std.err / e.err)^2, side_over_gen = side / gen, merit = (std.err / e.err)^2 * gen / (gen + side)))
    for (k, eps) in enumerate(inf.epss)
        p = only(filter(r -> r.L == L && r.beta == β && r.est == est && r.j == inf.jh && r.k == k, rows))
        c = cst(eps)
        side = c === nothing ? NaN : c.tangent_ms + (walk ? c.walkers_ms : 0.0); gen = c === nothing ? NaN : c.gen_ms
        push!(merit, (L = L, beta = β, est = est, steps = "one step size", eps = eps, val = p.val, err = p.err,
                      pull = (p.val - exact[(L, β)].dplaq) / p.err, var_ratio = (std.err / p.err)^2, side_over_gen = side / gen,
                      merit = (std.err / p.err)^2 * gen / (gen + side)))
    end
end
write_csv("g1h_merit.csv", merit)

io = IOBuffer()
println(io, "# G1 on HMC ensembles: tangent estimator of d<plaquette>/dβ from side runs on stored configurations\n")
println(io, "Generated by `julia --project=. src/est/g1h_analysis.jl ", datadir, " ", outdir, "`. The configurations come from the exact HMC")
println(io, "ensembles of `ens_table.md` (B's program); the side runs are Langevin without accept/reject (`g1h_run.jl`). Exact values:")
println(io, "`reference/u1_exact.md`, torus table for the same L. Errors: Γ-method (ADerrors.jl) on per-configuration series, every seed a")
println(io, "separate ensemble ID. The same configurations are used for all step sizes; `value` at eps → 0 is a generalised least-squares")
println(io, "linear fit with the covariance of the three step sizes (1 degree of freedom); `quadratic` is the parabola through the three")
println(io, "points. pull = (value - exact)/error.\n")
println(io, "## Side runs\n")
println(io, "| L | beta | seeds x configurations | step sizes | Langevin steps per side run | horizons T | N_w | code | core seconds of the side runs | core seconds reading files |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for i in infos
    @printf(io, "| %d | %g | %d x %d (seeds %d-%d) | %s | %s | %g to %g | %d | %s | %s | %.0f |\n", i.L, i.beta, i.nrep, i.nconf, minimum(i.seeds), maximum(i.seeds),
            join((@sprintf("%g", x) for x in i.epss), ", "), join(i.n_stride .* i.n_hor, ", "), i.n_stride[1] * i.epss[1], i.n_stride[1] * i.n_hor * i.epss[1],
            i.n_walkers, i.code, join((@sprintf("%.0f", x) for x in i.seconds_side), ", "), i.seconds_load)
end
println(io, "\nCommands: `results/G1/hmc/run_side.sh`; the full command, the seeds of the side runs and the ensemble file are stored in every file.\n")

println(io, "## Headline horizon β T = ", J_HEAD_BETA_T, ": d<plaquette>/dβ against the exact torus value\n")
println(io, "| L | beta | estimator | values at the three step sizes (smallest first) | eps → 0 | chi2 | exact | pull | quadratic | pull (quadratic) |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for inf in infos
    L = inf.L; β = inf.beta
    s = only(filter(r -> r.L == L && r.beta == β && r.est == "standard", rows))
    @printf(io, "| %d | %g | standard (ensemble only) | - | %s | - | %.10g | %+.2f | - | - |\n", L, β, fmt(s.val, s.err), exact[(L, β)].dplaq, (s.val - exact[(L, β)].dplaq) / s.err)
    for est in TREATMENTS
        e = only(filter(r -> r.L == L && r.beta == β && r.est == est && r.j == inf.jh, ext))
        p = sort(filter(r -> r.L == L && r.beta == β && r.est == est && r.j == inf.jh, rows), by = r -> r.k)
        @printf(io, "| %d | %g | %s | %s | %s | %.2f | %.10g | %+.2f | %s | %+.2f |\n", L, β, est, join((fmt(r.val, r.err) for r in p), ", "), fmt(e.val, e.err),
                e.chi2, e.exact, e.pull, fmt(e.quad, e.quad_err), e.pull_quad)
    end
end
for est in ("lagged", "walker")
    s = [only(filter(r -> r.L == i.L && r.beta == i.beta && r.est == est && r.j == i.jh, ext)) for i in infos]
    @printf(io, "\n- %s: chi2 against exact = %.1f for %d points, largest |pull| = %.2f", est, sum(r.pull^2 for r in s), length(s), maximum(abs(r.pull) for r in s))
end
std_rows = [only(filter(r -> r.L == i.L && r.beta == i.beta && r.est == "standard", rows)) for i in infos]
@printf(io, "\n- standard: chi2 against exact = %.1f for %d points, largest |pull| = %.2f", sum(((r.val - exact[(r.L, r.beta)].dplaq) / r.err)^2 for r in std_rows), length(std_rows),
        maximum(abs((r.val - exact[(r.L, r.beta)].dplaq) / r.err) for r in std_rows))
plaq_rows = [only(filter(r -> r.L == i.L && r.beta == i.beta && r.est == "plaq", rows)) for i in infos]
println(io, "\n- plaquette of the ensembles: ", join((@sprintf("%s (exact %.6f, pull %+.2f)", fmt(r.val, r.err), exact[(r.L, r.beta)].plaq, (r.val - exact[(r.L, r.beta)].plaq) / r.err) for r in plaq_rows), "; "), "\n")

println(io, "## All horizons, eps → 0\n")
println(io, "| L | beta | β T | T | dropped | pull | residual, lagged | lagged | pull | walker | pull |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
for inf in infos, j in 1:inf.n_hor
    g(est) = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == est && r.j == j, ext))
    d = g("dropped"); l = g("lagged"); w = g("walker"); rl = g("reslag")
    @printf(io, "| %d | %g | %g | %g | %s | %+.1f | %s | %s | %+.2f | %s | %+.2f |\n", inf.L, inf.beta, d.betaT, d.T, fmt(d.val, d.err), d.pull, fmt(rl.val, rl.err),
            fmt(l.val, l.err), l.pull, fmt(w.val, w.err), w.pull)
end
for est in ("lagged", "walker")
    s = filter(r -> r.est == est, ext)
    @printf(io, "\n- %s, all horizons: chi2 against exact = %.1f for %d values (horizons of one point are correlated), |pull| > 2 in %d of %d; mean chi2 of the fits %.2f",
            est, sum(r.pull^2 for r in s), length(s), count(r -> abs(r.pull) > 2, s), length(s), mean(r.chi2 for r in s))
end
println(io, "\n")

println(io, "## Step-size dependence at the headline horizon\n")
println(io, "Deviation from exact of the value at each single step size, in units of its own error, and the correlation of the values")
println(io, "at the smallest and largest step size (they share the configurations).\n")
println(io, "| L | beta | estimator | pull at the three step sizes (smallest first) | slope of the fit × largest eps / exact | correlation (smallest, largest) |")
println(io, "|---|---|---|---|---|---|")
for inf in infos, est in TREATMENTS
    e = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == est && r.j == inf.jh, ext))
    p = sort(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == est && r.j == inf.jh, rows), by = r -> r.k)
    @printf(io, "| %d | %g | %s | %s | %+.4f | %.2f |\n", inf.L, inf.beta, est, join((@sprintf("%+.2f", (r.val - e.exact) / r.err) for r in p), ", "),
            e.slope * inf.epss[end] / e.exact, e.corr13)
end

println(io, "\n## Error against the number of configurations N (headline horizon)\n")
println(io, "Errors from the first N/64, N/16, N/4, N configurations of every seed; `slope` of log(error) against log(N) (expected -0.5);")
println(io, "`ratio` = error(N/64)/error(N) (expected 8). `_ext` is the value at eps → 0 (fit weights of the full analysis).\n")
println(io, "| L | beta | estimator | eps | error at N/64 | N/16 | N/4 | N | slope | ratio |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for sl in sort(filter(r -> r.eps == 0.0, slopes), by = r -> (r.L, r.beta, r.est))
    s = sort(filter(r -> r.L == sl.L && r.beta == sl.beta && r.est == sl.est && r.eps == sl.eps, scal), by = r -> r.n_total)
    @printf(io, "| %d | %g | %s | %s | %s | %.3f | %.2f |\n", sl.L, sl.beta, sl.est, sl.est == "standard" ? "-" : "→ 0", join((@sprintf("%.5f", r.err) for r in s), " | "), sl.slope, sl.ratio)
end
@printf(io, "\nAll %d (point, estimator, step size) combinations: slope = %.3f ± %.3f (mean ± standard deviation), range %.3f to %.3f.\n", length(slopes),
        mean(r.slope for r in slopes), std([r.slope for r in slopes]), minimum(r.slope for r in slopes), maximum(r.slope for r in slopes))
@printf(io, "Automatic window failed (window then fixed to tau_int = 0.5) in %d of %d analyses.\n\n", sum(r.fallback for r in scal), length(scal))

println(io, "## Γ-method error against the scatter of the seed means (headline horizon, smallest step size)\n")
println(io, "| L | beta | estimator | value | Γ-method error | scatter of the seeds / sqrt(R) | tau_int (configurations) |")
println(io, "|---|---|---|---|---|---|---|")
for inf in infos, est in ("standard", TREATMENTS...)
    r = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == est && (est == "standard" || (r.j == inf.jh && r.k == 1)), rows))
    @printf(io, "| %d | %g | %s | %.5f | %.5f | %.5f | %.2f |\n", inf.L, inf.beta, est, r.val, r.err, r.err_scatter, r.tau)
end
allr = filter(r -> r.est in ("standard", TREATMENTS...), rows)
@printf(io, "\nAll horizons and step sizes: mean (scatter/Γ)² = %s.\n\n", join((@sprintf("%.2f (%s)", mean((r.err_scatter / r.err)^2 for r in allr if r.est == e), e) for e in ("standard", TREATMENTS...)), ", "))

println(io, "## Variance per configuration and cost (headline horizon)\n")
println(io, "`variance ratio` = (error of the standard estimator / error of the tangent estimator)² on the same configurations: the gain at a fixed")
println(io, "ensemble. `side/generation` = time of the side runs per configuration / time to generate one configuration (`g1h_cost.md`; the walker")
println(io, "average includes its N_w walkers; eps → 0 sums the three step sizes). `merit` = variance ratio × generation/(generation + side runs):")
println(io, "above 1 the side runs pay off against generating more configurations. A single step size has a step-size bias (pull column).\n")
println(io, "| L | beta | estimator | step size | value | pull | variance ratio | side/generation | merit |")
println(io, "|---|---|---|---|---|---|---|---|---|")
for r in merit
    @printf(io, "| %d | %g | %s | %s | %s | %+.2f | %.2f | %.0f | %.4f |\n", r.L, r.beta, r.est, r.eps == 0 ? r.steps : @sprintf("%g", r.eps), fmt(r.val, r.err), r.pull,
            r.var_ratio, r.side_over_gen, r.merit)
end

println(io, "\n## Variance ratio against the horizon\n")
println(io, "(error of the standard estimator / error of the tangent estimator)² on the same configurations, for the value at eps → 0 and")
println(io, "for the largest step size alone (which has a step-size bias).\n")
println(io, "| L | beta | β T | lagged, eps → 0 | walker, eps → 0 | lagged, largest eps | walker, largest eps |")
println(io, "|---|---|---|---|---|---|---|")
vratio = NamedTuple[]
for inf in infos, j in 1:inf.n_hor
    sd = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == "standard", rows))
    e(est) = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == est && r.j == j, ext))
    c(est) = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.est == est && r.j == j && r.k == length(inf.epss), rows))
    v = (L = inf.L, beta = inf.beta, j = j, betaT = e("lagged").betaT, lagged_ext = (sd.err / e("lagged").err)^2, walker_ext = (sd.err / e("walker").err)^2,
         lagged_coarse = (sd.err / c("lagged").err)^2, walker_coarse = (sd.err / c("walker").err)^2)
    push!(vratio, v)
    @printf(io, "| %d | %g | %g | %.2f | %.2f | %.2f | %.2f |\n", v.L, v.beta, v.betaT, v.lagged_ext, v.walker_ext, v.lagged_coarse, v.walker_coarse)
end
write_csv("g1h_variance_ratio.csv", vratio)

println(io, "\n## Tangent diagnostics against the horizon (smallest step size, pooled over seeds)\n")
println(io, "Variances of one configuration's contribution (plain), second moment and median of |ζ_T|², kurtosis and largest value of ∇g·ζ_T,")
println(io, "and the plaquette of the side walker at time T (exact dynamics would keep it at the ensemble value).\n")
println(io, "| L | beta | T | <|ζ|²> | median |ζ|² | Var dropped | Var lagged | Var walker | Var standard | kurtosis of ∇g·ζ | max |∇g·ζ| | plaquette at T |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|")
for inf in infos
    for r in sort(filter(r -> r.L == inf.L && r.beta == inf.beta && r.eps == inf.epss[1], diag), by = r -> r.j)
        @printf(io, "| %d | %g | %g | %.3g | %.3g | %.4g | %.4g | %.4g | %.4g | %.1f | %.3g | %.5f |\n", inf.L, inf.beta, r.T, r.mean_z2, r.median_z2, r.var_dropped,
                r.var_lagged, r.var_walker, inf.var_std_single, r.kurt_dropped, r.max_abs_d, r.plaq_T)
    end
end
write(joinpath(outdir, "g1h_table.md"), String(take!(io)))
println("wrote ", joinpath(outdir, "g1h_table.md"), " and g1h_*.csv")
