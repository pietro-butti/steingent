# G1 analysis: estimators of d<plaquette>/dβ on 2D U(1) from the Langevin chains of g1_run.jl,
# step-size extrapolation, comparison with the exact torus values of reference/u1_exact.md.
#
# Run from the repository root:
#     julia --project=. src/est/g1_analysis.jl results/G1/data results/G1
#
# Estimators (V = L², g = O/V mean plaquette, O = Σ_x cos θ_P, per segment: Z_0 → Z_T with ζ_0 = 0):
#   standard   (⟨O²⟩ - ⟨O⟩²)/V                                     all measurements of the main chain
#   dropped    ⟨∇O(Z_T)·ζ_T⟩/V                                      tangent term only
#   lagged     dropped + (⟨O(Z_0) O(Z_T)⟩ - ⟨O(Z_0)⟩⟨O(Z_T)⟩)/V     residual as lagged product on the main chain
#   walker     dropped + (⟨O(Z_0) W_T⟩ - ⟨O(Z_0)⟩⟨W_T⟩)/V           W_T = average of O over N_w side walkers
#                                                                  started at Z_0 with independent noise
# Errors: Γ-method (ADerrors.jl) on the per-segment series; every replica (seed) is a separate
# ensemble ID; derived quantities are functions of the replica-averaged primary means.
# Step size: weighted linear fit in eps of the three independent points (headline), and the exact
# quadratic through the three points (check of the fit ansatz).
#
# ADerrors keeps all primary data for the lifetime of the process, so every (L, β, eps) point is
# analysed in its own Julia process (`--point` mode), as in B's u1_g0_analysis.jl.

using Lattice, ADerrors, Printf, Statistics, Serialization

const SCALING_FRACTIONS = (64, 16, 4, 1)      # error scaling: first N/64, N/16, N/4, N segments of every replica
const J_HEAD_BETA_T = 1.0                     # headline horizon β T = 1 (fixed before the production runs)

# ---------------------------------------------------------------- one (L, β, eps) point

# replica-averaged primary means for the first n segments of every replica
function primaries(reps, ids, n, js, μ)
    R = length(reps)
    avg(f) = sum(uwreal(collect(Float64, f(o)), ids[r]) for (r, (_, o)) in enumerate(reps)) / R
    P = Dict{String,uwreal}()
    P["o1"] = avg(o -> vec(mean(o["O"][1:n, :] .- μ, dims = 2)))
    P["o2"] = avg(o -> vec(mean((o["O"][1:n, :] .- μ) .^ 2, dims = 2)))
    P["O0"] = avg(o -> o["O0"][1:n] .- μ)
    for j in js
        P["O$j"]  = avg(o -> o["O"][1:n, j] .- μ)
        P["D$j"]  = avg(o -> o["D"][1:n, j])
        P["OO$j"] = avg(o -> (o["O0"][1:n] .- μ) .* (o["O"][1:n, j] .- μ))
        P["W$j"]  = avg(o -> o["W"][1:n, j] .- μ)
        P["OW$j"] = avg(o -> (o["O0"][1:n] .- μ) .* (o["W"][1:n, j] .- μ))
    end
    return P
end

function derived(P, js, V, μ)
    q = Dict{String,uwreal}()
    q["plaq"] = (P["o1"] + μ) / V
    q["standard"] = (P["o2"] - P["o1"] * P["o1"]) / V
    for j in js
        q["dropped_$j"] = P["D$j"] / V
        q["reslag_$j"]  = (P["OO$j"] - P["O0"] * P["O$j"]) / V
        q["reswalk_$j"] = (P["OW$j"] - P["O0"] * P["W$j"]) / V
        q["lagged_$j"]  = q["dropped_$j"] + q["reslag_$j"]
        q["walker_$j"]  = q["dropped_$j"] + q["reswalk_$j"]
    end
    return q
end

# the same quantities for one replica from plain means (used only for the scatter of the replicas)
function plain(o, js, V, μ)
    q = Dict{String,Float64}()
    O = o["O"] .- μ; O0 = o["O0"] .- μ; W = o["W"] .- μ; D = o["D"]
    q["plaq"] = (mean(O) + μ) / V
    q["standard"] = (mean(O .^ 2) - mean(O)^2) / V
    for j in js
        q["dropped_$j"] = mean(D[:, j]) / V
        q["reslag_$j"]  = (mean(O0 .* O[:, j]) - mean(O0) * mean(O[:, j])) / V
        q["reswalk_$j"] = (mean(O0 .* W[:, j]) - mean(O0) * mean(W[:, j])) / V
        q["lagged_$j"]  = q["dropped_$j"] + q["reslag_$j"]
        q["walker_$j"]  = q["dropped_$j"] + q["reswalk_$j"]
    end
    return q
end

# Γ-method error with the automatic window. For very short series (only in the error-scaling study) the
# automatic window can give a negative tau_int for some replica and ADerrors then throws: in that case the
# window is fixed to the uncorrelated value (tau_int = 0.5) for all replicas, and the fallback is counted.
function safe_uwerr!(u, ids)
    try
        uwerr(u)
        return 0
    catch
        uwerr(u, Dict{String,Vector{Float64}}(id => [1.0, -1.0, -1.0, -1.0] for id in ids))
        return 1
    end
end

function analyse_point(dir)
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    reps = [load_ensemble(f) for f in files]
    sort!(reps, by = r -> r[1]["seed"])
    m = reps[1][1]
    L = m["L1"]; β = m["beta"]; ε = m["eps"]; V = L^2; J = m["n_hor"]; ns = m["n_stride"]; nseg = m["n_seg"]; nw = m["n_walkers"]
    for (mm, _) in reps
        all(mm[k] == m[k] for k in ("L1", "beta", "eps", "n_hor", "n_stride", "n_seg", "n_walkers", "code_version", "shortcut")) ||
            error("replicas in $dir do not share the same parameters")
    end
    R = length(reps); js = 1:J
    tag = "L$(L)_b$(β)_e$(ε)"
    μ = mean(mean(o["O"]) for (_, o) in reps)                 # constant shift of O (covariances do not depend on it)
    T(j) = j * ns * ε

    # --- full statistics, all horizons
    ids = [string(tag, "_s", mm["seed"]) for (mm, _) in reps]
    q = derived(primaries(reps, ids, nseg, js, μ), js, V, μ)
    pl = [plain(o, js, V, μ) for (_, o) in reps]
    rows = NamedTuple[]
    for (name, u) in q
        uwerr(u)
        τ = mean(taui(u, id) for id in ids)
        sc = [p[name] for p in pl]
        parts = split(name, "_"); j = length(parts) == 2 ? parse(Int, parts[2]) : 0
        push!(rows, (L = L, beta = β, eps = ε, est = String(parts[1]), j = j, T = j == 0 ? 0.0 : T(j),
                     val = value(u), err = ADerrors.err(u), tau = τ, err_scatter = std(sc) / sqrt(R)))
    end

    # --- error against the number of segments (headline horizon only)
    jh = round(Int, J_HEAD_BETA_T / (β * ns * ε))
    1 <= jh <= J && abs(β * T(jh) - J_HEAD_BETA_T) < 1e-9 || error("no horizon with β T = $J_HEAD_BETA_T in $dir")
    scal = NamedTuple[]
    for frac in SCALING_FRACTIONS
        frac == 1 && continue
        n = div(nseg, frac)
        idn = [string(tag, "_n", n, "_s", mm["seed"]) for (mm, _) in reps]
        qn = derived(primaries(reps, idn, n, jh:jh, μ), jh:jh, V, μ)
        for name in ("standard", "dropped_$jh", "lagged_$jh", "walker_$jh")
            u = qn[name]; fb = safe_uwerr!(u, idn)
            push!(scal, (L = L, beta = β, eps = ε, est = String(split(name, "_")[1]), n_total = n * R, val = value(u), err = ADerrors.err(u), fallback = fb))
        end
    end
    for name in ("standard", "dropped_$jh", "lagged_$jh", "walker_$jh")
        r = only(filter(r -> r.est == split(name, "_")[1] && (r.j == jh || r.j == 0), rows))
        push!(scal, (L = L, beta = β, eps = ε, est = r.est, n_total = nseg * R, val = r.val, err = r.err, fallback = 0))
    end

    # --- diagnostics of the tangent (pooled over replicas, plain statistics)
    diag = NamedTuple[]; tails = NamedTuple[]
    for j in js
        d  = reduce(vcat, [o["D"][:, j] ./ V for (_, o) in reps])
        z2 = reduce(vcat, [o["Z2"][:, j] for (_, o) in reps])
        O0 = reduce(vcat, [o["O0"] .- μ for (_, o) in reps]); Oj = reduce(vcat, [o["O"][:, j] .- μ for (_, o) in reps])
        Wj = reduce(vcat, [o["W"][:, j] .- μ for (_, o) in reps])
        rl = (O0 .- mean(O0)) .* (Oj .- mean(Oj)) ./ V
        rw = (O0 .- mean(O0)) .* (Wj .- mean(Wj)) ./ V
        a = sort(abs.(d))
        push!(diag, (L = L, beta = β, eps = ε, j = j, T = T(j), mean_z2 = mean(z2), median_z2 = median(z2),
                     var_dropped = var(d), var_lagged = var(d .+ rl), var_walker = var(d .+ rw),
                     kurt_dropped = mean((d .- mean(d)) .^ 4) / var(d)^2, max_abs_d = a[end],
                     q50 = a[div(end, 2)], q99 = a[ceil(Int, 0.99 * end)], q9999 = a[ceil(Int, 0.9999 * end)]))
        # complementary distribution of |∇g·ζ_T| at 60 log-spaced thresholds
        for x in exp10.(range(log10(max(a[div(end, 10)], 1e-12)), log10(a[end]), length = 60))
            push!(tails, (L = L, beta = β, eps = ε, j = j, T = T(j), x = x, ccdf = (length(a) - searchsortedfirst(a, x) + 1) / length(a)))
        end
    end
    Oall = reduce(vcat, [vec(o["O"]) .- μ for (_, o) in reps])
    var_std = var(Oall .^ 2 ./ V .- mean(Oall) .* 2 .* Oall ./ V)     # single-measurement variance of the standard estimator (linearised)

    info = (L = L, beta = β, eps = ε, nrep = R, nseg = nseg, n_stride = ns, n_hor = J, n_walkers = nw, jh = jh,
            seeds = [mm["seed"] for (mm, _) in reps], code = m["code_version"], command = m["command"],
            seconds = sum(mm["seconds"] for (mm, _) in reps), n_therm = m["n_therm"], var_std_single = var_std,
            ngrad_main = sum(mm["ngrad_main"] for (mm, _) in reps), nhvp_main = sum(mm["nhvp_main"] for (mm, _) in reps),
            ngsrc_main = sum(mm["ngsrc_main"] for (mm, _) in reps), ngrad_walkers = sum(mm["ngrad_walkers"] for (mm, _) in reps))
    return (rows = rows, scal = scal, diag = diag, tails = tails, info = info)
end

if length(ARGS) >= 1 && ARGS[1] == "--point"
    serialize(ARGS[2], analyse_point(ARGS[3]))
    exit(0)
end

# ---------------------------------------------------------------- main process

datadir = length(ARGS) >= 1 ? ARGS[1] : "results/G1/data"
outdir  = length(ARGS) >= 2 ? ARGS[2] : "results/G1"
root    = normpath(joinpath(@__DIR__, "..", ".."))

function read_exact(path)
    exact = Dict{Tuple{Int,Float64},NamedTuple}(); L = 0
    for line in eachline(path)
        m = match(r"^## Torus L = (\d+)", line)
        m !== nothing && (L = parse(Int, m[1]))
        if L > 0 && startswith(line, "| ") && isdigit(line[3])
            r = parse.(Float64, strip.(split(strip(line, ['|', ' ']), "|")))
            exact[(L, r[1])] = (plaq = r[2], dplaq = r[3])
        end
    end
    return exact
end
exact = read_exact(joinpath(root, "reference", "u1_exact.md"))

# B's plaquette (G0 table, HMC + instanton update, estimator from `action`), as printed there
function read_b(path)
    b = Dict{Tuple{Int,Float64},String}()
    for line in eachline(path)
        c = strip.(split(strip(line, ['|', ' ']), "|"))
        length(c) >= 5 && c[3] == "hmc+instanton" && c[4] == "plaq (action)" && (b[(parse(Int, c[1]), parse(Float64, c[2]))] = c[5])
    end
    return b
end
bplaq = read_b(joinpath(root, "src", "mc", "g0", "g0_table.md"))

dirs = sort(filter(isdir, readdir(datadir; join = true)))
isempty(dirs) && error("no point directories in $datadir")
results = asyncmap(dirs; ntasks = 3) do dir
    tmp = tempname()
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --point $tmp $dir`)
    r = deserialize(tmp); rm(tmp)
    r
end
rows  = reduce(vcat, [r.rows for r in results]);  scal  = reduce(vcat, [r.scal for r in results])
diag  = reduce(vcat, [r.diag for r in results]);  tails = reduce(vcat, [r.tails for r in results])
infos = [r.info for r in results]

function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.6g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end

# weighted linear fit y = a + b x of independent points; returns a, σ_a, χ², and the exact quadratic
# through three points (value at 0 and its error)
function extrapolate(x, y, e)
    w = 1 ./ e .^ 2
    S = sum(w); Sx = sum(w .* x); Sxx = sum(w .* x .^ 2); Sy = sum(w .* y); Sxy = sum(w .* x .* y)
    Δ = S * Sxx - Sx^2
    a = (Sxx * Sy - Sx * Sxy) / Δ; b = (S * Sxy - Sx * Sy) / Δ
    χ2 = sum(w .* (y .- a .- b .* x) .^ 2)
    qa = NaN; qe = NaN
    if length(x) == 3
        l = [prod(-x[k] / (x[i] - x[k]) for k in 1:3 if k != i) for i in 1:3]      # Lagrange weights at x = 0
        qa = sum(l .* y); qe = sqrt(sum((l .* e) .^ 2))
    end
    return (a = a, ea = sqrt(Sxx / Δ), b = b, eb = sqrt(S / Δ), chi2 = χ2, qa = qa, qe = qe)
end

points = sort(unique((r.L, r.beta) for r in rows))
ext = NamedTuple[]
for (L, β) in points, est in ("plaq", "standard", "dropped", "reslag", "reswalk", "lagged", "walker")
    sel = filter(r -> r.L == L && r.beta == β && r.est == est, rows)
    for βT in sort(unique(round(r.beta * r.T, digits = 9) for r in sel))
        s = sort(filter(r -> abs(r.beta * r.T - βT) < 1e-9, sel), by = r -> r.eps)
        f = extrapolate([r.eps for r in s], [r.val for r in s], [r.err for r in s])
        ex = est == "plaq" ? exact[(L, β)].plaq : est in ("reslag", "reswalk") ? NaN : exact[(L, β)].dplaq
        push!(ext, (L = L, beta = β, est = est, betaT = βT, T = βT / β, neps = length(s), val = f.a, err = f.ea, slope = f.b,
                    chi2 = f.chi2, quad = f.qa, quad_err = f.qe, exact = ex, pull = (f.a - ex) / f.ea, pull_quad = (f.qa - ex) / f.qe))
    end
end

# ---------------------------------------------------------------- output
mkpath(outdir)
function write_csv(name, tab)
    open(joinpath(outdir, name), "w") do io
        ks = keys(tab[1])
        println(io, join(ks, ","))
        for r in tab
            println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x) for x in values(r)), ","))
        end
    end
end
write_csv("g1_points.csv", sort(rows, by = r -> (r.L, r.beta, r.eps, r.est, r.j)))
write_csv("g1_extrap.csv", ext)
write_csv("g1_scaling.csv", sort(scal, by = r -> (r.L, r.beta, r.eps, r.est, r.n_total)))
write_csv("g1_diag.csv", sort(diag, by = r -> (r.L, r.beta, r.eps, r.j)))
write_csv("g1_tails.csv", sort(tails, by = r -> (r.L, r.beta, r.eps, r.j, r.x)))

# error scaling: slope of log(err) against log(N) for every (point, eps, estimator)
slopes = NamedTuple[]
for inf in infos, est in ("standard", "dropped", "lagged", "walker")
    s = sort(filter(r -> r.L == inf.L && r.beta == inf.beta && r.eps == inf.eps && r.est == est, scal), by = r -> r.n_total)
    x = log.([r.n_total for r in s]); y = log.([r.err for r in s])
    b = sum((x .- mean(x)) .* (y .- mean(y))) / sum((x .- mean(x)) .^ 2)
    push!(slopes, (L = inf.L, beta = inf.beta, eps = inf.eps, est = est, slope = b,
                   ratio = s[1].err / s[end].err, expected = sqrt(s[end].n_total / s[1].n_total)))
end
write_csv("g1_scaling_slopes.csv", slopes)

io = IOBuffer()
println(io, "# G1: tangent estimator of d<plaquette>/dβ on 2D U(1), Langevin dynamics\n")
println(io, "Generated by `julia --project=. src/est/g1_analysis.jl ", datadir, " ", outdir, "` from the ensembles in `", datadir, "`.")
println(io, "Exact values: `reference/u1_exact.md`, torus table for the same L (column du/dbeta). Errors: Γ-method (ADerrors.jl) on")
println(io, "per-segment series, each seed a separate ensemble ID. `value` is the weighted linear extrapolation eps → 0 of the three")
println(io, "step sizes (1 degree of freedom, chi2 given); `quadratic` is the parabola through the three points (no degree of freedom).")
println(io, "pull = (value - exact)/error. Horizon T in Langevin time; the tangent is reset to 0 at the start of each segment.\n")

println(io, "## Runs\n")
println(io, "| L | beta | eps | replicas x segments | steps per segment | horizons T | N_w | code | seeds | core seconds |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for inf in sort(infos, by = i -> (i.L, i.beta, i.eps))
    @printf(io, "| %d | %g | %g | %d x %d | %d | %g to %g (step %g) | %d | %s | %d-%d | %.0f |\n", inf.L, inf.beta, inf.eps, inf.nrep, inf.nseg,
            inf.n_stride * inf.n_hor, inf.n_stride * inf.eps, inf.n_stride * inf.n_hor * inf.eps, inf.n_stride * inf.eps, inf.n_walkers,
            inf.code, minimum(inf.seeds), maximum(inf.seeds), inf.seconds)
end
println(io, "\nCommands: `results/G1/run_g1.sh` (one `g1_run.jl` call per row; the full command is stored in every ensemble file).\n")

println(io, "## Cross-check: plaquette of the Langevin chain (tangent off = tangent on, bit for bit) against exact and against B\n")
println(io, "| L | beta | plaquette at the three eps (smallest first) | linear eps → 0 | chi2 | quadratic | exact (torus) | pull (linear) | pull (quadratic) | B (HMC, G0) |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for (L, β) in points
    s = sort(filter(r -> r.L == L && r.beta == β && r.est == "plaq", rows), by = r -> r.eps)
    e = only(filter(r -> r.L == L && r.beta == β && r.est == "plaq", ext))
    @printf(io, "| %d | %g | %s | %s | %.2f | %s | %.10g | %+.2f | %+.2f | %s |\n", L, β, join((fmt(r.val, r.err) for r in s), ", "),
            fmt(e.val, e.err), e.chi2, fmt(e.quad, e.quad_err), e.exact, e.pull, e.pull_quad, get(bplaq, (L, β), "-"))
end

println(io, "\n## d<plaquette>/dβ extrapolated to eps → 0, headline horizon β T = ", J_HEAD_BETA_T, "\n")
println(io, "| L | beta | T | estimator | value (linear) | chi2 | exact | pull | quadratic | pull (quadratic) |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for (L, β) in points
    e = only(filter(r -> r.L == L && r.beta == β && r.est == "standard", ext))
    @printf(io, "| %d | %g | - | standard | %s | %.2f | %.10g | %+.2f | %s | %+.2f |\n", L, β, fmt(e.val, e.err), e.chi2, e.exact, e.pull, fmt(e.quad, e.quad_err), e.pull_quad)
    for est in ("dropped", "lagged", "walker")
        e = only(filter(r -> r.L == L && r.beta == β && r.est == est && abs(r.betaT - J_HEAD_BETA_T) < 1e-9, ext))
        @printf(io, "| %d | %g | %g | %s | %s | %.2f | %.10g | %+.2f | %s | %+.2f |\n", L, β, e.T, est, fmt(e.val, e.err), e.chi2, e.exact, e.pull, fmt(e.quad, e.quad_err), e.pull_quad)
    end
end
for est in ("standard", "lagged", "walker")
    s = filter(r -> r.est == est && (est == "standard" || abs(r.betaT - J_HEAD_BETA_T) < 1e-9), ext)
    @printf(io, "\n- %s: chi2 against exact = %.1f for %d points, largest |pull| = %.2f", est, sum(r.pull^2 for r in s), length(s), maximum(abs(r.pull) for r in s))
end
println(io, "\n")

println(io, "## All horizons, eps → 0 (linear): value and pull against exact\n")
println(io, "The \"dropped\" column is the tangent term alone; its bias is minus the residual (column \"residual, lagged\").\n")
println(io, "| L | beta | β T | T | dropped | pull | residual, lagged | lagged | pull | walker | pull |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
for (L, β) in points, βT in sort(unique(r.betaT for r in ext if r.L == L && r.beta == β && r.est == "dropped"))
    g(est) = only(filter(r -> r.L == L && r.beta == β && r.est == est && abs(r.betaT - βT) < 1e-9, ext))
    d = g("dropped"); l = g("lagged"); w = g("walker"); rl = g("reslag")
    @printf(io, "| %d | %g | %g | %g | %s | %+.1f | %s | %s | %+.2f | %s | %+.2f |\n", L, β, βT, d.T, fmt(d.val, d.err), d.pull, fmt(rl.val, rl.err),
            fmt(l.val, l.err), l.pull, fmt(w.val, w.err), w.pull)
end
for est in ("lagged", "walker")
    s = filter(r -> r.est == est, ext)
    @printf(io, "\n- %s, all horizons: chi2 against exact = %.1f for %d values (horizons of one point are correlated), |pull| > 2 in %d of %d",
            est, sum(r.pull^2 for r in s), length(s), count(r -> abs(r.pull) > 2, s), length(s))
end
println(io, "\n")

println(io, "## Error against the number of segments N (headline horizon), smallest eps\n")
println(io, "Errors from the first N/64, N/16, N/4, N segments of every replica. `slope` is the least-squares slope of log(error) against log(N)")
println(io, "(expected -0.5); `ratio` is error(N/64)/error(N) (expected 8).\n")
println(io, "| L | beta | eps | estimator | error at N/64 | N/16 | N/4 | N | slope | ratio |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for (L, β) in points
    εmin = minimum(i.eps for i in infos if i.L == L && i.beta == β)
    for est in ("standard", "dropped", "lagged", "walker")
        s = sort(filter(r -> r.L == L && r.beta == β && r.eps == εmin && r.est == est, scal), by = r -> r.n_total)
        sl = only(filter(r -> r.L == L && r.beta == β && r.eps == εmin && r.est == est, slopes))
        @printf(io, "| %d | %g | %g | %s | %s | %.3f | %.2f |\n", L, β, εmin, est, join((@sprintf("%.5f", r.err) for r in s), " | "), sl.slope, sl.ratio)
    end
end
@printf(io, "\nAll %d (point, eps, estimator) combinations: slope = %.3f ± %.3f (mean ± standard deviation), range %.3f to %.3f.\n",
        length(slopes), mean(r.slope for r in slopes), std([r.slope for r in slopes]), minimum(r.slope for r in slopes), maximum(r.slope for r in slopes))
@printf(io, "Automatic window failed (negative tau_int, window then fixed to tau_int = 0.5) in %d of %d truncated analyses.\n\n", sum(r.fallback for r in scal), length(scal))

println(io, "## Γ-method error against the scatter of the replica means (headline horizon, all eps)\n")
println(io, "| L | beta | eps | estimator | value | Γ-method error | replica scatter / sqrt(R) | tau_int (segments) |")
println(io, "|---|---|---|---|---|---|---|---|")
for inf in sort(infos, by = i -> (i.L, i.beta, i.eps)), est in ("standard", "dropped", "lagged", "walker")
    r = only(filter(r -> r.L == inf.L && r.beta == inf.beta && r.eps == inf.eps && r.est == est && (r.j == inf.jh || r.j == 0), rows))
    @printf(io, "| %d | %g | %g | %s | %.5f | %.5f | %.5f | %.2f |\n", inf.L, inf.beta, inf.eps, est, r.val, r.err, r.err_scatter, r.tau)
end

println(io, "\n## Tangent diagnostics against the horizon (smallest eps, pooled over replicas)\n")
println(io, "Single-segment variances of the estimators (plain, no autocorrelation), second moment and median of |ζ_T|², kurtosis and largest")
println(io, "value of the tangent term ∇g·ζ_T. The single-measurement variance of the standard estimator is given for comparison.\n")
println(io, "| L | beta | T | <|ζ|²> | median |ζ|² | Var dropped | Var lagged | Var walker | Var standard (one measurement) | kurtosis of ∇g·ζ | max |∇g·ζ| |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
for (L, β) in points
    inf = first(sort(filter(i -> i.L == L && i.beta == β, infos), by = i -> i.eps))
    for r in sort(filter(r -> r.L == L && r.beta == β && r.eps == inf.eps, diag), by = r -> r.j)
        @printf(io, "| %d | %g | %g | %.3g | %.3g | %.4g | %.4g | %.4g | %.4g | %.1f | %.3g |\n", L, β, r.T, r.mean_z2, r.median_z2, r.var_dropped,
                r.var_lagged, r.var_walker, inf.var_std_single, r.kurt_dropped, r.max_abs_d)
    end
end
write(joinpath(outdir, "g1_table.md"), String(take!(io)))
println("wrote ", joinpath(outdir, "g1_table.md"), " and g1_*.csv")
