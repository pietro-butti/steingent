# G2a / G2b analysis: growth rates of the unforced tangent, tails, and the curvature diagnostics.
#
# Run from the repository root (one process per point: ADerrors keeps all data):
#     julia --project=. src/est/g2a_analysis.jl results/G2/data/pilot/L8_b2.0 results/G2 pilot_L8_b2 ["T1,T2;T1,T2;..." fit windows; default none]
#
# Input: the files of g2a_run.jl in <datadir>/<walker>_omf2/. Every seed of the ensemble is a replica (ADerrors ensemble ID, the same
# for all settings, so that differences between settings keep the correlation through the shared configurations); the series of a
# seed runs over its configurations (walkers of the same configuration are averaged first). Times and rates are in units of sqrt(β):
# t = T sqrt(β), and a rate r means growth like exp(r t). Every tangent starts with |ζ_θ(0)| = 1, ζ_π(0) = 0.
#
# Per setting (walker, parameter, step size) and horizon t:
#   lnE2   = ln E|ζ_θ(t)|²         Γ-method error (error of the mean propagated through the logarithm);
#   Elog   = E ln|ζ_θ(t)|²         Γ-method error;   var = Var ln|ζ_θ(t)|²;
#   lnmed  = ln median |ζ_θ(t)|²   jackknife over the replicas;
#   cumulative rates lnE2/t (-> γ_2), Elog/t (-> 2Λ), lnmed/t; local rates = differences between consecutive horizons;
#   lognormal estimate of γ_2: (Elog + var/2)/t (what γ_2 would be if ln|ζ|² were Gaussian: uses the bulk, not the tail);
#   Hill tail index α of |ζ_θ(t)|² from the largest k = N/100 values (N/200 and N/50 next to it), error α/sqrt(k);
#   reliability of the sample mean: mean/median, N_eff = (Σx)²/Σx², share of Σx carried by the largest walker and by the top 1 %;
#   Γ-method error of lnE2 against the scatter of the replica values.
# Fit windows [T1, T2] (if given): least-squares slope of lnE2, Elog, lnmed against t over the horizons in the window (unweighted;
# it is a fixed linear combination, so the error is propagated exactly, with the correlations between horizons). For every window the
# difference of the rates between the step sizes is given with its error.
# G2b: (i) the walkers with the largest |ζ_θ(t)| (top 1 %) against all walkers: minimum over the path of min_P cos θ_P, number of
# plaquettes with cos θ_P < 0 (path average and maximum), fraction with Q(t) ≠ Q(0); (ii) the same rates for the H+ tangent.
# Writes g2a_<tag>.md, g2a_<tag>_rates.csv, g2a_<tag>_fit.csv, g2a_<tag>_cause.csv in the output directory.

using Lattice, ADerrors, Printf, Statistics

datadir = rstrip(ARGS[1], '/'); outdir = ARGS[2]; tag = ARGS[3]
windows = length(ARGS) >= 4 ? [Tuple(parse.(Float64, split(w, ","))) for w in split(ARGS[4], ";")] : Tuple{Float64,Float64}[]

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
function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.4g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end
# Γ-method error; if the automatic window fails (negative tau_int estimate: the walkers of a seed are uncorrelated), the window is fixed to
# one lag, as in g1h_analysis.jl. The number of such cases is reported.
const CUR_IDS = Ref(String[]); const N_UWERR = Ref(0); const N_FALLBACK = Ref(0)
function uv(u)
    N_UWERR[] += 1
    try
        uwerr(u)
    catch
        N_FALLBACK[] += 1
        uwerr(u, Dict{String,Vector{Float64}}(id => [1.0, -1.0, -1.0, -1.0] for id in CUR_IDS[]))
    end
    return (value(u), ADerrors.err(u))
end

"Jackknife over replicas of a statistic of the pooled sample: f(vector of replica arrays without one) -> Vector."
function jack(f, reps)
    R = length(reps)
    full = f(reps)
    js = [f(reps[setdiff(1:R, r)]) for r in 1:R]
    m = sum(js) ./ R
    err = sqrt.((R - 1) / R .* sum((j .- m) .^ 2 for j in js))
    return full, err
end
hill(xs, k) = (s = partialsort(xs, 1:k+1; rev = true); 1 / (sum(log.(s[1:k] ./ s[k+1])) / k))

rates = NamedTuple[]; fits = NamedTuple[]; cause = NamedTuple[]; infos = NamedTuple[]; slopes = Dict{Any,Any}()
for wdir in sort(filter(isdir, readdir(datadir; join = true)))
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(wdir; join = true)))
    reps = [load_ensemble(f) for f in files]; R = length(reps)
    m = reps[1][1]; β = m["beta"]; L = m["L1"]; walker = m["walker"]; unit = m["unit"]; nh = m["n_hor"]; nc = m["n_conf"]
    nrep = get(m, "walkers_per_conf", 1)
    N = R * nc * nrep; ts = unit .* (1:nh)
    cmean(v) = nrep == 1 ? collect(Float64, v) : vec(sum(reshape(collect(Float64, v), nrep, nc); dims = 1)) ./ nrep     # mean over the walkers of a configuration
    ids = [@sprintf("%s_s%d", tag, mm["seed"]) for (mm, _) in reps]
    CUR_IDS[] = ids
    for q in eachindex(m["param_list"])
        p = m["param_list"][q]; er = m["eps_over_eps_max_list"][q]
        name = @sprintf("%s %g, eps/eps_max = %.3f", walker == "hmc" ? "HMC-like τ sqrt(β) =" : "SMD γ/sqrt(β) =", p, er)
        push!(infos, (walker = walker, p = p, er = er, eps = m["eps_list"][q], name = name, L = L, beta = β, N = N, R = R, code = m["code_version"],
                      seeds = [mm["seed"] for (mm, _) in reps], command = m["command"], noise = m["noise_offset"], seedw = [mm["seed_walkers"][q] for (mm, _) in reps],
                      comp = [maximum(mm[key][q, k] for (mm, _) in reps) for key in ("gauge_rel", "gauge_abs", "holonomy_rel", "holonomy_abs"), k in 1:2], nrep = nrep,
                      nforce = sum(mm["nforce_list"][q] for (mm, _) in reps) / N, secs = sum(mm["seconds_side"][q] for (mm, _) in reps),
                      stride = m["conf_stride"], enscmd = m["ensemble_command"]))
        for (tang, key) in (("unforced", "Z2"), ("hplus", "Y2"))
            Z = [o["$(key)_$q"] for (_, o) in reps]                       # per replica: n_conf × n_hor
            lnE = Vector{Any}(undef, nh); El = Vector{Any}(undef, nh); va = Vector{Any}(undef, nh)
            for j in 1:nh
                # scaled by the pooled mean, so that the series are of order one
                sc = mean(mean(z[:, j]) for z in Z)
                M = sum(uwreal(cmean(Z[r][:, j] ./ sc), ids[r]) for r in 1:R) / R
                lnE[j] = log(M) + log(sc)
                lm = mean(mean(log.(z[:, j])) for z in Z)
                l1 = sum(uwreal(cmean(log.(Z[r][:, j]) .- lm), ids[r]) for r in 1:R) / R
                l2 = sum(uwreal(cmean((log.(Z[r][:, j]) .- lm) .^ 2), ids[r]) for r in 1:R) / R
                El[j] = l1 + lm; va[j] = l2 - l1 * l1
            end
            medf(rs) = [log(median(reduce(vcat, [z[:, j] for z in rs]))) for j in 1:nh]
            lnmed, dlnmed = jack(medf, Z)
            lmedloc, dlmedloc = jack(rs -> (x = medf(rs); [(x[j] - (j > 1 ? x[j-1] : 0.0)) / unit for j in 1:nh]), Z)
            for j in 1:nh
                t = ts[j]; x = reduce(vcat, [z[:, j] for z in Z])
                prev(v) = j > 1 ? v[j-1] : 0.0 * v[1]
                g2c = uv(lnE[j] / t); g2l = uv((lnE[j] - prev(lnE)) / unit)
                lc = uv(El[j] / t);   ll = uv((El[j] - prev(El)) / unit)
                lnc = uv((El[j] + va[j] / 2) / t); vv = uv(va[j]); le = uv(lnE[j]); gap = uv((lnE[j] - El[j]) / t)
                k = N ÷ 100
                sx = sort(x; rev = true)
                repl = [log(mean(z[:, j])) for z in Z]
                push!(rates, (walker = walker, p = p, eps_ratio = er, tangent = tang, t = t, lnE2 = le[1], d_lnE2 = le[2],
                              g2_cum = g2c[1], d_g2_cum = g2c[2], g2_loc = g2l[1], d_g2_loc = g2l[2],
                              twoL_cum = lc[1], d_twoL_cum = lc[2], twoL_loc = ll[1], d_twoL_loc = ll[2],
                              med_cum = lnmed[j] / t, d_med_cum = dlnmed[j] / t, med_loc = lmedloc[j], d_med_loc = dlmedloc[j],
                              var_ln = vv[1], d_var_ln = vv[2], g2_lognormal = lnc[1], d_g2_lognormal = lnc[2],
                              jensen_gap = gap[1], d_jensen_gap = gap[2],
                              hill = hill(x, k), d_hill = hill(x, k) / sqrt(k), hill_half = hill(x, k ÷ 2), hill_double = hill(x, 2k),
                              mean_over_median = mean(x) / median(x), n_eff = sum(x)^2 / sum(abs2, x), share_top1 = sx[1] / sum(x),
                              share_top1pct = sum(sx[1:k]) / sum(x), err_scatter = std(repl) / sqrt(R),
                              tau_int = (uv(lnE[j]); mean(taui(lnE[j], id) for id in ids))))
            end
            for window in windows
                jsel = [j for j in 1:nh if window[1] - 1e-9 <= ts[j] <= window[2] + 1e-9]
                tt = ts[jsel]; c = (tt .- mean(tt)) ./ sum((tt .- mean(tt)) .^ 2)          # least-squares slope = Σ c_j y_j
                slu(v) = sum(c[i] * v[jsel[i]] for i in eachindex(jsel))
                ug2 = slu(lnE); ul2 = slu(El)
                g2 = uv(ug2); l2 = uv(ul2); gapw = uv(ug2 - ul2)
                lnf = uv(slu([El[j] + va[j] / 2 for j in 1:nh]))
                md, dmd = jack(rs -> (x = medf(rs); [sum(c[i] * x[jsel[i]] for i in eachindex(jsel))]), Z)
                slopes[(walker, p, er, tang, window)] = (ug2, ul2)
                push!(fits, (walker = walker, p = p, eps_ratio = er, tangent = tang, t1 = window[1], t2 = window[2], gamma2 = g2[1], d_gamma2 = g2[2],
                             twoLambda = l2[1], d_twoLambda = l2[2], median_rate = md[1], d_median_rate = dmd[1],
                             gamma2_lognormal = lnf[1], d_gamma2_lognormal = lnf[2], gap = gapw[1], d_gap = gapw[2],
                             n_eff_end = sum(Z[r][i, jsel[end]] for r in 1:R, i in 1:nc*nrep)^2 / sum(Z[r][i, jsel[end]]^2 for r in 1:R, i in 1:nc*nrep)))
            end
        end
        # G2b (i): top 1 % in |ζ_θ(t)| against all
        for j in 1:nh
            z = reduce(vcat, [o["Z2_$q"][:, j] for (_, o) in reps])
            mc = reduce(vcat, [o["mincos_$q"][:, j] for (_, o) in reps]); na = reduce(vcat, [o["negavg_$q"][:, j] for (_, o) in reps])
            nm = reduce(vcat, [o["negmax_$q"][:, j] for (_, o) in reps])
            dq = reduce(vcat, [o["Q_$q"][:, j] .!= repeat(o["Q0"]; inner = nrep) for (_, o) in reps])
            k = N ÷ 100; top = partialsortperm(z, 1:k; rev = true)
            se(v) = std(v) / sqrt(length(v))
            push!(cause, (walker = walker, p = p, eps_ratio = er, t = ts[j],
                          mincos_all = mean(mc), d_mincos_all = se(mc), mincos_top = mean(mc[top]), d_mincos_top = se(mc[top]),
                          frac_neg_all = mean(mc .< 0), frac_neg_top = mean(mc[top] .< 0),
                          negavg_all = mean(na), d_negavg_all = se(na), negavg_top = mean(na[top]), d_negavg_top = se(na[top]),
                          negmax_all = mean(nm), negmax_top = mean(nm[top]), dQ_all = mean(dq), dQ_top = mean(dq[top]),
                          corr_lnz_negavg = cor(log.(z), na), corr_lnz_mincos = cor(log.(z), mc)))
        end
    end
end

# ---------------------------------------------------------------------------------------------------- output
function write_csv(name, tab)
    isempty(tab) && return
    open(joinpath(outdir, name), "w") do io
        println(io, join(keys(tab[1]), ","))
        for r in tab
            println(io, join((x isa AbstractFloat ? @sprintf("%.8g", x) : string(x) for x in values(r)), ","))
        end
    end
end
write_csv("g2a_$(tag)_rates.csv", rates); write_csv("g2a_$(tag)_fit.csv", fits); write_csv("g2a_$(tag)_cause.csv", cause)

io = IOBuffer()
i1 = infos[1]
println(io, "# G2a/G2b: unforced tangent, L = ", i1.L, ", β = ", i1.beta, " (", tag, ")\n")
println(io, "Generated by `julia --project=. src/est/g2a_analysis.jl ", join(ARGS, " "), "`, analysis code ", code_version(), ".")
println(io, "Walkers: ", i1.N, " per setting (", i1.R, " seeds × ", i1.N ÷ (i1.R * i1.nrep), " configurations × ", i1.nrep, ", every ", i1.stride, ". stored configuration), OMF2, no accept/reject, run code ", join(unique(i.code for i in infos), ", "),
        ", noise offset ", i1.noise, ".")
println(io, "Times and rates in units of sqrt(β): t = T sqrt(β); |ζ_θ(0)| = 1. Errors: Γ-method with the seeds as replicas; median: jackknife over the seeds.")
@printf(io, "Automatic Γ-method window failed (window then fixed to one lag) in %d of %d error analyses; tau_int of E|ζ|²: %.2f to %.2f configurations.\n\n",
        N_FALLBACK[], N_UWERR[], extrema(r.tau_int for r in rates)...)
println(io, "## Runs\n")
println(io, "| setting | eps sqrt(β) | seeds | walker seeds (first, last) | force evaluations per walker | core s | unforced: gauge rel / abs | holonomy rel / abs | H+: gauge rel / abs | holonomy rel / abs |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for i in infos
    @printf(io, "| %s | %.4f | %d-%d | %d, %d | %.0f | %.0f | %.1e / %.1e | %.1e / %.1e | %.1e / %.1e | %.1e / %.1e |\n", i.name, i.eps * sqrt(i.beta), minimum(i.seeds), maximum(i.seeds),
            i.seedw[1], i.seedw[end], i.nforce, i.secs, i.comp[1, 1], i.comp[2, 1], i.comp[3, 1], i.comp[4, 1], i.comp[1, 2], i.comp[2, 2], i.comp[3, 2], i.comp[4, 2])
end
println(io, "\nCommands:\n")
for c in unique(i.command for i in infos)
    println(io, "    ", c)
end
println(io, "\nEnsemble: `", i1.enscmd, "` (and the other seeds).")
println(io, "`gauge`, `holonomy`: largest component of ζ_θ, ζ_π outside range(Bᵀ) at the last horizon over all walkers; `rel`: relative to the norm at that time,")
println(io, "`abs`: in units of |ζ_θ(0)| = 1.\n")

sel(tab; kw...) = filter(r -> all(getfield(r, k) == v for (k, v) in kw), tab)
for window in windows
    println(io, "## Fit window t in [", window[1], ", ", window[2], "]: rates\n")
    println(io, "Least-squares slopes over the horizons in the window. `gap` = γ_2 - 2Λ (must be ≥ 0). `lognormal` = slope of E ln|ζ|² + Var(ln|ζ|²)/2.")
    println(io, "`N_eff` = (Σ|ζ|²)²/Σ|ζ|⁴ at the last horizon of the window; below 50 the sample mean, and so γ_2 and the gap of that row, are flagged (not dropped).")
    println(io, "γ_2 is the rate in this window, not the asymptotic rate.\n")
    println(io, "| setting | tangent | γ_2 | 2Λ | gap γ_2 - 2Λ | median rate | γ_2 lognormal | N_eff at the end |")
    println(io, "|---|---|---|---|---|---|---|---|")
    for i in infos, tang in ("unforced", "hplus")
        f = only(sel(fits; walker = i.walker, p = i.p, eps_ratio = i.er, tangent = tang, t1 = window[1], t2 = window[2]))
        @printf(io, "| %s | %s | %s | %s | %s | %s | %s | %.0f%s |\n", i.name, tang, fmt(f.gamma2, f.d_gamma2), fmt(f.twoLambda, f.d_twoLambda), fmt(f.gap, f.d_gap),
                fmt(f.median_rate, f.d_median_rate), fmt(f.gamma2_lognormal, f.d_gamma2_lognormal), f.n_eff_end, f.n_eff_end < 50 ? " FLAG (γ_2: N_eff < 50)" : "")
    end
    ers = sort(unique(i.er for i in infos))
    if length(ers) >= 2
        println(io, "\nStep-size dependence, unforced tangent: rate at eps/eps_max = ", @sprintf("%.3f", ers[end]), " minus rate at ", @sprintf("%.3f", ers[1]), " (same configurations, independent draws).\n")
        println(io, "| walker | Δγ_2 | pull | Δ(2Λ) | pull |")
        println(io, "|---|---|---|---|---|")
        for (wk, p) in unique((i.walker, i.p) for i in infos)
            a = slopes[(wk, p, ers[end], "unforced", window)]; b = slopes[(wk, p, ers[1], "unforced", window)]
            d1 = uv(a[1] - b[1]); d2 = uv(a[2] - b[2])
            @printf(io, "| %s %g | %s | %+.2f | %s | %+.2f |\n", wk == "hmc" ? "HMC-like τ sqrt(β) =" : "SMD γ/sqrt(β) =", p, fmt(d1...), d1[1] / d1[2], fmt(d2...), d2[1] / d2[2])
        end
    end
    println(io)
end
for i in infos
    println(io, "## ", i.name, "\n")
    println(io, "Unforced tangent. `cum` = value/t, `loc` = difference to the previous horizon. `α` = Hill index of |ζ|² (k = N/100; in brackets k = N/200, N/50).")
    println(io, "`N_eff` = (Σx)²/Σx², `top` = share of Σ|ζ|² carried by the largest walker / by the top 1 %. `Γ/scatter` = Γ-method error of ln E|ζ|² over the scatter of the seeds.\n")
    println(io, "| t | ln E|ζ|² | γ_2 cum | γ_2 loc | 2Λ cum | 2Λ loc | median cum | median loc | Var ln|ζ|² | γ_2 lognormal cum | α | mean/median | N_eff | top 1 / top 1 % | Γ/scatter |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sel(rates; walker = i.walker, p = i.p, eps_ratio = i.er, tangent = "unforced")
        @printf(io, "| %g | %s | %s | %s | %s | %s | %s | %s | %s | %s | %.2f(%d) [%.2f, %.2f] | %.3g | %.0f | %.3f / %.3f | %.2f |\n", r.t, fmt(r.lnE2, r.d_lnE2),
                fmt(r.g2_cum, r.d_g2_cum), fmt(r.g2_loc, r.d_g2_loc), fmt(r.twoL_cum, r.d_twoL_cum), fmt(r.twoL_loc, r.d_twoL_loc),
                fmt(r.med_cum, r.d_med_cum), fmt(r.med_loc, r.d_med_loc), fmt(r.var_ln, r.d_var_ln), fmt(r.g2_lognormal, r.d_g2_lognormal),
                r.hill, round(Int, 100 * r.d_hill), r.hill_half, r.hill_double, r.mean_over_median, r.n_eff, r.share_top1, r.share_top1pct, r.d_lnE2 / r.err_scatter)
    end
    println(io, "\nH+ tangent (diagnostic intervention: D = β max(cos θ_P, 0)) on the same paths, and G2b (i): top 1 % of the walkers in |ζ_θ(t)| against all.")
    println(io, "`min cos` = mean over walkers of the minimum over the path of min_P cos θ_P; `any neg` = fraction of walkers with a plaquette at cos θ_P < 0 somewhere on the path;")
    println(io, "`n_neg` = number of plaquettes with cos θ_P < 0, averaged over the path (in brackets: its maximum over the path), mean over walkers; `ΔQ` = fraction with Q(t) ≠ Q(0).\n")
    println(io, "| t | H+: ln E|ζ|² | H+: γ_2 loc | H+: 2Λ loc | min cos all | top | any neg all | top | n_neg all | top | ΔQ all | top | corr(ln|ζ|², n_neg) |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    hp = sel(rates; walker = i.walker, p = i.p, eps_ratio = i.er, tangent = "hplus"); ca = sel(cause; walker = i.walker, p = i.p, eps_ratio = i.er)
    for (r, c) in zip(hp, ca)
        @printf(io, "| %g | %s | %s | %s | %s | %s | %.3f | %.3f | %s [%.2f] | %s [%.2f] | %.3f | %.3f | %+.3f |\n", r.t, fmt(r.lnE2, r.d_lnE2), fmt(r.g2_loc, r.d_g2_loc), fmt(r.twoL_loc, r.d_twoL_loc),
                fmt(c.mincos_all, c.d_mincos_all), fmt(c.mincos_top, c.d_mincos_top), c.frac_neg_all, c.frac_neg_top,
                fmt(c.negavg_all, c.d_negavg_all), c.negmax_all, fmt(c.negavg_top, c.d_negavg_top), c.negmax_top, c.dQ_all, c.dQ_top, c.corr_lnz_negavg)
    end
    println(io)
end
s = String(take!(io))
write(joinpath(outdir, "g2a_$(tag).md"), s)
println("wrote ", joinpath(outdir, "g2a_$(tag).md"), " (", length(rates), " rate rows)")
