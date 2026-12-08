# G1b, statistical checks of the molecular-dynamics walkers on the stored HMC configurations:
#   (a) ΔH against the step size: the energy violation of one walk of length t = 2/sqrt(β) from an exact
#       configuration with a fresh momentum. ΔH is summed over the integration steps (the refresh of the SMD
#       walker changes the energy by construction and is not counted). Expected for a walk of fixed length:
#       <ΔH> ≈ <ΔH²>/2 ∝ eps^(2 × order), i.e. eps⁴ for leapfrog and OMF2, eps⁸ for OMF4; and <exp(-ΔH)> = 1.
#   (b) the tangent-off field reproduces the ensemble plaquette: P(θ_t) - P(θ_0), paired per configuration,
#       must vanish like eps² (fit a + b eps², a compatible with 0).
#
# Run from the repository root:
#     julia -t 4 --project=. src/est/g1b_stat_checks.jl results/G1/hmc/data/ens results/G1b 2500
# (ensemble directory, output directory, configurations per seed). Writes g1b_stat_checks.md and .csv.
# Walkers: HMC-like (no refresh during the walk) with leapfrog, OMF2, OMF4; SMD with γ = sqrt(β) with leapfrog
# and OMF2. Steps per walk: the production step sizes, n = 14, 9, 6 (leapfrog), 11, 7, 5 (OMF2), 9, 6, 4 (OMF4),
# i.e. eps/eps_max = 0.20 to 0.47. Momentum draws of seed s, variant v (1..5), step size k: Xoshiro(900000000 + 100000 v + 100 s + k).
# Errors: standard error over configurations (the stored configurations are uncorrelated, tau_int = 0.5).

using Lattice, Random, Printf, Statistics
include(joinpath(@__DIR__, "SMDTangent.jl"))
using .SMDTangent

const VARIANTS = [("hmc", "leapfrog", [14, 9, 6]), ("hmc", "omf2", [11, 7, 5]), ("hmc", "omf4", [9, 6, 4]),
                  ("smd", "leapfrog", [14, 9, 6]), ("smd", "omf2", [11, 7, 5])]

function one_seed(ensfile, nconf)
    emeta, eobs = load_ensemble(ensfile)
    L = emeta["L1"]; β = emeta["beta"]; seed = emeta["seed"]; V = L^2
    lat = Grid{2}((L, L), (L, L)); dir = dirname(ensfile)
    t = 2 / sqrt(β)
    w = MDWalker(Float64, lat)
    out = Dict{Tuple{Int,Int},NamedTuple}()
    rngs = Dict((v, k) => Xoshiro(900_000_000 + 100_000 * v + 100 * seed + k) for v in eachindex(VARIANTS) for k in 1:3)
    dH = Dict((v, k) => zeros(nconf) for v in eachindex(VARIANTS) for k in 1:3)
    dP = Dict((v, k) => zeros(nconf) for v in eachindex(VARIANTS) for k in 1:3)
    for i in 1:nconf
        θ0, _ = load_config(joinpath(dir, config_name(emeta, lpad(i, 6, '0'))), lat)
        P0 = plaquette(θ0, lat)
        for (v, (walker, iname, ns)) in enumerate(VARIANTS), (k, n) in enumerate(ns)
            integ = md_integrator(iname); eps = t / n; rng = rngs[(v, k)]
            c1 = walker == "smd" ? exp(-sqrt(β) * eps) : 0.0; c2 = sqrt(1 - c1^2)
            start!(w, θ0, rng)
            acc = 0.0
            for s in 1:n
                (walker == "smd" || s == 1) && refresh!(w, c1, c2, rng)
                H0 = hamiltonian(w.θ, w.π, β, lat)
                md_step!(w, integ, eps, β, lat)
                acc += hamiltonian(w.θ, w.π, β, lat) - H0
            end
            dH[(v, k)][i] = acc
            dP[(v, k)][i] = plaquette(w.θ, lat) - P0
        end
    end
    return (L = L, beta = β, seed = seed, dH = dH, dP = dP)
end

# Asymptotic power (added after the first run of this script showed that OMF4 is not in its asymptotic regime at the
# production step sizes): rms ΔH of one HMC-like walk of length 2/sqrt(β) at smaller step sizes, n = 26, 36, 52, 72
# steps, on the first 400 configurations of the first seed, the same momenta for every step size (Xoshiro(7)).
const N_ASYM = (26, 36, 52, 72)
function asymptotic(ensfile)
    emeta, _ = load_ensemble(ensfile)
    L = emeta["L1"]; β = emeta["beta"]; lat = Grid{2}((L, L), (L, L)); dir = dirname(ensfile); t = 2 / sqrt(β)
    confs = [load_config(joinpath(dir, config_name(emeta, lpad(i, 6, '0'))), lat)[1] for i in 1:400]
    w = MDWalker(Float64, lat); out = NamedTuple[]
    for iname in ("leapfrog", "omf2", "omf4")
        integ = md_integrator(iname)
        for n in N_ASYM
            eps = t / n; rng = Xoshiro(7); acc = 0.0
            for θ0 in confs
                start!(w, θ0, rng); H0 = hamiltonian(w.θ, w.π, β, lat)
                for _ in 1:n
                    md_step!(w, integ, eps, β, lat)
                end
                acc += (hamiltonian(w.θ, w.π, β, lat) - H0)^2
            end
            push!(out, (L = L, beta = β, integrator = iname, order = integ.order, n = n, eps = eps, x = eps / eps_max(integ, β), dH2half = acc / length(confs) / 2))
        end
    end
    return out
end

ensdir = ARGS[1]; outdir = ARGS[2]; nconf = parse(Int, ARGS[3])
ver = try String(readchomp(`git -C $(normpath(joinpath(@__DIR__, "..", ".."))) rev-parse --short HEAD`)) catch; "unknown" end
rows = NamedTuple[]; asym = NamedTuple[]
for dir in sort(filter(isdir, readdir(ensdir; join = true)))
    files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true)))
    append!(asym, asymptotic(files[1]))
    res = Vector{Any}(undef, length(files))
    Threads.@threads for q in eachindex(files)
        res[q] = one_seed(files[q], nconf)
    end
    L = res[1].L; β = res[1].beta; t = 2 / sqrt(β)
    for (v, (walker, iname, ns)) in enumerate(VARIANTS), (k, n) in enumerate(ns)
        integ = md_integrator(iname); eps = t / n
        d = reduce(vcat, [r.dH[(v, k)] for r in res]); p = reduce(vcat, [r.dP[(v, k)] for r in res]); N = length(d)
        e = exp.(-d)
        push!(rows, (L = L, beta = β, walker = walker, integrator = iname, order = integ.order, n = n, eps = eps, x = eps / eps_max(integ, β),
                     N = N, dH = mean(d), dH_err = std(d) / sqrt(N), dH2half = mean(d .^ 2) / 2, dH2half_err = std(d .^ 2) / 2 / sqrt(N),
                     expdH = mean(e), expdH_err = std(e) / sqrt(N), acc = mean(min.(1.0, e)), dP = mean(p), dP_err = std(p) / sqrt(N)))
    end
end

# weighted fit y = a + b x of independent points: a, its error, chi2
function linfit(x, y, e)
    w = 1 ./ e .^ 2
    S = sum(w); Sx = sum(w .* x); Sxx = sum(w .* x .^ 2); Sy = sum(w .* y); Sxy = sum(w .* x .* y)
    Δ = S * Sxx - Sx^2
    a = (Sxx * Sy - Sx * Sxy) / Δ; b = (S * Sxy - Sx * Sy) / Δ
    return a, sqrt(Sxx / Δ), b, sum(w .* (y .- a .- b .* x) .^ 2)
end

io = IOBuffer()
println(io, "# G1b: statistical checks of the molecular-dynamics walkers\n")
println(io, "Generated by `julia -t 4 --project=. src/est/g1b_stat_checks.jl ", ensdir, " ", outdir, " ", nconf, "` (code ", ver, ").")
println(io, "One walk of length t = 2/sqrt(β) from each of the first ", nconf, " stored configurations of every seed, fresh momentum, no")
println(io, "accept/reject. HMC-like: no refresh during the walk; SMD: γ = sqrt(β), refresh before every step. ΔH is summed over the")
println(io, "integration steps. Errors: standard error over configurations. x = eps/eps_max.\n")
println(io, "## ΔH against the step size\n")
println(io, "`power` is the slope of log(<ΔH²>/2) against log(eps) between the smallest and the largest step size; expected 4 for")
println(io, "leapfrog and OMF2, 8 for OMF4. For an exact start <exp(-ΔH)> = 1, and <ΔH> = <ΔH²>/2 up to higher orders.\n")
println(io, "| L | beta | walker | integrator | x (smallest to largest eps) | <ΔH> | <ΔH²>/2 | <exp(-ΔH)> - 1 in sigma | acceptance a test would give | power | expected |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
summ = NamedTuple[]
groups = unique((r.L, r.beta, r.walker, r.integrator) for r in rows)
for gk in groups
    s = sort(filter(r -> (r.L, r.beta, r.walker, r.integrator) == gk, rows), by = r -> r.eps)
    pw = log(s[end].dH2half / s[1].dH2half) / log(s[end].eps / s[1].eps)
    pwe = sqrt((s[end].dH2half_err / s[end].dH2half)^2 + (s[1].dH2half_err / s[1].dH2half)^2) / log(s[end].eps / s[1].eps)
    a, ea, b, χ2 = linfit([r.eps^2 for r in s], [r.dP for r in s], [r.dP_err for r in s])
    push!(summ, (L = gk[1], beta = gk[2], walker = gk[3], integrator = gk[4], expected = 2 * s[1].order, power = pw, power_err = pwe,
                 maxexp = maximum(abs((r.expdH - 1) / r.expdH_err) for r in s), a = a, ea = ea, chi2 = χ2, b = b))
    @printf(io, "| %d | %g | %s | %s | %s | %s | %s | %s | %s | %.2f ± %.2f | %d |\n", gk[1], gk[2], gk[3], gk[4],
            join((@sprintf("%.3f", r.x) for r in s), ", "), join((@sprintf("%.2e ± %.1e", r.dH, r.dH_err) for r in s), ", "),
            join((@sprintf("%.2e", r.dH2half) for r in s), ", "), join((@sprintf("%+.1f", (r.expdH - 1) / r.expdH_err) for r in s), ", "),
            join((@sprintf("%.4f", r.acc) for r in s), ", "), pw, pwe, 2 * s[1].order)
end
dev = [abs(s.power - s.expected) / s.expected for s in summ]
dev2 = [abs(s.power - s.expected) / s.expected for s in summ if s.integrator != "omf4"]
ex = [(r.expdH - 1) / r.expdH_err for r in rows]
@printf(io, "\n- power at the production step sizes: largest relative deviation from the expected value %.1f %% (criterion fixed beforehand: below 15 %%): %s;\n  leapfrog and OMF2 alone: %.1f %% (%s)\n",
        100 * maximum(dev), maximum(dev) < 0.15 ? "pass" : "FAIL", 100 * maximum(dev2), maximum(dev2) < 0.15 ? "pass" : "FAIL")
@printf(io, "- <exp(-ΔH)> = 1: chi2 = %.1f for %d values, largest deviation %.1f sigma, %d above 3 sigma (criterion: none above 3.5 sigma): %s\n",
        sum(ex .^ 2), length(ex), maximum(abs, ex), count(x -> abs(x) > 3, ex), maximum(abs, ex) < 3.5 ? "pass" : "FAIL")
println(io, "\n## Asymptotic power of ΔH (added after seeing the table above)\n")
println(io, "At the production step sizes OMF4 is not yet in its asymptotic regime: its ΔH falls faster than eps⁸. The same quantity at smaller")
println(io, "step sizes, HMC-like walk of length 2/sqrt(β), first 400 configurations of the first seed, the same momenta at every step size.")
println(io, "`power` is the slope of log(<ΔH²>/2) between n = ", N_ASYM[end-1], " and n = ", N_ASYM[end], " steps.\n")
println(io, "| L | beta | integrator | x (largest to smallest eps) | <ΔH²>/2 | power | expected |")
println(io, "|---|---|---|---|---|---|---|")
adev = Float64[]
for gk in unique((r.L, r.beta, r.integrator) for r in asym)
    a = sort(filter(r -> (r.L, r.beta, r.integrator) == gk, asym), by = r -> -r.eps)
    pw = log(a[end].dH2half / a[end-1].dH2half) / log(a[end].eps / a[end-1].eps)
    push!(adev, abs(pw - 2 * a[1].order) / (2 * a[1].order))
    @printf(io, "| %d | %g | %s | %s | %s | %.2f | %d |\n", gk[1], gk[2], gk[3], join((@sprintf("%.3f", r.x) for r in a), ", "),
            join((@sprintf("%.2e", r.dH2half) for r in a), ", "), pw, 2 * a[1].order)
end
@printf(io, "\n- asymptotic power: largest relative deviation from the expected value %.1f %% (criterion: below 5 %%): %s\n", 100 * maximum(adev),
        maximum(adev) < 0.05 ? "pass" : "FAIL")
println(io, "\n## Tangent-off field against the ensemble plaquette\n")
println(io, "P(θ_t) - P(θ_0), paired per configuration, at the three step sizes, and the fit a + b eps² (1 degree of freedom).\n")
println(io, "| L | beta | walker | integrator | P(θ_t) - P(θ_0) (smallest to largest eps) | a (eps → 0) | a in sigma | chi2 |")
println(io, "|---|---|---|---|---|---|---|---|")
for (gk, sm) in zip(groups, summ)
    s = sort(filter(r -> (r.L, r.beta, r.walker, r.integrator) == gk, rows), by = r -> r.eps)
    @printf(io, "| %d | %g | %s | %s | %s | %.1e ± %.1e | %+.2f | %.2f |\n", gk[1], gk[2], gk[3], gk[4],
            join((@sprintf("%+.1e ± %.1e", r.dP, r.dP_err) for r in s), ", "), sm.a, sm.ea, sm.a / sm.ea, sm.chi2)
end
pa = [s.a / s.ea for s in summ]
@printf(io, "\n- plaquette at eps → 0 against the ensemble: chi2 = %.1f for %d values, largest deviation %.2f sigma (criterion: none above 3.5 sigma): %s\n",
        sum(pa .^ 2), length(pa), maximum(abs, pa), maximum(abs, pa) < 3.5 ? "pass" : "FAIL")
@printf(io, "- largest shift of the plaquette over all step sizes: %.1e\n", maximum(abs(r.dP) for r in rows))
s = String(take!(io)); print(s)
mkpath(outdir); write(joinpath(outdir, "g1b_stat_checks.md"), s)
open(joinpath(outdir, "g1b_stat_checks.csv"), "w") do f
    println(f, join(keys(rows[1]), ","))
    for r in rows
        println(f, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x) for x in values(r)), ","))
    end
end
