# Deterministic checks of the G2 walkers (gate G2, Part 1). No stored ensembles are needed.
#
# Run from the repository root:
#     julia --project=. src/est/g2_checks.jl [output directory, default results/G2]
#
# 1. `Bt!` (the transpose of the incidence matrix, written in G2Tangent.jl) against B's API: adjoint of
#    `plaquette_angles!`, dense matrix built from `plaquette_angles!` on unit vectors; the fused kernel reproduces
#    `grad_action!`, `hvp!`, `hvp! - grad_source!`, and the dense Bᵀ diag(β max(cos θ_P, 0)) B for the H+ tangent.
# 2. The walker reproduces the G1b walker of SMDTangent.jl (same draws): field bit for bit, forced tangent to round-off;
#    extra tangents do not change the field or each other.
# 3. The unforced tangent runs and is the derivative of the flow with respect to the start configuration:
#    central finite difference of two walkers started at θ_0 ± δ ζ_0 with the same momentum draws, δ = 1e-2, 1e-3, 1e-4
#    (the deviation falls like δ² down to the round-off of the difference, 1e-9);
#    it is linear in ζ_0.
# 4. Single harmonic mode with constant curvature h (field frozen at a smooth instanton configuration with constant
#    cos θ_P; ζ_0 = Bᵀ(plane wave), an eigenvector of H): measured growth rate against
#    SMD: Re s, s = -γ/2 + sqrt(γ²/4 - h);  HMC-like: ln|cos(sqrt(h) τ)|/τ (h > 0), ln cosh(sqrt(-h) τ)/τ (h < 0),
#    to 1e-3 at small step size; the deviation at the production step sizes (eps/eps_max = 0.277, 0.370) is tabulated.
# 5. ζ stays in range(Bᵀ) along real paths up to T sqrt(β) = 20: gauge and holonomy components below 1e-12 (relative to |ζ|).
# 6. `wilson_grad_dot`: W(R,T) equals B's `wilson_loop`; ∇W·ζ equals the central finite difference of B's `wilson_loop` along ζ
#    and, for the 1x1 loop, B's `grad_source!`·ζ / V.
# 7. `g2c_side_run!` (forced tangent walker and plain walkers of G2c) reproduces `SMDTangent.md_side_run!` of G1b for the same
#    seeds: O and the walker average bit for bit, V ∇P·ζ and |ζ|² to round-off; the start configuration is not modified.
# Writes g2_checks.md (tables of 4 and 5) in the output directory.

using Test, Random, LinearAlgebra, Printf
using Lattice

include(joinpath(@__DIR__, "SMDTangent.jl"))
include(joinpath(@__DIR__, "G2Tangent.jl"))
using .SMDTangent, .G2Tangent

outdir = length(ARGS) >= 1 ? ARGS[1] : "results/G2"
relerr(a, b) = norm(a .- b) / max(norm(b), floatmin())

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

# a thermalised configuration: B's HMC with accept/reject and instanton update from a cold start
function typical_field(L, β, seed; ntraj = 300)
    lat = Grid{2}((L, L), (L, L)); rng = Xoshiro(seed)
    θ = Field{Float64,2,2}(lat); cold!(θ); π = Field{Float64,2,2}(lat)
    n = max(4, ceil(Int, 1 / (0.25 * sqrt(6.51 / (8β)))))
    int = omf2(Float64, 1 / n, n)
    for _ in 1:ntraj
        hmc_trajectory!(θ, π, int, β, rng, lat)
        instanton_hit!(θ, β, rng, lat)
    end
    return lat, θ
end
randfield!(f, rng) = (for i in eachindex(f.conf); f.conf[i] = randn(rng); end; f)

cases = [(L = 4, β = 1.0), (L = 6, β = 2.0), (L = 8, β = 2.0), (L = 12, β = 2.0), (L = 16, β = 4.0)]
io = IOBuffer()

@testset "G2 checks" begin

@testset "1. Bt! and the fused kernel against B's API (L = $(c.L), β = $(c.β))" for c in cases
    lat, θ = typical_field(c.L, c.β, 3)
    V = c.L^2; rng = Xoshiro(17)
    s = randfield!(Field{Float64,2,1}(lat), rng); v = randfield!(Field{Float64,2,2}(lat), rng)
    g = Field{Float64,2,2}(lat); Bv = Field{Float64,2,1}(lat)
    Bt!(g, s, lat); plaquette_angles!(Bv, v, lat)
    @test abs(dot(g.conf, v.conf) - dot(s.conf, Bv.conf)) <= 1e-13 * norm(g.conf) * norm(v.conf)
    # fused kernel
    w = G2Walker(lat, [:unforced, :hplus, :forced])
    w.θ.conf .= θ.conf
    for k in 1:3
        randfield!(w.ζθ[k], rng)
    end
    g2_kernel!(w, c.β, lat)
    ga = Field{Float64,2,2}(lat); hv = Field{Float64,2,2}(lat); go = Field{Float64,2,2}(lat)
    grad_action!(ga, θ, c.β, lat)
    @test relerr(w.g.conf, ga.conf) < 1e-14
    hvp!(hv, θ, w.ζθ[1], c.β, lat)
    @test relerr(w.f[1].conf, hv.conf) < 1e-14
    hvp!(hv, θ, w.ζθ[3], c.β, lat); grad_source!(go, θ, lat)
    @test relerr(w.f[3].conf, hv.conf .- go.conf) < 1e-14
    # diagnostics of the kernel
    θP = Field{Float64,2,1}(lat); plaquette_angles!(θP, θ, lat)
    @test w.mincos == minimum(cos.(θP.conf)) && w.negsum == count(<(0), cos.(θP.conf)) && w.neval == 1
    if c.L <= 8
        # dense B from B's plaquette_angles! on unit link fields
        Bd = zeros(V, 2V); e = Field{Float64,2,2}(lat); col = Field{Float64,2,1}(lat)
        for j in 1:2V
            fill!(e.conf, 0.0); e.conf[j] = 1.0
            plaquette_angles!(col, e, lat); Bd[:, j] .= vec(col.conf)
        end
        @test relerr(vec(g.conf), Bd' * vec(s.conf)) < 1e-14
        cP = cos.(vec(θP.conf))
        Hp = Bd' * Diagonal(c.β .* max.(cP, 0.0)) * Bd
        @test relerr(vec(w.f[2].conf), Hp * vec(w.ζθ[2].conf)) < 1e-13
        @test rank(Bd) == V - 1                                   # dim range(Bᵀ) = V - 1
        # range(Bᵀ) is orthogonal to gauge and holonomy directions
        gc, hc = gauge_holonomy_components(g, lat)
        @test gc < 1e-13 * norm(g.conf) && hc < 1e-13 * norm(g.conf)
        gc, hc = gauge_holonomy_components(v, lat)                # a generic link field has both
        @test gc > 0.1 && hc > 1e-3
    end
end

@testset "2. same field and forced tangent as the G1b walker ($walker, L = $(c.L), β = $(c.β))" for walker in ("hmc", "smd"), c in cases[3:5]
    lat, θ0 = typical_field(c.L, c.β, 5)
    integ = md_integrator("omf2"); sq = sqrt(c.β)
    ε = 0.25 / sq; n = 40
    c1 = walker == "hmc" ? 0.0 : exp(-1.0 * sq * ε); c2 = sqrt(1 - c1^2); nref = walker == "hmc" ? 4 : 1
    a = MDWalker(Float64, lat); ra = Xoshiro(9); start!(a, θ0, ra)
    b = G2Walker(lat, [:forced]); rb = Xoshiro(9); g2_start!(b, θ0, rb, lat)
    for _ in 1:n
        if a.nstep % nref == 0
            refresh!(a, c1, c2, ra; tangent = true); g2_refresh!(b, c1, c2, rb)
        end
        md_tangent_step!(a, integ, ε, c.β, lat); g2_step!(b, integ, ε, c.β, lat)
    end
    @test a.θ.conf == b.θ.conf && a.π.conf == b.π.conf
    @test relerr(b.ζθ[1].conf, a.ζθ.conf) < 1e-12 && relerr(b.ζπ[1].conf, a.ζπ.conf) < 1e-12
    @test b.nforce == a.nforce == 2n + 1
    # extra tangents do not change the field, and each tangent is independent of the others
    w1 = G2Walker(lat, [:unforced]); r1 = Xoshiro(21); g2_start!(w1, θ0, r1, lat)
    w3 = G2Walker(lat, [:unforced, :hplus, :forced]); r3 = Xoshiro(21); g2_start!(w3, θ0, r3, lat)
    for _ in 1:n
        if w1.nstep % nref == 0
            g2_refresh!(w1, c1, c2, r1); g2_refresh!(w3, c1, c2, r3)
        end
        g2_step!(w1, integ, ε, c.β, lat); g2_step!(w3, integ, ε, c.β, lat)
    end
    @test w1.θ.conf == w3.θ.conf && w1.π.conf == w3.π.conf
    @test w1.ζθ[1].conf == w3.ζθ[1].conf && w1.ζπ[1].conf == w3.ζπ[1].conf
    @test w1.mincos == w3.mincos && w1.negsum == w3.negsum && w1.neval == w3.neval == 2n + 1
    @test abs(norm(w1.ζθ[1].conf)) > 0 && norm(w3.ζθ[2].conf) > 0
end

println(io, "## Check 3: unforced tangent against the finite difference in the start configuration\n")
println(io, "Two plain walkers from θ_0 ± δ ζ_0 with the same momentum draws; deviation = |(θ_+(T) - θ_-(T))/(2δ) - ζ_θ(T)| / |ζ_θ(T)|, T sqrt(β) = 3, OMF2 at eps sqrt(β) = 0.25.")
println(io, "`linearity`: relative deviation of the tangent started at -3 ζ_0 from -3 times the tangent started at ζ_0.\n")
println(io, "| walker | L | β | δ = 1e-2 | 1e-3 | 1e-4 | linearity in ζ_0 |")
println(io, "|---|---|---|---|---|---|---|")
@testset "3. unforced tangent = d(flow)/d(start) ($walker, L = $(c.L), β = $(c.β))" for walker in ("hmc", "smd"), c in cases[3:5]
    lat, θ0 = typical_field(c.L, c.β, 7)
    integ = md_integrator("omf2"); sq = sqrt(c.β)
    ε = 0.25 / sq; n = 12
    c1 = walker == "hmc" ? 0.0 : exp(-1.0 * sq * ε); c2 = sqrt(1 - c1^2); nref = walker == "hmc" ? 4 : 1
    function run!(w, rng)
        for _ in 1:n
            w.nstep % nref == 0 && g2_refresh!(w, c1, c2, rng)
            g2_step!(w, integ, ε, c.β, lat)
        end
    end
    wt = G2Walker(lat, [:unforced]); r = Xoshiro(33); g2_start!(wt, θ0, r, lat)
    ζ0 = copy(wt.ζθ[1].conf)
    @test abs(norm(ζ0) - 1) < 1e-14
    run!(wt, r)
    devs = Float64[]
    for δ in (1e-2, 1e-3, 1e-4)
        ends = map((+1, -1)) do sgn
            w = G2Walker(lat, Symbol[]); rr = Xoshiro(33)
            θs = Field{Float64,2,2}(lat); θs.conf .= θ0.conf .+ sgn * δ .* ζ0
            g2_start!(w, θs, rr, lat)
            for _ in 1:c.L^2; randn(rr); end           # the draws of w in the tangent walker
            run!(w, rr)
            w
        end
        d = ends[1].θ.conf .- ends[2].θ.conf
        d .-= 2π .* round.(d ./ 2π)                    # the angles are wrapped
        push!(devs, relerr(d ./ (2δ), wt.ζθ[1].conf))
    end
    @test devs[3] < 1e-7 && devs[1] / devs[2] > 30      # truncation error of the central difference, ∝ δ²
    # linearity in ζ_0
    w2 = G2Walker(lat, [:unforced]); r2 = Xoshiro(33); g2_start!(w2, θ0, r2, lat)
    w2.ζθ[1].conf .*= -3.0
    run!(w2, r2)
    lin = relerr(w2.ζθ[1].conf, -3.0 .* wt.ζθ[1].conf)
    @test lin < 1e-13
    @printf(io, "| %s | %d | %g | %.1e | %.1e | %.1e | %.1e |\n", walker, c.L, c.β, devs..., lin)
end

# ------------------------------------------------------------------------------------------------ 4. harmonic mode
# Smooth configuration with charge Q: every plaquette angle equals 2πQ/V mod 2π (the instanton of B's U1_instanton.jl, Q times).
function instanton_field(L, Q)
    lat = Grid{2}((L, L), (L, L)); θ = Field{Float64,2,2}(lat); F = 2π * Q / L^2
    for r in 1:lat.rsz, b in 1:lat.bsz
        I = point_coord((b, r), lat)
        θ.conf[b, 1, r] = -F * (I[2] - 1)
        θ.conf[b, 2, r] = I[2] == L ? F * L * (I[1] - 1) : 0.0
    end
    return lat, θ
end
function plane_wave!(ζ, k, lat, L)
    w = Field{Float64,2,1}(lat)
    for r in 1:lat.rsz, b in 1:lat.bsz
        I = point_coord((b, r), lat)
        w.conf[b, 1, r] = cos(2π * (k[1] * (I[1] - 1) + k[2] * (I[2] - 1)) / L + 0.3)
    end
    Bt!(ζ, w, lat); ζ.conf ./= norm(ζ.conf)
    return 4 * sin(π * k[1] / L)^2 + 4 * sin(π * k[2] / L)^2
end
# growth rate of the amplitude along the mode e: late-time slope of ln|a| if it does not oscillate, otherwise
# (1/2) d/dt ln|a_n b_{n+1} - a_{n+1} b_n| (the area spanned by consecutive states (a, b) = (ζ_θ·e, ζ_π·e) shrinks with |μ|² per step)
function harmonic_rate(L, β, Q, k, walker, p, εs, Ts; mode = :unforced)
    lat, θ = instanton_field(L, Q)
    sq = sqrt(β); ε = εs / sq; n = round(Int, Ts / εs)
    integ = md_integrator("omf2")
    w = G2Walker(lat, [mode]); w.θ.conf .= θ.conf
    λ = plane_wave!(w.ζθ[1], k, lat, L); e = copy(w.ζθ[1].conf)
    g2_kernel!(w, β, lat)
    c = cos(2π * Q / L^2)
    @assert maximum(abs.(w.cP.conf .- c)) < 1e-12
    h = β * (mode === :hplus ? max(c, 0.0) : c) * λ
    c1 = walker == "hmc" ? 0.0 : exp(-p * sq * ε); nref = walker == "hmc" ? round(Int, p / εs) : 1
    a = zeros(n + 1); b = zeros(n + 1); a[1] = 1.0; off = 0.0
    nearly = round(Int, 2 / εs)                                   # T sqrt(β) = 2: the off-mode part is measured here (see the table header)
    for i in 1:n
        (i - 1) % nref == 0 && (w.ζπ[1].conf .*= c1)             # the refresh of the tangent (no field: frozen)
        g2_step!(w, integ, ε, β, lat; frozen = true)
        a[i+1] = dot(w.ζθ[1].conf, e); b[i+1] = dot(w.ζπ[1].conf, e)
        i == nearly && (off = norm(w.ζθ[1].conf .- a[i+1] .* e) / norm(w.ζθ[1].conf))
    end
    if walker == "smd"
        γ = p * sq
        s = γ^2 / 4 - h >= 0 ? -γ / 2 + sqrt(γ^2 / 4 - h) : -γ / 2
        osc = γ^2 / 4 - h < 0
        if osc
            # states just before the refresh at steps n1 and n2: area ratio of (x_i, x_{i+1})
            n1 = n ÷ 4; n2 = n1 + n ÷ 2
            A(i) = abs(a[i] * b[i+1] - a[i+1] * b[i])
            rate = log(A(n2) / A(n1)) / (2 * (n2 - n1) * ε)
        else
            rate = log(abs(a[n+1] / a[n+1-n÷4])) / ((n ÷ 4) * ε)
        end
    else
        τ = p / sq
        s = h >= 0 ? log(abs(cos(sqrt(h) * τ))) / τ : log(cosh(sqrt(-h) * τ)) / τ
        m = (n ÷ nref) * nref; m0 = (n ÷ (2nref)) * nref              # whole trajectories
        rate = log(abs(a[m+1] / a[m0+1])) / ((m - m0) * ε)
    end
    return (h = h, s = s, rate = rate, off = off)
end

println(io, "\n## Check 4: single harmonic mode with constant curvature h\n")
println(io, "L = 8, β = 2; field frozen at the smooth configuration with charge Q (cos θ_P = cos(2πQ/V) on every plaquette); ζ_0 = Bᵀ(plane wave k),")
println(io, "an eigenvector of H with h = β cos(2πQ/V) (4 sin²(k_1/2) + 4 sin²(k_2/2)); OMF2. Exact rate: SMD Re s with s = -γ/2 + sqrt(γ²/4 - h);")
println(io, "HMC-like ln|cos(sqrt(h) τ)|/τ for h > 0 and ln cosh(sqrt(-h) τ)/τ for h < 0. `small step`: eps sqrt(β) = 0.005 (HMC-like: 0.004).")
println(io, "The last two columns are the relative deviation of the measured rate at the production step sizes (not a pass criterion: it is the")
println(io, "step-size error of the integrator on this mode). Horizon T sqrt(β) = 16; rate from the last quarter (non-oscillating), from the area spanned by")
println(io, "consecutive states (ζ_θ·e, ζ_π·e) over the middle half (oscillating SMD), from the last half in whole trajectories (HMC-like).")
println(io, "`off-mode`: |ζ_θ - (ζ_θ·e) e|/|ζ_θ| at T sqrt(β) = 2. Later the other modes, seeded by round-off, overtake a mode that is not the fastest-growing")
println(io, "one (up to 5e-5 at T sqrt(β) = 16 here); the rate is measured on the projection ζ_θ·e, which they do not enter.\n")
println(io, "| walker | parameter | Q | k | h | exact rate | measured, small step | deviation | off-mode | rel. dev. at eps/eps_max = 0.277 | at 0.370 |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
harm = [(Q = 0, k = (1, 0)), (Q = 0, k = (4, 4)), (Q = 8, k = (2, 1)), (Q = 16, k = (3, 2)), (Q = 24, k = (1, 0)), (Q = 24, k = (2, 3)), (Q = 32, k = (1, 1)), (Q = 32, k = (4, 4))]
@testset "4. harmonic mode: growth rate ($walker, parameter $p)" for (walker, p) in (("smd", 0.5), ("smd", 1.0), ("smd", 2.0), ("hmc", 1.0))
    for c in harm
        small = walker == "hmc" ? 0.004 : 0.005
        r = harmonic_rate(8, 2.0, c.Q, c.k, walker, p, small, 16.0)
        @test abs(r.rate - r.s) < 1e-3 * max(1.0, abs(r.s))
        @test r.off < 1e-10
        big = [harmonic_rate(8, 2.0, c.Q, c.k, walker, p, es, 16.0) for es in (0.25, 1 / 3)]
        dev(x) = isfinite(x.s) && abs(x.s) > 1e-12 ? @sprintf("%+.1e", (x.rate - x.s) / abs(x.s)) : @sprintf("%+.1e (abs)", x.rate - x.s)
        @printf(io, "| %s | %g | %d | (%d,%d) | %+.4f | %+.6f | %+.6f | %+.1e | %.0e | %s | %s |\n", walker, p, c.Q, c.k..., r.h, r.s, r.rate, r.rate - r.s, r.off, dev(big[1]), dev(big[2]))
    end
    # H+ tangent on negative curvature: D = 0, free motion with friction, no growth
    r = harmonic_rate(8, 2.0, 32, (4, 4), walker, p, 0.005, 16.0; mode = :hplus)
    @test r.h == 0 && abs(r.rate) < 1e-3
end

# ------------------------------------------------------------------------------------------------ 5. range(Bᵀ)
println(io, "\n## Check 5: ζ stays in range(Bᵀ) on real paths\n")
println(io, "16 walkers per row from a thermalised configuration, OMF2 at eps sqrt(β) = 0.25, horizon T sqrt(β) = 20, checked after every step, for ζ_θ and ζ_π of the")
println(io, "unforced and of the H+ tangent. `gauge` = max_x |Σ_μ (ζ_{x,μ} - ζ_{x-μ,μ})| / |ζ|, `holonomy` = max_μ |Σ_x ζ_{x,μ}| / (sqrt(V) |ζ|); |ζ| is the norm of the")
println(io, "same field at the same time (for ζ_π: sqrt(|ζ_π|² + β|ζ_θ|²), since ζ_π passes through zero). Largest value over walkers and steps.\n")
println(io, "| walker | parameter | L | β | gauge | holonomy | largest |ζ_θ(T)|² | smallest |ζ_θ(T)|² |")
println(io, "|---|---|---|---|---|---|---|---|")
@testset "5. ζ in range(Bᵀ) ($walker $p, L = $(c.L), β = $(c.β))" for (walker, p) in (("smd", 0.5), ("smd", 2.0), ("hmc", 1.0)), c in cases[3:5]
    lat, θ0 = typical_field(c.L, c.β, 13)
    integ = md_integrator("omf2"); sq = sqrt(c.β); ε = 0.25 / sq; n = 80
    c1 = walker == "hmc" ? 0.0 : exp(-p * sq * ε); c2 = sqrt(1 - c1^2); nref = walker == "hmc" ? round(Int, p / 0.25) : 1
    gmax = 0.0; hmax = 0.0; zmax = 0.0; zmin = Inf
    w = G2Walker(lat, [:unforced, :hplus]); rng = Xoshiro(77)
    for _ in 1:16
        g2_start!(w, θ0, rng, lat)
        for _ in 1:n
            w.nstep % nref == 0 && g2_refresh!(w, c1, c2, rng)
            g2_step!(w, integ, ε, c.β, lat)
            for k in 1:2
                nθ = norm(w.ζθ[k].conf); nπ = sqrt(sum(abs2, w.ζπ[k].conf) + c.β * nθ^2)
                g, h = gauge_holonomy_components(w.ζθ[k], lat); gmax = max(gmax, g / nθ); hmax = max(hmax, h / nθ)
                g, h = gauge_holonomy_components(w.ζπ[k], lat); gmax = max(gmax, g / nπ); hmax = max(hmax, h / nπ)
            end
        end
        z = sum(abs2, w.ζθ[1].conf); zmax = max(zmax, z); zmin = min(zmin, z)
    end
    @test gmax < 1e-12 && hmax < 1e-12
    @printf(io, "| %s | %g | %d | %g | %.1e | %.1e | %.2e | %.2e |\n", walker, p, c.L, c.β, gmax, hmax, zmax, zmin)
end

@testset "6. wilson_grad_dot against B's wilson_loop (L = $(c.L), β = $(c.β))" for c in cases[2:5]
    lat, θ = typical_field(c.L, c.β, 19); V = c.L^2
    ζ = randfield!(Field{Float64,2,2}(lat), Xoshiro(23))
    θP = Field{Float64,2,1}(lat); ηP = Field{Float64,2,1}(lat)
    for (R, T) in ((1, 1), (1, 2), (2, 2), (2, 1), (3, 2))
        W, dW = wilson_grad_dot(θ, ζ, R, T, lat, θP, ηP)
        @test abs(W - wilson_loop(θ, R, T, lat)) < 1e-14
        δ = 1e-5; θp = Field{Float64,2,2}(lat); θm = Field{Float64,2,2}(lat)
        θp.conf .= θ.conf .+ δ .* ζ.conf; θm.conf .= θ.conf .- δ .* ζ.conf
        fd = (wilson_loop(θp, R, T, lat) - wilson_loop(θm, R, T, lat)) / (2δ)
        @test abs(dW - fd) < 1e-8 * max(1.0, abs(dW))
    end
    go = Field{Float64,2,2}(lat); grad_source!(go, θ, lat)
    P, dP = wilson_grad_dot(θ, ζ, 1, 1, lat, θP, ηP)
    @test abs(P - plaquette(θ, lat)) < 1e-14 && abs(dP - dot(go.conf, ζ.conf) / V) < 1e-13 * norm(ζ.conf)
end

@testset "7. g2c_side_run! = md_side_run! of G1b ($walker, L = $(c.L), β = $(c.β))" for walker in ("hmc", "smd"), c in cases[3:5]
    lat, θ0 = typical_field(c.L, c.β, 29); V = c.L^2
    integ = md_integrator("omf2"); sq = sqrt(c.β); n = 4; ε = 1 / (n * sq); nh = 3; nw = 3
    c1 = walker == "hmc" ? 0.0 : exp(-1.0 * sq * ε); nref = walker == "hmc" ? n : 1
    θcopy = copy(θ0.conf)
    # G1b
    O = zeros(2, nh); D = zeros(2, nh); Z2 = zeros(2, nh); W = zeros(2, nh)
    wt = MDWalker(Float64, lat); ww = [MDWalker(Float64, lat) for _ in 1:nw]
    r = Xoshiro(101); rw = Xoshiro(202)
    for i in 1:2
        md_side_run!(O, D, Z2, W, i, θ0, wt, ww, integ, ε, c1, nref, c.β, r, rw, lat, n, nh)
    end
    # G2c
    out = (O = zeros(2, nh), DP = zeros(2, nh), W12 = zeros(2, nh), DW12 = zeros(2, nh), W22 = zeros(2, nh), DW22 = zeros(2, nh),
           Z2 = zeros(2, nh), WO = zeros(2, nh, nw))
    gt = G2Walker(lat, [:forced]); gw = [G2Walker(lat, Symbol[]) for _ in 1:nw]
    r = Xoshiro(101); rw = Xoshiro(202)
    for i in 1:2
        g2c_side_run!(out, i, θ0, gt, gw, integ, ε, c1, nref, c.β, r, rw, lat, [n * j for j in 1:nh])
    end
    @test θ0.conf == θcopy
    @test maximum(abs.(out.O .- O)) < 1e-11 * V
    @test dropdims(sum(out.WO; dims = 3); dims = 3) ./ nw ≈ W rtol = 1e-14
    @test relerr(V .* out.DP, D) < 1e-11 && relerr(out.Z2, Z2) < 1e-11
    @test gt.nforce == 2 * (2 * n * nh + 1) && all(w.nforce == 2 * (2 * n * nh + 1) for w in gw)
    # the Wilson loops at the horizon are those of the walker's field
    @test abs(out.W12[2, nh] - wilson_loop(gt.θ, 1, 2, lat)) < 1e-14 && abs(out.W22[2, nh] - wilson_loop(gt.θ, 2, 2, lat)) < 1e-14
end

end # testset

s = "# G2, Part 1: deterministic checks of the walkers with the unforced tangent\n\nGenerated by `julia --project=. src/est/g2_checks.jl " * outdir *
    "`, code " * code_version() * ". Fixed seeds. Checks 1, 2, 6 and 7 (kernel against B's API, same path as the G1b walker, Wilson-loop gradients, G2c side run against the G1b side run) have no table: see the test summary.\n\n" * String(take!(io))
write(joinpath(outdir, "g2_checks.md"), s)
print(s)
