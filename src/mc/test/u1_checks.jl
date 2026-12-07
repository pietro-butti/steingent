# Checks of the 2D U(1) module (docs/conventions.md §11, and a few more).
#
# Run from the repository root:
#     julia --project=. src/mc/test/u1_checks.jl
#
# The reference implementation used below is independent of the module: plaquette angles are
# built from Cartesian coordinates with explicit modular arithmetic, and gradient and Hessian
# from a dense incidence matrix B.

using Test, Random, LinearAlgebra, Statistics
using Lattice, FormalSeries

const S2 = Series{Float64,2}
const S3 = Series{Float64,3}

# ------------------------------------------------------------------ helpers (Cartesian reference)

# link index of (x1, x2, μ), plaquette index of (x1, x2); coordinates 1-based
lidx(x1, x2, μ, L1, L2) = (μ - 1) * L1 * L2 + (x2 - 1) * L1 + x1
pidx(x1, x2, L1, L2)    = (x2 - 1) * L1 + x1

# dense incidence matrix: θ_P(x) = θ_{x,1} + θ_{x+1,2} - θ_{x+2,1} - θ_{x,2}
function incidence(L1, L2)
    B = zeros(L1 * L2, 2 * L1 * L2)
    for x2 in 1:L2, x1 in 1:L1
        p = pidx(x1, x2, L1, L2)
        B[p, lidx(x1, x2, 1, L1, L2)]             += 1
        B[p, lidx(mod1(x1 + 1, L1), x2, 2, L1, L2)] += 1
        B[p, lidx(x1, mod1(x2 + 1, L2), 1, L1, L2)] -= 1
        B[p, lidx(x1, x2, 2, L1, L2)]             -= 1
    end
    return B
end

# field <-> Cartesian vector
function to_vec(f::Field{T,2,N}, lat) where {T,N}
    L1, L2 = lat.iL
    v = Vector{T}(undef, N * L1 * L2)
    for r in 1:lat.rsz, b in 1:lat.bsz, μ in 1:N
        I = point_coord((b, r), lat)
        v[lidx(I[1], I[2], μ, L1, L2)] = f.conf[b, μ, r]
    end
    return v
end
function to_field!(f::Field{T,2,N}, v, lat) where {T,N}
    L1, L2 = lat.iL
    for r in 1:lat.rsz, b in 1:lat.bsz, μ in 1:N
        I = point_coord((b, r), lat)
        f.conf[b, μ, r] = v[lidx(I[1], I[2], μ, L1, L2)]
    end
    return f
end
link(T, lat) = Field{T,2,2}(lat)
plaq(T, lat) = Field{T,2,1}(lat)
function random_links(rng, lat; scale = π)
    θ = link(Float64, lat)
    θ.conf .= scale .* (2 .* rand(rng, size(θ.conf)...) .- 1)
    return θ
end
function gaussian_links(rng, lat)
    v = link(Float64, lat); randn!(rng, v.conf); return v
end
dot_f(a, b) = sum(a.conf .* b.conf)
relerr(a, b) = norm(a .- b) / max(norm(b), 1e-300)
series_field(θ, v, lat) = (f = link(S2, lat); f.conf .= [S2((θ.conf[i], v.conf[i])) for i in CartesianIndices(θ.conf)]; f)
order(f, k) = [x.c[k] for x in f.conf]

# charge-one configuration with constant plaquette angle 2π/V
function instanton(lat)
    L1, L2 = lat.iL; F = 2π / (L1 * L2)
    v = zeros(2 * L1 * L2)
    for x2 in 1:L2, x1 in 1:L1
        v[lidx(x1, x2, 1, L1, L2)] = -F * (x2 - 1)
        v[lidx(x1, x2, 2, L1, L2)] = x2 == L2 ? F * L2 * (x1 - 1) : 0.0
    end
    return to_field!(link(Float64, lat), v, lat)
end

lattices = [Grid{2}((4, 4), (4, 4)), Grid{2}((4, 4), (2, 2)), Grid{2}((8, 8), (4, 4)), Grid{2}((6, 4), (3, 2)), Grid{2}((4, 8), (2, 4))]
β = 2.3
rng = Xoshiro(20261207)

@testset "U(1) checks" begin

@testset "definitions against the Cartesian reference ($(lat.iL), blocks $(lat.blk))" for lat in lattices
    L1, L2 = lat.iL; V = L1 * L2
    B = incidence(L1, L2)
    θ = random_links(rng, lat); x = to_vec(θ, lat)
    v = gaussian_links(rng, lat); y = to_vec(v, lat)
    θP = plaq(Float64, lat); plaquette_angles!(θP, θ, lat)
    @test to_vec(θP, lat) ≈ B * x rtol = 1e-14
    @test action(θ, β, lat) ≈ β * sum(1 .- cos.(B * x)) rtol = 1e-13
    @test source(θ, lat) ≈ sum(cos.(B * x)) atol = 1e-12
    @test plaquette(θ, lat) ≈ sum(cos.(B * x)) / V atol = 1e-13
    g = link(Float64, lat); grad_action!(g, θ, β, lat)
    @test relerr(to_vec(g, lat), B' * (β .* sin.(B * x))) < 1e-13
    w = link(Float64, lat); hvp!(w, θ, v, β, lat)
    @test relerr(to_vec(w, lat), B' * ((β .* cos.(B * x)) .* (B * y))) < 1e-13
    go = link(Float64, lat); grad_source!(go, θ, lat)
    @test relerr(go.conf, -g.conf ./ β) < 1e-13
    # structure quoted in the conventions: ‖BBᵀ‖ = 8 (even L), dim ker B = V + 1
    if iseven(L1) && iseven(L2)
        @test maximum(eigvals(Symmetric(B * B'))) ≈ 8 atol = 1e-10
    end
    @test rank(B) == V - 1
end

@testset "independence of the block size" begin
    la, lb = Grid{2}((8, 8), (8, 8)), Grid{2}((8, 8), (2, 4))
    θa = random_links(rng, la); θb = to_field!(link(Float64, lb), to_vec(θa, la), lb)
    @test action(θa, β, la) ≈ action(θb, β, lb) rtol = 1e-13
    @test wilson_loop(θa, 2, 3, la) ≈ wilson_loop(θb, 2, 3, lb) atol = 1e-13
    @test topological_charge(θa, la) ≈ topological_charge(θb, lb) atol = 1e-12
    ga = link(Float64, la); gb = link(Float64, lb)
    grad_action!(ga, θa, β, la); grad_action!(gb, θb, β, lb)
    @test relerr(to_vec(ga, la), to_vec(gb, lb)) < 1e-13
end

@testset "finite differences (§11: 1e-8 relative) $(lat.iL)" for lat in lattices[[1, 3]]
    θ = random_links(rng, lat); v = gaussian_links(rng, lat)
    g = link(Float64, lat); grad_action!(g, θ, β, lat)
    # full gradient, component by component, central differences
    h = 1e-5; gfd = link(Float64, lat); θh = link(Float64, lat)
    for i in eachindex(θ.conf)
        θh.conf .= θ.conf; θh.conf[i] += h; sp = action(θh, β, lat)
        θh.conf .= θ.conf; θh.conf[i] -= h; sm = action(θh, β, lat)
        gfd.conf[i] = (sp - sm) / (2h)
    end
    @test relerr(gfd.conf, g.conf) < 1e-8
    # Hessian-vector product: central difference of the gradient along v
    w = link(Float64, lat); hvp!(w, θ, v, β, lat)
    gp = link(Float64, lat); gm = link(Float64, lat)
    θh.conf .= θ.conf .+ h .* v.conf; grad_action!(gp, θh, β, lat)
    θh.conf .= θ.conf .- h .* v.conf; grad_action!(gm, θh, β, lat)
    @test relerr((gp.conf .- gm.conf) ./ (2h), w.conf) < 1e-8
    # source gradient
    go = link(Float64, lat); grad_source!(go, θ, lat)
    θh.conf .= θ.conf .+ h .* v.conf; op = source(θh, lat)
    θh.conf .= θ.conf .- h .* v.conf; om = source(θh, lat)
    @test (op - om) / (2h) ≈ dot_f(go, v) rtol = 1e-8
    println("  FD $(lat.iL): grad rel err ", relerr(gfd.conf, g.conf), ", hvp rel err ", relerr((gp.conf .- gm.conf) ./ (2h), w.conf))
end

@testset "FormalSeries derivatives of the action $(lat.iL)" for lat in lattices[[2, 3]]
    θ = random_links(rng, lat); v = gaussian_links(rng, lat)
    g = link(Float64, lat); grad_action!(g, θ, β, lat)
    w = link(Float64, lat); hvp!(w, θ, v, β, lat)
    # S(θ + t v) = S + t <∇S, v> + t²/2 <v, Hv> + ...
    θ3 = link(S3, lat); θ3.conf .= [S3((θ.conf[i], v.conf[i], 0.0)) for i in CartesianIndices(θ.conf)]
    s = action(θ3, β, lat)
    @test s.c[1] ≈ action(θ, β, lat) rtol = 1e-14
    @test s.c[2] ≈ dot_f(g, v) rtol = 1e-12
    @test s.c[3] ≈ dot_f(v, w) / 2 rtol = 1e-12
    # ∇S(θ + t v) = ∇S + t Hv
    θ2 = series_field(θ, v, lat); g2 = link(S2, lat); grad_action!(g2, θ2, β, lat)
    @test relerr(order(g2, 1), g.conf) < 1e-14
    @test relerr(order(g2, 2), w.conf) < 1e-13
    # derivative with respect to β:  dS/dβ = S/β,  d∇S/dβ = ∇S/β = -∇O
    βs = S2((β, 1.0)); θ0 = series_field(θ, link(Float64, lat) |> f -> (fill!(f.conf, 0.0); f), lat)
    @test action(θ0, βs, lat).c[2] ≈ action(θ, β, lat) / β rtol = 1e-13
    grad_action!(g2, θ0, βs, lat); go = link(Float64, lat); grad_source!(go, θ, lat)
    @test relerr(order(g2, 2), -go.conf) < 1e-13
end

@testset "gauge invariance, gauge directions, symmetry of H $(lat.iL)" for lat in lattices[[2, 3, 4]]
    L1, L2 = lat.iL
    θ = random_links(rng, lat); v = gaussian_links(rng, lat)
    α = plaq(Float64, lat); α.conf .= 2π .* randn(rng, size(α.conf)...)
    θg = link(Float64, lat); θg.conf .= θ.conf; gauge_transform!(θg, α, lat)
    @test action(θg, β, lat) ≈ action(θ, β, lat) rtol = 1e-12
    @test source(θg, lat) ≈ source(θ, lat) atol = 1e-11
    @test topological_charge(θg, lat) ≈ topological_charge(θ, lat) atol = 1e-10
    for (R, T) in ((1, 1), (1, 2), (2, 2), (3, 2), (L2, L1))
        @test wilson_loop(θg, R, T, lat) ≈ wilson_loop(θ, R, T, lat) atol = 1e-11
    end
    # the same after wrapping the links to (-π, π]
    wrap!(θg, lat)
    @test all(x -> -π < x <= π, θg.conf)
    @test action(θg, β, lat) ≈ action(θ, β, lat) rtol = 1e-12
    @test topological_charge(θg, lat) ≈ topological_charge(θ, lat) atol = 1e-10
    @test wilson_loop(θg, 2, 2, lat) ≈ wilson_loop(θ, 2, 2, lat) atol = 1e-11
    # gauge directions (and the two holonomies): ∇S ⊥ them, H annihilates them
    g = link(Float64, lat); grad_action!(g, θ, β, lat); w = link(Float64, lat)
    dirs = Field{Float64,2,2}[]
    d = link(Float64, lat); fill!(d.conf, 0.0); gauge_transform!(d, α, lat); push!(dirs, d)
    for μ in 1:2
        d = link(Float64, lat); fill!(d.conf, 0.0); d.conf[:, μ, :] .= 1.0; push!(dirs, d)
    end
    for d in dirs
        @test abs(dot_f(g, d)) < 1e-10 * norm(g.conf) * norm(d.conf)
        hvp!(w, θ, d, β, lat)
        @test norm(w.conf) < 1e-10 * β * norm(d.conf)
    end
    # H is symmetric
    u = gaussian_links(rng, lat); wu = link(Float64, lat)
    hvp!(w, θ, v, β, lat); hvp!(wu, θ, u, β, lat)
    @test dot_f(u, w) ≈ dot_f(v, wu) rtol = 1e-11
    @test_throws ArgumentError hvp!(v, θ, v, β, lat)
end

@testset "topological charge" begin
    for lat in lattices
        for _ in 1:20
            θ = random_links(rng, lat); Q = topological_charge(θ, lat)
            @test abs(Q - round(Q)) < 1e-10
        end
        inst = instanton(lat)
        @test topological_charge(inst, lat) ≈ 1 atol = 1e-10
        inst.conf .*= -1
        @test topological_charge(inst, lat) ≈ -1 atol = 1e-10
        cold = link(Float64, lat); cold!(cold)
        @test topological_charge(cold, lat) == 0
        # a small fluctuation on top of the instanton does not change Q
        inst.conf .= -inst.conf .+ 0.01 .* randn(rng, size(inst.conf)...)
        @test topological_charge(inst, lat) ≈ 1 atol = 1e-10
    end
end

@testset "Wilson loops: Stokes and special cases" begin
    lat = lattices[3]; L1, L2 = lat.iL
    θ = random_links(rng, lat); x = to_vec(θ, lat)
    @test wilson_loop(θ, 1, 1, lat) ≈ plaquette(θ, lat) atol = 1e-13
    # link sum around the rectangle, in Cartesian coordinates
    function loop_reference(R, T)
        s = 0.0
        for x2 in 1:L2, x1 in 1:L1
            Φ = 0.0
            for t in 0:T-1
                Φ += x[lidx(mod1(x1 + t, L1), x2, 1, L1, L2)] - x[lidx(mod1(x1 + t, L1), mod1(x2 + R, L2), 1, L1, L2)]
            end
            for r in 0:R-1
                Φ += x[lidx(mod1(x1 + T, L1), mod1(x2 + r, L2), 2, L1, L2)] - x[lidx(x1, mod1(x2 + r, L2), 2, L1, L2)]
            end
            s += cos(Φ)
        end
        return s / (L1 * L2)
    end
    for (R, T) in ((1, 2), (2, 1), (2, 2), (3, 2), (2, 5))
        @test wilson_loop(θ, R, T, lat) ≈ loop_reference(R, T) atol = 1e-12
    end
    @test_throws ArgumentError wilson_loop(θ, 0, 1, lat)
end

@testset "wrap" begin
    @test wrap(Float64(π)) == Float64(π)
    @test wrap(-Float64(π)) == Float64(π)
    @test wrap(π) ≈ π && wrap(7) ≈ 7 - 2π
    @test wrap(3π + 0.1) ≈ -π + 0.1
    @test wrap(0.3) == 0.3
    s = wrap(S2((7.0, 0.4)))
    @test s.c[1] ≈ 7.0 - 2π && s.c[2] == 0.4
end

# ---------------------------------------------------------------- molecular dynamics

integrators(T, ε, n) = (leapfrog(T, ε, n), omf2(T, ε, n), omf4(T, ε, n))

@testset "integrators: reversibility, order, cost" begin
    lat = lattices[3]
    θ0 = random_links(rng, lat; scale = 1.0); π0 = gaussian_links(rng, lat)
    for (k, name) in enumerate(("leapfrog", "omf2", "omf4"))
        ws = U1Workspace(Float64, lat)
        errs = Float64[]
        for n in (10, 20)
            int = integrators(Float64, 1.0 / n, n)[k]
            θ = link(Float64, lat); p = link(Float64, lat); θ.conf .= θ0.conf; p.conf .= π0.conf
            H0 = hamiltonian(θ, p, β, lat)
            ws.nforce[] = 0
            Lattice.U1._integrate!(θ, p, int, n, β, lat, ws)
            push!(errs, abs(hamiltonian(θ, p, β, lat) - H0))
            @test ws.nforce[] == n * (length(int.r) - 1) + 1          # leapfrog n+1, omf2 2n+1, omf4 5n+1
            p.conf .*= -1
            Lattice.U1._integrate!(θ, p, int, n, β, lat, ws)
            @test relerr(θ.conf, θ0.conf) < 1e-11
            @test relerr(-p.conf, π0.conf) < 1e-11
        end
        ratio = errs[1] / errs[2]
        println("  $name: |ΔH| at ε = 0.1, 0.05: ", errs, "  ratio ", ratio)
        k <= 2 ? (@test 2.5 < ratio < 6.5) : (@test 8 < ratio < 40)       # ε² and ε⁴
    end
end

# Explicit reference for one step I_ε and its linearisation (docs/conventions.md §6):
#   I_p: π → π - h ∇S,  ζ_π → ζ_π - h (H ζ_θ - ∇O);   I_q: θ → θ + h π,  ζ_θ → ζ_θ + h ζ_π
# written without merging momentum updates, with the coefficients spelled out.
function reference_step!(θ, p, ζθ, ζp, name, ε, β, lat)
    g = link(Float64, lat); w = link(Float64, lat); go = link(Float64, lat)
    function P(h)
        grad_action!(g, θ, β, lat); hvp!(w, θ, ζθ, β, lat); grad_source!(go, θ, lat)
        p.conf .-= h .* g.conf
        ζp.conf .-= h .* (w.conf .- go.conf)
    end
    function Qs(h)
        θ.conf .+= h .* p.conf
        ζθ.conf .+= h .* ζp.conf
    end
    if name == "leapfrog"
        P(ε / 2); Qs(ε); P(ε / 2)
    elseif name == "omf2"
        r1 = 0.1931833275037836
        P(r1 * ε); Qs(ε / 2); P((1 - 2r1) * ε); Qs(ε / 2); P(r1 * ε)
    else
        r1, r2, r3, r4 = 0.08398315262876693, 0.25397851084105950, 0.68223653357190910, -0.03230286765269967
        r5 = 0.5 - r1 - r3; r6 = 1 - 2 * (r2 + r4)
        P(r1 * ε); Qs(r2 * ε); P(r3 * ε); Qs(r4 * ε); P(r5 * ε); Qs(r6 * ε)
        P(r5 * ε); Qs(r4 * ε); P(r3 * ε); Qs(r2 * ε); P(r1 * ε)
    end
end

@testset "tangent: automatic (Series) against explicit (hvp!, grad_source!), $name" for (k, name) in enumerate(("leapfrog", "omf2", "omf4"))
    lat = lattices[2]; ε = 0.08; γ = 0.7; nstep = 60
    θ0 = random_links(rng, lat; scale = 1.5)
    βs = S2((β, 1.0))
    c1 = exp(-γ * ε); c2 = sqrt(1 - c1^2)

    # --- SMD without accept/reject
    θs = series_field(θ0, (f = link(Float64, lat); fill!(f.conf, 0.0); f), lat)
    ps = link(S2, lat); fill!(ps.conf, zero(S2))
    wss = U1Workspace(S2, lat); rs = Xoshiro(99)
    θ = link(Float64, lat); θ.conf .= θ0.conf
    p = link(Float64, lat); ζθ = link(Float64, lat); ζp = link(Float64, lat)
    fill!(p.conf, 0.0); fill!(ζθ.conf, 0.0); fill!(ζp.conf, 0.0)
    rr = Xoshiro(99)
    dHs = 0.0
    for _ in 1:nstep
        dH, acc = smd_step!(θs, ps, integrators(S2, ε, 1)[k], γ, βs, rs, lat; accept_reject = false, ws = wss)
        @test acc
        dHs = dH
        for i in eachindex(p.conf)
            p.conf[i] = c1 * p.conf[i] + c2 * randn(rr)
            ζp.conf[i] *= c1
        end
        reference_step!(θ, p, ζθ, ζp, name, ε, β, lat)
        wrap!(θ, lat)
    end
    @test relerr(order(θs, 1), θ.conf) < 1e-11
    @test relerr(order(ps, 1), p.conf) < 1e-11
    @test relerr(order(θs, 2), ζθ.conf) < 1e-10
    @test relerr(order(ps, 2), ζp.conf) < 1e-10
    @test norm(ζθ.conf) > 1e-3                      # the tangent is not trivially zero
    @test dHs isa S2
    println("  SMD $name: |ζθ| = ", norm(ζθ.conf), ", rel dev Series vs explicit: ", relerr(order(θs, 2), ζθ.conf))
    # the tangent has no gauge component: ζθ ∈ range(Bᵀ) ⊥ gauge directions
    α = plaq(Float64, lat); randn!(rng, α.conf)
    d = link(Float64, lat); fill!(d.conf, 0.0); gauge_transform!(d, α, lat)
    @test abs(dot_f(ζθ, d)) < 1e-10 * norm(ζθ.conf) * norm(d.conf)

    # --- the same in Float64: zeroth order of the Series run is the Float64 run
    θf = link(Float64, lat); θf.conf .= θ0.conf; pf = link(Float64, lat); fill!(pf.conf, 0.0); rf = Xoshiro(99)
    for _ in 1:nstep
        smd_step!(θf, pf, integrators(Float64, ε, 1)[k], γ, β, rf, lat; accept_reject = false)
    end
    @test relerr(order(θs, 1), θf.conf) < 1e-11

    # --- HMC trajectory without accept/reject: momenta tangent reset at each refresh
    n = 5
    θs = series_field(θ0, (f = link(Float64, lat); fill!(f.conf, 0.0); f), lat); rs = Xoshiro(5)
    θ.conf .= θ0.conf; fill!(ζθ.conf, 0.0); rr = Xoshiro(5)
    for _ in 1:8
        hmc_trajectory!(θs, ps, integrators(S2, ε, n)[k], βs, rs, lat; accept_reject = false, ws = wss)
        for i in eachindex(p.conf)
            p.conf[i] = randn(rr); ζp.conf[i] = 0.0
        end
        for _ in 1:n
            reference_step!(θ, p, ζθ, ζp, name, ε, β, lat)
        end
        wrap!(θ, lat)
    end
    @test relerr(order(θs, 1), θ.conf) < 1e-11
    @test relerr(order(θs, 2), ζθ.conf) < 1e-10
    @test relerr(order(ps, 2), ζp.conf) < 1e-10
end

@testset "every API function runs with Series{Float64,2}; accept/reject on the zeroth order" begin
    lat = lattices[2]; βs = S2((β, 1.0))
    θ0 = random_links(rng, lat; scale = 1.0); v0 = gaussian_links(rng, lat)
    θs = series_field(θ0, v0, lat); vs = series_field(v0, θ0, lat)
    θP = plaq(S2, lat); g = link(S2, lat); w = link(S2, lat)
    plaquette_angles!(θP, θs, lat)
    @test action(θs, βs, lat) isa S2
    grad_action!(g, θs, βs, lat); hvp!(w, θs, vs, βs, lat)
    @test source(θs, lat) isa S2
    grad_source!(g, θs, lat)
    @test plaquette(θs, lat) isa S2
    @test wilson_loop(θs, 2, 2, lat) isa S2
    @test wilson_loop(θs, 2, 2, lat).c[1] ≈ wilson_loop(θ0, 2, 2, lat)
    @test topological_charge(θs, lat) == topological_charge(θ0, lat)
    θw = series_field(θ0, v0, lat); θw.conf .= θw.conf .+ 2π; wrap!(θw, lat)
    @test relerr(order(θw, 1), θ0.conf) < 1e-14 && order(θw, 2) == v0.conf
    # Float64 fields with a Series coupling need Series outputs
    gF = link(S2, lat); grad_action!(gF, θ0, βs, lat)
    @test relerr(order(gF, 2), order(gF, 1) ./ β) < 1e-14
    # mixed: Float64 configuration, Series direction
    hvp!(w, θ0, vs, β, lat)
    wf = link(Float64, lat); hvp!(wf, θ0, v0, β, lat)
    @test relerr(order(w, 1), wf.conf) < 1e-14

    # with accept/reject the Series run follows the Float64 run exactly (same random numbers)
    for (k, name) in enumerate(("leapfrog", "omf2", "omf4")), smd in (true, false)
        ε = 0.45                                          # coarse on purpose: some rejections
        θs = series_field(θ0, (f = link(Float64, lat); fill!(f.conf, 0.0); f), lat)
        ps = link(S2, lat); fill!(ps.conf, zero(S2))
        θf = link(Float64, lat); θf.conf .= θ0.conf; pf = link(Float64, lat); fill!(pf.conf, 0.0)
        rs = Xoshiro(3); rf = Xoshiro(3); nacc = 0; N = 200; same = true
        for _ in 1:N
            if smd
                _, a1 = smd_step!(θs, ps, integrators(S2, ε, 1)[k], 0.5, βs, rs, lat)
                _, a2 = smd_step!(θf, pf, integrators(Float64, ε, 1)[k], 0.5, β, rf, lat)
            else
                _, a1 = hmc_trajectory!(θs, ps, integrators(S2, ε, 3)[k], βs, rs, lat)
                _, a2 = hmc_trajectory!(θf, pf, integrators(Float64, ε, 3)[k], β, rf, lat)
            end
            same &= a1 == a2; nacc += a1
        end
        @test same
        @test relerr(order(θs, 1), θf.conf) < 1e-10
        @test all(isfinite, order(θs, 2))
        @test all(x -> -π < x <= π, θf.conf)
        k == 1 && @test 0 < nacc < N                      # both branches of accept/reject were taken
    end
end

@testset "rejection restores the fields and flips the momenta" begin
    lat = lattices[2]
    for T in (Float64, S2)
        θ = link(T, lat); hot!(θ, Xoshiro(1)); θ.conf .= wrap.(θ.conf)
        p = link(T, lat); fill!(p.conf, zero(T))
        θ0 = copy(θ.conf)
        int = leapfrog(T, 50.0, 1)                        # absurd step: ΔH is huge, always rejected
        ws = U1Workspace(T, lat)
        dH, acc = smd_step!(θ, p, int, 0.0, 30.0, Xoshiro(2), lat; ws = ws)      # γ = 0: momenta unchanged by the refresh
        @test !acc || zeroth(dH) < 0
        if !acc
            @test θ.conf == θ0
            @test all(iszero ∘ zeroth, p.conf)
        end
        fill!(p.conf, one(T)); p0 = copy(p.conf)
        dH, acc = smd_step!(θ, p, int, 0.0, 30.0, Xoshiro(4), lat; ws = ws)
        if !acc
            @test θ.conf == θ0
            @test p.conf == -1 .* p0
        end
    end
end

# ---------------------------------------------------------------- statistics (short runs, fixed seeds)

# exact torus plaquette (1/V) ∂_β ln Σ_n I_n(β)^V, with I_n from its integral representation
function torus_plaquette(β, V; nmax = 30, M = 4000)
    t = range(0, π, length = M + 1)
    # e^{-β} I_n(β) = (1/π) ∫_0^π e^{β(cos t - 1)} cos(nt) dt, trapezoidal rule (periodic integrand)
    bessel(n) = (f = exp.(β .* (cos.(t) .- 1)) .* cos.(n .* t); (f[1] / 2 + sum(f[2:end-1]) + f[end] / 2) / M)
    I  = [bessel(abs(n)) for n in -nmax-1:nmax+1]
    In = I[2:end-1]; dI = (I[1:end-2] .+ I[3:end]) ./ 2
    return sum(In .^ (V - 1) .* dI) / sum(In .^ V)
end

function binned(x; nbin = 50)
    m = length(x) ÷ nbin
    b = [mean(@view x[(i-1)*m+1:i*m]) for i in 1:nbin]
    return mean(b), std(b) / sqrt(nbin)
end

@testset "exact torus plaquette helper" begin
    @test torus_plaquette(2.0, 16) ≈ 0.6992519268 atol = 2e-10      # reference/u1_exact.md
    @test torus_plaquette(8.0, 64) ≈ 0.9354770909 atol = 2e-10
end

@testset "HMC and SMD sample the torus plaquette (short runs)" begin
    # HMC, L = 4
    for (βr, nmd) in ((1.0, 5), (4.0, 8))
        meta, obs = run_hmc(L1 = 4, L2 = 4, B1 = 2, B2 = 2, beta = βr, seed = 11, n_therm = 2000, n_traj = 60000, n_md = nmd)
        exact = torus_plaquette(βr, 16)
        for key in ("plaq", "plaq_g", "plaq_h")
            m, e = binned(obs[key])
            println("  HMC L=4 β=$βr $key: ", m, " ± ", e, "   exact ", exact, "   pull ", (m - exact) / e)
            @test abs(m - exact) < 4e
        end
        @test meta["acceptance"] > 0.8
    end
    # SMD with accept/reject, L = 4, β = 2
    lat = Grid{2}((4, 4), (4, 4)); βr = 2.0; exact = torus_plaquette(βr, 16)
    for (name, int) in (("omf2", omf2(Float64, 0.25, 1)), ("leapfrog", leapfrog(Float64, 0.2, 1)))
        θ = link(Float64, lat); cold!(θ); p = link(Float64, lat); fill!(p.conf, 0.0)
        ws = U1Workspace(Float64, lat); r = Xoshiro(21); N = 400000
        x = Vector{Float64}(undef, N); nacc = 0
        for i in 1:N+5000
            _, acc = smd_step!(θ, p, int, 0.5, βr, r, lat; ws = ws)
            i > 5000 && (x[i-5000] = plaquette(θ, lat); nacc += acc)
        end
        m, e = binned(x)
        println("  SMD L=4 β=$βr $name γ=0.5: ", m, " ± ", e, "   exact ", exact, "   pull ", (m - exact) / e, "   acceptance ", nacc / N)
        @test abs(m - exact) < 4e
    end
end

@testset "instanton update" begin
    lat = lattices[3]; V = prod(lat.iL); F = 2π / V
    θ = random_links(rng, lat); wrap!(θ, lat)
    θP0 = plaq(Float64, lat); θP1 = plaq(Float64, lat)
    r = Xoshiro(8); nacc = 0
    for _ in 1:200
        plaquette_angles!(θP0, θ, lat); Q0 = topological_charge(θ, lat)
        s = instanton_hit!(θ, 0.05, r, lat)                    # small β: most proposals are accepted
        plaquette_angles!(θP1, θ, lat)
        @test s in (-1, 0, 1)
        @test maximum(abs, cos.(θP1.conf) .- cos.(θP0.conf .+ s * F)) < 1e-12      # every plaquette angle shifts by sF
        @test maximum(abs, sin.(θP1.conf) .- sin.(θP0.conf .+ s * F)) < 1e-12
        # Q changes by s, minus one unit for every reduced plaquette angle pushed across ±π
        ncross = s == 1 ? count(x -> wrap(x) > π - F, θP0.conf) : s == -1 ? count(x -> wrap(x) <= -π + F, θP0.conf) : 0
        @test topological_charge(θ, lat) ≈ Q0 + s * (1 - ncross) atol = 1e-9
        @test all(x -> -π < x <= π, θ.conf)
        nacc += abs(s)
    end
    @test 100 < nacc < 200
    # smooth configuration: Q changes by exactly s
    θ.conf .= 0.05 .* randn(rng, size(θ.conf)...); Q = 0
    for _ in 1:50
        Q += instanton_hit!(θ, 0.05, r, lat)
        abs(Q) <= 6 && @test topological_charge(θ, lat) ≈ Q atol = 1e-9
    end
    # Series: same decisions as the Float64 run, tangent untouched
    θ0 = random_links(rng, lat); v0 = gaussian_links(rng, lat); wrap!(θ0, lat)
    θs = series_field(θ0, v0, lat); r1 = Xoshiro(9); r2 = Xoshiro(9)
    for _ in 1:20
        @test instanton_hit!(θs, S2((0.3, 1.0)), r1, lat) == instanton_hit!(θ0, 0.3, r2, lat)
    end
    @test relerr(order(θs, 1), θ0.conf) < 1e-12 && order(θs, 2) == v0.conf
    # L = 8, β = 8: HMC alone never changes Q; with the instanton update <Q²>/V and the plaquette are right
    meta, obs = run_hmc(L1 = 8, L2 = 8, beta = 8.0, seed = 5, n_therm = 2000, n_traj = 100000, n_md = 8, instanton = true)
    m, e = binned(obs["Q"] .^ 2 ./ 64); exact = 0.002621422077                 # reference/u1_exact.md
    println("  HMC+instanton L=8 β=8: chi_t = ", m, " ± ", e, "   exact ", exact, "   pull ", (m - exact) / e,
            "   instanton acceptance ", meta["instanton_acceptance"])
    @test abs(m - exact) < 4e
    m, e = binned(obs["plaq"]); exact = torus_plaquette(8.0, 64)
    println("  HMC+instanton L=8 β=8: plaq  = ", m, " ± ", e, "   exact ", exact, "   pull ", (m - exact) / e)
    @test abs(m - exact) < 4e
end

@testset "configuration and ensemble files" begin
    lat = lattices[2]; dir = mktempdir()
    meta, obs = run_hmc(L1 = 4, L2 = 4, B1 = 2, B2 = 2, beta = 1.0, seed = 3, n_therm = 10, n_traj = 50, n_md = 4,
                        outdir = dir, code_version = "test", n_save = 25)
    @test sort(readdir(dir)) == ["u1_L4x4_b1.0_s3_00000025.jld2", "u1_L4x4_b1.0_s3_00000050.jld2",
                                 "u1_L4x4_b1.0_s3_ens.jld2", "u1_L4x4_b1.0_s3_last.jld2"]
    m2, o2 = load_ensemble(joinpath(dir, "u1_L4x4_b1.0_s3_ens.jld2"))
    @test o2["plaq"] == obs["plaq"] && m2["seed"] == 3 && m2["code_version"] == "test"
    for key in ("beta", "L1", "L2", "B1", "B2", "bc", "algorithm", "integrator", "gamma", "eps", "n_md", "seed",
                "code_version", "acceptance", "n_therm", "n_skip")
        @test haskey(m2, key)
    end
    θ, m3 = load_config(joinpath(dir, "u1_L4x4_b1.0_s3_last.jld2"), lat)
    @test plaquette(θ, lat) ≈ obs["plaq"][end] atol = 1e-13
    @test size(θ.conf) == (lat.bsz, 2, lat.rsz)
    # same seed, same result
    meta_b, obs_b = run_hmc(L1 = 4, L2 = 4, B1 = 2, B2 = 2, beta = 1.0, seed = 3, n_therm = 10, n_traj = 50, n_md = 4)
    @test obs_b["plaq"] == obs["plaq"]
end

@testset "generate_configs and the command-line program u1_main.jl" begin
    common = (L1 = 4, L2 = 4, B1 = 2, B2 = 2, beta = 2.0, seed = 7, integrator = "omf2", accept_reject = true,
              instanton = true, start = "cold", n_therm = 200, n_skip = 10, verbose = false)
    exact = torus_plaquette(2.0, 16)
    for (alg, eps, n_md, gamma) in (("hmc", 0.2, 5, Inf), ("smd", 0.25, 4, 0.5))
        dir = mktempdir()
        meta, obs = generate_configs(; common..., algorithm = alg, eps = eps, n_md = n_md, gamma = gamma, n_conf = 2000, outdir = dir)
        @test length(readdir(dir)) == 2001
        m, e = binned(obs["plaq"])
        println("  generate_configs $alg: plaq = ", m, " ± ", e, "   exact ", exact, "   pull ", (m - exact) / e, "   acceptance ", meta["acceptance"])
        @test abs(m - exact) < 4e
        @test meta["grad_evals_per_update"] == (alg == "hmc" ? 2 * n_md + 1 : 3 * n_md)
        lat = Grid{2}((4, 4), (2, 2))
        θ, cm = load_config(joinpath(dir, "u1_L4x4_b2.0_s7_002000.jld2"), lat)
        @test plaquette(θ, lat) ≈ obs["plaq"][end] atol = 1e-13
        @test cm["index"] == 2000 && cm["algorithm"] == alg * "+instanton" && cm["gamma"] == gamma && cm["eps"] == eps
        @test all(x -> -π < x <= π, θ.conf)
    end
    @test_throws ArgumentError generate_configs(; common..., algorithm = "hmc", eps = 0.2, n_md = 5, gamma = 0.5, n_conf = 1, outdir = mktempdir())
    @test_throws ArgumentError generate_configs(; common..., B1 = 3, algorithm = "hmc", eps = 0.2, n_md = 5, gamma = Inf, n_conf = 1, outdir = mktempdir())

    # command line: same flags, same seed -> identical files; continuation from a file; errors
    main = joinpath(@__DIR__, "..", "u1_main.jl")
    jl(args) = `$(Base.julia_cmd()) --project=$(Base.active_project()) $main $args`
    base = ["--L", "4", "--B", "2", "--beta", "2.0", "--seed", "3", "--algorithm", "smd", "--gamma=0.5", "--integrator", "omf2",
            "--eps", "0.25", "--n-md", "4", "--accept-reject", "true", "--instanton", "false", "--n-therm", "10",
            "--n-conf", "3", "--n-skip", "2", "--verbose", "false"]
    d1 = mktempdir(); d2 = mktempdir(); d3 = mktempdir()
    run(pipeline(jl(vcat(base, ["--start", "cold", "--outdir", d1])), stdout = devnull))
    run(pipeline(jl(vcat(base, ["--start", "cold", "--outdir", d2])), stdout = devnull))
    @test readdir(d1) == ["u1_L4x4_b2.0_s3_000001.jld2", "u1_L4x4_b2.0_s3_000002.jld2", "u1_L4x4_b2.0_s3_000003.jld2", "u1_L4x4_b2.0_s3_ens.jld2"]
    lat = Grid{2}((4, 4), (2, 2))
    θ1, m1 = load_config(joinpath(d1, "u1_L4x4_b2.0_s3_000003.jld2"), lat)
    θ2, _  = load_config(joinpath(d2, "u1_L4x4_b2.0_s3_000003.jld2"), lat)
    @test θ1.conf == θ2.conf
    for key in ("beta", "L1", "L2", "B1", "B2", "bc", "algorithm", "integrator", "gamma", "eps", "n_md", "seed",
                "code_version", "acceptance", "n_therm", "n_skip", "command")
        @test haskey(m1, key)
    end
    run(pipeline(jl(vcat(base, ["--start", joinpath(d1, "u1_L4x4_b2.0_s3_000003.jld2"), "--outdir", d3])), stdout = devnull))
    @test length(readdir(d3)) == 4
    bad(args) = !success(pipeline(jl(args), stdout = devnull, stderr = devnull))
    @test bad(base)                                                        # --start and --outdir missing
    @test bad(vcat(base, ["--start", "cold", "--outdir", d1]))               # would overwrite an existing ensemble
    @test bad(vcat(base, ["--start", "cold", "--outdir", d3, "--tau", "1"]))    # unknown flag
    @test bad(vcat(replace(base, "smd" => "hmc"), ["--start", "cold", "--outdir", d3]))   # gamma with hmc
    @test bad(vcat(replace(base, "0.25" => "abc"), ["--start", "cold", "--outdir", d3]))  # not a number
end

end
