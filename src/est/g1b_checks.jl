# Deterministic checks of the molecular-dynamics walkers with tangent (gate G1b).
#
# Run from the repository root:
#     julia --project=. src/est/g1b_checks.jl
#
# 1. the list integrators (leapfrog, omf2, omf4) reproduce B's `hmc_trajectory!` without accept/reject for the
#    same momenta, are time-reversible, and cost 1, 2, 5 force evaluations per chained step;
# 2. field with tangent on = field with tangent off, bit for bit (HMC-like and SMD, same draws);
# 3. explicit tangent = Series{Float64,2} tangent (same seed, same momentum draws);
# 4. explicit tangent = finite difference of two walkers at β ± h with the same draws, h = 1e-4, 1e-5, 1e-6:
#    the deviation falls like h² (it is the truncation error of the central difference);
# 5. `md_side_run!`: start configuration untouched, equals a by-hand computation.
# The statistical checks (ΔH against eps, plaquette of the tangent-off field) are in g1b_stat_checks.jl.

using Test, Random, LinearAlgebra, Printf
using Lattice, FormalSeries

include(joinpath(@__DIR__, "SMDTangent.jl"))
using .SMDTangent

const S2 = Series{Float64,2}
relerr(a, b) = norm(a .- b) / max(norm(b), floatmin())
order(f::Field, k) = [x[k] for x in f.conf]
function hot_field(lat, seed)
    θ = Field{Float64,2,2}(lat); hot!(θ, Xoshiro(seed)); return θ
end
# a field typical of the ensemble: a few HMC trajectories from a hot start
function typical_field(L, β, seed)
    lat = Grid{2}((L, L), (L, L)); rng = Xoshiro(seed)
    θ = Field{Float64,2,2}(lat); hot!(θ, rng); π = Field{Float64,2,2}(lat)
    int = omf2(Float64, 1 / 8, 8)
    for _ in 1:30
        hmc_trajectory!(θ, π, int, β, rng, lat)
    end
    return lat, θ
end

integrators = ["leapfrog", "omf2", "omf4"]
cases = [(L = 4, β = 1.0), (L = 4, β = 2.0), (L = 8, β = 1.0), (L = 8, β = 2.0)]

@testset "integrator lists: B's trajectory, reversibility, force count ($name)" for name in integrators
    integ = md_integrator(name)
    @test integ.nforce == Dict("leapfrog" => 1, "omf2" => 2, "omf4" => 5)[name]
    @test count(integ.isp) == integ.nforce + 1
    for c in cases
        lat, θ0 = typical_field(c.L, c.β, 11)
        ε = 0.3 * eps_max(integ, c.β); n = 7; V2 = length(θ0.conf)
        # mine: fresh momentum, full refresh, n steps
        w = MDWalker(Float64, lat); r = Xoshiro(5)
        start!(w, θ0, r); refresh!(w, 0.0, 1.0, r)
        π1 = copy(w.π.conf)
        for _ in 1:n
            md_step!(w, integ, ε, c.β, lat)
        end
        @test w.nforce == n * integ.nforce + 1
        # B's trajectory with the same momenta (its generator skips the draws of π_0)
        rb = Xoshiro(5); for _ in 1:V2; randn(rb); end
        θb = Field{Float64,2,2}(lat); θb.conf .= θ0.conf; πb = Field{Float64,2,2}(lat)
        intb = name == "leapfrog" ? leapfrog(Float64, ε, n) : name == "omf2" ? omf2(Float64, ε, n) : omf4(Float64, ε, n)
        hmc_trajectory!(θb, πb, intb, c.β, rb, lat; accept_reject = false)
        @test relerr(w.θ.conf, θb.conf) < 1e-12
        @test relerr(w.π.conf, πb.conf) < 1e-12
        # reversibility: flip the momenta and integrate back
        w.π.conf .*= -1
        for _ in 1:n
            md_step!(w, integ, ε, c.β, lat)
        end
        @test norm(wrap.(w.θ.conf .- θ0.conf)) < 1e-11 * norm(θ0.conf)
        @test relerr(-w.π.conf, π1) < 1e-11
    end
end

# one walker run: HMC-like (c1 = 0 every n_refresh steps) or SMD (c1 every step)
function run_field!(w, θ0, integ, ε, β, lat, c1, n_refresh, nstep, seed; tangent = false, βstep = β)
    r = Xoshiro(seed); c2 = sqrt(1 - c1^2)
    start!(w, θ0, r)
    for k in 0:nstep-1
        k % n_refresh == 0 && refresh!(w, c1, c2, r; tangent = tangent)
        tangent ? md_tangent_step!(w, integ, ε, β, lat) : md_step!(w, integ, ε, βstep, lat)
    end
    return r
end

variants = [(walker = "hmc", c1 = (ε, β) -> 0.0, nref = n -> n), (walker = "smd", c1 = (ε, β) -> exp(-1.0 * sqrt(β) * ε), nref = n -> 1)]

@testset "tangent on = tangent off (field, bit for bit), $(v.walker) $name" for v in variants, name in integrators
    integ = md_integrator(name)
    for c in cases
        lat, θ0 = typical_field(c.L, c.β, 12)
        ε = 0.3 * eps_max(integ, c.β); n = 6; nstep = 3n
        a = MDWalker(Float64, lat); b = MDWalker(Float64, lat)
        ra = run_field!(a, θ0, integ, ε, c.β, lat, v.c1(ε, c.β), v.nref(n), nstep, 3)
        rb = run_field!(b, θ0, integ, ε, c.β, lat, v.c1(ε, c.β), v.nref(n), nstep, 3; tangent = true)
        @test a.θ.conf == b.θ.conf && a.π.conf == b.π.conf
        @test rand(ra) == rand(rb)
        @test norm(b.ζθ.conf) > 1e-3
        @test a.nforce == b.nforce == nstep * integ.nforce + 1 && b.ntforce == b.nforce && a.ntforce == 0
    end
end

@testset "explicit tangent = Series{Float64,2} tangent, $(v.walker) $name" for v in variants, name in integrators
    integ = md_integrator(name)
    worst = 0.0; worstp = 0.0; worstD = 0.0; nz = Inf
    for c in cases
        lat, θ0 = typical_field(c.L, c.β, 13)
        ε = 0.3 * eps_max(integ, c.β); n = 6; nstep = 4n
        b = MDWalker(Float64, lat)
        run_field!(b, θ0, integ, ε, c.β, lat, v.c1(ε, c.β), v.nref(n), nstep, 7; tangent = true)
        s = MDWalker(S2, lat)
        run_field!(s, θ0, integ, ε, c.β, lat, v.c1(ε, c.β), v.nref(n), nstep, 7; βstep = S2((c.β, 1.0)))
        @test order(s.θ, 1) == b.θ.conf && order(s.π, 1) == b.π.conf            # zeroth order is the Float64 run
        worst = max(worst, relerr(b.ζθ.conf, order(s.θ, 2))); worstp = max(worstp, relerr(b.ζπ.conf, order(s.π, 2)))
        Os = source(s.θ, lat)
        worstD = max(worstD, abs(source_grad_dot(b, lat) - Os[2]) / abs(Os[2])); nz = min(nz, norm(b.ζθ.conf))
    end
    @test worst < 1e-12 && worstp < 1e-12 && worstD < 1e-11 && nz > 1e-3
    @printf("  %s %-8s: max rel dev explicit vs Series: ζ_θ %.1e, ζ_π %.1e, ∇O·ζ %.1e (smallest |ζ_θ| %.3f)\n", v.walker, name, worst, worstp, worstD, nz)
end

@testset "explicit tangent = finite difference at β ± 1e-5 with the same draws, $(v.walker) $name" for v in variants, name in integrators
    integ = md_integrator(name)
    worst = Dict(h => 0.0 for h in (1e-4, 1e-5, 1e-6)); ratio_lo = Inf; ratio_hi = 0.0
    for c in cases
        lat, θ0 = typical_field(c.L, c.β, 14)
        ε = 0.3 * eps_max(integ, c.β); n = max(1, round(Int, 1 / (sqrt(c.β) * ε))); nstep = 3n   # MD time 3/sqrt(β), trajectories of 1/sqrt(β)
        c1 = v.c1(ε, c.β)                                             # the refresh does not depend on β
        b = MDWalker(Float64, lat); p = MDWalker(Float64, lat); m = MDWalker(Float64, lat)
        run_field!(b, θ0, integ, ε, c.β, lat, c1, v.nref(n), nstep, 9; tangent = true)
        dev = Dict{Float64,Float64}()
        for h in (1e-4, 1e-5, 1e-6)
            run_field!(p, θ0, integ, ε, c.β + h, lat, c1, v.nref(n), nstep, 9)
            run_field!(m, θ0, integ, ε, c.β - h, lat, c1, v.nref(n), nstep, 9)
            dev[h] = max(relerr(wrap.(p.θ.conf .- m.θ.conf) ./ (2h), b.ζθ.conf), relerr((p.π.conf .- m.π.conf) ./ (2h), b.ζπ.conf))
            worst[h] = max(worst[h], dev[h])
        end
        if dev[1e-5] > 1e-8                                           # above round-off: the central difference converges like h²
            ratio_lo = min(ratio_lo, dev[1e-4] / dev[1e-5]); ratio_hi = max(ratio_hi, dev[1e-4] / dev[1e-5])
        end
    end
    @test worst[1e-5] < 1e-5                                          # at the prescribed h = 1e-5
    @test worst[1e-6] < 1e-7                                          # and it keeps converging
    @test ratio_lo > 80 && (ratio_hi == 0.0 || ratio_hi < 125)        # deviation ∝ h²: it is the error of the finite difference
    @printf("  %s %-8s: max rel dev finite difference vs explicit (ζ_θ and ζ_π): %.1e at h = 1e-4, %.1e at h = 1e-5, %.1e at h = 1e-6\n", v.walker, name,
            worst[1e-4], worst[1e-5], worst[1e-6])
end

@testset "md_side_run!: start configuration untouched, equals a by-hand computation ($(v.walker))" for v in variants
    integ = md_integrator("omf2"); β = 2.0; ns = 3; nh = 3; nw = 2
    lat, θ0 = typical_field(4, β, 15); ref = copy(θ0.conf)
    ε = 0.3 * eps_max(integ, β); c1 = v.c1(ε, β); nref = v.nref(4); c2 = sqrt(1 - c1^2)
    wt = MDWalker(Float64, lat); ww = [MDWalker(Float64, lat) for _ in 1:nw]
    O = zeros(2, nh); D = zeros(2, nh); Z2 = zeros(2, nh); W = zeros(2, nh)
    md_side_run!(O, D, Z2, W, 2, θ0, wt, ww, integ, ε, c1, nref, β, Xoshiro(8), Xoshiro(9), lat, ns, nh)
    @test θ0.conf == ref
    @test all(iszero, O[1, :]) && all(iszero, W[1, :])
    a = MDWalker(Float64, lat); bs = [MDWalker(Float64, lat) for _ in 1:nw]
    r = Xoshiro(8); rw = Xoshiro(9)
    start!(a, θ0, r)
    for b in bs
        start!(b, θ0, rw)
    end
    for j in 1:nh
        for _ in 1:ns
            a.nstep % nref == 0 && refresh!(a, c1, c2, r; tangent = true)
            md_tangent_step!(a, integ, ε, β, lat)
        end
        @test O[2, j] == source(a.θ, lat) && D[2, j] == source_grad_dot(a, lat) && Z2[2, j] == sum(abs2, a.ζθ.conf)
        acc = 0.0
        for b in bs
            for _ in 1:ns
                b.nstep % nref == 0 && refresh!(b, c1, c2, rw)
                md_step!(b, integ, ε, β, lat)
            end
            acc += source(b.θ, lat)
        end
        @test W[2, j] == acc / nw
    end
    @test wt.nforce == ns * nh * integ.nforce + 1 && wt.ntforce == wt.nforce
    @test all(w.nforce == ns * nh * integ.nforce + 1 && w.ntforce == 0 for w in ww)
end
