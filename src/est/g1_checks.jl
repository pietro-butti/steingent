# Deterministic checks of the Langevin dynamics with tangent (gate G1).
#
# Run from the repository root:
#     julia --project=. src/est/g1_checks.jl
#
# 1. tangent off = tangent on for the field (bit for bit, same seed);
# 2. explicit linearised tangent = automatic tangent from Series{Float64,2} (same seed, same noise);
# 3. explicit tangent = finite difference of twin walkers at β ± h with shared noise;
# 4. the measured tangent term ∇O·ζ equals the first-order coefficient of O(θ_series);
# 5. run_langevin: reproducible, main chain independent of tangent / walkers / shortcut,
#    measurements of the first segment equal a by-hand computation.

using Test, Random, LinearAlgebra, Printf
using Lattice, FormalSeries

include(joinpath(@__DIR__, "LangevinTangent.jl"))
using .LangevinTangent

const S2 = Series{Float64,2}

relerr(a, b) = norm(a .- b) / max(norm(b), floatmin())
order(f::Field, k) = [x[k] for x in f.conf]

function hot_field(lat, seed)
    θ = Field{Float64,2,2}(lat)
    hot!(θ, Xoshiro(seed))
    return θ
end

cases = [(L = 4, β = 1.0, δ = 0.02, n = 200), (L = 4, β = 2.0, δ = 0.02, n = 200),
         (L = 8, β = 1.0, δ = 0.01, n = 400), (L = 8, β = 2.0, δ = 0.04, n = 100)]

@testset "tangent off = tangent on (field, bit for bit), L=$(c.L) β=$(c.β) δ=$(c.δ)" for c in cases
    lat = Grid{2}((c.L, c.L), (c.L, c.L))
    θa = hot_field(lat, 11); θb = hot_field(lat, 11); θc = hot_field(lat, 11)
    ζb = Field{Float64,2,2}(lat); fill!(ζb.conf, 0.0)
    ζc = Field{Float64,2,2}(lat); fill!(ζc.conf, 0.0)
    wa = LangevinWorkspace(Float64, lat); wb = LangevinWorkspace(Float64, lat); wc = LangevinWorkspace(Float64, lat)
    ra = Xoshiro(3); rb = Xoshiro(3); rc = Xoshiro(3)
    for _ in 1:c.n
        langevin_step!(θa, c.δ, c.β, ra, lat, wa)
        langevin_tangent_step!(θb, ζb, c.δ, c.β, rb, lat, wb)
        langevin_tangent_step!(θc, ζc, c.δ, c.β, rc, lat, wc; shortcut = true)
    end
    @test θa.conf == θb.conf
    @test θa.conf == θc.conf
    @test rand(ra) == rand(rb) == rand(rc)                    # same number of random numbers used
    @test relerr(ζc.conf, ζb.conf) < 1e-12                    # ∇O = -∇S/β
    @test norm(ζb.conf) > 1e-3
    @test (wa.ngrad[], wa.nhvp[], wa.ngsrc[]) == (c.n, 0, 0)
    @test (wb.ngrad[], wb.nhvp[], wb.ngsrc[]) == (c.n, c.n, c.n)
    @test (wc.ngrad[], wc.nhvp[], wc.ngsrc[]) == (c.n, c.n, 0)
end

@testset "explicit tangent = Series{Float64,2} tangent, L=$(c.L) β=$(c.β) δ=$(c.δ)" for c in cases
    lat = Grid{2}((c.L, c.L), (c.L, c.L)); V = c.L^2
    θ0 = hot_field(lat, 21)
    # automatic: Series fields, Series coupling β + λ, same step function as the plain dynamics
    θs = Field{S2,2,2}(lat)
    for i in eachindex(θs.conf)
        θs.conf[i] = S2((θ0.conf[i], 0.0))
    end
    βs  = S2((c.β, 1.0))
    wss = LangevinWorkspace(S2, lat); rs = Xoshiro(77)
    # explicit
    θ = Field{Float64,2,2}(lat); θ.conf .= θ0.conf
    ζ = Field{Float64,2,2}(lat); fill!(ζ.conf, 0.0)
    ws = LangevinWorkspace(Float64, lat); rr = Xoshiro(77)
    worst = 0.0; worstD = 0.0
    for k in 1:c.n
        langevin_step!(θs, c.δ, βs, rs, lat, wss)
        langevin_tangent_step!(θ, ζ, c.δ, c.β, rr, lat, ws)
        if k % 10 == 0
            worst = max(worst, relerr(ζ.conf, order(θs, 2)))
            Os = source(θs, lat)                                # Series: O and dO/dβ = ∇O·ζ
            D  = grad_dot(θ, ζ, lat, ws)
            worstD = max(worstD, abs(D - Os[2]) / abs(Os[2]))
            @test Os[1] == source(θ, lat) || abs(Os[1] - source(θ, lat)) < 1e-12 * V
        end
    end
    @test order(θs, 1) == θ.conf                                # zeroth order is the Float64 run
    @test worst < 1e-12
    @test worstD < 1e-11
    @test norm(ζ.conf) > 1e-3
    @printf("  L=%d β=%.1f δ=%.2f, %d steps: |ζ| = %.4f, max rel dev explicit vs Series: tangent %.1e, ∇O·ζ %.1e\n",
            c.L, c.β, c.δ, c.n, norm(ζ.conf), worst, worstD)
end

@testset "explicit tangent = twin walkers at β ± h with shared noise, L=$(c.L) β=$(c.β) δ=$(c.δ)" for c in cases
    lat = Grid{2}((c.L, c.L), (c.L, c.L)); h = 1e-5
    θp = hot_field(lat, 31); θm = hot_field(lat, 31); θ = hot_field(lat, 31)
    ζ = Field{Float64,2,2}(lat); fill!(ζ.conf, 0.0)
    wp = LangevinWorkspace(Float64, lat); wm = LangevinWorkspace(Float64, lat); ws = LangevinWorkspace(Float64, lat)
    rp = Xoshiro(5); rm_ = Xoshiro(5); rr = Xoshiro(5)
    for _ in 1:c.n
        langevin_step!(θp, c.δ, c.β + h, rp, lat, wp)
        langevin_step!(θm, c.δ, c.β - h, rm_, lat, wm)
        langevin_tangent_step!(θ, ζ, c.δ, c.β, rr, lat, ws)
    end
    fd = wrap.(θp.conf .- θm.conf) ./ (2h)                      # the walkers may be wrapped at different steps
    @test relerr(fd, ζ.conf) < 1e-6
    @printf("  L=%d β=%.1f δ=%.2f: rel dev finite difference vs explicit tangent %.1e\n", c.L, c.β, c.δ, relerr(fd, ζ.conf))
end

@testset "run_langevin: reproducible, main chain independent of tangent/walkers/shortcut" begin
    kw = (L = 4, beta = 2.0, eps = 0.02, seed = 7, n_therm = 100, n_seg = 20, n_stride = 5, n_hor = 4)
    m1, o1 = run_langevin(; kw..., n_walkers = 2, tangent = true)
    m2, o2 = run_langevin(; kw..., n_walkers = 2, tangent = true)
    m3, o3 = run_langevin(; kw..., n_walkers = 0, tangent = false)
    m4, o4 = run_langevin(; kw..., n_walkers = 3, tangent = true, shortcut = true)
    @test all(o1[k] == o2[k] for k in keys(o1))
    @test o1["O"] == o3["O"] && o1["O0"] == o3["O0"]
    @test o1["O"] == o4["O"]
    @test relerr(o4["D"], o1["D"]) < 1e-12
    @test o1["W"] != o4["W"]                                    # different number of walkers
    @test o1["O0"][2:end] == o1["O"][1:end-1, end]              # one continuous chain
    @test size(o3["D"]) == (0, 0) && size(o3["W"]) == (0, 0)
    n = kw.n_seg * kw.n_hor * kw.n_stride
    @test (m1["ngrad_main"], m1["nhvp_main"], m1["ngrad_walkers"]) == (n, n, 2n)
    @test m1["ngsrc_main"] == n + kw.n_seg * kw.n_hor          # one per step plus one per measurement
    @test (m3["ngrad_main"], m3["nhvp_main"], m3["ngsrc_main"]) == (n, 0, 0)
    @test (m4["nhvp_main"], m4["ngsrc_main"]) == (n, kw.n_seg * kw.n_hor)

    # first segment by hand
    lat = Grid{2}((4, 4), (4, 4)); rng = Xoshiro(7); rngw = Xoshiro(7 + 500_000)
    θ = Field{Float64,2,2}(lat); hot!(θ, rng)
    ζ = Field{Float64,2,2}(lat); fill!(ζ.conf, 0.0)
    ws = LangevinWorkspace(Float64, lat)
    for _ in 1:kw.n_therm
        langevin_step!(θ, kw.eps, kw.beta, rng, lat, ws)
    end
    @test source(θ, lat) == o1["O0"][1]
    θw = [Field{Float64,2,2}(lat) for _ in 1:2]
    for w in 1:2
        θw[w].conf .= θ.conf
    end
    for j in 1:kw.n_hor
        for _ in 1:kw.n_stride
            langevin_tangent_step!(θ, ζ, kw.eps, kw.beta, rng, lat, ws)
        end
        @test source(θ, lat) == o1["O"][1, j]
        @test grad_dot(θ, ζ, lat, ws) == o1["D"][1, j]
        @test sum(abs2, ζ.conf) == o1["Z2"][1, j]
        acc = 0.0
        for w in 1:2
            for _ in 1:kw.n_stride
                langevin_step!(θw[w], kw.eps, kw.beta, rngw, lat, ws)
            end
            acc += source(θw[w], lat)
        end
        @test acc / 2 == o1["W"][1, j]
    end
end

@testset "side_run!: start configuration untouched, equals a by-hand computation" begin
    L = 4; β = 2.0; δ = 0.005; ns = 10; nh = 3; nw = 2
    lat = Grid{2}((L, L), (L, L))
    θ0 = hot_field(lat, 41); ref = copy(θ0.conf)
    θ = Field{Float64,2,2}(lat); ζ = Field{Float64,2,2}(lat); θw = [Field{Float64,2,2}(lat) for _ in 1:nw]
    ws = LangevinWorkspace(Float64, lat); wsw = LangevinWorkspace(Float64, lat)
    O = zeros(2, nh); D = zeros(2, nh); Z2 = zeros(2, nh); W = zeros(2, nh)
    side_run!(O, D, Z2, W, 2, θ0, θ, ζ, θw, δ, β, Xoshiro(8), Xoshiro(9), lat, ws, wsw, ns, nh)
    @test θ0.conf == ref
    @test all(iszero, O[1, :]) && all(iszero, W[1, :])               # only row 2 is written
    a = Field{Float64,2,2}(lat); a.conf .= ref; z = Field{Float64,2,2}(lat); fill!(z.conf, 0.0)
    b = [Field{Float64,2,2}(lat) for _ in 1:nw]
    for w in 1:nw
        b[w].conf .= ref
    end
    r = Xoshiro(8); rw = Xoshiro(9); w2 = LangevinWorkspace(Float64, lat)
    for j in 1:nh
        for _ in 1:ns
            langevin_tangent_step!(a, z, δ, β, r, lat, w2)
        end
        @test O[2, j] == source(a, lat)
        @test D[2, j] == grad_dot(a, z, lat, w2)
        @test Z2[2, j] == sum(abs2, z.conf)
        acc = 0.0
        for w in 1:nw
            for _ in 1:ns
                langevin_step!(b[w], δ, β, rw, lat, w2)
            end
            acc += source(b[w], lat)
        end
        @test W[2, j] == acc / nw
    end
    @test (ws.ngrad[], ws.nhvp[], wsw.ngrad[]) == (ns * nh, ns * nh, nw * ns * nh)
end
