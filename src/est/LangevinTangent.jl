###
### file:    LangevinTangent.jl
### created: 2026-12-08 (steingent, Agent C, gate G1)
###
### Overdamped Langevin dynamics for 2D U(1) with a tangent carried alongside the field,
### and the raw measurements for the tangent estimators of d<g>/dβ (g = mean plaquette).
### Built on Agent B's module (Lattice.U1): grad_action!, hvp!, source, grad_source!, wrap.
### Notation: docs/summary.md §4.3-4.4; conventions: docs/conventions.md §4, §6.
###
###   field:    θ_{k+1} = θ_k - δ ∇S(θ_k) + sqrt(2δ) ξ_k                (Euler-Maruyama, no accept/reject)
###   tangent:  ζ_{k+1} = ζ_k - δ (H(θ_k) ζ_k - ∇O(θ_k)),   ζ_0 = 0     (derivative wrt β at fixed noise ξ)
###
### The tangent is the derivative of the field with respect to β with the noise shared between
### the walkers at β and β + dβ, so the noise drops out of the tangent update. The angles are
### wrapped to (-π, π] after every step (zeroth order only); the tangent is never wrapped.
###
### `langevin_step!` is generic in the element type: with Series{Float64,2} fields and
### β = Series((β, 1.0)) its first-order coefficient is the automatic tangent, which must equal
### the explicit one of `langevin_tangent_step!` (checked in g1_checks.jl).
###

module LangevinTangent

using Lattice, Random

export LangevinWorkspace, langevin_step!, langevin_tangent_step!, grad_dot, run_langevin, side_run!

# real type under the element type T (Float64 for Float64 and for Series{Float64,N})
@inline _real(::Type{T}) where {T} = typeof(zeroth(zero(T)))

"""
    LangevinWorkspace(T, lat)

Scratch fields: `g` (∇S), `h` (Hζ), `go` (∇O), `sp` (plaquette field), and the counter
`nforce` of calls to B's kernels in units of one `grad_action!` (docs/conventions.md §7):
`ngrad` (∇S), `nhvp` (Hζ), `ngsrc` (∇O) are counted separately.
"""
struct LangevinWorkspace{T}
    g::Field{T,2,2}
    h::Field{T,2,2}
    go::Field{T,2,2}
    sp::Field{T,2,1}
    ngrad::Base.RefValue{Int}
    nhvp::Base.RefValue{Int}
    ngsrc::Base.RefValue{Int}
    function LangevinWorkspace(::Type{T}, lat) where {T}
        return new{T}(Field{T,2,2}(lat), Field{T,2,2}(lat), Field{T,2,2}(lat), Field{T,2,1}(lat), Ref(0), Ref(0), Ref(0))
    end
end

"""
    langevin_step!(θ, δ, β, rng, lat, ws)

One Euler-Maruyama step θ → θ - δ ∇S(θ) + sqrt(2δ) ξ, ξ ~ N(0,1) per link, then wrap.
No tangent. Generic in the element type of θ (Float64 or a series type) and of β; the noise
is real, so for a series it enters the zeroth order only (shared noise).
The random numbers are drawn in the storage order of `θ.conf`, one per link.
"""
function langevin_step!(θ::Field{T,2,2}, δ, β, rng::AbstractRNG, lat, ws::LangevinWorkspace{T}) where {T}
    R = _real(T)
    grad_action!(ws.g, θ, β, lat; scratch = ws.sp)
    ws.ngrad[] += 1
    s = sqrt(2 * R(δ))
    g = ws.g.conf
    @inbounds for i in eachindex(θ.conf)
        θ.conf[i] = wrap(θ.conf[i] - δ * g[i] + s * randn(rng, R))
    end
    return nothing
end

"""
    langevin_tangent_step!(θ, ζ, δ, β, rng, lat, ws; shortcut = false)

One Euler-Maruyama step of the field together with the explicit linearised step of the
tangent ζ = ∂θ/∂β at fixed noise:

    ζ → ζ - δ (H(θ) ζ - ∇O(θ)),        θ → wrap(θ - δ ∇S(θ) + sqrt(2δ) ξ),

both evaluated at the field before the step. The field update is identical, bit for bit and
random number for random number, to `langevin_step!`: the tangent never feeds back.

`shortcut = false` gets ∇O from B's `grad_source!` (valid for any source once B provides its
gradient). `shortcut = true` uses ∇O = -∇S/β, which holds for the β-source only and saves one
kernel call per step.
"""
function langevin_tangent_step!(θ::Field{Float64,2,2}, ζ::Field{Float64,2,2}, δ::Float64, β::Float64, rng::AbstractRNG,
                                lat, ws::LangevinWorkspace{Float64}; shortcut::Bool = false)
    hvp!(ws.h, θ, ζ, β, lat; scratch = ws.sp)
    ws.nhvp[] += 1
    grad_action!(ws.g, θ, β, lat; scratch = ws.sp)
    ws.ngrad[] += 1
    s = sqrt(2δ)
    g = ws.g.conf; h = ws.h.conf
    if shortcut
        ib = 1 / β
        @inbounds for i in eachindex(θ.conf)
            ζ.conf[i] -= δ * (h[i] + ib * g[i])
            θ.conf[i] = wrap(θ.conf[i] - δ * g[i] + s * randn(rng, Float64))
        end
    else
        grad_source!(ws.go, θ, lat; scratch = ws.sp)
        ws.ngsrc[] += 1
        go = ws.go.conf
        @inbounds for i in eachindex(θ.conf)
            ζ.conf[i] -= δ * (h[i] - go[i])
            θ.conf[i] = wrap(θ.conf[i] - δ * g[i] + s * randn(rng, Float64))
        end
    end
    return nothing
end

"""
    grad_dot(θ, ζ, lat, ws)

∇O(θ)·ζ, with ∇O from B's `grad_source!`. For g = mean plaquette, ∇g·ζ = ∇O·ζ / V.
"""
function grad_dot(θ::Field{Float64,2,2}, ζ::Field{Float64,2,2}, lat, ws::LangevinWorkspace{Float64})
    grad_source!(ws.go, θ, lat; scratch = ws.sp)
    ws.ngsrc[] += 1
    d = 0.0
    go = ws.go.conf
    @inbounds for i in eachindex(ζ.conf)
        d += go[i] * ζ.conf[i]
    end
    return d
end

"""
    run_langevin(; L, beta, eps, seed, n_therm, n_seg, n_stride, n_hor, n_walkers = 0,
                   tangent = true, shortcut = false, start = "hot",
                   code_version = "unknown", command = "")

One replica of the Langevin chain on an L×L torus, in segments of `n_hor * n_stride` steps.

* `n_therm` steps are discarded (start: "hot" or "cold").
* At the start of each segment the tangent is reset to ζ = 0 and (if `n_walkers > 0`)
  `n_walkers` side walkers are started from the current field Z_0. The main chain is not
  touched by the reset: it is one continuous stationary chain.
* The horizons are T_j = j * n_stride * eps, j = 1..n_hor. At each horizon the following are
  recorded for the segment (matrices `n_seg × n_hor`):

  | key   | quantity |
  |---|---|
  | `O`   | O(Z_{T_j}) = Σ_x cos θ_P on the main chain |
  | `D`   | ∇O(Z_{T_j})·ζ_{T_j}                    (tangent term × V; only with `tangent`) |
  | `Z2`  | |ζ_{T_j}|²                              (diagnostic; only with `tangent`) |
  | `W`   | (1/N_w) Σ_w O(Z'^{(w)}_{T_j})          (walker average; only with `n_walkers > 0`) |

  and per segment (vectors of length `n_seg`): `O0` = O(Z_0).

Random numbers: the main chain uses `Xoshiro(seed)`, the side walkers `Xoshiro(seed + 500_000)`
(so the main chain does not depend on `n_walkers`, `tangent`, or the horizons).

Returns `(meta, obs)` in the format of B's `save_ensemble`.
"""
function run_langevin(; L::Int, beta::Float64, eps::Float64, seed::Int, n_therm::Int, n_seg::Int, n_stride::Int,
                      n_hor::Int, n_walkers::Int = 0, tangent::Bool = true, shortcut::Bool = false,
                      start::String = "hot", code_version::String = "unknown", command::String = "")
    0 <= seed < 500_000 || throw(ArgumentError("seed must be in 0:499999 (the walkers use seed + 500000)"))
    lat  = Grid{2}((L, L), (L, L))
    rng  = Xoshiro(seed)
    rngw = Xoshiro(seed + 500_000)
    θ    = Field{Float64,2,2}(lat)
    ζ    = Field{Float64,2,2}(lat)
    ws   = LangevinWorkspace(Float64, lat)
    wsw  = LangevinWorkspace(Float64, lat)
    θw   = [Field{Float64,2,2}(lat) for _ in 1:n_walkers]

    start == "cold" ? cold!(θ) : start == "hot" ? hot!(θ, rng) : throw(ArgumentError("unknown start $start"))
    fill!(ζ.conf, 0.0)
    for _ in 1:n_therm
        langevin_step!(θ, eps, beta, rng, lat, ws)
    end

    O0 = Vector{Float64}(undef, n_seg)
    O  = Matrix{Float64}(undef, n_seg, n_hor)
    D  = tangent ? Matrix{Float64}(undef, n_seg, n_hor) : Matrix{Float64}(undef, 0, 0)
    Z2 = tangent ? Matrix{Float64}(undef, n_seg, n_hor) : Matrix{Float64}(undef, 0, 0)
    W  = n_walkers > 0 ? Matrix{Float64}(undef, n_seg, n_hor) : Matrix{Float64}(undef, 0, 0)

    ws.ngrad[] = 0; ws.nhvp[] = 0; ws.ngsrc[] = 0
    t0 = time()
    _segments!(O0, O, D, Z2, W, θ, ζ, θw, eps, beta, rng, rngw, lat, ws, wsw, n_seg, n_stride, n_hor, tangent, shortcut)
    seconds = time() - t0

    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L, "L2" => L, "B1" => L, "B2" => L, "bc" => "periodic",
        "algorithm" => "langevin", "integrator" => "euler-maruyama", "gamma" => Inf, "eps" => eps, "n_md" => 1,
        "accept_reject" => false, "seed" => seed, "seed_walkers" => seed + 500_000, "rng" => "Xoshiro",
        "start" => start, "code_version" => code_version, "command" => command,
        "n_therm" => n_therm, "n_skip" => n_stride, "n_seg" => n_seg, "n_stride" => n_stride, "n_hor" => n_hor,
        "n_walkers" => n_walkers, "tangent" => tangent, "shortcut" => shortcut, "seconds" => seconds,
        "ngrad_main" => ws.ngrad[], "nhvp_main" => ws.nhvp[], "ngsrc_main" => ws.ngsrc[], "ngrad_walkers" => wsw.ngrad[])
    obs = Dict{String,Any}("O0" => O0, "O" => O, "D" => D, "Z2" => Z2, "W" => W)
    return meta, obs
end

# function barrier: all types concrete here
function _segments!(O0, O, D, Z2, W, θ, ζ, θw, eps, beta, rng, rngw, lat, ws, wsw, n_seg, n_stride, n_hor, tangent, shortcut)
    nw = length(θw)
    @inbounds for s in 1:n_seg
        O0[s] = source(θ, lat)
        tangent && fill!(ζ.conf, 0.0)
        for w in 1:nw
            copyto!(θw[w].conf, θ.conf)
        end
        for j in 1:n_hor
            if tangent
                for _ in 1:n_stride
                    langevin_tangent_step!(θ, ζ, eps, beta, rng, lat, ws; shortcut = shortcut)
                end
                D[s, j]  = grad_dot(θ, ζ, lat, ws)
                Z2[s, j] = sum(abs2, ζ.conf)
            else
                for _ in 1:n_stride
                    langevin_step!(θ, eps, beta, rng, lat, ws)
                end
            end
            O[s, j] = source(θ, lat)
            if nw > 0
                acc = 0.0
                for w in 1:nw
                    for _ in 1:n_stride
                        langevin_step!(θw[w], eps, beta, rngw, lat, wsw)
                    end
                    acc += source(θw[w], lat)
                end
                W[s, j] = acc / nw
            end
        end
    end
    return nothing
end

"""
    side_run!(O, D, Z2, W, i, θ0, θ, ζ, θw, eps, beta, rng, rngw, lat, ws, wsw, n_stride, n_hor; shortcut = false)

One side run from a stored configuration `θ0` (not modified), for an ensemble that was generated
beforehand by another algorithm. A tangent walker starts at Z_0 = θ0 with ζ = 0 and takes
`n_hor * n_stride` Langevin steps of size `eps`; `length(θw)` plain walkers start at the same Z_0
with independent noise (`rngw`). At the horizons T_j = j * n_stride * eps the row `i` of the
matrices is filled:

    O[i, j]  = O(Z_{T_j})            on the tangent walker
    D[i, j]  = ∇O(Z_{T_j})·ζ_{T_j}   (tangent term × V)
    Z2[i, j] = |ζ_{T_j}|²
    W[i, j]  = mean over the plain walkers of O(Z'_{T_j})     (not touched if there are no walkers)

`θ`, `ζ` and `θw` are scratch fields. The kernel calls are counted in `ws` (tangent walker) and
`wsw` (plain walkers).
"""
function side_run!(O, D, Z2, W, i::Int, θ0::Field{Float64,2,2}, θ::Field{Float64,2,2}, ζ::Field{Float64,2,2},
                   θw::Vector{Field{Float64,2,2}}, eps::Float64, beta::Float64, rng::AbstractRNG, rngw::AbstractRNG,
                   lat, ws::LangevinWorkspace{Float64}, wsw::LangevinWorkspace{Float64}, n_stride::Int, n_hor::Int;
                   shortcut::Bool = false)
    nw = length(θw)
    copyto!(θ.conf, θ0.conf)
    fill!(ζ.conf, 0.0)
    for w in 1:nw
        copyto!(θw[w].conf, θ0.conf)
    end
    @inbounds for j in 1:n_hor
        for _ in 1:n_stride
            langevin_tangent_step!(θ, ζ, eps, beta, rng, lat, ws; shortcut = shortcut)
        end
        D[i, j]  = grad_dot(θ, ζ, lat, ws)
        Z2[i, j] = sum(abs2, ζ.conf)
        O[i, j]  = source(θ, lat)
        if nw > 0
            acc = 0.0
            for w in 1:nw
                for _ in 1:n_stride
                    langevin_step!(θw[w], eps, beta, rngw, lat, wsw)
                end
                acc += source(θw[w], lat)
            end
            W[i, j] = acc / nw
        end
    end
    return nothing
end

end # module
