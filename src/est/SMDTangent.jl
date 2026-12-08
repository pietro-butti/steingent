###
### file:    SMDTangent.jl
### created: 2026-12-09 (steingent, Agent C, gate G1b)
###
### Molecular-dynamics walkers (HMC-like and SMD, docs/conventions.md §6) for 2D U(1) with a tangent
### carried alongside, started from stored configurations. No accept/reject.
### Built on Agent B's module (Lattice.U1): grad_action!, hvp!, grad_source!, source, wrap!; the integrator
### coefficients are taken from Lattice.MolecularDynamics (leapfrog, omf2, omf4).
###
### An integrator is a list of elementary stages with coefficients (in units of the step size eps):
###     momentum stage  P(c):  π  → π  - c eps ∇S(θ)              ζ_π → ζ_π - c eps (H(θ) ζ_θ - ∇O(θ))
###     position stage  Q(c):  θ  → θ  + c eps π                  ζ_θ → ζ_θ + c eps ζ_π
###     refresh:               π  → c1 π + c2 υ, υ ~ N(0,1)       ζ_π → c1 ζ_π
### The tangent ζ = ∂(θ, π)/∂β at fixed momentum draws follows from the same list, stage by stage.
### The force ∇S(θ) (and the tangent force Hζ_θ - ∇O) is kept until θ changes, so the last momentum stage of
### one step and the first of the next share one evaluation, also across a refresh: leapfrog costs 1,
### OMF2 2 and OMF4 5 force evaluations per step.
###
### `md_step!` is generic in the element type: with Series{Float64,2} fields and β = Series((β, 1.0)) the
### first-order coefficients are the automatic tangent, which must equal the explicit one of
### `md_tangent_step!` (checked in g1b_checks.jl).
###

module SMDTangent

using Lattice, Random

export MDIntegrator, md_integrator, eps_max, MDWalker, reset!, start!, refresh!, md_step!, md_tangent_step!,
       source_grad_dot, md_side_run!

@inline _real(::Type{T}) where {T} = typeof(zeroth(zero(T)))

"""
    MDIntegrator

List of stages of one step I_eps: `isp[k]` is true for a momentum stage P and false for a position stage Q,
`coef[k]` its length in units of eps. `nforce` is the number of force evaluations per step when steps are
chained, `kappa` the stability constant of docs/conventions.md §6 (eps² ‖H‖ < kappa), `order` the order.
"""
struct MDIntegrator
    name::String
    isp::Vector{Bool}
    coef::Vector{Float64}
    nforce::Int
    kappa::Float64
    order::Int
end

"""
    md_integrator(name)

"leapfrog", "omf2" or "omf4", with the coefficients of `Lattice.MolecularDynamics`: for the scheme with
coefficients r_1..r_N one step is the palindromic sequence r_1, ..., r_N, ..., r_1, alternating momentum and
position stages and starting with the momentum (the convention of B's `U1_md.jl`).
"""
function md_integrator(name::AbstractString)
    sch, kappa, order = name == "leapfrog" ? (leapfrog(Float64, 1.0, 1), 4.0, 2) :
                        name == "omf2"     ? (omf2(Float64, 1.0, 1), 6.51, 2) :
                        name == "omf4"     ? (omf4(Float64, 1.0, 1), 9.87, 4) :
                        throw(ArgumentError("integrator must be leapfrog, omf2 or omf4"))
    r = sch.r; N = length(r)
    coef = [Float64(r[k <= N ? k : 2N - k]) for k in 1:2N-1]
    isp  = [isodd(k) for k in 1:2N-1]
    abs(sum(coef[isp]) - 1) < 1e-14 && abs(sum(coef[.!isp]) - 1) < 1e-14 || error("integrator $name: coefficients do not sum to 1")
    return MDIntegrator(String(name), isp, coef, N - 1, kappa, order)
end

"eps_max = sqrt(kappa / (8 β)): the step size at the stability bound eps² ‖H‖ < kappa with ‖H‖ ≤ 8β."
eps_max(integ::MDIntegrator, beta) = sqrt(integ.kappa / (8 * beta))

"""
    MDWalker(T, lat)

One walker: angles `θ`, momenta `π`, the tangent `ζθ`, `ζπ` (used by the explicit tangent step, Float64 only); scratch
fields; the cached force `g` = ∇S(θ) and tangent force `f` = Hζ_θ - ∇O with their validity flags; counters of
force evaluations (`nforce`: ∇S; `ntforce`: Hζ_θ and ∇O).
"""
mutable struct MDWalker{T}
    θ::Field{T,2,2}
    π::Field{T,2,2}
    ζθ::Field{T,2,2}
    ζπ::Field{T,2,2}
    g::Field{T,2,2}
    f::Field{T,2,2}
    go::Field{T,2,2}
    sp::Field{T,2,1}
    gvalid::Bool
    fvalid::Bool
    nforce::Int
    ntforce::Int
    nstep::Int
    function MDWalker(::Type{T}, lat) where {T}
        F() = Field{T,2,2}(lat)
        w = new{T}(F(), F(), F(), F(), F(), F(), F(), Field{T,2,1}(lat), false, false, 0, 0, 0)
        for x in (w.θ, w.π, w.ζθ, w.ζπ)
            fill!(x.conf, zero(T))
        end
        return w
    end
end

"Forget the cached forces (to be called whenever θ or ζ_θ is set from outside)."
reset!(w::MDWalker) = (w.gvalid = false; w.fvalid = false; nothing)

"""
    start!(w, θ0, rng)

Start the walker at the configuration `θ0` with a fresh momentum π_0 ~ N(0,1) (one draw per link, in storage
order) and ζ_θ = ζ_π = 0.
"""
function start!(w::MDWalker{T}, θ0::Field, rng::AbstractRNG) where {T}
    R = _real(T)
    @inbounds for i in eachindex(w.θ.conf)
        w.θ.conf[i] = zero(T) + θ0.conf[i]
        w.π.conf[i] = zero(T) + randn(rng, R)
        w.ζθ.conf[i] = zero(T)
        w.ζπ.conf[i] = zero(T)
    end
    w.nstep = 0
    reset!(w)
    return nothing
end

"""
    refresh!(w, c1, c2, rng; tangent = false)

π → c1 π + c2 υ with υ ~ N(0,1) per link in storage order; with `tangent`, ζ_π → c1 ζ_π. The draws are real
numbers, so for a series type they enter the zeroth order only (the momentum draws do not depend on β).
"""
function refresh!(w::MDWalker{T}, c1::Real, c2::Real, rng::AbstractRNG; tangent::Bool = false) where {T}
    R = _real(T)
    @inbounds for i in eachindex(w.π.conf)
        w.π.conf[i] = c1 * w.π.conf[i] + c2 * randn(rng, R)
    end
    if tangent
        @inbounds for i in eachindex(w.ζπ.conf)
            w.ζπ.conf[i] = c1 * w.ζπ.conf[i]
        end
    end
    return nothing
end

@inline function _force!(w::MDWalker, beta, lat)
    if !w.gvalid
        grad_action!(w.g, w.θ, beta, lat; scratch = w.sp)
        w.nforce += 1
        w.gvalid = true
    end
    return nothing
end

@inline function _tangent_force!(w::MDWalker{Float64}, beta::Float64, lat)
    if !w.fvalid
        hvp!(w.f, w.θ, w.ζθ, beta, lat; scratch = w.sp)
        grad_source!(w.go, w.θ, lat; scratch = w.sp)
        @inbounds for i in eachindex(w.f.conf)
            w.f.conf[i] -= w.go.conf[i]
        end
        w.ntforce += 1
        w.fvalid = true
    end
    return nothing
end

"""
    md_step!(w, integ, eps, beta, lat)

One step I_eps of the field (θ, π), stage by stage, then the angles are wrapped to (-π, π]. No tangent.
Generic in the element type of the walker and of `beta`.
"""
function md_step!(w::MDWalker{T}, integ::MDIntegrator, eps::Real, beta, lat) where {T}
    @inbounds for k in eachindex(integ.coef)
        h = integ.coef[k] * eps
        if integ.isp[k]
            _force!(w, beta, lat)
            for i in eachindex(w.π.conf)
                w.π.conf[i] -= h * w.g.conf[i]
            end
        else
            for i in eachindex(w.θ.conf)
                w.θ.conf[i] += h * w.π.conf[i]
            end
            reset!(w)
        end
    end
    wrap!(w.θ, lat)          # ∇S, H and ∇O are periodic: the cached forces stay valid
    w.nstep += 1
    return nothing
end

"""
    md_tangent_step!(w, integ, eps, beta, lat)

One step I_eps of the field and of the explicit tangent, from the same list of stages:
P(c): π → π - c eps ∇S, ζ_π → ζ_π - c eps (Hζ_θ - ∇O);   Q(c): θ → θ + c eps π, ζ_θ → ζ_θ + c eps ζ_π.
The field update is identical, bit for bit, to `md_step!`; the tangent is never wrapped.
"""
function md_tangent_step!(w::MDWalker{Float64}, integ::MDIntegrator, eps::Float64, beta::Float64, lat)
    @inbounds for k in eachindex(integ.coef)
        h = integ.coef[k] * eps
        if integ.isp[k]
            _force!(w, beta, lat)
            _tangent_force!(w, beta, lat)
            for i in eachindex(w.π.conf)
                w.π.conf[i]  -= h * w.g.conf[i]
                w.ζπ.conf[i] -= h * w.f.conf[i]
            end
        else
            for i in eachindex(w.θ.conf)
                w.θ.conf[i]  += h * w.π.conf[i]
                w.ζθ.conf[i] += h * w.ζπ.conf[i]
            end
            reset!(w)
        end
    end
    wrap!(w.θ, lat)
    w.nstep += 1
    return nothing
end

"""
    source_grad_dot(w, lat)

∇O(θ)·ζ_θ for the tangent walker (for g = mean plaquette, ∇g·ζ = ∇O·ζ / V). After a step the gradient of the
source is already in the cache; otherwise it is computed.
"""
function source_grad_dot(w::MDWalker{Float64}, lat)
    if !w.fvalid
        grad_source!(w.go, w.θ, lat; scratch = w.sp)
    end
    d = 0.0
    @inbounds for i in eachindex(w.ζθ.conf)
        d += w.go.conf[i] * w.ζθ.conf[i]
    end
    return d
end

"""
    md_side_run!(O, D, Z2, W, i, θ0, wt, ww, integ, eps, c1, n_refresh, beta, rng, rngw, lat, n_stride, n_hor)

One side run from the stored configuration `θ0` (not modified). The tangent walker `wt` starts at θ0 with
π_0 ~ N(0,1) and ζ = 0; before every `n_refresh`-th step (steps 0, n_refresh, 2 n_refresh, ...) the momentum is
refreshed with `c1` (c2 = sqrt(1 - c1²)):
* SMD:       `n_refresh = 1`, `c1 = exp(-γ eps)`;
* HMC-like:  `n_refresh = τ/eps`, `c1 = 0` (full refresh at the start of every trajectory, ζ_π → 0).
The plain walkers `ww` start at the same θ0 with independent momentum draws (`rngw`) and follow the same
schedule without tangent. At the horizons T_j = j * n_stride * eps the row `i` of the matrices is filled:

    O[i, j]  = O(θ_{T_j})             on the tangent walker
    D[i, j]  = ∇O(θ_{T_j})·ζ_θ(T_j)   (tangent term × V)
    Z2[i, j] = |ζ_θ(T_j)|²
    W[i, j]  = mean over the plain walkers of O(θ'_{T_j})      (not touched if there are no plain walkers)
"""
function md_side_run!(O, D, Z2, W, i::Int, θ0::Field{Float64,2,2}, wt::MDWalker{Float64}, ww::Vector{MDWalker{Float64}},
                      integ::MDIntegrator, eps::Float64, c1::Float64, n_refresh::Int, beta::Float64,
                      rng::AbstractRNG, rngw::AbstractRNG, lat, n_stride::Int, n_hor::Int)
    c2 = sqrt(1 - c1 * c1)
    start!(wt, θ0, rng)
    for w in ww
        start!(w, θ0, rngw)
    end
    @inbounds for j in 1:n_hor
        for _ in 1:n_stride
            wt.nstep % n_refresh == 0 && refresh!(wt, c1, c2, rng; tangent = true)
            md_tangent_step!(wt, integ, eps, beta, lat)
        end
        D[i, j]  = source_grad_dot(wt, lat)
        Z2[i, j] = sum(abs2, wt.ζθ.conf)
        O[i, j]  = source(wt.θ, lat)
        if !isempty(ww)
            acc = 0.0
            for w in ww
                for _ in 1:n_stride
                    w.nstep % n_refresh == 0 && refresh!(w, c1, c2, rngw)
                    md_step!(w, integ, eps, beta, lat)
                end
                acc += source(w.θ, lat)
            end
            W[i, j] = acc / length(ww)
        end
    end
    return nothing
end

end # module
