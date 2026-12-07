###
### file:    U1_types.jl
### Element-type helpers, field initialisation and the workspace.
###

# Only periodic boundary conditions are implemented. A grid with other boundary
# conditions gives a MethodError instead of a silently wrong result.
const PeriodicGrid2 = Grid{2,M,BC_PERIODIC,D} where {M,D}

"""
    zeroth(x)

Zeroth-order part of `x`: `x` itself for a real number, the first coefficient `x[1]` for a
series type (e.g. `FormalSeries.Series`). All decisions that cannot be differentiated
(wrapping, accept/reject, topological charge) use `zeroth` only.
"""
@inline zeroth(x::Real) = x
@inline zeroth(x)       = x[1]

# Real type underlying the element type T (Float64 for Float64 and for Series{Float64,N}).
@inline realtype(::Type{T}) where {T} = typeof(zeroth(zero(T)))

"""
    wrap(x)

Shift `x` by a multiple of 2π so that its zeroth order lies in (-π, π]. For a series only
the zeroth order is shifted; the higher orders (tangent) are left untouched.
"""
@inline function wrap(x)
    v   = float(zeroth(x))
    pi_ = oftype(v, π)
    return x - 2pi_ * ceil((v - pi_) / (2pi_))
end

"""
    cold!(θ)

Set all angles to zero (ordered start, Q = 0).
"""
function cold!(θ::Field{T,2,N}) where {T,N}
    fill!(θ.conf, zero(T))
    return nothing
end

"""
    hot!(θ, rng)

Set all angles to independent uniform random numbers in (-π, π] (zeroth order only; the
higher orders of a series are set to zero).
"""
function hot!(θ::Field{T,2,N}, rng::AbstractRNG) where {T,N}
    R = realtype(T)
    @inbounds for i in eachindex(θ.conf)
        θ.conf[i] = wrap(2 * R(π) * rand(rng, R))
    end
    return nothing
end

"""
    U1Workspace(T, lat)

Scratch fields for the molecular dynamics (one plaquette field, the gradient, and a copy
of angles and momenta for the accept/reject step), plus a counter of gradient
evaluations (`nforce`), the unit of cost of docs/conventions.md §7.
"""
struct U1Workspace{T}
    p::Field{T,2,1}
    g::Field{T,2,2}
    θ0::Field{T,2,2}
    π0::Field{T,2,2}
    nforce::Base.RefValue{Int}
    function U1Workspace(::Type{T}, lat::PeriodicGrid2) where {T}
        return new{T}(Field{T,2,1}(lat), Field{T,2,2}(lat), Field{T,2,2}(lat), Field{T,2,2}(lat), Ref(0))
    end
end
