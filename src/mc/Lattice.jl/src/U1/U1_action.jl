###
### file:    U1_action.jl
### Plaquette angles, action, gradient, Hessian-vector product, source.
### docs/conventions.md §2-§4.
###
###   θ_P(x) = θ_{x,1} + θ_{x+1,2} - θ_{x+2,1} - θ_{x,2}          (θ_P = Bθ, not reduced)
###   S      = β Σ_x (1 - cos θ_P(x))
###   ∇S     = Bᵀ (β sin θ_P)            (the force is F = -∇S)
###   H v    = Bᵀ (β cos θ_P · (Bv)_P)
###   O      = Σ_x cos θ_P(x),   ∇O = -∇S/β
###

# (Bv)_P at the site (b,r): the plaquette angle of the link field `v`.
@inline function _plaq(v::Field{T,2,2}, b::Int, r::Int, lat::PeriodicGrid2) where {T}
    b1, r1 = up((b, r), 1, lat)
    b2, r2 = up((b, r), 2, lat)
    @inbounds return v.conf[b, 1, r] + v.conf[b1, 2, r1] - v.conf[b2, 1, r2] - v.conf[b, 2, r]
end

# g = Bᵀ s for a plaquette field s:
#   g_{y,1} = s(y) - s(y-2),   g_{y,2} = s(y-1) - s(y).
@inline function _Bt!(g::Field{Tg,2,2}, s::Field{Ts,2,1}, lat::PeriodicGrid2) where {Tg,Ts}
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        b1, r1 = dw((b, r), 1, lat)
        b2, r2 = dw((b, r), 2, lat)
        sx = s.conf[b, 1, r]
        g.conf[b, 1, r] = sx - s.conf[b2, 1, r2]
        g.conf[b, 2, r] = s.conf[b1, 1, r1] - sx
    end
    return nothing
end

"""
    plaquette_angles!(θP, θ, lat)

Fill `θP` with the plaquette angles θ_P(x) (not reduced to (-π, π]), stored at the
lower-left corner x of the plaquette.
"""
function plaquette_angles!(θP::Field{TP,2,1}, θ::Field{T,2,2}, lat::PeriodicGrid2) where {TP,T}
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        θP.conf[b, 1, r] = _plaq(θ, b, r, lat)
    end
    return nothing
end

"""
    action(θ, β, lat)

Wilson action S = β Σ_x (1 - cos θ_P(x)).
"""
function action(θ::Field{T,2,2}, β, lat::PeriodicGrid2) where {T}
    s = zero(T)
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        s += 1 - cos(_plaq(θ, b, r, lat))
    end
    return β * s
end

"""
    source(θ, lat)

O = Σ_x cos θ_P(x), the operator conjugate to β (S_λ = S - λ O).
"""
function source(θ::Field{T,2,2}, lat::PeriodicGrid2) where {T}
    s = zero(T)
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        s += cos(_plaq(θ, b, r, lat))
    end
    return s
end

"""
    grad_action!(g, θ, β, lat; scratch)

g = ∇S = Bᵀ(β sin θ_P). The force is -g. `scratch` is a plaquette field with the element
type of `g`; it is allocated if not given.
"""
function grad_action!(g::Field{Tg,2,2}, θ::Field{T,2,2}, β, lat::PeriodicGrid2;
                      scratch::Field{Tg,2,1} = Field{Tg,2,1}(lat)) where {Tg,T}
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        scratch.conf[b, 1, r] = β * sin(_plaq(θ, b, r, lat))
    end
    _Bt!(g, scratch, lat)
    return nothing
end

"""
    grad_source!(g, θ, lat; scratch)

g = ∇O = -Bᵀ sin θ_P = -∇S/β.
"""
function grad_source!(g::Field{Tg,2,2}, θ::Field{T,2,2}, lat::PeriodicGrid2;
                      scratch::Field{Tg,2,1} = Field{Tg,2,1}(lat)) where {Tg,T}
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        scratch.conf[b, 1, r] = -sin(_plaq(θ, b, r, lat))
    end
    _Bt!(g, scratch, lat)
    return nothing
end

"""
    hvp!(w, θ, v, β, lat; scratch)

w = H v with H = Bᵀ diag(β cos θ_P) B, the Hessian of S at θ. `w` and `v` must be
different fields. `scratch` is a plaquette field with the element type of `w`.
"""
function hvp!(w::Field{Tw,2,2}, θ::Field{T,2,2}, v::Field{Tv,2,2}, β, lat::PeriodicGrid2;
              scratch::Field{Tw,2,1} = Field{Tw,2,1}(lat)) where {Tw,T,Tv}
    w === v && throw(ArgumentError("hvp!: output and input must be different fields"))
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        scratch.conf[b, 1, r] = (β * cos(_plaq(θ, b, r, lat))) * _plaq(v, b, r, lat)
    end
    _Bt!(w, scratch, lat)
    return nothing
end
