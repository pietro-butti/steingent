###
### file:    U1_observables.jl
### Plaquette, Wilson loops, topological charge, wrapping, gauge transformations.
### docs/conventions.md §5.
###

"""
    plaquette(θ, lat)

Average plaquette (1/V) Σ_x cos θ_P(x).
"""
plaquette(θ::Field{T,2,2}, lat::PeriodicGrid2) where {T} = source(θ, lat) / (lat.bsz * lat.rsz)

"""
    wilson_loop(θ, R, T, lat; scratch)

Position-averaged Wilson loop W(R,T) = (1/V) Σ_x cos Φ_A(x), where Φ_A(x) is the sum of
the (unreduced) plaquette angles inside the R×T rectangle with lower-left corner x.
T is the extent along μ = 1 ("time"), R the extent along μ = 2 ("space").
"""
function wilson_loop(θ::Field{Tθ,2,2}, R::Int, T::Int, lat::PeriodicGrid2;
                     scratch::Field{Tθ,2,1} = Field{Tθ,2,1}(lat)) where {Tθ}
    (1 <= T <= lat.iL[1] && 1 <= R <= lat.iL[2]) ||
        throw(ArgumentError("wilson_loop: need 1 <= T <= L1 and 1 <= R <= L2"))
    plaquette_angles!(scratch, θ, lat)
    w = zero(Tθ)
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        Φ = zero(Tθ)
        row = (b, r)                       # first plaquette of the current row (fixed x1 offset)
        for _ in 1:T
            p = row
            for _ in 1:R
                Φ += scratch.conf[p[1], 1, p[2]]
                p = up(p, 2, lat)
            end
            row = up(row, 1, lat)
        end
        w += cos(Φ)
    end
    return w / (lat.bsz * lat.rsz)
end

"""
    topological_charge(θ, lat)

Geometric charge Q = (1/2π) Σ_x [θ_P(x)], with [.] the reduction to (-π, π]. Uses the
zeroth order only and returns a real number, which is an integer up to round-off on the
torus (it is not rounded here, so that this can be checked).
"""
function topological_charge(θ::Field{T,2,2}, lat::PeriodicGrid2) where {T}
    R = realtype(T)
    q = zero(R)
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        q += wrap(zeroth(_plaq(θ, b, r, lat)))
    end
    return q / (2 * R(π))
end

"""
    wrap!(θ, lat)

Bring all link angles to (-π, π] by shifts of 2π decided on the zeroth order only.
"""
function wrap!(θ::Field{T,2,2}, lat::PeriodicGrid2) where {T}
    @inbounds for i in eachindex(θ.conf)
        θ.conf[i] = wrap(θ.conf[i])
    end
    return nothing
end

"""
    gauge_transform!(θ, α, lat)

θ_{x,μ} → θ_{x,μ} + α_x - α_{x+μ} for a site field α (used by the checks).
"""
function gauge_transform!(θ::Field{T,2,2}, α::Field{Tα,2,1}, lat::PeriodicGrid2) where {T,Tα}
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz, μ in 1:2
        bu, ru = up((b, r), μ, lat)
        θ.conf[b, μ, r] += α.conf[b, 1, r] - α.conf[bu, 1, ru]
    end
    return nothing
end
