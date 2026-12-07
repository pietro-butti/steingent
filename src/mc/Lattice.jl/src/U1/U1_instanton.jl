###
### file:    U1_instanton.jl
### Global Metropolis update that changes the topological charge by ±1.
###
### HMC and SMD change Q only when a plaquette angle crosses ±π, which costs an action
### of order 2β: at large β the charge freezes (L = 8, β = 8: no change in 20000
### trajectories of length 1). The update below adds or subtracts the smooth charge-one
### configuration with constant plaquette angle 2π/V,
###
###     θ_{x,1} → θ_{x,1} ∓ (2π/V) x2,       θ_{x,2} → θ_{x,2} ± (2π/V) L2 x1 δ_{x2,L2-1}
###
### (x1, x2 counted from 0), so that every plaquette angle shifts by ±2π/V mod 2π, and
### accepts with probability min(1, exp(-ΔS)). The two signs are proposed with equal
### probability, so the update satisfies detailed balance; it uses `action` only.
###

"""
    instanton_hit!(θ, β, rng, lat) -> s

Propose θ → θ + s (charge-one instanton), s = ±1, and accept with probability
min(1, exp(-ΔS)), decided on the zeroth order. Returns s if the proposal was accepted
and 0 if it was rejected. The geometric charge Q changes by s, except when the shift
pushes reduced plaquette angles across ±π (each crossing takes one unit back; this only
happens on rough configurations, i.e. at small β). The angles are wrapped to (-π, π]
after an accepted update.
"""
function instanton_hit!(θ::Field{T,2,2}, β, rng::AbstractRNG, lat::PeriodicGrid2) where {T}
    R = realtype(T)
    L1, L2 = lat.iL
    F = 2 * R(π) / (L1 * L2)
    s = rand(rng, Bool) ? 1 : -1
    # action before and after: all plaquette angles shift by sF
    S0 = zero(T); S1 = zero(T)
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        θP = _plaq(θ, b, r, lat)
        S0 += 1 - cos(θP)
        S1 += 1 - cos(θP + s * F)
    end
    dS = zeroth(β * (S1 - S0))
    rand(rng, R) < exp(-dS) || return 0
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        I = point_coord((b, r), lat)
        θ.conf[b, 1, r] = wrap(θ.conf[b, 1, r] - s * F * (I[2] - 1))
        if I[2] == L2
            θ.conf[b, 2, r] = wrap(θ.conf[b, 2, r] + s * F * L2 * (I[1] - 1))
        end
    end
    return s
end
