###
### file:    U1_md.jl
### Molecular dynamics, SMD cycle and HMC trajectory. docs/conventions.md §6.
###
###   H = ½ Σ π² + S(θ),      I_{p,h}: π → π - h ∇S(θ),      I_{q,h}: θ → θ + h π
###
### The integrators are the symmetric schemes of `MolecularDynamics.IntrScheme{N}`:
### one step I_ε is the palindromic sequence of coefficients r1, r2, ..., rN, ..., r2, r1
### (times ε), alternating momentum and position updates and starting with the momentum:
###   N = 2 (leapfrog):  p(ε/2) q(ε) p(ε/2)
###   N = 3 (omf2):      p(ε r1) q(ε/2) p(ε r3) q(ε/2) p(ε r1)
###   N = 6 (omf4):      the 11-stage sequence of Dalla Brida and Lüscher.
###

"""
    hamiltonian(θ, π, β, lat)

H = ½ Σ π² + S(θ).
"""
function hamiltonian(θ::Field{T,2,2}, π::Field{T,2,2}, β, lat::PeriodicGrid2) where {T}
    k = zero(T)
    @inbounds for i in eachindex(π.conf)
        k += π.conf[i] * π.conf[i]
    end
    return k / 2 + action(θ, β, lat)
end

# I_{p,h}: one gradient evaluation.
@inline function _pstep!(π::Field{T,2,2}, θ::Field{T,2,2}, h, β, lat::PeriodicGrid2, ws::U1Workspace{T}) where {T}
    grad_action!(ws.g, θ, β, lat; scratch = ws.p)
    ws.nforce[] += 1
    @inbounds for i in eachindex(π.conf)
        π.conf[i] -= h * ws.g.conf[i]
    end
    return nothing
end

# I_{q,h}
@inline function _qstep!(θ::Field{T,2,2}, π::Field{T,2,2}, h) where {T}
    @inbounds for i in eachindex(θ.conf)
        θ.conf[i] += h * π.conf[i]
    end
    return nothing
end

# nsteps steps of I_ε. The last momentum update of one step and the first of the next are
# merged, so nsteps steps cost nsteps*(N-1) + 1 gradient evaluations.
function _integrate!(θ::Field{T,2,2}, π::Field{T,2,2}, int::IntrScheme{N}, nsteps::Int, β,
                     lat::PeriodicGrid2, ws::U1Workspace{T}) where {T,N}
    N >= 2 || throw(ArgumentError("integrator needs at least two coefficients (leapfrog, omf2, omf4)"))
    ε = int.eps
    r = int.r
    _pstep!(π, θ, ε * r[1], β, lat, ws)
    for step in 1:nsteps
        for k in 2:2N-2
            i = k <= N ? k : 2N - k
            if iseven(k)
                _qstep!(θ, π, ε * r[i])
            else
                _pstep!(π, θ, ε * r[i], β, lat, ws)
            end
        end
        _pstep!(π, θ, step == nsteps ? ε * r[1] : 2 * (ε * r[1]), β, lat, ws)
    end
    return nothing
end

# Common part of the SMD cycle and of the HMC trajectory: integrate, then accept/reject.
# The decision uses the zeroth order of ΔH only; on rejection the full fields (all orders)
# are restored and the momenta are flipped.
function _evolve!(θ::Field{T,2,2}, π::Field{T,2,2}, int::IntrScheme, nsteps::Int, β, rng::AbstractRNG,
                  lat::PeriodicGrid2, accept_reject::Bool, ws::U1Workspace{T}) where {T}
    if accept_reject
        copyto!(ws.θ0.conf, θ.conf)
        copyto!(ws.π0.conf, π.conf)
    end
    H0 = hamiltonian(θ, π, β, lat)
    _integrate!(θ, π, int, nsteps, β, lat, ws)
    dH = hamiltonian(θ, π, β, lat) - H0
    acc = true
    if accept_reject
        R = realtype(T)
        d = zeroth(dH)
        acc = rand(rng, R) < exp(-d)          # false if ΔH is NaN
        if !acc
            copyto!(θ.conf, ws.θ0.conf)
            @inbounds for i in eachindex(π.conf)
                π.conf[i] = -ws.π0.conf[i]
            end
        end
    end
    wrap!(θ, lat)
    return dH, acc
end

"""
    smd_step!(θ, π, int, γ, β, rng, lat; accept_reject = true, ws = U1Workspace(T, lat))

One SMD cycle of step size ε = `int.eps` (docs/conventions.md §6):
1. momentum refresh π → c1 π + c2 υ, c1 = exp(-γ ε), c2 = sqrt(1 - c1²), υ ~ N(0,1);
2. one integration step I_ε (`int.Nleaps` is not used);
3. accept with probability min(1, exp(-ΔH)); on rejection θ is kept and π → -π.

With `accept_reject = false` step 3 is skipped. The angles are wrapped to (-π, π] at the
end. The noise υ is real, so for a series type it enters the zeroth order only and
the tangent of the momenta is multiplied by c1.

Returns `(ΔH, accepted)`; ΔH has the element type of the fields (use `zeroth(ΔH)`), and
is returned also when there is no accept/reject step.
"""
function smd_step!(θ::Field{T,2,2}, π::Field{T,2,2}, int::IntrScheme, γ, β, rng::AbstractRNG, lat::PeriodicGrid2;
                   accept_reject::Bool = true, ws::U1Workspace{T} = U1Workspace(T, lat)) where {T}
    R  = realtype(T)
    ε  = int.eps
    if isinf(zeroth(γ))                 # full refresh
        c1 = zero(ε); c2 = one(ε)
    elseif iszero(zeroth(γ))            # no refresh
        c1 = one(ε); c2 = zero(ε)
    else
        c1 = exp(-(γ * ε)); c2 = sqrt(1 - c1 * c1)
    end
    @inbounds for i in eachindex(π.conf)
        π.conf[i] = c1 * π.conf[i] + c2 * randn(rng, R)
    end
    return _evolve!(θ, π, int, 1, β, rng, lat, accept_reject, ws)
end

"""
    hmc_trajectory!(θ, π, int, β, rng, lat; accept_reject = true, ws = U1Workspace(T, lat))

One HMC trajectory of length τ = `int.Nleaps * int.eps`: full refresh of the momenta
(for a series type their tangent is reset to zero), `int.Nleaps` steps of I_ε, then one
accept/reject step (skipped with `accept_reject = false`). The angles are wrapped to
(-π, π] at the end.

Returns `(ΔH, accepted)` as `smd_step!`.
"""
function hmc_trajectory!(θ::Field{T,2,2}, π::Field{T,2,2}, int::IntrScheme, β, rng::AbstractRNG, lat::PeriodicGrid2;
                         accept_reject::Bool = true, ws::U1Workspace{T} = U1Workspace(T, lat)) where {T}
    R = realtype(T)
    @inbounds for i in eachindex(π.conf)
        π.conf[i] = randn(rng, R)
    end
    return _evolve!(θ, π, int, int.Nleaps, β, rng, lat, accept_reject, ws)
end
