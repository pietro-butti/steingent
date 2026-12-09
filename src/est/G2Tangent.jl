###
### file:    G2Tangent.jl
### created: 2026-12-09 (steingent, Agent C, gate G2)
###
### Molecular-dynamics walkers (HMC-like and SMD, docs/conventions.md §6, no accept/reject) for 2D U(1) that carry
### several tangents along the same path, for the instability map of gate G2:
###
###     :unforced   ζ'' + γ ζ' + H ζ = 0             H = Bᵀ diag(β cos θ_P) B on the real path, ∇O set to 0
###     :hplus      the same with D = β max(cos θ_P, 0) instead of β cos θ_P        (diagnostic intervention of G2b)
###     :forced     ζ'' + γ ζ' + H ζ = ∇O            the tangent of G1b (ζ = ∂θ/∂β at fixed momentum draws)
###
### Stage by stage, with the list integrators of SMDTangent.jl (coefficients of Lattice.MolecularDynamics):
###     P(c):  π → π - c eps ∇S(θ)          ζ_π → ζ_π - c eps Bᵀ(D ⊙ Bζ_θ)   [+ c eps ∇O for :forced, ∇O = -Bᵀ sin θ_P]
###     Q(c):  θ → θ + c eps π              ζ_θ → ζ_θ + c eps ζ_π
###     refresh:  π → c1 π + c2 υ           ζ_π → c1 ζ_π
###
### Built on Agent B's API: `plaquette_angles!` gives Bθ and Bζ (B = the ±1 incidence matrix of conventions §2), `wrap!`,
### `topological_charge`, and the geometry (`dw`). The transpose Bᵀ is written here (`Bt!`, formula of conventions §3)
### because B's module does not export one; g2_checks.jl verifies it against B's API (adjoint of `plaquette_angles!`,
### `grad_action!`, `grad_source!`, `hvp!`) to round-off. One kernel pass per new θ fills ∇S and all tangent forces from
### one evaluation of the plaquette angles, and records the curvature diagnostics of G2b:
###     min_P cos θ_P  and  #{P: cos θ_P < 0}  at every θ where the force is evaluated (start and middle of each OMF2 step).
###

module G2Tangent

using Lattice, Random
using ..SMDTangent: MDIntegrator

export Bt!, G2Walker, g2_start!, g2_refresh!, g2_step!, g2_kernel!, random_range_Bt!, gauge_holonomy_components,
       wilson_grad_dot, g2_reset_diag!, g2c_side_run!

"""
    Bt!(g, s, lat)

g = Bᵀ s for a plaquette field `s`:  g_{y,1} = s(y) - s(y-2̂),  g_{y,2} = s(y-1̂) - s(y)   (conventions §3).
"""
function Bt!(g::Field{T,2,2}, s::Field{T,2,1}, lat) where {T}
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
    G2Walker(lat, modes)

Walker with angles `θ`, momenta `π` and one tangent (`ζθ[k]`, `ζπ[k]`) per entry of `modes` (:unforced, :hplus, :forced).
`g` = ∇S(θ) and `f[k]` = tangent force are cached until θ changes. Diagnostics since the last `g2_reset_diag!`:
`mincos` (minimum over the path of min_P cos θ_P), `negsum` (sum over force evaluations of #{P: cos θ_P < 0}),
`negmax` (its maximum), `neval` (number of force evaluations = distinct θ visited). `nforce` counts all kernel passes.
"""
mutable struct G2Walker
    θ::Field{Float64,2,2}
    π::Field{Float64,2,2}
    g::Field{Float64,2,2}
    ζθ::Vector{Field{Float64,2,2}}
    ζπ::Vector{Field{Float64,2,2}}
    f::Vector{Field{Float64,2,2}}
    modes::Vector{Symbol}
    θP::Field{Float64,2,1}
    cP::Field{Float64,2,1}
    sP::Field{Float64,2,1}
    ηP::Field{Float64,2,1}
    valid::Bool
    nforce::Int
    nstep::Int
    mincos::Float64
    negsum::Int
    negmax::Int
    neval::Int
    function G2Walker(lat, modes)
        all(m -> m in (:unforced, :hplus, :forced), modes) || throw(ArgumentError("modes must be :unforced, :hplus or :forced"))
        F() = (x = Field{Float64,2,2}(lat); fill!(x.conf, 0.0); x)
        P() = (x = Field{Float64,2,1}(lat); fill!(x.conf, 0.0); x)
        n = length(modes)
        return new(F(), F(), F(), [F() for _ in 1:n], [F() for _ in 1:n], [F() for _ in 1:n], collect(Symbol, modes),
                   P(), P(), P(), P(), false, 0, 0, Inf, 0, 0, 0)
    end
end

g2_reset_diag!(w::G2Walker) = (w.mincos = Inf; w.negsum = 0; w.negmax = 0; w.neval = 0; nothing)

"""
    g2_kernel!(w, beta, lat)

If θ has changed since the last call: θ_P = Bθ (B's `plaquette_angles!`), ∇S = Bᵀ(β sin θ_P), and for every tangent
f = Bᵀ(D ⊙ Bζ_θ) with D = β cos θ_P (:unforced, :forced) or β max(cos θ_P, 0) (:hplus); :forced adds -∇O = Bᵀ sin θ_P.
Updates the curvature diagnostics. One call counts as one force evaluation.
"""
function g2_kernel!(w::G2Walker, beta::Float64, lat)
    w.valid && return nothing
    plaquette_angles!(w.θP, w.θ, lat)
    mc = Inf; nneg = 0
    @inbounds for i in eachindex(w.θP.conf)
        s, c = sincos(w.θP.conf[i])
        w.cP.conf[i] = c
        w.θP.conf[i] = s                      # θP now holds sin θ_P
        w.sP.conf[i] = beta * s
        mc = min(mc, c); nneg += c < 0
    end
    Bt!(w.g, w.sP, lat)
    @inbounds for k in eachindex(w.modes)
        plaquette_angles!(w.ηP, w.ζθ[k], lat)             # Bζ_θ
        m = w.modes[k]
        if m === :unforced
            for i in eachindex(w.ηP.conf)
                w.sP.conf[i] = beta * w.cP.conf[i] * w.ηP.conf[i]
            end
        elseif m === :hplus
            for i in eachindex(w.ηP.conf)
                w.sP.conf[i] = beta * max(w.cP.conf[i], 0.0) * w.ηP.conf[i]
            end
        else
            for i in eachindex(w.ηP.conf)
                w.sP.conf[i] = beta * w.cP.conf[i] * w.ηP.conf[i] + w.θP.conf[i]
            end
        end
        Bt!(w.f[k], w.sP, lat)
    end
    w.mincos = min(w.mincos, mc); w.negsum += nneg; w.negmax = max(w.negmax, nneg); w.neval += 1
    w.nforce += 1
    w.valid = true
    return nothing
end

"""
    random_range_Bt!(ζ, w, rng, lat)

ζ = Bᵀ w / |Bᵀ w| with w a plaquette field of independent N(0,1) numbers (drawn in storage order): a random unit vector
of range(Bᵀ), the space orthogonal to the gauge and holonomy directions.
"""
function random_range_Bt!(ζ::Field{Float64,2,2}, w::Field{Float64,2,1}, rng::AbstractRNG, lat)
    @inbounds for i in eachindex(w.conf)
        w.conf[i] = randn(rng)
    end
    Bt!(ζ, w, lat)
    n = sqrt(sum(abs2, ζ.conf))
    ζ.conf ./= n
    return nothing
end

"""
    g2_start!(w, θ0, rng)

Start at the configuration `θ0` with π_0 ~ N(0,1) (one draw per link, storage order). Tangents: :forced starts at
ζ_θ = ζ_π = 0; :unforced and :hplus start at the same ζ_θ = Bᵀw/|Bᵀw| (w drawn after the momenta), ζ_π = 0.
"""
function g2_start!(w::G2Walker, θ0::Field{Float64,2,2}, rng::AbstractRNG, lat)
    @inbounds for i in eachindex(w.θ.conf)
        w.θ.conf[i] = θ0.conf[i]
        w.π.conf[i] = randn(rng)
    end
    first = 0
    for k in eachindex(w.modes)
        fill!(w.ζπ[k].conf, 0.0)
        if w.modes[k] === :forced
            fill!(w.ζθ[k].conf, 0.0)
        elseif first == 0
            random_range_Bt!(w.ζθ[k], w.ηP, rng, lat); first = k
        else
            copyto!(w.ζθ[k].conf, w.ζθ[first].conf)
        end
    end
    w.nstep = 0; w.valid = false
    g2_reset_diag!(w)
    return nothing
end

"π → c1 π + c2 υ, υ ~ N(0,1) per link in storage order; ζ_π → c1 ζ_π for every tangent."
function g2_refresh!(w::G2Walker, c1::Float64, c2::Float64, rng::AbstractRNG)
    @inbounds for i in eachindex(w.π.conf)
        w.π.conf[i] = c1 * w.π.conf[i] + c2 * randn(rng)
    end
    for k in eachindex(w.modes)
        w.ζπ[k].conf .*= c1
    end
    return nothing
end

"""
    g2_step!(w, integ, eps, beta, lat; frozen = false)

One step I_eps of the field and of all tangents. With `frozen = true` the field (θ, π) is not moved (the tangents then
see a constant Hessian: used by the harmonic check).
"""
function g2_step!(w::G2Walker, integ::MDIntegrator, eps::Float64, beta::Float64, lat; frozen::Bool = false)
    @inbounds for j in eachindex(integ.coef)
        h = integ.coef[j] * eps
        if integ.isp[j]
            g2_kernel!(w, beta, lat)
            if !frozen
                for i in eachindex(w.π.conf)
                    w.π.conf[i] -= h * w.g.conf[i]
                end
            end
            for k in eachindex(w.modes)
                zp = w.ζπ[k].conf; f = w.f[k].conf
                for i in eachindex(zp)
                    zp[i] -= h * f[i]
                end
            end
        else
            if !frozen
                for i in eachindex(w.θ.conf)
                    w.θ.conf[i] += h * w.π.conf[i]
                end
            end
            for k in eachindex(w.modes)
                zt = w.ζθ[k].conf; zp = w.ζπ[k].conf
                for i in eachindex(zt)
                    zt[i] += h * zp[i]
                end
            end
            w.valid = false
        end
    end
    frozen || wrap!(w.θ, lat)        # ∇S and H are periodic: a valid cache stays valid
    w.nstep += 1
    return nothing
end

"""
    gauge_holonomy_components(ζ, lat) -> (gauge, hol)

Components of a link field outside range(Bᵀ) = ker(B)^⊥:
`gauge` = max_x |Σ_μ (ζ_{x,μ} - ζ_{x-μ̂,μ})|  (projection on the gauge direction δθ_{y,μ} = δ_{y,x} - δ_{y+μ̂,x}),
`hol`   = max_μ |Σ_x ζ_{x,μ}| / sqrt(V)     (projection on the two normalised constant fields, the holonomy directions).
Both vanish identically for ζ in range(Bᵀ).
"""
function gauge_holonomy_components(ζ::Field{Float64,2,2}, lat)
    gmax = 0.0; h1 = 0.0; h2 = 0.0
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        b1, r1 = dw((b, r), 1, lat)
        b2, r2 = dw((b, r), 2, lat)
        d = (ζ.conf[b, 1, r] - ζ.conf[b1, 1, r1]) + (ζ.conf[b, 2, r] - ζ.conf[b2, 2, r2])
        gmax = max(gmax, abs(d))
        h1 += ζ.conf[b, 1, r]; h2 += ζ.conf[b, 2, r]
    end
    V = lat.bsz * lat.rsz
    return gmax, max(abs(h1), abs(h2)) / sqrt(V)
end

"""
    wilson_grad_dot(θ, ζ, R, T, lat, θP, ηP) -> (W, ∇W·ζ)

Position-averaged Wilson loop W(R,T) = (1/V) Σ_x cos Φ_A(x) and its directional derivative along the link field ζ,
∇W·ζ = -(1/V) Σ_x sin Φ_A(x) Σ_{P in A(x)} (Bζ)_P   (conventions §5; T along μ = 1, R along μ = 2, as B's `wilson_loop`).
`θP`, `ηP` are plaquette scratch fields (filled with Bθ and Bζ).
"""
function wilson_grad_dot(θ::Field{Float64,2,2}, ζ::Field{Float64,2,2}, R::Int, T::Int, lat,
                         θP::Field{Float64,2,1}, ηP::Field{Float64,2,1})
    plaquette_angles!(θP, θ, lat)
    plaquette_angles!(ηP, ζ, lat)
    W = 0.0; D = 0.0
    @inbounds for r in 1:lat.rsz, b in 1:lat.bsz
        Φ = 0.0; dΦ = 0.0
        row = (b, r)
        for _ in 1:T
            p = row
            for _ in 1:R
                Φ += θP.conf[p[1], 1, p[2]]; dΦ += ηP.conf[p[1], 1, p[2]]
                p = up(p, 2, lat)
            end
            row = up(row, 1, lat)
        end
        s, c = sincos(Φ)
        W += c; D -= s * dΦ
    end
    V = lat.bsz * lat.rsz
    return W / V, D / V
end

"""
    g2c_side_run!(out, i, θ0, wt, ww, integ, eps, c1, n_refresh, beta, rng, rngw, lat, hsteps)

One side run of G2c from the stored configuration `θ0` (not modified). `wt` is a walker with the single tangent `:forced`
(ζ = 0 at the start: the tangent of G1b, ζ = ∂θ/∂β at fixed momentum draws); `ww` are plain walkers (no tangent) from the
same θ0 with independent momenta (`rngw`). Refresh with `c1` before every `n_refresh`-th step (SMD: n_refresh = 1,
c1 = exp(-γ eps); HMC-like: n_refresh = τ/eps, c1 = 0). At the horizons after `hsteps[j]` steps, row `i` is filled:

    out.O[i, j]    O(θ_T) = Σ_P cos θ_P on the tangent walker            out.Z2[i, j]   |ζ_θ(T)|²
    out.DP[i, j]   ∇P(θ_T)·ζ_θ(T), P = O/V                                (tangent term of the mean plaquette)
    out.W12[i, j], out.DW12[i, j]   W(1x2)(θ_T) and ∇W(1x2)(θ_T)·ζ_θ(T)   (R×T = 1×2 as in B's run_hmc)
    out.W22[i, j], out.DW22[i, j]   the same for W(2x2)
    out.WO[i, j, k]   O(θ'_T) of the k-th plain walker

The order of the random draws is that of `SMDTangent.md_side_run!` (start of the tangent walker, start of the plain walkers,
then per horizon the tangent walker and the plain walkers one after the other), so that the two agree for the mean plaquette.
"""
function g2c_side_run!(out, i::Int, θ0::Field{Float64,2,2}, wt::G2Walker, ww::Vector{G2Walker}, integ::MDIntegrator, eps::Float64,
                       c1::Float64, n_refresh::Int, beta::Float64, rng::AbstractRNG, rngw::AbstractRNG, lat, hsteps::Vector{Int})
    wt.modes == [:forced] || throw(ArgumentError("g2c_side_run!: the tangent walker must carry the single tangent :forced"))
    c2 = sqrt(1 - c1 * c1)
    V = lat.bsz * lat.rsz
    g2_start!(wt, θ0, rng, lat)
    for w in ww
        g2_start!(w, θ0, rngw, lat)
    end
    @inbounds for j in eachindex(hsteps)             # θP, ηP serve as scratch below: the cached forces g, f do not depend on them
        while wt.nstep < hsteps[j]
            wt.nstep % n_refresh == 0 && g2_refresh!(wt, c1, c2, rng)
            g2_step!(wt, integ, eps, beta, lat)
        end
        ζ = wt.ζθ[1]
        P, dP = wilson_grad_dot(wt.θ, ζ, 1, 1, lat, wt.θP, wt.ηP)
        out.O[i, j] = P * V; out.DP[i, j] = dP
        out.W12[i, j], out.DW12[i, j] = wilson_grad_dot(wt.θ, ζ, 1, 2, lat, wt.θP, wt.ηP)
        out.W22[i, j], out.DW22[i, j] = wilson_grad_dot(wt.θ, ζ, 2, 2, lat, wt.θP, wt.ηP)
        out.Z2[i, j] = sum(abs2, ζ.conf)
        for (k, w) in enumerate(ww)
            while w.nstep < hsteps[j]
                w.nstep % n_refresh == 0 && g2_refresh!(w, c1, c2, rngw)
                g2_step!(w, integ, eps, beta, lat)
            end
            out.WO[i, j, k] = source(w.θ, lat)
        end
    end
    return nothing
end

end # module
