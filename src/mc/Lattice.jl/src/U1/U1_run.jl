###
### file:    U1_run.jl
### Production run: HMC with accept/reject and measurements after every trajectory.
###

"""
    run_hmc(; L1, L2, B1 = L1, B2 = L2, beta, seed, n_therm, n_traj, n_md, tau = 1.0,
              integrator = "omf2", instanton = false, start = "cold", outdir = nothing,
              code_version = "unknown", command = "", n_save = 0)

HMC for 2D U(1) with periodic boundary conditions (Float64). `n_therm` trajectories are
discarded, then `n_traj` trajectories are run with measurements after each one. Every
`n_save`-th configuration is written to `outdir` (0: only the last one).

With `instanton = true` every trajectory is followed by one `instanton_hit!` (global
Metropolis update of the topological charge); the metadata then say
`algorithm = "hmc+instanton"`. Both updates are exact, so the sampled distribution is
the same; the second one is needed where HMC alone does not change Q (large β).

Measured after each trajectory (keys of the returned `obs` dictionary):

| key      | quantity |
|---|---|
| `plaq`   | (1/V) Σ cos θ_P = 1 - S/(βV)                 (from `action`) |
| `plaq_g` | ‖∇S‖² / (4βV)                                (from `grad_action!`) |
| `plaq_h` | vᵀHv / (4βV), v a random ±1 link field       (from `hvp!`) |
| `Q`      | topological charge |
| `W12`    | Wilson loop R×T = 1×2 (area 2) |
| `W22`    | Wilson loop R×T = 2×2 (area 4) |
| `dH`     | ΔH of the trajectory |
| `acc`    | 1 if the trajectory was accepted |
| `inst`   | sign of the accepted instanton proposal (0 if rejected or switched off) |

`plaq_g` and `plaq_h` have the same expectation value as `plaq`: integrating by parts,
⟨‖∇S‖²⟩ = ⟨Tr H⟩, and Tr H = 4β Σ cos θ_P because every plaquette contains four links;
vᵀHv averaged over v is Tr H.

Returns `(meta, obs)`; if `outdir` is given both are also written with `save_ensemble`.
"""
function run_hmc(; L1::Int, L2::Int, B1::Int = L1, B2::Int = L2, beta::Float64, seed::Int,
                 n_therm::Int, n_traj::Int, n_md::Int, tau::Float64 = 1.0, integrator::String = "omf2",
                 instanton::Bool = false, start::String = "cold", outdir::Union{Nothing,String} = nothing,
                 code_version::String = "unknown", command::String = "", n_save::Int = 0)
    lat = Grid{2}((L1, L2), (B1, B2))
    V   = L1 * L2
    eps = tau / n_md
    int = integrator == "omf2"     ? omf2(Float64, eps, n_md) :
          integrator == "leapfrog" ? leapfrog(Float64, eps, n_md) :
          integrator == "omf4"     ? omf4(Float64, eps, n_md) :
          throw(ArgumentError("unknown integrator $integrator"))
    rng = Xoshiro(seed)

    θ  = Field{Float64,2,2}(lat)
    π  = Field{Float64,2,2}(lat)
    g  = Field{Float64,2,2}(lat)
    v  = Field{Float64,2,2}(lat)
    w  = Field{Float64,2,2}(lat)
    sp = Field{Float64,2,1}(lat)
    ws = U1Workspace(Float64, lat)

    start == "cold" ? cold!(θ) : start == "hot" ? hot!(θ, rng) : throw(ArgumentError("unknown start $start"))

    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L1, "L2" => L2, "B1" => B1, "B2" => B2, "bc" => "periodic",
        "algorithm" => (instanton ? "hmc+instanton" : "hmc"), "integrator" => integrator, "gamma" => Inf, "eps" => eps, "n_md" => n_md,
        "tau" => tau, "seed" => seed, "rng" => "Xoshiro", "start" => start, "code_version" => code_version,
        "command" => command, "n_therm" => n_therm, "n_skip" => 1, "n_traj" => n_traj)

    acc_therm = 0
    for _ in 1:n_therm
        _, acc = hmc_trajectory!(θ, π, int, beta, rng, lat; ws = ws)
        acc_therm += acc
        instanton && instanton_hit!(θ, beta, rng, lat)
    end

    names = ("plaq", "plaq_g", "plaq_h", "Q", "W12", "W22", "dH", "acc", "inst")
    obs = Dict{String,Vector{Float64}}(n => Vector{Float64}(undef, n_traj) for n in names)
    ws.nforce[] = 0
    t0 = time()
    for i in 1:n_traj
        dH, acc = hmc_trajectory!(θ, π, int, beta, rng, lat; ws = ws)
        obs["inst"][i] = instanton ? instanton_hit!(θ, beta, rng, lat) : 0

        obs["plaq"][i] = 1 - action(θ, beta, lat) / (beta * V)

        grad_action!(g, θ, beta, lat; scratch = sp)
        obs["plaq_g"][i] = sum(abs2, g.conf) / (4 * beta * V)

        @inbounds for j in eachindex(v.conf)
            v.conf[j] = rand(rng, Bool) ? 1.0 : -1.0
        end
        hvp!(w, θ, v, beta, lat; scratch = sp)
        vHv = 0.0
        @inbounds for j in eachindex(v.conf)
            vHv += v.conf[j] * w.conf[j]
        end
        obs["plaq_h"][i] = vHv / (4 * beta * V)

        obs["Q"][i]   = topological_charge(θ, lat)
        obs["W12"][i] = wilson_loop(θ, 1, 2, lat; scratch = sp)
        obs["W22"][i] = wilson_loop(θ, 2, 2, lat; scratch = sp)
        obs["dH"][i]  = dH
        obs["acc"][i] = acc

        if outdir !== nothing && n_save > 0 && i % n_save == 0
            save_config(outdir, θ, meta, lpad(i, 8, '0'))
        end
    end
    meta["seconds"]              = time() - t0
    meta["acceptance"]           = sum(obs["acc"]) / n_traj
    meta["acceptance_therm"]     = n_therm > 0 ? acc_therm / n_therm : NaN
    meta["instanton_acceptance"] = count(!iszero, obs["inst"]) / n_traj
    meta["grad_evals_per_traj"]  = ws.nforce[] / n_traj

    if outdir !== nothing
        save_config(outdir, θ, meta, "last")
        save_ensemble(outdir, meta, obs)
    end
    return meta, obs
end
