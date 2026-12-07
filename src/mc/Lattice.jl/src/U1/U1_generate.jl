###
### file:    U1_generate.jl
### Generation of configurations (HMC or SMD), written one file per configuration.
### Used by the command-line program src/mc/u1_main.jl.
###

"""
    generate_configs(; L1, L2, B1, B2, beta, seed, algorithm, integrator, eps, n_md, gamma,
                       accept_reject, instanton, start, n_therm, n_conf, n_skip, outdir,
                       code_version = "unknown", command = "", verbose = true)

Generate `n_conf` configurations of 2D U(1) (Float64, periodic boundary conditions) and
write them to `outdir`. There are no defaults for the physical and algorithmic parameters.

One **update** has molecular-dynamics time `eps * n_md`:
- `algorithm = "hmc"`: one HMC trajectory of `n_md` steps of size `eps` (`gamma` must be `Inf`);
- `algorithm = "smd"`: `n_md` SMD cycles of step size `eps` with friction `gamma`.
With `instanton = true` every update is followed by one `instanton_hit!`.
With `accept_reject = false` the accept/reject step is skipped (the sampling is then not
exact: step-size errors).

`n_therm` updates are discarded; then a configuration is written after every `n_skip`
updates. `start` is `"cold"`, `"hot"`, or the path of a configuration file to continue from.

Files (docs/conventions.md §8), with `index` = 000001, 000002, ...:
- `u1_L{L1}x{L2}_b{beta}_s{seed}_{index}.jld2`: `conf` (layout `[b, μ, r]`) and `meta`;
- `u1_L{L1}x{L2}_b{beta}_s{seed}_ens.jld2`: `meta` and `obs`, with per saved configuration
  `plaq` and `Q`, and per update `acc` (fraction of accepted steps) and `dH` (ΔH of the
  trajectory for HMC, mean ΔH of the `n_md` steps for SMD).

Returns `(meta, obs)`.
"""
function generate_configs(; L1::Int, L2::Int, B1::Int, B2::Int, beta::Float64, seed::Int, algorithm::String,
                          integrator::String, eps::Float64, n_md::Int, gamma::Float64, accept_reject::Bool,
                          instanton::Bool, start::String, n_therm::Int, n_conf::Int, n_skip::Int, outdir::String,
                          code_version::String = "unknown", command::String = "", verbose::Bool = true)
    # ---- checks
    (L1 >= 2 && L2 >= 2) || throw(ArgumentError("L1 and L2 must be at least 2"))
    (B1 >= 1 && B2 >= 1 && L1 % B1 == 0 && L2 % B2 == 0) || throw(ArgumentError("block sizes B1, B2 must divide L1, L2"))
    beta > 0 || throw(ArgumentError("beta must be positive"))
    eps > 0 || throw(ArgumentError("eps must be positive"))
    n_md >= 1 || throw(ArgumentError("n_md must be at least 1"))
    (n_therm >= 0 && n_conf >= 1 && n_skip >= 1) || throw(ArgumentError("need n_therm >= 0, n_conf >= 1, n_skip >= 1"))
    algorithm in ("hmc", "smd") || throw(ArgumentError("algorithm must be hmc or smd"))
    algorithm == "hmc" && gamma != Inf && throw(ArgumentError("hmc has a full momentum refresh: gamma must be Inf"))
    algorithm == "smd" && !(gamma >= 0) && throw(ArgumentError("smd needs gamma >= 0"))

    lat = Grid{2}((L1, L2), (B1, B2))
    V   = L1 * L2
    mk  = integrator == "omf2" ? omf2 : integrator == "leapfrog" ? leapfrog : integrator == "omf4" ? omf4 :
          throw(ArgumentError("integrator must be leapfrog, omf2 or omf4"))
    int = mk(Float64, eps, algorithm == "hmc" ? n_md : 1)
    rng = Xoshiro(seed)

    θ  = Field{Float64,2,2}(lat)
    π  = Field{Float64,2,2}(lat)
    ws = U1Workspace(Float64, lat)
    fill!(π.conf, 0.0)
    if start == "cold"
        cold!(θ)
    elseif start == "hot"
        hot!(θ, rng)
    elseif isfile(start)
        θ0, _ = load_config(start, lat)
        θ.conf .= θ0.conf
        wrap!(θ, lat)
    else
        throw(ArgumentError("start must be cold, hot, or the path of a configuration file (got $start)"))
    end

    meta = Dict{String,Any}(
        "beta" => beta, "L1" => L1, "L2" => L2, "B1" => B1, "B2" => B2, "bc" => "periodic",
        "algorithm" => (instanton ? algorithm * "+instanton" : algorithm), "integrator" => integrator,
        "gamma" => gamma, "eps" => eps, "n_md" => n_md, "tau" => eps * n_md, "accept_reject" => accept_reject,
        "instanton" => instanton, "seed" => seed, "rng" => "Xoshiro", "start" => start,
        "code_version" => code_version, "command" => command,
        "n_therm" => n_therm, "n_skip" => n_skip, "n_conf" => n_conf)

    # never overwrite an existing ensemble
    for index in ("ens", lpad(1, 6, '0'))
        f = joinpath(outdir, config_name(meta, index))
        isfile(f) && throw(ArgumentError("$f exists: choose another outdir or seed (nothing was written)"))
    end

    # one update; returns (fraction of accepted steps, ΔH)
    function update!()
        if algorithm == "hmc"
            dH, acc = hmc_trajectory!(θ, π, int, beta, rng, lat; accept_reject = accept_reject, ws = ws)
            a = Float64(acc); d = dH
        else
            a = 0.0; d = 0.0
            for _ in 1:n_md
                dH, acc = smd_step!(θ, π, int, gamma, beta, rng, lat; accept_reject = accept_reject, ws = ws)
                a += acc; d += dH
            end
            a /= n_md; d /= n_md
        end
        instanton && instanton_hit!(θ, beta, rng, lat)
        return a, d
    end

    verbose && println("# thermalisation: ", n_therm, " updates")
    acc_therm = 0.0
    for _ in 1:n_therm
        a, _ = update!()
        acc_therm += a
    end
    meta["acceptance_therm"] = n_therm > 0 ? acc_therm / n_therm : NaN

    n_upd = n_conf * n_skip
    obs = Dict{String,Vector{Float64}}("plaq" => zeros(n_conf), "Q" => zeros(n_conf),
                                       "acc" => zeros(n_upd), "dH" => zeros(n_upd))
    ws.nforce[] = 0
    t0 = time(); acc_sum = 0.0
    verbose && println("# index  plaquette  Q  acceptance")
    for i in 1:n_conf
        for k in 1:n_skip
            a, d = update!()
            j = (i - 1) * n_skip + k
            obs["acc"][j] = a; obs["dH"][j] = d; acc_sum += a
        end
        obs["plaq"][i] = plaquette(θ, lat)
        obs["Q"][i]    = round(topological_charge(θ, lat))
        cmeta = copy(meta)
        cmeta["index"] = i; cmeta["acceptance"] = acc_sum / (i * n_skip)
        cmeta["plaq"] = obs["plaq"][i]; cmeta["Q"] = obs["Q"][i]
        save_config(outdir, θ, cmeta, lpad(i, 6, '0'))
        verbose && println(lpad(i, 7), "  ", rpad(round(obs["plaq"][i], digits = 6), 9), "  ", lpad(Int(obs["Q"][i]), 3),
                           "  ", round(acc_sum / (i * n_skip), digits = 4))
    end
    meta["seconds"]             = time() - t0
    meta["acceptance"]          = acc_sum / n_upd
    meta["grad_evals_per_update"] = ws.nforce[] / n_upd
    save_ensemble(outdir, meta, obs)
    return meta, obs
end
