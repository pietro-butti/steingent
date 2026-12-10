# G2c: cost of the side runs against the generation of the ensemble, measured on one thread at every G2 point.
#
# Run from the repository root on an otherwise idle machine:
#     julia --project=. src/est/g2c_cost.jl results/G2/data/ens results/G2
#
# Per point (first seed of the ensemble directory, its HMC parameters, its first stored configuration as start):
#   trajectory   one HMC trajectory of the ensemble (B's `hmc_trajectory!`, accept/reject) + one `instanton_hit!`, no measurement;
#   force        one `grad_action!` (the unit of conventions §7);
#   tangent step one OMF2 step of the forced tangent walker (fused kernel: ∇S and Hζ - ∇O), with refresh and wrapping;
#   plain step   one OMF2 step of a plain walker;
#   measurement  at a horizon: P, W(1x2), W(2x2) with their gradients along ζ, and |ζ|² (tangent walker); O (plain walker);
#   start        copy of the configuration and momentum draw.
# Times are minima over 100 blocks; one block = enough repetitions for about 20 ms. HMC-like (τ sqrt(β) = 1) and SMD
# (γ/sqrt(β) = 1) at eps sqrt(β) = 1/4. A side run to the horizon h (T sqrt(β) = h, 4h steps) costs
#   dropped:        start + 4h tangent steps + measurement
#   walker average: that + N_w (start + 4h plain steps + O).
# Writes g2c_cost.md and g2c_cost.csv.

using Lattice, Random, Printf
include(joinpath(@__DIR__, "SMDTangent.jl"))
include(joinpath(@__DIR__, "G2Tangent.jl"))
using .SMDTangent, .G2Tangent

function code_version()
    root = normpath(joinpath(@__DIR__, "..", ".."))
    try
        h = String(readchomp(`git -C $root rev-parse --short HEAD`))
        dirty = !isempty(readchomp(`git -C $root status --porcelain -- src`))
        return dirty ? h * "+dirty" : h
    catch
        return "unknown"
    end
end

# time per call in μs: `f()` is called in blocks sized for about 20 ms; the minimum over the blocks is returned (timing noise only adds)
function timeit(f; blocks = 100)
    f(); t0 = time_ns(); f(); dt = max(time_ns() - t0, 1)
    n = max(1, round(Int, 2e7 / dt))
    best = Inf
    for _ in 1:blocks
        t0 = time_ns()
        for _ in 1:n
            f()
        end
        best = min(best, (time_ns() - t0) / n / 1e3)
    end
    return best
end

function point_cost(dir)
    ensfile = first(sort(filter(f -> endswith(f, "_ens.jld2"), readdir(dir; join = true))))
    m, _ = load_ensemble(ensfile)
    L = m["L1"]; β = m["beta"]; lat = Grid{2}((L, L), (L, L)); sq = sqrt(β)
    stem = replace(basename(ensfile), "_ens.jld2" => "_")
    f0 = first(sort(filter(f -> startswith(f, stem) && all(isdigit, f[length(stem)+1:end-5]), readdir(dir))))
    θ0, _ = load_config(joinpath(dir, f0), lat)
    rng = Xoshiro(4242)
    # generation
    θ = Field{Float64,2,2}(lat); θ.conf .= θ0.conf; π = Field{Float64,2,2}(lat); ws = U1Workspace(Float64, lat)
    int = omf2(Float64, m["eps"], m["n_md"])
    t_traj = timeit(() -> (hmc_trajectory!(θ, π, int, β, rng, lat; accept_reject = true, ws = ws); instanton_hit!(θ, β, rng, lat)))
    g = Field{Float64,2,2}(lat); sp = Field{Float64,2,1}(lat)
    t_grad = timeit(() -> grad_action!(g, θ, β, lat; scratch = sp))
    integ = md_integrator("omf2"); ε = 1 / (4 * sq)
    rows = NamedTuple[]
    for (walker, c1, nref) in (("hmc", 0.0, 4), ("smd", exp(-1.0 * sq * ε), 1))
        c2 = sqrt(1 - c1^2)
        wt = G2Walker(lat, [:forced]); wp = G2Walker(lat, Symbol[])
        g2_start!(wt, θ0, rng, lat); g2_start!(wp, θ0, rng, lat)
        for _ in 1:8                                   # a generic tangent
            wt.nstep % nref == 0 && g2_refresh!(wt, c1, c2, rng); g2_step!(wt, integ, ε, β, lat)
        end
        # the walkers are restarted every 48 steps (the tangent must stay finite); the start is 1/48 of a start per step in these two times
        t_tan = timeit(() -> (wt.nstep >= 48 && g2_start!(wt, θ0, rng, lat); wt.nstep % nref == 0 && g2_refresh!(wt, c1, c2, rng); g2_step!(wt, integ, ε, β, lat)))
        t_plain = timeit(() -> (wp.nstep >= 48 && g2_start!(wp, θ0, rng, lat); wp.nstep % nref == 0 && g2_refresh!(wp, c1, c2, rng); g2_step!(wp, integ, ε, β, lat)))
        t_meas = timeit(() -> (wilson_grad_dot(wt.θ, wt.ζθ[1], 1, 1, lat, wt.θP, wt.ηP); wilson_grad_dot(wt.θ, wt.ζθ[1], 1, 2, lat, wt.θP, wt.ηP);
                               wilson_grad_dot(wt.θ, wt.ζθ[1], 2, 2, lat, wt.θP, wt.ηP); sum(abs2, wt.ζθ[1].conf)))
        t_O = timeit(() -> source(wp.θ, lat))
        ws2 = G2Walker(lat, [:forced])
        t_start = timeit(() -> g2_start!(ws2, θ0, rng, lat))
        push!(rows, (beta = β, L = L, walker = walker, n_md = m["n_md"], forces_per_traj = 2 * m["n_md"] + 1, t_traj = t_traj, t_grad = t_grad,
                     t_tan = t_tan, t_plain = t_plain, t_meas = t_meas, t_O = t_O, t_start = t_start))
    end
    return rows
end

ensdir = rstrip(ARGS[1], '/'); outdir = ARGS[2]
dirs = sort(filter(isdir, readdir(ensdir; join = true)), by = d -> (parse(Float64, split(basename(d), "_b")[2]), parse(Int, split(basename(d), "_b")[1][2:end])))
rows = reduce(vcat, [point_cost(d) for d in dirs])
io = IOBuffer()
println(io, "# G2c: cost of the side runs and of the generation\n")
println(io, "Generated by `julia --project=. src/est/g2c_cost.jl ", join(ARGS, " "), "`, code ", code_version(), ", one thread; minima over 100 blocks, times in μs.")
println(io, "`trajectory`: one HMC trajectory of the ensemble with its instanton update (no measurement). `force`: one `grad_action!`.")
println(io, "Walkers at eps sqrt(β) = 1/4 (eps/eps_max = 0.277), OMF2: two force evaluations per step. `tangent/plain` is the cost ratio c of a tangent step.")
println(io, "Side run to T sqrt(β) = h: dropped = start + 4h tangent steps + measurement; walker average adds N_w (start + 4h plain steps + O).\n")
println(io, "| beta | L | walker | trajectory | in forces (counted: 2 n_md + 1) | force | tangent step | plain step | tangent/plain | plain step in forces | measurement | O | start | side run h = 2, N_w = 4, in trajectories |")
println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows
    side = r.t_start + 8 * r.t_tan + r.t_meas + 4 * (r.t_start + 8 * r.t_plain + r.t_O)
    @printf(io, "| %g | %d | %s | %.1f | %.2f (%d) | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n", r.beta, r.L, r.walker == "hmc" ? "HMC-like" : "SMD",
            r.t_traj, r.t_traj / r.t_grad, r.forces_per_traj, r.t_grad, r.t_tan, r.t_plain, r.t_tan / r.t_plain, r.t_plain / r.t_grad, r.t_meas, r.t_O, r.t_start, side / r.t_traj)
end
s = String(take!(io)); print(s)
write(joinpath(outdir, "g2c_cost.md"), s)
open(joinpath(outdir, "g2c_cost.csv"), "w") do f
    println(f, join(keys(rows[1]), ","))
    for r in rows
        println(f, join((x isa AbstractFloat ? @sprintf("%.6g", x) : string(x) for x in values(r)), ","))
    end
end
