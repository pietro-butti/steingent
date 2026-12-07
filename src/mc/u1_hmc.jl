# Production run of 2D U(1) with HMC (accept/reject), measurements after every trajectory.
#
# Run from the repository root, for example
#     julia --project=. src/mc/u1_hmc.jl L=8 beta=2.0 seed=1 n_therm=5000 n_traj=250000 n_md=6 outdir=src/mc/data/g0
#
# Arguments (key=value): L (or L1, L2), B (block size, default L), beta, seed, n_therm, n_traj, n_md,
# tau (default 1.0), integrator (omf2 | leapfrog | omf4), instanton (0 | 1: one global instanton update after
# every trajectory), start (cold | hot), outdir, n_save.
# Output: <outdir>/u1_L{L1}x{L2}_b{beta}_s{seed}_ens.jld2 (metadata and measurement histories) and the last
# configuration. The metadata record this command, the git commit of the code and the seed.

using Lattice, Printf, Statistics

args = Dict(String(split(a, "=", limit = 2)[1]) => String(split(a, "=", limit = 2)[2]) for a in ARGS)
geti(k, d) = haskey(args, k) ? parse(Int, args[k]) : d
getf(k, d) = haskey(args, k) ? parse(Float64, args[k]) : d
L  = geti("L", 0)
L1 = geti("L1", L); L2 = geti("L2", L)
(L1 > 0 && L2 > 0 && haskey(args, "beta") && haskey(args, "seed")) || error("need L (or L1, L2), beta and seed")
B  = geti("B", 0)

function code_version()
    root = normpath(joinpath(@__DIR__, "..", ".."))
    try
        hash  = String(readchomp(`git -C $root rev-parse --short HEAD`))
        dirty = !isempty(readchomp(`git -C $root status --porcelain -- src/mc`))
        return dirty ? hash * "-dirty" : hash
    catch
        return "unknown"
    end
end

command = "julia --project=. src/mc/u1_hmc.jl " * join(ARGS, " ")
meta, obs = run_hmc(L1 = L1, L2 = L2, B1 = B > 0 ? B : L1, B2 = B > 0 ? B : L2,
                    beta = parse(Float64, args["beta"]), seed = parse(Int, args["seed"]),
                    n_therm = geti("n_therm", 1000), n_traj = geti("n_traj", 10000), n_md = geti("n_md", 10),
                    tau = getf("tau", 1.0), integrator = get(args, "integrator", "omf2"), instanton = geti("instanton", 0) == 1,
                    start = get(args, "start", "cold"), outdir = get(args, "outdir", nothing),
                    code_version = code_version(), command = command, n_save = geti("n_save", 0))

Q = round.(Int, obs["Q"])
@printf("L=%dx%d beta=%s seed=%d %s %s eps=%.4f n_md=%d | traj=%d acc=%.4f <exp(-dH)>=%.4f inst.acc=%.4f | plaq=%.6f | <Q^2>=%.4f Q changes=%d | %.1f s | code %s\n",
        L1, L2, args["beta"], meta["seed"], meta["algorithm"], meta["integrator"], meta["eps"], meta["n_md"], meta["n_traj"],
        meta["acceptance"], mean(exp.(-obs["dH"])), meta["instanton_acceptance"], mean(obs["plaq"]), mean(abs2, Q),
        count(!iszero, diff(Q)), meta["seconds"], meta["code_version"])
