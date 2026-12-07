# Generate configurations of 2D U(1) lattice gauge theory (Wilson action, periodic boundary conditions).
#
# Run from the repository root; every quantity is set with a flag (`--name value` or `--name=value`), there are
# no hidden defaults. Example:
#
#   julia --project=. src/mc/u1_main.jl --L1 8 --L2 8 --B1 8 --B2 8 --beta 2.0 --seed 1 \
#         --algorithm hmc --integrator omf2 --eps 0.125 --n-md 8 --accept-reject true --instanton false \
#         --start cold --n-therm 1000 --n-conf 100 --n-skip 10 --outdir src/mc/data/example
#
# `julia --project=. src/mc/u1_main.jl --help` prints the list of flags.

using Lattice

const USAGE = """
usage: julia --project=. src/mc/u1_main.jl [flags]        (all flags are required unless marked optional)

lattice
  --L1 INT            lattice size in direction 1 ("time")
  --L2 INT            lattice size in direction 2 ("space")
  --B1 INT            block size in direction 1 (must divide L1; fixes the storage layout [b, mu, r])
  --B2 INT            block size in direction 2 (must divide L2)
  --L INT             optional shorthand for --L1 and --L2 together
  --B INT             optional shorthand for --B1 and --B2 together

action
  --beta FLOAT        coupling, S = beta * sum_P (1 - cos theta_P)

algorithm               one update has molecular-dynamics time eps * n_md
  --algorithm NAME    hmc : one trajectory of n_md steps, full momentum refresh, one accept/reject
                      smd : n_md SMD cycles (partial refresh with friction gamma, one step, accept/reject)
  --integrator NAME   leapfrog | omf2 | omf4
  --eps FLOAT         step size
  --n-md INT          steps per update
  --gamma FLOAT       friction of the SMD momentum refresh, c1 = exp(-gamma * eps); required for smd, not allowed for hmc
  --accept-reject BOOL  true: exact algorithm; false: no accept/reject step (step-size errors)
  --instanton BOOL    true: one global instanton update (changes Q by +-1, Metropolis) after every update

run
  --seed INT          seed of the random number generator (Xoshiro)
  --start WHAT        cold | hot | path of a configuration file (.jld2) to continue from
  --n-therm INT       updates discarded before the first configuration
  --n-conf INT        number of configurations to write
  --n-skip INT        updates between written configurations
  --outdir PATH       output directory (created if missing; an existing ensemble with the same name is never overwritten)
  --verbose BOOL      optional, default true: one line per written configuration

output in --outdir
  u1_L{L1}x{L2}_b{beta}_s{seed}_{index}.jld2   one per configuration: "conf" (array [b, mu, r]) and "meta"
  u1_L{L1}x{L2}_b{beta}_s{seed}_ens.jld2       "meta" and "obs" (plaquette and Q per configuration, acceptance and dH per update)
BOOL is true/false (or 1/0).
"""

fail(msg) = (println(stderr, "error: ", msg, "\n\n", USAGE); exit(2))

# ---------------------------------------------------------------- flags -> Dict
function parse_flags(argv)
    flags = Dict{String,String}()
    i = 1
    while i <= length(argv)
        a = argv[i]
        startswith(a, "--") || fail("unexpected argument `$a` (flags start with --)")
        if occursin("=", a)
            name, value = split(a[3:end], "=", limit = 2)
        else
            name = a[3:end]
            name == "help" && (print(USAGE); exit(0))
            i < length(argv) || fail("flag --$name needs a value")
            i += 1
            value = argv[i]
        end
        name == "help" && (print(USAGE); exit(0))
        haskey(flags, name) && fail("flag --$name given twice")
        flags[String(name)] = String(value)
        i += 1
    end
    return flags
end

isempty(ARGS) && (print(USAGE); exit(0))
flags = parse_flags(ARGS)

known = ["L", "L1", "L2", "B", "B1", "B2", "beta", "algorithm", "integrator", "eps", "n-md", "gamma", "accept-reject",
         "instanton", "seed", "start", "n-therm", "n-conf", "n-skip", "outdir", "verbose"]
for name in keys(flags)
    name in known || fail("unknown flag --$name")
end

# shorthands
for (short, long) in (("L", ("L1", "L2")), ("B", ("B1", "B2")))
    if haskey(flags, short)
        any(haskey(flags, l) for l in long) && fail("give either --$short or --$(long[1]) and --$(long[2]), not both")
        for l in long
            flags[l] = flags[short]
        end
        delete!(flags, short)
    end
end

required = ["L1", "L2", "B1", "B2", "beta", "algorithm", "integrator", "eps", "n-md", "accept-reject", "instanton",
            "seed", "start", "n-therm", "n-conf", "n-skip", "outdir"]
missing_flags = [name for name in required if !haskey(flags, name)]
isempty(missing_flags) || fail("missing flags: " * join("--" .* missing_flags, ", "))

function get_int(name)
    v = tryparse(Int, flags[name]); v === nothing && fail("--$name needs an integer, got `$(flags[name])`"); v
end
function get_float(name)
    v = tryparse(Float64, flags[name]); v === nothing && fail("--$name needs a number, got `$(flags[name])`"); v
end
function get_bool(name)
    s = lowercase(flags[name])
    s in ("true", "1") && return true
    s in ("false", "0") && return false
    fail("--$name needs true or false, got `$(flags[name])`")
end

algorithm = flags["algorithm"]
algorithm in ("hmc", "smd") || fail("--algorithm must be hmc or smd")
if algorithm == "smd"
    haskey(flags, "gamma") || fail("--algorithm smd needs --gamma")
    gamma = get_float("gamma")
else
    haskey(flags, "gamma") && fail("--gamma is not allowed with --algorithm hmc (the momenta are fully refreshed)")
    gamma = Inf
end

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

params = (L1 = get_int("L1"), L2 = get_int("L2"), B1 = get_int("B1"), B2 = get_int("B2"), beta = get_float("beta"),
          seed = get_int("seed"), algorithm = algorithm, integrator = flags["integrator"], eps = get_float("eps"),
          n_md = get_int("n-md"), gamma = gamma, accept_reject = get_bool("accept-reject"),
          instanton = get_bool("instanton"), start = flags["start"], n_therm = get_int("n-therm"),
          n_conf = get_int("n-conf"), n_skip = get_int("n-skip"), outdir = flags["outdir"],
          code_version = code_version(), command = "julia --project=. src/mc/u1_main.jl " * join(ARGS, " "),
          verbose = haskey(flags, "verbose") ? get_bool("verbose") : true)

if params.verbose
    println("# 2D U(1), configuration generation")
    for (k, v) in pairs(params)
        k == :verbose || println("# ", rpad(k, 14), v)
    end
end

meta, obs = try
    generate_configs(; params...)
catch e
    e isa ArgumentError ? fail(e.msg) : rethrow()
end

nQ = count(!iszero, diff(obs["Q"]))
println("# done: ", params.n_conf, " configurations in ", params.outdir, " | acceptance ", round(meta["acceptance"], digits = 4),
        " | mean plaquette ", round(sum(obs["plaq"]) / params.n_conf, digits = 6),
        " | Q changed between ", nQ, " of ", params.n_conf - 1, " consecutive configurations",
        " | ", round(meta["grad_evals_per_update"], digits = 1), " gradient evaluations per update | ",
        round(meta["seconds"], digits = 1), " s")
