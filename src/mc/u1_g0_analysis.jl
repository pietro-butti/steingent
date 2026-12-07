# G0 analysis: plaquette of 2D U(1) from the ensembles in a directory, against the exact torus
# values of reference/u1_exact.md. Errors with the Γ-method (ADerrors.jl); every replica (seed) is a
# separate ensemble ID.
#
# Run from the repository root:
#     julia --project=. src/mc/u1_g0_analysis.jl src/mc/data/g0 src/mc/g0/g0_table.md
#
# Three estimators of the plaquette are compared with the exact value (see `run_hmc`):
#   plaq   = 1 - S/(βV)          uses `action`
#   plaq_g = ‖∇S‖²/(4βV)         uses `grad_action!`
#   plaq_h = vᵀHv/(4βV)          uses `hvp!` (v = random ±1 field)

using Lattice, ADerrors, Printf, Statistics, Serialization

worker  = length(ARGS) >= 1 && ARGS[1] == "--group"
datadir = !worker && length(ARGS) >= 1 ? ARGS[1] : "src/mc/data/g0"
outfile = !worker && length(ARGS) >= 2 ? ARGS[2] : nothing
reffile = normpath(joinpath(@__DIR__, "..", "..", "reference", "u1_exact.md"))

# ---------------------------------------------------------------- exact values
function read_exact(path)
    tab = Dict{String,Vector{Vector{Float64}}}(); sec = ""
    for line in eachline(path)
        if startswith(line, "## ")
            sec = strip(line[4:end])
        elseif startswith(line, "| ") && isdigit(line[3])
            push!(get!(tab, sec, Vector{Float64}[]), parse.(Float64, strip.(split(strip(line, ['|', ' ']), "|"))))
        end
    end
    exact = Dict{Tuple{Int,Float64},NamedTuple}()
    inf = Dict(r[1] => r[2] for r in tab["Infinite volume"])
    for (sec, rows) in tab
        m = match(r"Torus L = (\d+)", sec); m === nothing && continue
        L = parse(Int, m[1])
        for r in rows
            exact[(L, r[1])] = (plaq = r[2], dplaq = r[3], W2 = r[5], W4 = r[6], chi = r[7], inf = inf[r[1]])
        end
    end
    return exact
end
exact = read_exact(reffile)

# ---------------------------------------------------------------- ensembles
# ADerrors keeps every primary observable (and its Fourier transform) in a global workspace for the lifetime
# of the process: 56 ensembles of 10^6 measurements do not fit in memory. So every (L, beta, algorithm) group
# is analysed in its own Julia process (`--group` mode below), which returns its rows to the main process.

# value(error) with two digits of the error
function fmt(v, e)
    (isfinite(e) && e > 0) || return @sprintf("%.6g", v)
    d = max(0, 1 - floor(Int, log10(e)))
    return @sprintf("%.*f(%d)", d, v, round(Int, e * 10.0^d))
end

# average over replicas of a (possibly derived) quantity; f maps one replica's obs to the vectors that enter
# g(means...). Returns (value, error, mean τ_int of the first primary observable).
function estimate(reps, tag, f, g = identity)
    ids = [string(tag, "_s", m["seed"]) for (m, _) in reps]
    prim = [f(o) for (_, o) in reps]                       # per replica: tuple of vectors
    nprim = length(prim[1])
    means = [sum(uwreal(collect(Float64, prim[r][k]), ids[r]) for r in eachindex(reps)) / length(reps) for k in 1:nprim]
    u = g(means...)
    uwerr(u)
    first = means[1]; uwerr(first)
    τ = mean(taui(first, id) for id in ids)
    return value(u), ADerrors.err(u), τ
end

struct Row
    L::Int; β::Float64; alg::String; name::String; val::Float64; err::Float64; exact::Float64; τ::Float64
end
pull(r::Row) = r.err > 0 ? (r.val - r.exact) / r.err : NaN        # no error estimate (e.g. frozen charge): no pull

group_key(meta) = (meta["L1"], meta["beta"], meta["algorithm"])

# rows, run information and commands of one group
function analyse_group(files, key)
    L, β, alg = key; V = L^2; ex = exact[(L, β)]
    reps = [load_ensemble(f) for f in files]
    tag = "L$(L)_b$(β)_$(alg)"
    m1 = reps[1][1]
    info = @sprintf("%d x %d | %d | %.4f | %.4f | %.3f | %.4f", length(reps), m1["n_traj"], m1["n_md"], m1["eps"],
                    mean(m["acceptance"] for (m, _) in reps), mean(m["grad_evals_per_traj"] for (m, _) in reps),
                    mean(m["instanton_acceptance"] for (m, _) in reps))
    runs = [string("`", m["command"], "` (code ", m["code_version"], ", ", round(m["seconds"], digits = 1), " s)") for (m, _) in reps]
    # Nearly frozen topological charge (some replica changes Q, but fewer than 200 times): the autocorrelation
    # time is comparable to the run length, the Γ-method has no usable window (and its window search takes
    # hours). Then the error is taken from the scatter of the replica means and τ_int is not quoted.
    nQ = [count(!iszero, diff(round.(o["Q"]))) for (_, o) in reps]
    frozen = any(n -> 0 < n < 200, nQ)
    info *= frozen ? @sprintf(" | Q changes per seed: %s; errors from the scatter of the %d seeds", join(nQ, ", "), length(reps)) :
                     @sprintf(" | Q changes per seed: %d to %d", minimum(nQ), maximum(nQ))
    rows = Tuple[]
    function add(name, exval, f, g = identity)
        if frozen
            x = [g((mean(v) for v in f(o))...) for (_, o) in reps]
            v, e, τ = mean(x), std(x) / sqrt(length(x)), NaN
        else
            v, e, τ = estimate(reps, tag, f, g)
        end
        push!(rows, (L, β, alg, name, v, e, exval, τ))
    end
    add("plaq (action)", ex.plaq, o -> (o["plaq"],))
    add("plaq (gradient)", ex.plaq, o -> (o["plaq_g"],))
    add("plaq (hvp)", ex.plaq, o -> (o["plaq_h"],))
    add("W(A=2)", ex.W2, o -> (o["W12"],))
    add("W(A=4)", ex.W4, o -> (o["W22"],))
    add("chi_t", ex.chi, o -> (round.(o["Q"]) .^ 2 ./ V,))
    add("du/dbeta", ex.dplaq, o -> (o["plaq"] .^ 2, o["plaq"]), (p2, p) -> V * (p2 - p * p))
    return rows, info, runs
end

if worker
    # ARGS: --group <result file> <ensemble files...>
    files = ARGS[3:end]
    key = group_key(load_ensemble(files[1])[1])
    serialize(ARGS[2], analyse_group(files, key))
    exit(0)
end

files = sort(filter(f -> endswith(f, "_ens.jld2"), readdir(datadir; join = true)))
isempty(files) && error("no ensemble files in $datadir")
groups = Dict{Tuple{Int,Float64,String},Vector{String}}()
for f in files
    meta = load_ensemble(f)[1]
    meta["L1"] == meta["L2"] || continue
    push!(get!(groups, group_key(meta), String[]), f)
end

keys_sorted = sort(collect(keys(groups)))
results = asyncmap(keys_sorted; ntasks = 3) do key
    tmp = tempname()
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --group $tmp $(groups[key])`)
    r = deserialize(tmp); rm(tmp)
    r
end
rows = Row[]; info = Dict{Tuple{Int,Float64,String},String}(); runs = String[]
for (key, (rws, inf, rns)) in zip(keys_sorted, results)
    append!(rows, [Row(t...) for t in rws]); info[key] = inf; append!(runs, rns)
end

# ---------------------------------------------------------------- report
io = IOBuffer()
println(io, "# G0: plaquette of 2D U(1) against the exact torus values\n")
println(io, "Generated by `src/mc/u1_g0_analysis.jl` from the ensembles in `", datadir, "`. Exact values: `reference/u1_exact.md`")
println(io, "(torus table for the same L). Errors: Γ-method (ADerrors.jl), each seed a separate ensemble ID; τ_int in units of")
println(io, "trajectories (length 1), averaged over the seeds. pull = (value - exact)/error.\n")
println(io, "Estimators: plaq (action) = 1 - S/(βV); plaq (gradient) = ‖∇S‖²/(4βV); plaq (hvp) = vᵀHv/(4βV) with v a random ±1 field.")
println(io, "All three have expectation value ⟨cos θ_P⟩ (integration by parts: ⟨‖∇S‖²⟩ = ⟨Tr H⟩ = 4β⟨Σ cos θ_P⟩).\n")

function table(io, title, alg_filter, names; show_inf = false)
    sel = [r for r in rows if alg_filter(r.alg) && r.name in names]
    isempty(sel) && return
    println(io, "## ", title, "\n")
    println(io, "| L | beta | algorithm | quantity | value | exact (torus) |", show_inf ? " I1/I0 (inf. vol.) |" : "", " pull | tau_int |")
    println(io, "|---|---|---|---|---|---|", show_inf ? "---|" : "", "---|---|")
    for r in sel
        @printf(io, "| %d | %s | %s | %s | %s | %.10g |%s %s | %s |\n", r.L, r.β, r.alg, r.name, fmt(r.val, r.err), r.exact,
                !show_inf ? "" : startswith(r.name, "plaq") ? @sprintf(" %.10g |", exact[(r.L, r.β)].inf) : " |", isfinite(pull(r)) ? @sprintf("%+.2f", pull(r)) : "n/a", isfinite(r.τ) ? @sprintf("%.2f", r.τ) : "n/a (frozen)")
    end
    println(io)
    for n in names
        s = [r for r in sel if r.name == n]; isempty(s) && continue
        s = [r for r in s if isfinite(pull(r))]; isempty(s) && continue
        @printf(io, "- %s: chi2 = %.1f for %d points, largest |pull| = %.2f\n", n, sum(pull(r)^2 for r in s), length(s), maximum(abs(pull(r)) for r in s))
    end
    println(io)
end
plaqs = ["plaq (action)", "plaq (gradient)", "plaq (hvp)"]
table(io, "Plaquette, HMC + instanton update (production)", ==("hmc+instanton"), plaqs; show_inf = true)
table(io, "Other observables on the same ensembles (not part of G0)", ==("hmc+instanton"), ["W(A=2)", "W(A=4)", "chi_t", "du/dbeta"])
table(io, "Control: HMC alone (no instanton update)", ==("hmc"), vcat(plaqs, ["chi_t"]); show_inf = true)

println(io, "## Runs\n")
println(io, "| L | beta | algorithm | seeds x trajectories | n_md | eps | acceptance | gradient evaluations per trajectory | instanton acceptance | note |")
println(io, "|---|---|---|---|---|---|---|---|---|---|")
for key in sort(collect(keys(info)))
    println(io, "| ", key[1], " | ", key[2], " | ", key[3], " | ", info[key], " |")
end
println(io, "\nIntegrator OMF2, trajectory length 1, cold start, measurements after every trajectory. Commands (one per seed):\n")
for r in runs
    println(io, "- ", r)
end
text = String(take!(io))
print(text)
if outfile !== nothing
    mkpath(dirname(outfile)); write(outfile, text)
end
