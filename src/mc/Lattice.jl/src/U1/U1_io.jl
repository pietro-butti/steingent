###
### file:    U1_io.jl
### Configuration and ensemble files (JLD2). docs/conventions.md §8.
###
### A configuration file  u1_L{L1}x{L2}_b{beta}_s{seed}_{index}.jld2  holds
###   "conf" : the array θ.conf, layout [b, μ, r]
###   "meta" : Dict{String,Any} with the keys of §8
### An ensemble file      u1_L{L1}x{L2}_b{beta}_s{seed}_ens.jld2      holds
###   "meta" : the same dictionary
###   "obs"  : Dict{String,Vector} with one entry per measured quantity, one value per
###            measurement
###

"""
    config_name(meta, index)

File name (without directory) `u1_L{L1}x{L2}_b{beta}_s{seed}_{index}.jld2`.
"""
config_name(meta::AbstractDict, index) =
    string("u1_L", meta["L1"], "x", meta["L2"], "_b", meta["beta"], "_s", meta["seed"], "_", index, ".jld2")

"""
    save_config(dir, θ, meta, index)

Write the configuration `θ` and its metadata; returns the path.
"""
function save_config(dir::AbstractString, θ::Field{T,2,2}, meta::AbstractDict, index) where {T}
    mkpath(dir)
    path = joinpath(dir, config_name(meta, index))
    jldsave(path; conf = θ.conf, meta = Dict{String,Any}(meta))
    return path
end

"""
    load_config(path, lat) -> (θ, meta)
"""
function load_config(path::AbstractString, lat::PeriodicGrid2)
    conf, meta = jldopen(path, "r") do f
        f["conf"], f["meta"]
    end
    θ = Field{eltype(conf),2,2}(lat)
    size(conf) == size(θ.conf) || error("load_config: configuration of size $(size(conf)) does not fit the lattice")
    θ.conf .= conf
    return θ, meta
end

"""
    save_ensemble(dir, meta, obs)

Write metadata and measurement histories of one run; returns the path.
"""
function save_ensemble(dir::AbstractString, meta::AbstractDict, obs::AbstractDict)
    mkpath(dir)
    path = joinpath(dir, config_name(meta, "ens"))
    jldsave(path; meta = Dict{String,Any}(meta), obs = Dict{String,Any}(obs))
    return path
end

"""
    load_ensemble(path) -> (meta, obs)
"""
function load_ensemble(path::AbstractString)
    return jldopen(path, "r") do f
        f["meta"], f["obs"]
    end
end
