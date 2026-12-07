###
### file:    U1.jl
### created: 2026-12-07 (steingent, Agent B)
###
### 2D U(1) pure gauge theory, Wilson action, periodic boundary conditions.
### Notation, sign conventions and API: docs/conventions.md of steingent (sections 1-10).
###
### Everything is generic in the element type of the fields: the same code runs with
### Float64 and with FormalSeries.Series{Float64,N} (automatic tangent). This module does
### not depend on FormalSeries: the only thing it needs from a series type is `x[1]`
### (the zeroth-order coefficient), `zero`, `+ - *` with numbers and with itself, `sin`,
### `cos`, `exp`, `sqrt`.
###

module U1
    using ..Geometry
    using ..Fields
    using ..MolecularDynamics
    using Random, JLD2

    include("U1_types.jl")
        export zeroth, wrap, cold!, hot!, U1Workspace

    include("U1_action.jl")
        export plaquette_angles!, action, grad_action!, hvp!, source, grad_source!

    include("U1_observables.jl")
        export plaquette, wilson_loop, topological_charge, wrap!, gauge_transform!

    include("U1_md.jl")
        export hamiltonian, smd_step!, hmc_trajectory!

    include("U1_instanton.jl")
        export instanton_hit!

    include("U1_io.jl")
        export config_name, save_config, load_config, save_ensemble, load_ensemble

    include("U1_run.jl")
        export run_hmc

    include("U1_generate.jl")
        export generate_configs

end
