module Lattice
    using TimerOutputs

    include("Geometry.jl")
        using .Geometry
        export Grid
        export up, dw, updw, point_coord, point_index
        export BC_PERIODIC

    include("Fields.jl")
        using .Fields 
        export Field, heatup!, freeze!, save, read!

    # include("Groups/Groups.jl")
    #     using .Groups
    #     export Group, Algebra
    #     export U1, U1alg
    #     export dot, expm, exp, dag, unitarize, inverse, tr, projalg, norm, norm2, isgroup, alg2mat, dev_one
    
    include("HMC.jl")
        using .MolecularDynamics
        export IntrScheme, omf4, leapfrog, omf2
            
    include("Scalar/Scalar.jl")
        using .Scalar
        export NScalarField, ScalarField, scemo, ssb_params
        export Phi4_params, action_krnl!, compute_action!, force_krnl!, compute_force!, Phi4_workspace, leapfrog!, HMC!
        export conf_to_pic, pic_to_conf, pic_to_conf!

    include("U1/U1.jl")
        using .U1
        export zeroth, wrap, cold!, hot!, U1Workspace
        export plaquette_angles!, action, grad_action!, hvp!, source, grad_source!
        export plaquette, wilson_loop, topological_charge, wrap!, gauge_transform!
        export hamiltonian, smd_step!, hmc_trajectory!, instanton_hit!
        export config_name, save_config, load_config, save_ensemble, load_ensemble
        export run_hmc, generate_configs

    # include("GaugeFields/GaugeFields.jl")
    #     using .GaugeFields
    #     export GaugeField, heatup!
    #     export gauge_params, plaquette_krnl!, compute_plaquette!
    #     export gauge_workspace, force_wilson_krnl!, compute_force_wilson!
        
    # include("Ising.jl")
    #     using .IsingModel
    #     export SpinField, behold
    #     export heatup!, freeze!
    #     export staple_sum, localE, magnetization
    #     export accept, update_ranflips!


end # module Lattice
