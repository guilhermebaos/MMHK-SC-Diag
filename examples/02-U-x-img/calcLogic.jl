module calcLogic

    using MMHKDiag
    export default_calc

    using HDF5
    using Accessors
    using Random
    using Plots
    using Plots.Measures

    ## --- DEFAULT FUNCTIONS ---
    function default_simulate(runID::Int; kwargs...)
        
        # Read kwargs with defaults
        pp = get(kwargs, :pp, nothing)
        mode = get(kwargs, :mode, "local")
        dirout = get(kwargs, :dirout, nothing)::String
        runGroups = get(kwargs, :runGroups, length(pp))::Int
        
        nTarget_eps = get(kwargs, :nTarget_eps, 1/(2*40))::Float64
        nTarget_delta_conv = get(kwargs, :nTarget_delta_conv, 5e-3)::Float64

        # Randomize to make sure all jobs take the same time
        rng = Xoshiro(42)
        shuffle!(rng, pp)
        
        # Find the first and last indices
        index_start = runGroups * runID + 1
        index_end = min(runGroups * (runID + 1), length(pp))

        # Run the calculations
        for index in index_start:index_end
            
            # Get parameters for this computation
            sysParams = pp[index]

            # Get the desired mu
            nTarget = sysParams.physParams.mu
            muTarget = computeMu(nTarget, sysParams; zerog=true, kwargs...)

            # Update mu
            sysParams = @set sysParams.physParams.mu = muTarget
            
            # Try running the solver
            local output, output_arr
            try
                # Solver
                output, output_arr = computeDelta(sysParams; kwargs..., delta_conv=nTarget_delta_conv)
            
                # Generate the filename and save output
                prefix = "$index-"
                saveSolver(dirout, prefix, sysParams, output, output_arr)
            
            # Got an error
            catch e
                @warn """Error occurred in computeDelta!
                Parameters are: $(systemParametersDict(sysParams))
                
                Error is:
                $(sprint(showerror, e, catch_backtrace()))
                """
                continue
            end

            # Check that filling is withing target range
            if abs(output["n"] - nTarget) > nTarget_eps
                
                # Otherwise, get the desired mu by solving the system with BCS
                @warn "Using full computeMu for nTarget=$(muTarget)."

                # First, solve the system for nTarget = 1 without BCS
                mu_max = computeMu(1.0, sysParams; zerog=true, kwargs...)

                # We assume that the previous solution has too many holes
                mu_min = muTarget

                # Re-run the solver
                try
                    # We compute the desired mu in the reduced range
                    muTarget = computeMu(nTarget, sysParams; kwargs..., compute_mu_min=mu_min, compute_mu_max=mu_max, delta_conv=nTarget_delta_conv)
                    sysParams = @set sysParams.physParams.mu = muTarget

                    # Solver
                    output, output_arr = computeDelta(sysParams; kwargs...)
                
                    # Generate the filename and save output
                    prefix = "$index-"
                    saveSolver(dirout, prefix, sysParams, output, output_arr)
                
                # Got an error
                catch e
                    @warn "Error occurred in re-run"
                    continue
                end
            end

            # Show progress
            if mode == "local"
                print("\r\e[KProgress: $index / $(index_end - index_start + 1)")
                index == index_end && println("\n")
            end
        end
    end


    function default_aggregate(; kwargs...)

        # Get the output directory
        dirout = get(kwargs, :dirout, nothing)
        job_dir = get(kwargs, :job_dir, @__DIR__)

        # Output aggregated file
        outname = "out-agg.hdf5"
        outpath = joinpath(job_dir, outname)
        rm(outpath, force=true)

        # Aggregate!
        aggSolver(dirout, outpath)
    end

    
    function default_plot(; kwargs...)
        
        # Get the output directory
        job_dir = get(kwargs, :job_dir, @__DIR__)

        # Aggregated file
        outname = "out-agg.hdf5"
        outpath = joinpath(job_dir, outname)

        # Common arguments
        xxSpecs = ("x", "out", "\$x\$")
        yySpecs = ("U", "in", "\$U\$")
        ttSpecs = [("d", "in", "\$d\$"), ("L", "in", "\$L\$"), ("nMMHK", "in", "\$n\$"), ("scsym", "in", "\$sym\$")]
        xxScale = (0.0, 0.5, 40)

        # Set fonts
        default(
            guidefontsize = 21,             # Axis labels (xlabel, ylabel)
            tickfontsize = 14,              # Axis tick numbers
            legendfontsize = 14,
            colorbar_titlefontsize = 16
        )

        # Plot
        plotImg(
            xxSpecs,
            yySpecs,
            ("deltaIter", "out", "Iterations"),
            "Iterations for ",
            ttSpecs,
            xxScale,
            outpath;
            points=true,
            save_svg=true,
            title_svg="00-",
            kwargs...
        )

        plotImg(
            xxSpecs,
            yySpecs,
            ("deltaAbs", "out", "\$\\Delta\$"),
            "Value of \$\\Delta\$ for ",
            ttSpecs,
            xxScale,
            outpath;
            save_svg=true,
            title_empty=true,
            title_svg="01-",
            kwargs...
        )
        
        plotImg(
            xxSpecs,
            yySpecs,
            ("mu", "in", "\$\\mu\$"),
            "Value of \$\\mu\$ for ",
            ttSpecs,
            xxScale,
            outpath;
            save_svg=true,
            title_svg="02-",
            kwargs...
        )
    end

    function default_calc(; kwargs...)
        calcPipeline(; 
            simulate_fn = default_simulate,
            aggregate_fn = default_aggregate,
            plot_fn = default_plot,
            kwargs...
        )
    end
end
