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
        runGroups = get(kwargs, :runGroups, length(pp))::Int
        dirout = get(kwargs, :dirout, nothing)::String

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
            muTarget = computeMu(sysParams.physParams.mu, sysParams; kwargs...)

            # Update mu
            sysParams = @set sysParams.physParams.mu = muTarget
            
            # Run the solver
            output, output_arr = solveMain(sysParams; kwargs...)

            # Generate the filename
            prefix = "$index-"
            
            # Save the output
            saveSolver(dirout, prefix, sysParams, output, output_arr)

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
        eta = get(kwargs, :eta, 0.1)::Float64

        # Aggregated file
        outname = "out-agg.hdf5"
        outpath = joinpath(job_dir, outname)

        # Common parameters
        xxlabel = ("beta", "out", "\$\\beta\$")
        ddlabel = [("L", "in", "\$L\$")]
        
        # Set fonts
        default(
            guidefontsize = 21,             # Axis labels (xlabel, ylabel)
            tickfontsize = 14,              # Axis tick numbers
            legendfontsize = 14
        )

        # Plot
        plotMultiLine(
            xxlabel,
            ("-spinFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\mathbf{0})\$"),
            "",
            ddlabel,
            "FM Spin Susceptibility",
            outpath;
            save_svg=true,
            title_svg="01-",
            data_verbose=true,
            marg=8.0,
            kwargs...
        )

        plotMultiLine(
            xxlabel,
            ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi)\$"),
            "",
            ddlabel,
            "AFM Spin Susceptibility",
            outpath;
            save_svg=true,
            title_svg="02-",
            marg=8.0,
            kwargs...
        )

        
        plotMultiLine(
            xxlabel,
            ("-spinFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\mathbf{0})\$"),
            "",
            ddlabel,
            "FM Spin Susceptibility",
            outpath;
            save_svg=true,
            title_svg="01-log-",
            log_x=true,
            marg=8.0,
            kwargs...
        )

        plotMultiLine(
            xxlabel,
            ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi)\$"),
            "",
            ddlabel,
            "AFM Spin Susceptibility",
            outpath;
            save_svg=true,
            title_svg="02-log-",
            log_x=true,
            marg=8.0,
            kwargs...
        )

        
        plotMultiLine(
            xxlabel,
            ("-spinFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\mathbf{0})\$"),
            "",
            ddlabel,
            "FM Spin Susceptibility",
            outpath;
            save_svg=true,
            title_svg="01-log2-",
            log_x=true,
            log_y=true,
            marg=8.0,
            kwargs...
        )

        plotMultiLine(
            xxlabel,
            ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi)\$"),
            "",
            ddlabel,
            "AFM Spin Susceptibility",
            outpath;
            save_svg=true,
            title_svg="02-log2-",
            log_x=true,
            log_y=true,
            marg=8.0,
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
