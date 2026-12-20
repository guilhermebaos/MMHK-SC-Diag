function default_simulate(runID::Int; kwargs...)

end


function default_aggregate(; kwargs...)
    
end


function default_plot(; kwargs...)
    
end


"""
Run a calculation in three steps: simulate (solve every parameter set), aggregate (join the
outputs into one HDF5 file) and plot.

The `mode` keyword picks what to run (if it is not given, the first command-line argument is used):
- "local": all three steps, one after the other (the default)
- "simulate": only the parameter sets of job number `runID`, read from the second command-line
  argument. Job `runID` runs the sets `runGroups * runID + 1` to `runGroups * (runID + 1)`, so a long
  sweep can be split into independent jobs, e.g. on a computing cluster.
- "aggregate": only join the outputs, once all jobs are done
- "plot": only make the plots from the aggregated file
"""
function calcPipeline(; kwargs...)

    # Read kwargs with defaults
    job_dir            = get(kwargs, :job_dir, @__DIR__)

    simulate_fn        = get(kwargs, :simulate_fn, default_simulate)
    aggregate_fn       = get(kwargs, :aggregate_fn, default_aggregate)
    plot_fn            = get(kwargs, :plot_fn, default_plot)

    # Parse mode directly from Julia's ARGS
    mode = isempty(ARGS) ? "local" : ARGS[1]

    # Override with explicit kwarg if given
    mode = get(kwargs, :mode, mode)

    # Directory for the output file of each run
    dirout = joinpath(job_dir, "outputs")

    if mode == "simulate"
        # Extract the job number from the second command-line argument
        runID = parse(Int, ARGS[2])
        mkpath(dirout)
        @time simulate_fn(runID; kwargs..., dirout=dirout)
        
    elseif mode == "aggregate"
        aggregate_fn(; kwargs..., dirout=dirout)
        
    elseif mode == "plot"
        plot_fn(; kwargs..., dirout=dirout)
    
    elseif mode == "local"

        # Clear output directory
        rm(dirout, force=true, recursive=true)
        mkpath(dirout)

        # Run the code
        runID = 0
        @time simulate_fn(runID; kwargs..., dirout=dirout)
        aggregate_fn(; kwargs..., dirout=dirout)
        plot_fn(; kwargs..., dirout=dirout)
        
    else
        error("Unknown mode: $mode")
    end
end
