function default_simulate(runID::Int; kwargs...)

end


function default_aggregate(; kwargs...)
    
end


function default_plot(; kwargs...)
    
end


function calcPipeline(; kwargs...)

    # Read kwargs with defaults
    project_name       = get(kwargs, :project_name, basename(@__DIR__))
    job_name           = get(kwargs, :job_name, "NAME-")
    job_dir            = get(kwargs, :job_dir, @__DIR__)
    
    slurm_account      = get(kwargs, :slurm_account, "def-account")
    slurm_account_proc = get(kwargs, :slurm_account_proc, slurm_account)
    slurm_project_path = get(kwargs, :slurm_project_path, "/")
    slurm_jobs         = get(kwargs, :slurm_jobs, 1)
    slurm_time         = get(kwargs, :slurm_time, "12:00:00")
    slurm_nodes        = get(kwargs, :slurm_nodes, 1)
    slurm_cpus         = get(kwargs, :slurm_cpus, 1)
    slurm_mem          = get(kwargs, :slurm_mem, "4GB")

    proc_time          = get(kwargs, :proc_time, "8:00:00")
    proc_cpus          = get(kwargs, :proc_cpus, 2)
    proc_mem           = get(kwargs, :proc_mem, "8GB")

    julia_num_threads  = get(kwargs, :julia_num_threads, 1)
    mkl_num_threads    = get(kwargs, :mkl_num_threads, 1)
    
    simulate_fn        = get(kwargs, :simulate_fn, default_simulate)
    aggregate_fn       = get(kwargs, :aggregate_fn, default_aggregate)
    plot_fn            = get(kwargs, :plot_fn, default_plot)

    # Parse mode directly from Julia's ARGS
    mode = isempty(ARGS) ? "setup" : ARGS[1]

    # Override with explicit kwarg if given
    mode = get(kwargs, :mode, mode)
    
    # Give the script the name of the calling file
    script_name = basename(PROGRAM_FILE)
    

    # Directory for temporary output files
    if mode == "local"
        dirout = joinpath(job_dir, "outputs")
    else
        dirout = joinpath(homedir(), "scratch", project_name)
    end


    # SLURM Files (we leave them here for readability and re-usage)
    job_script = """#!/bin/bash WRITE YOUR DEFAULT"""

    process_script = """#!/bin/bash WRITE YOUR DEFAULT"""

    view_script = """#!/bin/bash WRITE YOUR DEFAULT"""

    if mode == "setup"
        
        # Clear output directory
        rm(dirout, force=true, recursive=true)
        mkpath(dirout)

        # Remove old SLURM and output files
        rm("out-agg.hdf5", force=true)
        foreach(f -> startswith(f, "slurm-") && rm(f), filter(isfile, readdir()))
        foreach(f -> startswith(f, "output-agg") && rm(f), filter(isfile, readdir()))
        foreach(f -> endswith(f, ".gif") && rm(f), filter(isfile, readdir()))
        foreach(f -> endswith(f, ".png") && rm(f), filter(isfile, readdir()))

        # Generate job.slurm
        write(".temp_job.slurm", job_script)
        
        # Submit with --parsable to capture the Job ID
        job_id = strip(read(`sbatch --parsable .temp_job.slurm`, String))
        println("Submitted job $job_name: Job ID $job_id")

        # Generate and submit process.slurm
        write(".temp_process.slurm", process_script)

        # Submit with --parsable to easily capture the Job ID
        proc_id = strip(read(`sbatch --dependency=afterok:$job_id --parsable .temp_process.slurm`, String))
        println("Submitted job agg-$job_name: Job ID $proc_id")

        # Cleanup temp scripts
        rm(".temp_job.slurm")
        rm(".temp_process.slurm")
    
    elseif mode == "submit_agg"

        # Generate and submit process.slurm
        write(".temp_process.slurm", process_script)

        # Submit with --parsable to easily capture the Job ID
        proc_id = strip(read(`sbatch --parsable .temp_process.slurm`, String))
        println("Submitted job agg-$job_name: Job ID $proc_id")

        # Cleanup temp scripts
        rm(".temp_process.slurm")


    elseif mode == "submit_view"
        
        # Generate standalone plotting script
        write(".temp_view.slurm", view_script)
        
        # Submit with --parsable to easily capture the Job ID
        view_id = strip(read(`sbatch --parsable .temp_view.slurm`, String))
        println("Submitted job view-$job_name: Job ID $view_id")
        
        # Cleanup temp scripts
        rm(".temp_view.slurm")

    elseif mode == "simulate"
        # Extract the task ID from the second argument passed by SLURM
        runID = parse(Int, ARGS[2])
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
