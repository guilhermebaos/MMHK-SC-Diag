# ## --- DESCRIPTION ---
# Helper function for writing, aggregating, and reading simulation data.

"""
Take in a dictionary and save it to a file.
"""
function saveDict(data::Dict, filename::String, groupname::String, dirout::String)
    # Create folder
    mkpath(dirout)

    # Create file
    outpath = joinpath(dirout, filename)

    # Save the data
    h5open(outpath, "cw") do file

        # Save the data from the dictionary
        group = create_group(file, groupname)
        for (k, v) in data
            write(group, k, v)
        end
    end
end


function saveDict!(data::Dict, groupname::String, file)
    # Save the data from the dictionary
    group = create_group(file, groupname)
    for (k, v) in data
        write(group, k, v)
    end
end


"""
Write simulation data to the specified path.
"""
function saveSolver(dirout::String, prefix::String, sysParams::systemParameters, output, output_arr)
    
    # Convert parameters to dictionary
    params = systemParametersDict(sysParams)
    
    # Get filename
    suffix = ".h5"
    filename = prefix * "-run-nMMHK=$(params["nMMHK"])-d=$(params["d"])-U=$(params["U"])-L=$(params["L"])" * suffix

    # Save to the output file
    h5open(joinpath(dirout, filename), "w") do file
        saveDict!(params, "params", file)
        saveDict!(output, "out", file)
        saveDict!(output_arr, "out_arr", file)
    end
end


"""
Aggregate the results of different HDF5 files in a single file.

# Arguments
- `dirout::String`: Directory were files to aggregate reside.
- `fileout::String`: Path for the aggregated output file.
"""
function aggSolver(dirout::String, fileout::String)

    # Get all .h5 files in the target directory
    files = filter(f -> endswith(f, ".h5"), readdir(dirout, join=true))
    
    # Check that some files were found
    if isempty(files)
        println("No HDF5 files found in the directory: $dirout")
        return
    end
    println("Found $(length(files)) files. Starting aggregation...")

    # Open the new aggregated file in write mode
    h5open(fileout, "w") do h5_out

        for file in files

            # The filename without the path and extension is the unique group name
            run_group_name = splitext(basename(file))[1]
            println("  -> Aggregating: $run_group_name")
            
            # Open the individual run file in read mode
            h5open(file, "r") do h5_in

                # Create a top-level group for this specific run in the master file
                g_run = create_group(h5_out, run_group_name)
                
                # Iterate over the top-level groups in the input file
                for group_name in keys(h5_in)
                    g_src = h5_in[group_name]
                    g_dst = create_group(g_run, group_name)
                    
                    # Read each dataset/ attribute and write it to the new file
                    for dataset_name in keys(g_src)
                        data = read(g_src[dataset_name])
                        write(g_dst, dataset_name, data)
                    end
                end
            end
        end
    end
    
    println("\nAggregation complete! All data saved to: $fileout")
end


"""
Reads an aggregated HDF5 file and converts it into a nested Julia Dictionary.
Data becomes accessible via nested keys, e.g.: data[group_name][dataset_name]
which returns an array of values, one for each runID.
"""
function readSolver(filepath::String)

    # Dictionary for aggregated data
    process_data = Dict{String, Dict{String, Vector{Any}}}()
    
    # Go through each file
    h5open(filepath, "r") do h5_in
        
        # Go through each run in that file
        for run_id in keys(h5_in)
            g_run = h5_in[run_id]
            
            # Go through each group
            for group_name in keys(g_run)
                g_group = g_run[group_name]
                
                # Ensure the group exists in our dictionary
                if !haskey(process_data, group_name)
                    process_data[group_name] = Dict{String, Vector{Any}}()
                end
                
                # Save the group data to the dictionary
                for dataset_name in keys(g_group)
                    
                    # Ensure the dataset array exists in our dictionary
                    if !haskey(process_data[group_name], dataset_name)
                        process_data[group_name][dataset_name] = Any[]
                    end
                    
                    # Append the value for this runID to the array
                    push!(process_data[group_name][dataset_name], read(g_group[dataset_name]))
                end
            end
        end
    end
    
    return process_data
end


"""
Append the aggregated results from one HDF5 file into another aggregated HDF5 file.
Does not modify `filein`, but appends its runs into `fileout`.
"""
function joinAgg(filein::String, fileout::String)

    # Check that the input file exists
    if !isfile(filein)
        println("Input HDF5 file not found: $filein")
        return
    end

    # Prevent appending a file onto itself
    if abspath(filein) == abspath(fileout)
        println("Input and output paths point to the same file: $filein")
        return
    end

    # Open the source aggregated file in read mode
    h5open(filein, "r") do h5_in

        # Get all run IDs in the input file
        run_ids = keys(h5_in)
        if isempty(run_ids)
            println("No runs found in the input file: $filein")
            return
        end

        # Open the target aggregated file in read/write mode (creates it if needed)
        h5open(fileout, "cw") do h5_out

            # Find the maximum leading numeric index in fileout
            max_id = 0
            for existing_run_id in keys(h5_out)
                m = match(r"^(\d+)", existing_run_id)
                if !isnothing(m)
                    max_id = max(max_id, parse(Int, m.captures[1]))
                end
            end

            println("Found $(length(run_ids)) runs in $filein (max existing index in $fileout: $max_id). Starting join...")

            # Go through each run in the input file
            for run_id in run_ids

                # Shift the leading run index by max_id while preserving the rest of the name
                m = match(r"^(\d+)(.*)$", run_id)
                if !isnothing(m)
                    shifted_id = parse(Int, m.captures[1]) + max_id
                    new_run_id = string(shifted_id, m.captures[2])
                else
                    new_run_id = run_id
                end

                # Safety check in case a non-numeric run_id collides
                if haskey(h5_out, new_run_id)
                    println("  -> Skipping (already exists): $new_run_id")
                    continue
                end
                println("  -> Appending: $run_id as $new_run_id")

                g_run_src = h5_in[run_id]
                g_run_dst = create_group(h5_out, new_run_id)

                # Iterate over the groups in this run (e.g., params, out, out_arr)
                for group_name in keys(g_run_src)
                    g_src = g_run_src[group_name]
                    g_dst = create_group(g_run_dst, group_name)

                    # Read each dataset and write it to the target file
                    for dataset_name in keys(g_src)
                        data = read(g_src[dataset_name])
                        write(g_dst, dataset_name, data)
                    end
                end
            end
        end
    end

    println("\nJoin complete! All data saved to: $fileout")
end
