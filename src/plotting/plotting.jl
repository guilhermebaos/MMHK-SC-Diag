## --- HELPER ---

"""
Saves the value of item in dict[key] and returns true if it differs from the previously saved value.
"""
function saveDiff!(dict::Dict, key::String, item)

    # Check if key exists and whether values differ (accounting for NaNs)
    equal = haskey(dict, key) ? ((dict[key] == item) || (item isa Number && isnan(item) && isnan(dict[key]))) : true
    dict[key] = item
    
    return !equal
end


"""
Extracts a full array of data across all runs for a given dataset.
"""
function fetchData(name::String, source::String, processData::Dict)

    # Determine the correct group name
    groupName = source == "in" ? "params" : (source == "out" ? "out" : "out_arr")
    
    # Fetch the group dictionary
    groupDict = get(processData, groupName, Dict{String, Vector{Any}}())
    
    # Return the full vector of values for all runs
    return get(groupDict, name, Any[])
end

"""
Generate titles for plots using a dictionary of labels.
"""
function titleGenerate(titleStart::String, dict::Dict)

    # Start of the plot name is given by user
    titlePlot = titleStart
    items = collect(dict)
    
    # Append labels iteratively
    for (i, (key, value)) in enumerate(items)
        titlePlot *= i == length(items) ? "$key = $value" : "$key = $value, "
    end
    
    return titlePlot
end


"""
Generate titles for plots dynamically from processData using a specific run index.
"""
function titleGenerate(titleStart::String, titleSpecs::Vector, processData::Dict, idx::Int)
    titlePlot = titleStart
    
    # Append labels using data extracted at the specific run index
    for (i, (tName, tSource, tLabel)) in enumerate(titleSpecs)

        # Get the data value
        tDataArr = fetchData(tName, tSource, processData)
        tData = isempty(tDataArr) ? NaN : tDataArr[idx]

        # Append to the title
        titlePlot *= i == length(titleSpecs) ? "$tLabel = $tData" : "$tLabel = $tData, "
    end
    
    return titlePlot
end


# Make the title-string filesystem safe
function titleReplacer(title::String)
    return replace(
        title,
        ", " => "_",
        " = " => "",
        "\$" => "",
        "{" => "",
        "}" => "",
        "\\" => "",
        " " => "-",
        "/" => "-",
    )
end


function extractFirstNumber(str::AbstractString, decreasing::Bool=false)::Float64
    # Matches integers, decimals, negative values, and scientific notation (e.g. -2.5, 1e-4)
    m = match(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", str)
    # Place any label lacking a number at the end of the sorted list
    return isnothing(m) ? (decreasing ? -Inf : Inf) : parse(Float64, m.match)
end


"""
Linearly interpolate z(x) for each fixed y.
"""
function linearInterpolationXX(xx::Vector{Float64}, yy::Vector{Float64}, zz::Vector{Float64})

    # Get unique y-values
    y_indices = Dict{Float64, Vector{Int}}()
    
    for i in eachindex(yy)
        # Unpack the value
        y = yy[i]

        # Add its index to the dictionary
        if !haskey(y_indices, y)
            y_indices[y] = Int[]
        end
        push!(y_indices[y], i)
    end

    # Dictionary with sorted x and corresponding z values
    interpols = Dict{Float64, Any}()

    for (y, idxs) in y_indices
        # Get the x and z values at all the indices with this y-value
        x_vals = xx[idxs]
        z_vals = zz[idxs]
        
        # Get the permutation array that sorts x_vals in increasing order
        p = sortperm(x_vals)

        # Build the linear interpolator for this y-value
        interpols[y] = linear_interpolation(x_vals[p], z_vals[p], extrapolation_bc=Flat())
    end

    # Get unique y-values explictly
    yy_unique = sort(collect(keys(y_indices)))

    return yy_unique, interpols
end


"""
Compute indices of local minima for a vector.
"""
function localMinimaFinder(yy::Vector{Float64})

    # Array of indices with local minima
    ii = Int[]

    for i in 1:length(yy)

        # Check bulk conditions
        if 1 < i < length(yy)
            if yy[i - 1] > yy[i] && yy[i + 1] > yy[i]
                push!(ii, i) 
            end
        
        # Check boundary conditions
        elseif i == 1 && length(yy) > 1
            if yy[i + 1] > yy[i]
                push!(ii, i)
            end
        end
    end
    
    return ii
end


## --- DATA EXTRACTION ---

"""
Extracts image (x, y, z) data from processData arrays.
"""
function extractImgData(xxSpecs, yySpecs, zzSpecs, llSpecs, processData::Dict)
    
    # Fetch arrays containing values for all runs
    xxRaw = fetchData(xxSpecs[1], xxSpecs[2], processData)
    yyRaw = fetchData(yySpecs[1], yySpecs[2], processData)
    zzRaw = fetchData(zzSpecs[1], zzSpecs[2], processData)
    
    # Format and convert data
    xx = Float64.(xxRaw)
    yy = Float64.(yyRaw)
    zz = Float64.(zzRaw)

    # Establish label constant checks
    labelDict = Dict{String, Any}()
    for item in llSpecs
        valArr = fetchData(item[1], item[2], processData)
        val = isempty(valArr) ? NaN : valArr[1]
        
        labelDict[item[3]] = val
        if any(x -> x != val, valArr)
            println("Warning: Label $(item[3]) is not constant across runs.")
        end
    end
    
    return xx, yy, zz, labelDict
end


"""
Extracts (x, y) line data mapped by their associated specific label permutations.
"""
function extractLineData(xxSpecs, yySpecs, llSpecs, processData::Dict)

    # Dictionary with the organized data
    dataDict = Dict{Vector{Tuple{String, Any}}, Tuple{Vector{Float64}, Vector{Float64}}}()

    # Fetch total runs mapping
    xxRaw = fetchData(xxSpecs[1], xxSpecs[2], processData)
    yyRaw = fetchData(yySpecs[1], yySpecs[2], processData)
    
    for i in eachindex(xxRaw)
        x = xxRaw[i]
        y = yyRaw[i]

        # Filter out corrupted or completely missing data
        if (x isa Number && isnan(x)) || (y isa Number && isnan(y))
            continue
        end

        # Capture the label combination for this specific run
        labelArr = Tuple{String, Any}[]
        for item in llSpecs
            valArr = fetchData(item[1], item[2], processData)
            push!(labelArr, (item[3], valArr[i]))
        end

        # Instantiate dictionary mapping if missing
        if !haskey(dataDict, labelArr)
            dataDict[labelArr] = (Float64[], Float64[])
        end

        # Append vectors appropriately dependent on whether output is arrays or scalars
        if x isa AbstractArray
            append!(dataDict[labelArr][1], Float64.(x))
            append!(dataDict[labelArr][2], Float64.(y))
        else
            push!(dataDict[labelArr][1], Float64(x))
            push!(dataDict[labelArr][2], Float64(y))
        end
    end

    # Sort via increasing x-coordinate
    for (key, (xx, yy)) in dataDict
        p = sortperm(xx)
        dataDict[key] = (xx[p], yy[p])
    end
    
    return dataDict
end


## --- PLOTTING BARRIERS ---

function plotImg(
    xxSpecs, yySpecs, zzSpecs, titleStart::String, titleSpecs, xxDomain, filepath::String;
    kwargs...
)
    # Extract the directory from the filepath to save SVGs in the same location
    currentDir = dirname(filepath)

    # Read formatted data directly from the provided file
    processData = readSolver(filepath)
    
    # Extract specific plot data
    xx, yy, zz, labelDict = extractImgData(
        (xxSpecs[1], xxSpecs[2]), (yySpecs[1], yySpecs[2]), (zzSpecs[1], zzSpecs[2]), 
        titleSpecs, processData
    )

    # Plot function barrier
    renderImg(xx, yy, zz, labelDict, xxSpecs, yySpecs, zzSpecs, titleStart, xxDomain, currentDir; kwargs...)
end

function renderImg(
    xx::Vector{Float64}, yy::Vector{Float64}, zz::Vector{Float64}, labelDict::Dict,
    xxSpecs, yySpecs, zzSpecs, titleStart::String, xxDomain, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    logScale = get(kwargs, :log_scale, false)::Bool
    minCutoff = get(kwargs, :min_cutoff, -1.0)::Float64
    points = get(kwargs, :points, false)::Bool
    seriescolor = get(kwargs, :seriescolor, :auto)
    saveSvg = get(kwargs, :save_svg, false)::Bool
    titleSvg = get(kwargs, :title_svg, "")::String
    titlefontsize = get(kwargs, :titlefontsize, 14.0)::Float64
    yMinLimit = get(kwargs, :yMinLimit, -1.0)::Float64
    zMaxLimit = get(kwargs, :zMaxLimit, -1.0)::Float64
    marg = get(kwargs, :marg, 4.0)::Float64
    xflip = get(kwargs, :xflip, false)::Bool
    titleEmpty = get(kwargs, :title_empty, false)::Bool

    # Remove valid NaNs
    validMask = .!isnan.(xx) .& .!isnan.(yy) .& .!isnan.(zz)
    xx, yy, zz = xx[validMask], yy[validMask], zz[validMask]

    # Imbue log-scale minimum thresholds
    if minCutoff > 0.0
        mask = zz .>= (minCutoff * maximum(zz))
        xx, yy, zz = xx[mask], yy[mask], zz[mask]
    end

    # Filter bounds
    if yMinLimit > 0.0
        mask = yy .>= yMinLimit
        xx, yy, zz = xx[mask], yy[mask], zz[mask]
    end

    # Perform Linear Interpolation if xDomain specifies a sequence
    xMin, xMax, xNum = xxDomain
    if xNum > 1
        yyUnique, interpols = linearInterpolationXX(xx, yy, zz)
        xxPlot = range(xMin, xMax, length=xNum)
        yyPlot = yyUnique 
        zzPlot = [interpols[y](x) for x in xxPlot, y in yyPlot]
    else
        xxPlot, yyPlot, zzPlot = copy(xx), copy(yy), copy(zz)
    end

    # Extrema Logging
    maxiIndex, miniIndex = argmax(zzPlot), argmin(zzPlot)
    maxiVal, miniVal = zzPlot[maxiIndex], zzPlot[miniIndex]
    println("Maximum z-value: $(maxiVal) for x=$(xxPlot[maxiIndex[1]]) and y=$(yyPlot[maxiIndex[2]])")
    println("Minimum z-value: $(miniVal) for x=$(xxPlot[miniIndex[1]]) and y=$(yyPlot[miniIndex[2]])")

    # Define color scale formatting
    extrVal = max(abs(maxiVal), abs(miniVal))
    titlePlot = titleGenerate(titleStart, labelDict)
    climsVal = seriescolor == :PRGn ? (-extrVal, +extrVal) : (zMaxLimit > 0 ? (0, zMaxLimit) : :auto)

    if logScale
        zzPlot = log10.(zzPlot)
    end

    # Make the plot
    plt = heatmap(xxPlot, yyPlot, zzPlot', 
        title = titleEmpty ? "" : titlePlot, xlabel = xxSpecs[3], ylabel = yySpecs[3],
        colorbar_title = logScale ? "\nlog($(zzSpecs[3]))" : "\n$(zzSpecs[3])",
        xflip = xflip, seriescolor = seriescolor, clims = climsVal, margin=marg*mm, titlefontsize=titlefontsize
    )

    # Overlays
    if points
        scatter!(plt, xx, yy, color=:red, label="True data", legend=:best)
    end

    # Show the plot
    display(plt)

    # Save SVG
    if saveSvg
        cleanTitle = titleReplacer(titlePlot)
        savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
    end
end


function plotLine(
    xxSpecs, yySpecs, titleStart::String, titleSpecs, filepath::String;
    kwargs...
)
    # Extract the directory from the filepath to save SVGs in the same location
    currentDir = dirname(filepath)

    # Process the file data directly from the provided file
    processData = readSolver(filepath)
    
    # Check source type for looping procedure 
    plotArray = (xxSpecs[2] != "in") && (xxSpecs[2] != "out")
    
    xxAll, yyAll = Float64[], Float64[]
    xxList, yyList = Vector{Float64}[], Vector{Float64}[]
    idxList = Int[]

    xxRaw = fetchData(xxSpecs[1], xxSpecs[2], processData)
    yyRaw = fetchData(yySpecs[1], yySpecs[2], processData)

    # Distill points out of entire collection
    for i in eachindex(xxRaw)
        x = xxRaw[i]
        y = yyRaw[i]

        if isnothing(x) || isnothing(y) || (x isa Number && isnan(x)) || (y isa Number && isnan(y))
            continue
        end

        # Push appropriately based on array structure
        if plotArray
            push!(xxList, Float64.(x))
            push!(yyList, Float64.(y))
            push!(idxList, i)
        else
            push!(xxAll, Float64(x))
            push!(yyAll, Float64(y))
            push!(idxList, i)
        end
    end

    # Flatten container representation for singular plot sets
    if !plotArray
        xxList, yyList = [xxAll], [yyAll]
        idxList = isempty(idxList) ? [1] : [idxList[1]]
    end

    # Plot function barrier (remains unchanged)
    renderLine(xxList, yyList, idxList, processData, xxSpecs, yySpecs, titleStart, titleSpecs, currentDir; kwargs...)
end


function renderLine(
    xxList, yyList, idxList, processData::Dict, xxSpecs, yySpecs, titleStart::String, titleSpecs, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    globalTitle = get(kwargs, :global_title, "")::String
    points = get(kwargs, :points, false)::Bool
    logScale = get(kwargs, :log_scale, false)::Bool
    saveSvg = get(kwargs, :save_svg, false)::Bool
    legendPos = get(kwargs, :legend, :topright) # Symbol or String
    marg = get(kwargs, :marg, 4.0)::Float64
    titleSvg = get(kwargs, :title_svg, "")::String

    overlap = !isempty(globalTitle)
    plt = overlap ? plot(legend=legendPos, margin=marg*mm) : nothing

    # Generate sequential line arrays
    for (xxArr, yyArr, idx) in zip(xxList, yyList, idxList)
        titlePlot = titleGenerate(titleStart, titleSpecs, processData, idx)
        
        println("Minimum y-value: $(minimum(yyArr))")
        println("Maximum y-value: $(maximum(yyArr))")

        # Sort coordinates together
        p = sortperm(xxArr)
        xxArr, yyArr = xxArr[p], yyArr[p]

        # Log filter
        if logScale
            mask = yyArr .> 0
            xxArr, yyArr = xxArr[mask], yyArr[mask]
        end

        # Populate plots dynamically
        if overlap
            plot!(plt, xxArr, yyArr, xlabel=xxSpecs[3], ylabel=yySpecs[3],
                  yaxis=logScale ? :log10 : :identity, label=titlePlot)
        else
            plt = plot(xxArr, yyArr, title=titlePlot, xlabel=xxSpecs[3], ylabel=yySpecs[3],
                       yaxis=logScale ? :log10 : :identity, label="")
        end

        if points
            scatter!(plt, xxArr, yyArr, color=:red, label="True data")
        end

        if !overlap
            display(plt)
            if saveSvg
                cleanTitle = titleReplacer(titlePlot)
                savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
            end
        end
    end

    # Overlapping line plots
    if overlap
        plot!(plt, title=globalTitle, legend_position=legendPos)
        display(plt)
        if saveSvg
            cleanTitle = titleReplacer(globalTitle)
            savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
        end
    end
end


function plotMultiLine(
    xxSpecs, yySpecs, llStart::String, llSpecs, globalTitle::String, filepath::String;
    kwargs...
)
    # Extract the directory from the filepath to save SVGs in the same location
    currentDir = dirname(filepath)

    # Read formatted data directly from the provided file
    processData = readSolver(filepath)
    
    # Build multi-line layout grouped directly by labels
    dataDict = extractLineData((xxSpecs[1], xxSpecs[2]), (yySpecs[1], yySpecs[2]), llSpecs, processData)

    # Plot function barrier (remains unchanged)
    renderMultiLine(dataDict, xxSpecs, yySpecs, llStart, globalTitle, currentDir; kwargs...)
end


function renderMultiLine(
    dataDict::Dict, xxSpecs, yySpecs, llStart::String, globalTitle::String, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    normalize = get(kwargs, :normalize, false)::Bool
    saveSvg = get(kwargs, :save_svg, false)::Bool
    logX = get(kwargs, :log_x, false)::Bool
    logX2 = get(kwargs, :log_x2, false)::Bool
    logX2ticks = get(kwargs, :log_x2_ticks, 4)::Int
    logY = get(kwargs, :log_y, false)::Bool
    minCutoff = get(kwargs, :min_cutoff, -1.0)::Float64
    xflip = get(kwargs, :xflip, false)::Bool
    xlims = get(kwargs, :xlims, :auto)
    ylims = get(kwargs, :ylims, :auto)
    legendPos = get(kwargs, :legend, :topright)
    titlefontsize = get(kwargs, :titlefontsize, 14.0)::Float64
    marg = get(kwargs, :marg, 4.0)::Float64
    markMini = get(kwargs, :markMini, false)::Bool
    markLocalMini = get(kwargs, :markLocalMini, false)::Bool
    points = get(kwargs, :points, false)::Bool
    titleSvg = get(kwargs, :title_svg, "")::String
    titleEmpty = get(kwargs, :title_empty, false)::Bool
    dataVerbose = get(kwargs, :data_verbose, false)::Bool
    labelEmpty = get(kwargs, :label_empty, false)::Bool
    decreasing = get(kwargs, :decreasing, false)::Bool
    insetText = get(kwargs, :inset_text, "")::AbstractString
    insetPos = get(kwargs, :inset_pos, (0.5, 0.5))
    insetSize = get(kwargs, :inset_size, 20)::Int

    # We cannot have different log scales at the same time
    if logX2
        logX = false
        
        # Warn the user of the limitations
        @warn("This scale only works if all x-values are greater then 1.")
    end

    # Set initial frame structure
    plt = plot(
        title = titleEmpty ? "" : globalTitle, size=(1000, 500), xlabel = xxSpecs[3], ylabel = yySpecs[3],
        xlims = xlims, ylims = ylims, xflip = xflip, legend = legendPos, margin=marg*mm,
        xaxis = logX ? :log10 : :identity, yaxis = logY ? :log10 : :identity
    )

    # Generate labels and sort by the first number found in each label
    sortedEntries = map(collect(dataDict)) do (key, (xx, yy))
        dictLabel = Dict(label => value for (label, value) in key)
        label = titleGenerate(llStart, dictLabel)
        sortKey = extractFirstNumber(label, decreasing)
        (label = label, sortKey = sortKey, xx = xx, yy = yy)
    end
    sort!(sortedEntries, by = entry -> entry.sortKey, rev = decreasing)

    # Load plots in sorted order
    xmini, xmaxi = Inf, -Inf
    for entry in sortedEntries
        label = entry.label
        xx, yy = entry.xx, entry.yy

        if normalize
            yy = yy ./ maximum(yy)
        end

        if minCutoff > 0
            mask = yy .> minCutoff
            xx, yy = xx[mask], yy[mask]
        end

        if dataVerbose
            # Print data
            println("Label: $label")
            println("X-axis data: $(xx)")
            println("Y-axis data: $(yy)")

            # Show maximum and minimum for each line
            println("$label -> Minimum is $(minimum(yy)) for $(xx[argmin(yy)])")
            println("$label -> Maximum is $(maximum(yy)) for $(xx[argmax(yy)])")
            println("")
        end

        if logX2
            xx = log.(xx).^2
        end

        plot!(plt, xx, yy, label = labelEmpty ? "" : label, markershape = points ? :circle : :none, titlefontsize=titlefontsize)

        # Map minimum indicators overlays
        if markLocalMini
            ii = localMinimaFinder(yy)
            scatter!(plt, xx[ii], yy[ii], markercolor=:blue, markersize=4, label="")
        end
        if markMini
            miniIndex = argmin(yy)
            scatter!(plt, [xx[miniIndex]], [yy[miniIndex]], markercolor=:red, markersize=4, label="")
        end

        # Range of the data
        xmini = min(xmini, minimum(xx))
        xmaxi = max(xmaxi, maximum(xx))
    end
    
    # Adjust to log^2(x) scale
    if logX2

        # Check user-supplied limits
        if xlims != :auto
            xmini = xlims[1] 
            xmaxi = xlims[2]
            plot!(xlims=(log(xlims[1])^2, log(xlims[2])^2))
        end
        
        # Determine tick values
        xxticks = range(xmini, xmaxi, logX2ticks)

        # Determine tick text (inverse function)
        ttticks = round.(exp.(sqrt.(xxticks)), sigdigits=3)

        plot!(plt, xticks = (xxticks, ttticks))
    end

    # Add inset text annotation
    if !isempty(insetText)
        xl, yl = Plots.xlims(plt), Plots.ylims(plt)

        xLabel = logX ? exp(insetPos[1] * (log(xl[2]) - log(xl[1])) + log(xl[1])) : (xl[2] - xl[1]) * insetPos[1] + xl[1]
        yLabel = logY ? exp(insetPos[2] * (log(yl[2]) - log(yl[1])) + log(yl[1])) : (yl[2] - yl[1]) * insetPos[2] + yl[1]
        pos = (xLabel, yLabel)

        annotate!(plt, pos[1], pos[2], text(insetText, insetSize, :left))
    end

    # Show plot
    display(plt)

    # Save SVG
    cleanTitle = titleReplacer(globalTitle)
    if saveSvg
        savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
    end

    return plt, cleanTitle
end


function plotMultiLineTwo(
    xxSpecs, yy1Specs, yy2Specs, llStart::String, llSpecs, globalTitle::String, filepath::String;
    kwargs...
)
    # Extract the directory from the filepath to save SVGs in the same location
    currentDir = dirname(filepath)

    # Read formatted data directly from the provided file
    processData = readSolver(filepath)
    
    # Dual extraction maps
    dataDict1 = extractLineData((xxSpecs[1], xxSpecs[2]), (yy1Specs[1], yy1Specs[2]), llSpecs, processData)
    dataDict2 = extractLineData((xxSpecs[1], xxSpecs[2]), (yy2Specs[1], yy2Specs[2]), llSpecs, processData)

    # Plot function barrier (remains unchanged)
    renderMultiLineTwo(dataDict1, dataDict2, xxSpecs, yy1Specs, yy2Specs, llStart, globalTitle, currentDir; kwargs...)
end


function renderMultiLineTwo(
    dataDict1::Dict, dataDict2::Dict, xxSpecs, yy1Specs, yy2Specs,
    llStart::String, globalTitle::String, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    normalize = get(kwargs, :normalize, false)::Bool
    saveSvg = get(kwargs, :save_svg, false)::Bool
    logX = get(kwargs, :log_x, false)::Bool
    logY1 = get(kwargs, :log_y1, false)::Bool
    logY2 = get(kwargs, :log_y2, false)::Bool
    minCutoff = get(kwargs, :min_cutoff, -1.0)::Float64
    xflip = get(kwargs, :xflip, false)::Bool
    xlims = get(kwargs, :xlims, :auto)
    ylims1 = get(kwargs, :ylims1, :auto)
    ylims2 = get(kwargs, :ylims2, :auto)
    legend1 = get(kwargs, :legend1, :topleft)
    legend2 = get(kwargs, :legend2, :topright)
    titlefontsize = get(kwargs, :titlefontsize, 14.0)::Float64
    marg = get(kwargs, :marg, 4.0)::Float64
    markMini = get(kwargs, :markMini, false)::Bool
    markLocalMini = get(kwargs, :markLocalMini, false)::Bool
    titleSvg = get(kwargs, :title_svg, "")::String
    titleEmpty = get(kwargs, :title_empty, false)::Bool

    # Left-axis Initialization
    plt = plot(
        title = titleEmpty ? "" : globalTitle, size=(1000, 500), xlabel = xxSpecs[3], ylabel = yy1Specs[3],
        xlims = xlims, ylims = ylims1, xflip = xflip, legend = legend1, margin = marg*mm,
        xaxis = logX ? :log10 : :identity, yaxis = logY1 ? :log10 : :identity
    )

    # Right-axis Initialization
    plt2 = twinx(plt)
    plot!(plt2, ylabel = yy2Specs[3], xlims = xlims, ylims = ylims2,
          legend = legend2, yaxis = logY2 ? :log10 : :identity)

    # --- Local Sub-Plotting Component --- 
    function plotSingleLineTwo(ax, xx, yy, label, ls, lcMini, cMini, axisName)
        if normalize; yy .= yy ./ maximum(yy); end
        if minCutoff > 0
            mask = yy .> minCutoff
            xx, yy = xx[mask], yy[mask]
        end

        plot!(ax, xx, yy, label=label, linestyle=ls, titlefontsize=titlefontsize)
        println("$axisName | $label -> Minimum is $(minimum(yy))")
        println("$axisName | $label -> Maximum is $(maximum(yy))")

        if markLocalMini
            ii = localMinimaFinder(yy)
            scatter!(ax, xx[ii], yy[ii], markercolor=lcMini, markersize=4, label="")
        end
        if markMini
            miniIndex = argmin(yy)
            scatter!(ax, [xx[miniIndex]], [yy[miniIndex]], markercolor=cMini, markersize=4, label="")
        end
    end

    # Graph mapped Left-Axis inputs 
    for (key, (xx, yy)) in dataDict1
        label = titleGenerate(llStart, Dict(l => v for (l, v) in key))
        plotSingleLineTwo(plt, xx, yy, label * " ($(yy1Specs[3]))", :solid, :blue, :red, "Left Axis")
    end

    # Graph mapped Right-Axis inputs
    for (key, (xx, yy)) in dataDict2
        label = titleGenerate(llStart, Dict(l => v for (l, v) in key))
        plotSingleLineTwo(plt2, xx, yy, label * " ($(yy2Specs[3]))", :dash, :lightblue, :orange, "Right Axis")
    end

    # Show plot
    display(plt)

    # Save SVG
    if saveSvg
        cleanTitle = titleReplacer(globalTitle)
        savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
    end
end




## --- SPECTRAL FUNCTION ---

## --- SPECTRAL HELPERS & DATA EXTRACTION ---

"""
Undoes the C4 symmetry for 2D Brillouin zone data (kx, ky, zz),
mapping all symmetry-equivalent points into (-π, π] without duplicates.
"""
function undoC4Symmetry(
    kx::Vector{Float64}, ky::Vector{Float64}, zz::Vector{Float64};
    ktol::Float64=1e-12
)
    kxFull = Float64[]
    kyFull = Float64[]
    zzFull = Float64[]

    # Maintain canonical coordinates so points within ktol share exact Float64 representations
    canonicalCoords = Float64[0.0, Float64(pi)]
    function snapCoord(val::Float64)
        w = wrapBZ(val; ktol=ktol)
        for c in canonicalCoords
            if isapprox(w, c; atol=ktol)
                return c
            end
        end
        push!(canonicalCoords, w)
        return w
    end

    # Track visited (kx, ky) pairs to avoid duplicating boundary/diagonal points
    seen = Set{Tuple{Float64, Float64}}()

    for i in eachindex(zz)
        x, y, z = kx[i], ky[i], zz[i]
        if isnan(x) || isnan(y) || isnan(z)
            continue
        end

        # Full C4v (rotations + reflections) symmetry partners on the square lattice
        symPoints = (
            ( x,  y), (-x,  y), ( x, -y), (-x, -y),
            ( y,  x), (-y,  x), ( y, -x), (-y, -x)
        )

        for (rx, ry) in symPoints
            wx = snapCoord(rx)
            wy = snapCoord(ry)
            pt = (wx, wy)

            if !(pt in seen)
                push!(seen, pt)
                push!(kxFull, wx)
                push!(kyFull, wy)
                push!(zzFull, z)
            end
        end
    end

    return kxFull, kyFull, zzFull
end


"""
Extracts 2D spectral function (kx, ky, A(k, ω=0)) across all runs and undoes C4 symmetry.
"""
function extractSpectral2DData(
    xxSpecs, yySpecs, zzSpecs, llSpecs, processData::Dict;
    ktol::Float64=1e-12
)
    # Fetch arrays containing k-space coordinates and spectral weights for all runs
    kxRaw = fetchData(xxSpecs[1], xxSpecs[2], processData)
    kyRaw = fetchData(yySpecs[1], yySpecs[2], processData)
    zzRaw = fetchData(zzSpecs[1], zzSpecs[2], processData)

    # Group data by parameter combinations so each parameter set gets its own plot
    dataDict = Dict{Vector{Tuple{String, Any}}, Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}}}()

    for i in eachindex(zzRaw)
        kxRun = kxRaw[i]
        kyRun = kyRaw[i]
        zzRun = zzRaw[i]

        if isnothing(kxRun) || isnothing(kyRun) || isnothing(zzRun)
            continue
        end

        # Unfold C4 symmetry into the full Brillouin zone
        kxFull, kyFull, zzFull = undoC4Symmetry(
            Float64.(kxRun), Float64.(kyRun), Float64.(zzRun);
            ktol=ktol
        )

        # Capture the label combination for this specific run
        labelArr = Tuple{String, Any}[]
        for item in llSpecs
            valArr = fetchData(item[1], item[2], processData)
            push!(labelArr, (item[3], isempty(valArr) ? NaN : valArr[i]))
        end

        if !haskey(dataDict, labelArr)
            dataDict[labelArr] = (kxFull, kyFull, zzFull)
        else
            append!(dataDict[labelArr][1], kxFull)
            append!(dataDict[labelArr][2], kyFull)
            append!(dataDict[labelArr][3], zzFull)
        end
    end

    return dataDict
end


"""
Extracts 1D spectral function along (0, 0) -> (π, 0) -> (π, π) after undoing C4 symmetry.
"""
function extractSpectral1DData(
    xxSpecs, yySpecs, zzSpecs, llSpecs, processData::Dict;
    ktol::Float64=1e-12
)
    # Dictionary mapping label permutations to (k_path, spectral_weight) vectors
    dataDict = Dict{Vector{Tuple{String, Any}}, Tuple{Vector{Float64}, Vector{Float64}}}()

    kxRaw = fetchData(xxSpecs[1], xxSpecs[2], processData)
    kyRaw = fetchData(yySpecs[1], yySpecs[2], processData)
    zzRaw = fetchData(zzSpecs[1], zzSpecs[2], processData)

    for i in eachindex(zzRaw)
        kxRun = kxRaw[i]
        kyRun = kyRaw[i]
        zzRun = zzRaw[i]

        if isnothing(kxRun) || isnothing(kyRun) || isnothing(zzRun)
            continue
        end

        # Undo C4 symmetry to populate all quadrants of the Brillouin zone
        kxFull, kyFull, zzFull = undoC4Symmetry(
            Float64.(kxRun), Float64.(kyRun), Float64.(zzRun);
            ktol=ktol
        )

        # Filter points along (0, 0) -> (π, 0) -> (π, π) and compute 1D path coordinate in [0, 2π]
        kPath = Float64[]
        aPath = Float64[]
        for j in eachindex(zzFull)
            kx, ky, z = kxFull[j], kyFull[j], zzFull[j]
            if isPseudogapKpoint((kx, ky), 2, ktol)
                # (0, 0) -> (π, 0) maps to [0, π]; (π, 0) -> (π, π) maps to [π, 2π]
                s = isapprox(ky, 0.0; atol=ktol) ? kx : (Float64(pi) + ky)
                push!(kPath, s)
                push!(aPath, z)
            end
        end

        # Capture the label combination for this specific run
        labelArr = Tuple{String, Any}[]
        for item in llSpecs
            valArr = fetchData(item[1], item[2], processData)
            push!(labelArr, (item[3], isempty(valArr) ? NaN : valArr[i]))
        end

        if !haskey(dataDict, labelArr)
            dataDict[labelArr] = (Float64[], Float64[])
        end

        append!(dataDict[labelArr][1], kPath)
        append!(dataDict[labelArr][2], aPath)
    end

    # Sort via increasing path coordinate and deduplicate if multiple runs shared labels
    for (key, (xx, yy)) in dataDict
        p = sortperm(xx)
        xxSorted, yySorted = xx[p], yy[p]

        xxUnique = Float64[]
        yyUnique = Float64[]
        for idx in eachindex(xxSorted)
            if isempty(xxUnique) || !isapprox(xxSorted[idx], xxUnique[end]; atol=ktol)
                push!(xxUnique, xxSorted[idx])
                push!(yyUnique, yySorted[idx])
            end
        end
        dataDict[key] = (xxUnique, yyUnique)
    end

    return dataDict
end


## --- SPECTRAL PLOTTING BARRIERS ---

"""
Plots the 2D spectral function heatmap over the full Brillouin zone after undoing C4 symmetry.
Generates a separate plot for each parameter set.
"""
function plotSpectral2D(
    xxSpecs, yySpecs, zzSpecs, titleStart::String, titleSpecs, xxDomain, filepath::String;
    kwargs...
)
    # Extract the directory from the filepath to save SVGs in the same location
    currentDir = dirname(filepath)

    # Read formatted data directly from the provided file
    processData = readSolver(filepath)

    # Extract and unfold 2D spectral data for each parameter set
    ktol = get(kwargs, :ktol, 1e-12)::Float64
    dataDict = extractSpectral2DData(xxSpecs, yySpecs, zzSpecs, titleSpecs, processData; ktol=ktol)

    # Plot function barrier
    renderSpectral2D(dataDict, xxSpecs, yySpecs, zzSpecs, titleStart, xxDomain, currentDir; kwargs...)
end

# Convenience dispatches using default ("k1", "k2", "aaValues") dataset specs
function plotSpectral2D(
    titleStart::String, titleSpecs, xxDomain, filepath::String;
    kwargs...
)
    xxSpecs = ("k1", "out_arr", "k_x")
    yySpecs = ("k2", "out_arr", "k_y")
    zzSpecs = ("aaValues", "out_arr", "A(k, ω=0)")
    plotSpectral2D(xxSpecs, yySpecs, zzSpecs, titleStart, titleSpecs, xxDomain, filepath; kwargs...)
end

function plotSpectral2D(
    titleStart::String, titleSpecs, filepath::String;
    kwargs...
)
    xxDomain = get(kwargs, :xxDomain, (-Float64(pi), Float64(pi), 0))
    plotSpectral2D(titleStart, titleSpecs, xxDomain, filepath; kwargs...)
end


function renderSpectral2D(
    dataDict::Dict, xxSpecs, yySpecs, zzSpecs, titleStart::String, xxDomain, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    logScale = get(kwargs, :log_scale, false)::Bool
    minCutoff = get(kwargs, :min_cutoff, -1.0)::Float64
    points = get(kwargs, :points, false)::Bool
    seriescolor = get(kwargs, :seriescolor, :auto)
    saveSvg = get(kwargs, :save_svg, false)::Bool
    titleSvg = get(kwargs, :title_svg, "")::String
    yMinLimit = get(kwargs, :yMinLimit, -Inf)::Float64
    zMaxLimit = get(kwargs, :zMaxLimit, -1.0)::Float64
    titlefontsize = get(kwargs, :titlefontsize, 14.0)::Float64
    marg = get(kwargs, :marg, 4.0)::Float64
    xflip = get(kwargs, :xflip, false)::Bool

    for (key, (xxIn, yyIn, zzIn)) in dataDict
        labelDict = Dict{String, Any}(label => value for (label, value) in key)

        # Remove NaNs
        validMask = .!isnan.(xxIn) .& .!isnan.(yyIn) .& .!isnan.(zzIn)
        xx, yy, zz = xxIn[validMask], yyIn[validMask], zzIn[validMask]
        if isempty(zz)
            continue
        end

        # Imbue log-scale minimum thresholds
        if minCutoff > 0.0
            mask = zz .>= (minCutoff * maximum(zz))
            xx, yy, zz = xx[mask], yy[mask], zz[mask]
        end

        # Filter bounds if specified
        if isfinite(yMinLimit)
            mask = yy .>= yMinLimit
            xx, yy, zz = xx[mask], yy[mask], zz[mask]
        end

        # Build 2D grid via linear interpolation or native k-grid coordinates
        xMin, xMax, xNum = xxDomain
        yyUnique, interpols = linearInterpolationXX(xx, yy, zz)
        xxPlot = xNum > 1 ? range(xMin, xMax, length=xNum) : sort(unique(xx))
        yyPlot = yyUnique
        zzPlot = [interpols[y](x) for x in xxPlot, y in yyPlot]

        # Extrema Logging
        maxiIndex, miniIndex = argmax(zzPlot), argmin(zzPlot)
        maxiVal, miniVal = zzPlot[maxiIndex], zzPlot[miniIndex]
        println("Maximum z-value: $(maxiVal) for x=$(xxPlot[maxiIndex[1]]) and y=$(yyPlot[maxiIndex[2]])")
        println("Minimum z-value: $(miniVal) for x=$(xxPlot[miniIndex[1]]) and y=$(yyPlot[miniIndex[2]])")

        # Define color scale formatting
        extrVal = max(abs(maxiVal), abs(miniVal))
        titlePlot = titleGenerate(titleStart, labelDict)
        climsVal = seriescolor == :PRGn ? (-extrVal, +extrVal) : (zMaxLimit > 0 ? (0, zMaxLimit) : :auto)

        if logScale
            zzPlot = log10.(zzPlot)
        end

        # Make the plot
        plt = heatmap(xxPlot, yyPlot, zzPlot',
            title = titlePlot, xlabel = xxSpecs[3], ylabel = yySpecs[3],
            colorbar_title = logScale ? "\nlog($(zzSpecs[3]))" : "\n$(zzSpecs[3])",
            xflip = xflip, seriescolor = seriescolor, clims = climsVal, margin = marg*mm, titlefontsize=titlefontsize
        )

        # Overlays
        if points
            scatter!(plt, xx, yy, color=:red, label="True data", legend=:best)
        end

        # Show the plot
        display(plt)

        # Save SVG
        if saveSvg
            cleanTitle = titleReplacer(titlePlot)
            savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
        end
    end
end


"""
Plots the 1D spectral function along the path (0, 0) -> (π, 0) -> (π, π) after undoing C4 symmetry.
Different parameter sets are plotted as separate lines on the same plot.
"""
function plotSpectral1D(
    xxSpecs, yySpecs, zzSpecs, llStart::String, llSpecs, globalTitle::String, filepath::String;
    kwargs...
)
    # Extract the directory from the filepath to save SVGs in the same location
    currentDir = dirname(filepath)

    # Read formatted data directly from the provided file
    processData = readSolver(filepath)

    # Extract 1D path data grouped by parameter labels
    ktol = get(kwargs, :ktol, 1e-12)::Float64
    dataDict = extractSpectral1DData(xxSpecs, yySpecs, zzSpecs, llSpecs, processData; ktol=ktol)

    # Plot function barrier
    renderSpectral1D(dataDict, xxSpecs, zzSpecs, llStart, globalTitle, currentDir; kwargs...)
end

# Convenience dispatches matching plotMultiLine and default dataset specs
function plotSpectral1D(
    xxSpecs, zzSpecs, llStart::String, llSpecs, globalTitle::String, filepath::String;
    kwargs...
)
    yySpecs = ("k2", "out_arr", "k_y")
    plotSpectral1D(xxSpecs, yySpecs, zzSpecs, llStart, llSpecs, globalTitle, filepath; kwargs...)
end

function plotSpectral1D(
    llStart::String, llSpecs, globalTitle::String, filepath::String;
    kwargs...
)
    xxSpecs = ("k1", "out_arr", "k-path")
    yySpecs = ("k2", "out_arr", "k_y")
    zzSpecs = ("aaValues", "out_arr", "A(k, ω=0)")
    plotSpectral1D(xxSpecs, yySpecs, zzSpecs, llStart, llSpecs, globalTitle, filepath; kwargs...)
end


function renderSpectral1D(
    dataDict::Dict, xxSpecs, yySpecs, llStart::String, globalTitle::String, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    normalize = get(kwargs, :normalize, false)::Bool
    saveSvg = get(kwargs, :save_svg, false)::Bool
    logX = get(kwargs, :log_x, false)::Bool
    logY = get(kwargs, :log_y, false)::Bool
    minCutoff = get(kwargs, :min_cutoff, -1.0)::Float64
    xflip = get(kwargs, :xflip, false)::Bool
    xlims = get(kwargs, :xlims, :auto)
    ylims = get(kwargs, :ylims, :auto)
    legendPos = get(kwargs, :legend, :topright)
    marg = get(kwargs, :marg, 4.0)::Float64
    markMini = get(kwargs, :markMini, false)::Bool
    markLocalMini = get(kwargs, :markLocalMini, false)::Bool
    points = get(kwargs, :points, false)::Bool
    titleSvg = get(kwargs, :title_svg, "")::String
    titlefontsize = get(kwargs, :titlefontsize, 14.0)::Float64
    defaultTicks = ([0.0, Float64(pi), 2.0 * Float64(pi)], ["(0, 0)", "(π, 0)", "(π, π)"])
    xticksVal = get(kwargs, :xticks, defaultTicks)

    # Set initial frame structure
    plt = plot(
        title = globalTitle, size = (1000, 500), xlabel = xxSpecs[3], ylabel = yySpecs[3],
        xlims = xlims, ylims = ylims, xticks = xticksVal, xflip = xflip,
        legend = legendPos, margin = marg*mm,
        xaxis = logX ? :log10 : :identity, yaxis = logY ? :log10 : :identity
    )

    # Load plots
    for (key, (xxIn, yyIn)) in dataDict
        xx, yy = copy(xxIn), copy(yyIn)
        if isempty(yy)
            continue
        end

        dictLabel = Dict(label => value for (label, value) in key)
        label = titleGenerate(llStart, dictLabel)

        if normalize
            yy .= yy ./ maximum(yy)
        end

        if minCutoff > 0
            mask = yy .> minCutoff
            xx, yy = xx[mask], yy[mask]
        end

        plot!(plt, xx, yy, label = label, markershape = points ? :circle : :none, titlefontsize=titlefontsize)

        println("$label -> Minimum is $(minimum(yy)) for $(xx[argmin(yy)])")
        println("$label -> Maximum is $(maximum(yy)) for $(xx[argmax(yy)])")

        # Map minimum indicators overlays
        if markLocalMini
            ii = localMinimaFinder(yy)
            scatter!(plt, xx[ii], yy[ii], markercolor = :blue, markersize = 4, label = "")
        end
        if markMini
            miniIndex = argmin(yy)
            scatter!(plt, [xx[miniIndex]], [yy[miniIndex]], markercolor = :red, markersize = 4, label = "")
        end
    end

    # Show plot
    display(plt)

    # Save SVG
    if saveSvg
        cleanTitle = titleReplacer(titlePlot)
        savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
    end
end
