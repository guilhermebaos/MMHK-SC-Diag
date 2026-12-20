## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag


## --- OTHER IMPORTS ---
using HDF5
using Accessors
using Random
using Plots
using Plots.Measures


## --- TABLE PLOTTING HELPERS ---

"""
Preprocesses (x, y, z) vectors for heatmap rendering (NaN removal, filtering,
optional interpolation, extrema logging, and optional log10 scaling).
"""
function prepareHeatmapData(
    xx::Vector{Float64}, yy::Vector{Float64}, zz::Vector{Float64},
    xxDomain, minCutoff::Float64, yMinLimit::Float64, logScale::Bool
)
    # Remove NaNs
    validMask = .!isnan.(xx) .& .!isnan.(yy) .& .!isnan.(zz)
    xxClean, yyClean, zzClean = xx[validMask], yy[validMask], zz[validMask]

    # Apply relative z cutoff
    if minCutoff > 0.0 && !isempty(zzClean)
        mask = zzClean .>= (minCutoff * maximum(zzClean))
        xxClean, yyClean, zzClean = xxClean[mask], yyClean[mask], zzClean[mask]
    end

    # Filter lower y bound
    if yMinLimit > 0.0
        mask = yyClean .>= yMinLimit
        xxClean, yyClean, zzClean = xxClean[mask], yyClean[mask], zzClean[mask]
    end

    # Perform linear interpolation if xxDomain specifies a sequence
    xMin, xMax, xNum = xxDomain
    if xNum > 1
        yyUnique, interpols = linearInterpolationXX(xxClean, yyClean, zzClean)
        xxPlot = collect(range(xMin, xMax, length = Int(xNum)))
        yyPlot = yyUnique
        zzPlot = [interpols[y](x) for x in xxPlot, y in yyPlot]
    else
        xxPlot, yyPlot, zzPlot = copy(xxClean), copy(yyClean), copy(zzClean)
    end

    # Log extrema (before log10 transform)
    maxiIndex, miniIndex = argmax(zzPlot), argmin(zzPlot)
    maxiVal, miniVal = zzPlot[maxiIndex], zzPlot[miniIndex]
    if zzPlot isa AbstractMatrix
        println("Maximum z-value: $(maxiVal) for x=$(xxPlot[maxiIndex[1]]) and y=$(yyPlot[maxiIndex[2]])")
        println("Minimum z-value: $(miniVal) for x=$(xxPlot[miniIndex[1]]) and y=$(yyPlot[miniIndex[2]])")
    else
        println("Maximum z-value: $(maxiVal) for x=$(xxPlot[maxiIndex]) and y=$(yyPlot[maxiIndex])")
        println("Minimum z-value: $(miniVal) for x=$(xxPlot[miniIndex]) and y=$(yyPlot[miniIndex])")
    end

    if logScale
        zzPlot = log10.(zzPlot)
    end

    return (xxClean = xxClean, yyClean = yyClean, xxPlot = xxPlot, yyPlot = yyPlot, zzPlot = zzPlot)
end

function makeEmptyPlot()
    return plot(framestyle = :none, grid = false, axis = nothing, ticks = nothing, margin = 0mm)
end

function makeAnnotationPlot(
    label::AbstractString, fontsize::Int;
    rotation::Int = 0, title::AbstractString = ""
)
    return plot(
        xlims = (0, 1), ylims = (0, 1),
        framestyle = :none, grid = false, axis = nothing, ticks = nothing,
        title = title,
        annotations = (0.5, 0.5, text(label, fontsize, :center, rotation = rotation)),
        margin = 0mm
    )
end


function validateZzDiff(zzDiff, zzSpecs, expectedLen::Int)
    if !(zzDiff isa Tuple)
        throw(ArgumentError("`zzDiff` must be a `Tuple`, got $(typeof(zzDiff))."))
    end
    if !isempty(zzDiff)
        if length(zzDiff) != expectedLen
            throw(ArgumentError("`zzDiff` must have length $expectedLen (matching `filepaths`), got $(length(zzDiff))."))
        end
        for (i, spec) in enumerate(zzDiff)
            if !(spec isa Tuple && length(spec) == 3)
                throw(ArgumentError("Each element of `zzDiff` must be a 3-tuple `(key, group, label)`; got $(repr(spec)) at index $i."))
            end
        end
    elseif isnothing(zzSpecs)
        throw(ArgumentError("`zzSpecs` cannot be `nothing` when `zzDiff` is empty."))
    end
    return !isempty(zzDiff)
end


"""
Computes y-axis tick positions within `[yMin, yMax]` while forcing the largest
tick to equal `yMax`. Replaces the last automatic tick if it is too close to
`yMax` to avoid overlapping tick labels.
"""
function computeYTicks(
    yMin::Real, yMax::Real;
    k_min::Int = 4, k_max::Int = 9, k_ideal::Int = 6
)
    yMinF, yMaxF = Float64(yMin), Float64(yMax)
    if yMinF >= yMaxF
        return [yMaxF]
    end

    rawTicks = first(Plots.optimize_ticks(
        yMinF, yMaxF;
        k_min = k_min,
        k_max = k_max,
        k_ideal = k_ideal,
        strict_span = true
    ))
    ticks = Float64[t for t in rawTicks if yMinF <= t <= yMaxF]

    if isempty(ticks)
        return [yMinF, yMaxF]
    end

    span = yMaxF - yMinF
    tol = 1e-9 * span
    if isapprox(ticks[end], yMaxF; atol = tol)
        ticks[end] = yMaxF
    else
        step = length(ticks) >= 2 ? (ticks[end] - ticks[end - 1]) : span
        if (yMaxF - ticks[end]) < 0.35 * step
            ticks[end] = yMaxF
        else
            push!(ticks, yMaxF)
        end
    end

    return ticks
end


## --- TABLE PLOTTING BARRIER ---

"""
Plots multiple heatmaps from a tuple of HDF5 file paths arranged in a `rows` × `cols` grid
(filled row-by-row in the order given by `filepaths`).

# Additional Keyword Arguments
- `zzDiff`: Tuple of `(key, group, label)` 3-tuples matching the length and order of `filepaths` to override `zzSpecs` per dataset (default: `()`, using `zzSpecs` for all datasets). When provided, `zzSpecs` may be `nothing`.
- `col_titles`: Collection of `cols` strings used as column header annotations.
- `row_titles`: Collection of `rows` strings used as row header annotations.
- `colors_orientation`: Axis along which colors are uniform — `:columns` (default, also accepts `:cols`) or `:rows`.
- `colors_list`: Collection of color schemes applied per column or per row depending on `colors_orientation` (default: alternates `:oslo` and `:lajolla`, starting with `:oslo`).
- `col_title_height`: Relative height reserved for column titles (default: `0.04`).
- `row_title_width`: Relative width reserved for row titles (default: `0.04`).
- `row_title_rotation`: Text rotation in degrees for row titles (default: `90`).
- `common_cmin`: Common colorbar minimum across all subplots. Accepts `nothing` (unset, default — per-subplot min), `:auto` (inferred from all datasets), or a `Real` number (in plotted colorbar units).
- `common_cmax`: Common colorbar maximum across all subplots. Accepts `nothing` (unset, default — per-subplot max), `:auto` (inferred from all datasets), or a `Real` number (in plotted colorbar units).
- `shared_clims`: Render shared right-hand colorbar(s) instead of per-subplot colorbars (default: `true` when both `common_cmin` and `common_cmax` are set, `false` otherwise). If explicitly set to `true`, any unset `common_cmin`/`common_cmax` defaults to `:auto`.
- `colorbar_width`: Relative width of the shared colorbar panel (default: `0.08`).
- `size`: Overall figure size tuple `(width, height)` (default: `(600 * cols, 450 * rows)`).
- `dir_out`: Output directory for SVG export (default: directory of `filepaths[1]`).
"""
function plotTableOfImg(
    xxSpecs, yySpecs, zzSpecs, titleStart::String, titleSpecs, xxDomain,
    filepaths::Tuple, rows::Int, cols::Int;
    kwargs...
)
    # Validate grid dimensions against provided files
    if rows < 1 || cols < 1
        throw(ArgumentError("`rows` and `cols` must be positive integers."))
    end
    if isempty(filepaths)
        throw(ArgumentError("`filepaths` must contain at least one file path."))
    end
    if length(filepaths) > rows * cols
        throw(ArgumentError("Received $(length(filepaths)) files for a $(rows)×$(cols) grid (max $(rows * cols))."))
    end

    zzDiff = get(kwargs, :zzDiff, ())
    hasZzDiff = validateZzDiff(zzDiff, zzSpecs, length(filepaths))

    currentDir = String(get(kwargs, :dir_out, dirname(filepaths[1])))

    xxList = Vector{Vector{Float64}}(undef, length(filepaths))
    yyList = Vector{Vector{Float64}}(undef, length(filepaths))
    zzList = Vector{Vector{Float64}}(undef, length(filepaths))
    labelDict = Dict{String, Any}()

    for (i, fp) in enumerate(filepaths)
        processData = readSolver(String(fp))
        curZzSpecs = hasZzDiff ? zzDiff[i] : zzSpecs
        xx, yy, zz, fileLabels = extractImgData(
            (xxSpecs[1], xxSpecs[2]), (yySpecs[1], yySpecs[2]), (curZzSpecs[1], curZzSpecs[2]),
            titleSpecs, processData
        )
        xxList[i], yyList[i], zzList[i] = xx, yy, zz

        if i == 1
            labelDict = fileLabels
        else
            for (k, v) in fileLabels
                if haskey(labelDict, k) && labelDict[k] != v
                    println("Warning: Title label $k differs across files ($(labelDict[k]) vs $v).")
                end
            end
        end
    end

    return renderTableOfImg(
        xxList, yyList, zzList, labelDict,
        xxSpecs, yySpecs, zzSpecs, titleStart, xxDomain,
        rows, cols, currentDir;
        kwargs...
    )
end

function renderTableOfImg(
    xxList::Vector{Vector{Float64}}, yyList::Vector{Vector{Float64}}, zzList::Vector{Vector{Float64}},
    labelDict::Dict, xxSpecs, yySpecs, zzSpecs, titleStart::String, xxDomain,
    rows::Int, cols::Int, currentDir::String;
    kwargs...
)
    # --- Type-stable Kwarg Extraction ---
    logScale = get(kwargs, :log_scale, false)::Bool
    minCutoff = Float64(get(kwargs, :min_cutoff, -1.0))
    points = get(kwargs, :points, false)::Bool
    saveSvg = get(kwargs, :save_svg, false)::Bool
    titleSvg = String(get(kwargs, :title_svg, ""))
    annotFontsize = Int(get(kwargs, :annotFontsize, 22))
    yMinLimit = Float64(get(kwargs, :yMinLimit, -1.0))
    zMaxLimit = Float64(get(kwargs, :zMaxLimit, -1.0))
    marg = Float64(get(kwargs, :marg, 6.0))
    margRight = Float64(get(kwargs, :marg_right, marg))
    margBottom = Float64(get(kwargs, :marg_bottom, marg))
    xflip = get(kwargs, :xflip, false)::Bool
    titleEmpty = get(kwargs, :title_empty, true)::Bool

    zzDiff = get(kwargs, :zzDiff, ())
    hasZzDiff = validateZzDiff(zzDiff, zzSpecs, length(zzList))

    colTitles = get(kwargs, :col_titles, String[])
    rowTitles = get(kwargs, :row_titles, String[])

    colorsOrientationInput = get(kwargs, :colors_orientation, :columns)
    colorsOrientation = if colorsOrientationInput in (:columns, :cols)
        :columns
    elseif colorsOrientationInput in (:rows, :row)
        :rows
    else
        throw(ArgumentError("`colors_orientation` must be `:columns` or `:rows`, got $(repr(colorsOrientationInput))."))
    end

    expectedColorsLen = colorsOrientation == :columns ? cols : rows
    colorsListInput = get(kwargs, :colors_list, nothing)
    colorsList = isnothing(colorsListInput) ?
        [isodd(i) ? :oslo : :lajolla for i in 1:expectedColorsLen] :
        collect(colorsListInput)

    colTitleHeight = Float64(get(kwargs, :col_title_height, 0.04))
    rowTitleWidth = Float64(get(kwargs, :row_title_width, 0.04))
    rowTitleRotation = Int(get(kwargs, :row_title_rotation, 90))

    commonCminInput = get(kwargs, :common_cmin, nothing)
    commonCmaxInput = get(kwargs, :common_cmax, nothing)
    for (name, val) in ((:common_cmin, commonCminInput), (:common_cmax, commonCmaxInput))
        if !(isnothing(val) || val === :auto || (val isa Real && !(val isa Bool)))
            throw(ArgumentError("`$name` must be `nothing`, `:auto`, or a `Real` number, got $(repr(val))."))
        end
    end

    sharedClimsDefault = !isnothing(commonCminInput) && !isnothing(commonCmaxInput)
    sharedClims = get(kwargs, :shared_clims, sharedClimsDefault)::Bool

    # A single right-hand colorbar requires both bounds to be shared across subplots
    effectiveCminInput = (sharedClims && isnothing(commonCminInput)) ? :auto : commonCminInput
    effectiveCmaxInput = (sharedClims && isnothing(commonCmaxInput)) ? :auto : commonCmaxInput

    cbWidth = Float64(get(kwargs, :colorbar_width, 0.08))
    plotSize = get(kwargs, :size, (600 * cols, 450 * rows))

    # Validate row/column annotation and color scheme lengths
    hasColTitles = !isempty(colTitles)
    hasRowTitles = !isempty(rowTitles)
    if hasColTitles && length(colTitles) != cols
        throw(ArgumentError("`col_titles` must have length $cols, got $(length(colTitles))."))
    end
    if hasRowTitles && length(rowTitles) != rows
        throw(ArgumentError("`row_titles` must have length $rows, got $(length(rowTitles))."))
    end
    if length(colorsList) != expectedColorsLen
        dimName = colorsOrientation == :columns ? "cols" : "rows"
        throw(ArgumentError("`colors_list` must have length $expectedColorsLen ($dimName) for `colors_orientation = :$colorsOrientation`, got $(length(colorsList))."))
    end

    # Preprocess all datasets
    nPlots = length(xxList)
    prepared = [
        begin
            println("--- Dataset $i ---")
            prepareHeatmapData(xxList[i], yyList[i], zzList[i], xxDomain, minCutoff, yMinLimit, logScale)
        end
        for i in 1:nPlots
    ]

    # Shared axis limits across all subplots
    globalXlims = (
        minimum(minimum(d.xxPlot) for d in prepared),
        maximum(maximum(d.xxPlot) for d in prepared)
    )
    globalYlims = (
        minimum(minimum(d.yyPlot) for d in prepared),
        maximum(maximum(d.yyPlot) for d in prepared)
    )
    yTicks = computeYTicks(globalYlims[1], globalYlims[2])

    # Helper to compute color limits consistently
    function computeClims(zMin::Float64, zMax::Float64, colorScheme)
        extrVal = max(abs(zMax), abs(zMin))
        if colorScheme == :PRGn
            return (-extrVal, +extrVal)
        elseif zMaxLimit > 0.0
            return logScale ? (zMin, log10(zMaxLimit)) : (0.0, zMaxLimit)
        else
            return (zMin, zMax)
        end
    end

    function resolveCommonBound(val, autoVal::Float64)
        if isnothing(val)
            return nothing
        elseif val === :auto
            return autoVal
        else
            return Float64(val)
        end
    end

    # Compute automatic global bounds and resolve common min/max
    globalZMin = minimum(minimum(d.zzPlot) for d in prepared)
    globalZMax = maximum(maximum(d.zzPlot) for d in prepared)
    autoMin, autoMax = computeClims(
        globalZMin, globalZMax,
        any(==(:PRGn), colorsList) ? :PRGn : colorsList[1]
    )

    commonCmin = resolveCommonBound(effectiveCminInput, autoMin)
    commonCmax = resolveCommonBound(effectiveCmaxInput, autoMax)

    if !isnothing(commonCmin) && !isnothing(commonCmax) && commonCmin > commonCmax
        throw(ArgumentError("Common colorbar minimum ($commonCmin) exceeds maximum ($commonCmax)."))
    end

    globalClims = if sharedClims
        cMin, cMax = commonCmin::Float64, commonCmax::Float64
        cMin == cMax ? (cMin - 0.5, cMax + 0.5) : (cMin, cMax)
    else
        :auto
    end

    formatCbLabel(lbl::AbstractString) = isempty(lbl) ? "" : (logScale ? "\nlog($lbl)" : "\n$lbl")

    cbTitle = if hasZzDiff
        uniqueLabels = unique(filter(!isempty, [String(s[3]) for s in zzDiff]))
        if !isempty(uniqueLabels)
            formatCbLabel(join(uniqueLabels, " / "))
        elseif !isnothing(zzSpecs) && length(zzSpecs) >= 3
            formatCbLabel(String(zzSpecs[3]))
        else
            ""
        end
    else
        formatCbLabel(String(zzSpecs[3]))
    end

    # Build grid layout (no separate top row needed for column titles)
    totalCols = cols + (hasRowTitles ? 1 : 0)
    colWidths = hasRowTitles ?
        vcat(rowTitleWidth, fill((1.0 - rowTitleWidth) / cols, cols)) :
        fill(1.0 / cols, cols)

    layoutGrid = grid(rows, totalCols, widths = colWidths)

    # Populate subplots in row-major order
    subplots = Any[]

    for r in 1:rows
        if hasRowTitles
            push!(subplots, makeAnnotationPlot(
                rowTitles[r], annotFontsize;
                rotation = rowTitleRotation,
                title = (r == 1 && hasColTitles) ? " " : ""
            ))
        end

        for c in 1:cols
            idx = (r - 1) * cols + c
            colTitle = (r == 1 && hasColTitles) ? colTitles[c] : ""

            if idx > nPlots
                push!(subplots, plot(
                    framestyle = :none, grid = false, axis = nothing, ticks = nothing,
                    title = colTitle, margin = 0mm
                ))
                continue
            end

            d = prepared[idx]
            subColor = colorsOrientation == :columns ? colorsList[c] : colorsList[r]
            isLeftCol = (c == 1)
            isRightCol = (c == cols) || (idx == nPlots)
            isBottomRow = (r == rows) || (idx + cols > nPlots)

            if sharedClims
                subClims = globalClims
            else
                localMin, localMax = computeClims(minimum(d.zzPlot), maximum(d.zzPlot), subColor)
                cMin = isnothing(commonCmin) ? localMin : commonCmin
                cMax = isnothing(commonCmax) ? localMax : commonCmax
                if cMin > cMax
                    throw(ArgumentError("Subplot $idx colorbar minimum ($cMin) exceeds maximum ($cMax)."))
                elseif cMin == cMax
                    cMin, cMax = cMin - 0.5, cMax + 0.5
                end
                subClims = (cMin, cMax)
            end

            zzArg = d.zzPlot isa AbstractMatrix ? d.zzPlot' : d.zzPlot
            subCbTitle = (!sharedClims && !hasZzDiff && isRightCol) ? cbTitle : ""

            subPlt = heatmap(
                d.xxPlot, d.yyPlot, zzArg,
                title = colTitle,
                xlabel = isBottomRow ? xxSpecs[3] : "",
                ylabel = isLeftCol ? yySpecs[3] : "",
                xformatter = isBottomRow ? :auto : (_ -> ""),
                yformatter = isLeftCol ? :auto : (_ -> ""),
                xlims = globalXlims,
                ylims = globalYlims,
                yticks = yTicks,
                xflip = xflip,
                seriescolor = subColor,
                clims = subClims,
                colorbar = !sharedClims,
                colorbar_title = subCbTitle,
                left_margin = marg * mm,
                right_margin = margRight * mm,
                top_margin = marg * mm,
                bottom_margin = margBottom * mm
            )

            if points
                scatter!(
                    subPlt, d.xxClean, d.yyClean,
                    color = :red,
                    label = idx == 1 ? "True data" : "",
                    legend = idx == 1 ? :best : false
                )
            end

            push!(subplots, subPlt)
        end
    end

    titlePlot = titleGenerate(titleStart, labelDict)

    # Assemble final figure
    if sharedClims
        cMin, cMax = globalClims
        zRange = collect(range(cMin, cMax, length = 256))

        uniqueColors = unique(colorsList)
        nCb = length(uniqueColors)

        cbPlots = [
            begin
                isLastCb = (k == nCb)
                heatmap(
                    [0.0, 1.0], zRange, repeat(zRange, 1, 2),
                    title = hasColTitles ? " " : "",
                    seriescolor = colorScheme,
                    clims = (cMin, cMax),
                    colorbar = false,
                    xticks = nothing,
                    xshowaxis = false,
                    yticks = isLastCb ? :auto : nothing,
                    yshowaxis = isLastCb,
                    xlims = (0.0, 1.0),
                    ylims = (cMin, cMax),
                    ymirror = isLastCb,
                    ylabel = isLastCb ? strip(cbTitle) : "",
                    left_margin = 0mm,
                    right_margin = isLastCb ? margRight * mm : 1mm,
                    top_margin = marg * mm,
                    bottom_margin = margBottom * mm
                )
            end
            for (k, colorScheme) in enumerate(uniqueColors)
        ]

        mainGrid = plot(subplots..., layout = layoutGrid)
        if nCb == 1
            plt = plot(
                mainGrid, cbPlots[1],
                layout = grid(1, 2, widths = [1.0 - cbWidth, cbWidth]),
                size = plotSize,
                plot_title = titleEmpty ? "" : titlePlot,
            )
        else
            extraBarWidth = cbWidth * 0.45
            totalCbWidth = min(0.45, cbWidth + extraBarWidth * (nCb - 1))
            barWidths = vcat(fill(extraBarWidth, nCb - 1), [cbWidth])
            barWidths ./= sum(barWidths)
            cbPanel = plot(cbPlots..., layout = grid(1, nCb, widths = barWidths))
            plt = plot(
                mainGrid, cbPanel,
                layout = grid(1, 2, widths = [1.0 - totalCbWidth, totalCbWidth]),
                size = plotSize,
                plot_title = titleEmpty ? "" : titlePlot,
            )
        end
    else
        plt = plot(
            subplots...,
            layout = layoutGrid,
            size = plotSize,
            plot_title = titleEmpty ? "" : titlePlot,
        )
    end

    display(plt)

    if saveSvg
        cleanTitle = titleReplacer(titlePlot)
        savefig(plt, joinpath(currentDir, titleSvg * cleanTitle * ".svg"))
    end

    return plt
end


## --- PLOTTING T = 0 with g = 0 ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17,
    colorbar_titlefontsize = 18,
)


# Input files
files_relative = (
    "fig09/n1-0w-T0.hdf5", "fig09/n2-0w-T0.hdf5", "fig09/n4-0w-T0.hdf5"
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)


plotTableOfImg(
    ("x", "out", "\$x\$"),
    ("U", "in", "\$U\$"),
    ("rhoEF", "out", "\$A(0)\$"),
    "Value of \$\\Delta\$ for ",
    [("d", "in", "\$d\$"), ("L", "in", "\$L\$")],
    (0.0, 0.5, 60),
    files,
    1, 3;
    col_titles = ("\$n=1\$", "\$n=2\$", "\$n=4\$"),
    colors_list = (:magma, :magma, :magma),
    shared_clims = false,
    size = (1600, 400),
    marg = 10.0,
    save_svg = true,
    common_cmin = 0.0,
    margin_right = 11.0,
)


## --- PLOTTING T = 0 ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17,
    colorbar_titlefontsize = 19,
)


# Input files
files_relative = (
    "fig03/sw-n1.hdf5", "fig03/dw-n1.hdf5",
    "fig03/sw-n2.hdf5", "fig03/dw-n2.hdf5",
    "fig03/sw-n4.hdf5", "fig03/dw-n4.hdf5"
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)


plotTableOfImg(
    ("x", "out", "\$x\$"),
    ("U", "in", "\$U\$"),
    ("deltaAbs", "out", "\$\\Delta\$"),
    "Value of \$\\Delta\$ for ",
    [("d", "in", "\$d\$"), ("L", "in", "\$L\$"), ("nMMHK", "in", "\$n\$"), ("scsym", "in", "\$sym\$")],
    (0.0, 0.5, 40),
    files,
    3, 2;
    col_titles = ("\$s\$-wave", "\$d\$-wave"),
    row_titles = ("\$n=1\$", "\$n=2\$", "\$n=4\$"),
    shared_clims = false,
    save_svg = true,
    marg = 4.0,
    marg_right = 11.0,
)


## --- PLOTTING U = 4 with t' = 0 ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17,
    colorbar_titlefontsize = 19,
)

# Input files
files_relative = (
    "fig04-and-05/sw-n1-U4.hdf5", "fig04-and-05/dw-n1-U4.hdf5",
    "fig04-and-05/sw-n2-U4.hdf5", "fig04-and-05/dw-n2-U4.hdf5",
    "fig04-and-05/sw-n4-U4.hdf5", "fig04-and-05/dw-n4-U4.hdf5",
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)


pp = [
    ("deltaAbs", "out", "\$\\Delta\$"),
]

pptt = [
    "Value of \$\\Delta\$ for ",
]

for (ppspecs, pptitle) in zip(pp, pptt)
    plotTableOfImg(
        ("x", "out", "\$x\$"),
        ("T", "in", "\$T\$"),
        ppspecs,
        pptitle,
        [("d", "in", "\$d\$"), ("U", "in", "\$U\$")],
        (0.0, 0.5, 40),
        files,
        3, 2;
        col_titles = ("\$s\$-wave", "\$d\$-wave"),
        row_titles = ("\$n=1\$", "\$n=2\$", "\$n=4\$"),
        shared_clims = false,
        save_svg = true,
        marg = 4.0,
        marg_right = 11.0,
        marg_bottom = 0.0,
    )
end


## --- PLOTTING U = 4 with t' = 0 v2 ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17,
    colorbar_titlefontsize = 18,
)

# Input files
files_relative = (
    "fig10/sw-n1-U4.hdf5", "fig10/sw-n2-U4.hdf5", "fig10/sw-n4-U4.hdf5",
    "fig10/dw-n1-U4.hdf5", "fig10/dw-n2-U4.hdf5", "fig10/dw-n4-U4.hdf5",
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)


pp = [
    ("deltaAbs", "out", "\$\\Delta\$"),
]

pptt = [
    "Value of \$\\Delta\$ for ",
]

for (ppspecs, pptitle) in zip(pp, pptt)
    plotTableOfImg(
        ("x", "out", "\$x\$"),
        ("T", "in", "\$T\$"),
        ppspecs,
        pptitle,
        [("d", "in", "\$d\$"), ("U", "in", "\$U\$")],
        (0.0, 0.5, 40),
        files,
        2, 3;
        col_titles = ("\$n=1\$", "\$n=2\$", "\$n=4\$"),
        row_titles = ("\$s\$-wave", "\$d\$-wave"),
        colors_orientation = :rows,
        shared_clims = false,
        save_svg = true,
        common_cmin = 0.0,
        marg_right = 11.0,
        marg_bottom = 0.0,
    )
end


## --- PLOTTING U = 4 with t' = 0 v3 ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17
)

# Input files
files_relative = (
    "fig04-and-05/dw-n4-U4.hdf5", "fig04-and-05/dw-n4-U4.hdf5"
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)

plotTableOfImg(
    ("x", "out", "\$x\$"),
    ("T", "in", "\$T\$"),
    nothing,
    "Spin susceptibility for ",
    [("d", "in", "\$d\$"), ("U", "in", "\$U\$")],
    (0.0, 0.5, 40),
    files,
    1, 2;
    col_titles = ("\$\\chi_s^{\\mathrm{iso}}(0, 0)\$", "\$\\chi_s^{\\mathrm{iso}}(\\pi, \\pi)\$"),
    colors_list = (:lajolla, :lajolla),
    zzDiff = (
        ("-spinFM",  "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi, \\pi)\$"),
        ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(0, 0)\$"),
    ),
    shared_clims = false,
    save_svg = true,
    marg = 8.0,
    common_cmin = 0.0,
)


## --- PLOTTING U = 4 with t' ≠ 0 ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17,
    colorbar_titlefontsize = 17,
)

# Input files
files_relative = (
    "fig06/dw-n4-U4-tp01.hdf5", "fig06/dw-n4-U4-tp02.hdf5"
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)


pp = [
    ("deltaAbs", "out", "\$\\Delta\$"),
]

pptt = [
    "Value of \$\\Delta\$ for ",
]

for (ppspecs, pptitle) in zip(pp, pptt)
    plotTableOfImg(
        ("x", "out", "\$x\$"),
        ("T", "in", "\$T\$"),
        ppspecs,
        pptitle,
        [("d", "in", "\$d\$"), ("U", "in", "\$U\$"), ("tprime", "in", "\$tp\$")],
        (0.0, 0.5, 40),
        files,
        1, 2;
        col_titles = ("\$t' = -0.1\$", "\$t' = -0.2\$"),
        colors_list = (:lajolla, :lajolla),
        shared_clims = false,
        save_svg = true,
        marg = 8.5,
    )
end

## --- PLOTTING U = 4 with t' ≠ 0 (v2) ---

# Set fonts
default(
    fontfamily = "Computer Modern", # Font
    titlefontsize = 28,             # Top column titles (col_titles)
    guidefontsize = 24,             # Axis labels (xlabel, ylabel)
    tickfontsize = 17,              # Axis tick numbers
    legendfontsize = 17,
    colorbar_titlefontsize = 17,
)

# Input files
files_relative = (
    "fig11/dw-n4-U4-tp01.hdf5", "fig11/dw-n4-U4-tp02.hdf5"
)

files = Tuple(joinpath(@__DIR__, ff) for ff in files_relative)


pp = [
    ("rhoEF", "out", "\$A(0)\$"),
]

pptt = [
    "Value of \$A(0)\$ for ",
]

for (ppspecs, pptitle) in zip(pp, pptt)
    plotTableOfImg(
        ("x", "out", "\$x\$"),
        ("T", "in", "\$T\$"),
        ppspecs,
        pptitle,
        [("d", "in", "\$d\$"), ("U", "in", "\$U\$"), ("tprime", "in", "\$tp\$")],
        (0.0, 0.5, 40),
        files,
        1, 2;
        col_titles = ("\$t' = -0.1\$", "\$t' = -0.2\$"),
        colors_list = (:lajolla, :lajolla),
        shared_clims = false,
        save_svg = true,
        marg = 8.5,
    )
end
