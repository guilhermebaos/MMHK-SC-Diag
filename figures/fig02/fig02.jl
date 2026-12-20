## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag

using Plots
using Plots.Measures


# Aggregated file
outname = "out-agg.hdf5"
outpath = joinpath(@__DIR__, outname)

# Common parameters
xxlabel = ("beta", "out", "\$\\beta\$")
ddlabel = [("nMMHK", "in", "\$n\$")]

# Set fonts
default(
    guidefontsize = 21,             # Axis labels (xlabel, ylabel)
    tickfontsize = 14,              # Axis tick numbers
    legendfontsize = 14,
    linewidth = 2,
)


pltIn, titleIn = plotMultiLine(
    xxlabel,
    ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi)\$"),
    "",
    ddlabel,
    "AFM Spin Susceptibility",
    outpath;
    title_svg="02-log-v2-",
    title_empty=true,
    label_empty=true,
    log_x=true,
    ylims=(-0.2, 5.2),
    marg=8.0,
    legend = :topleft,
    titlefontsize = 8.0
)


plt1, title1 = plotMultiLine(
    xxlabel,
    ("-spinFM", "out", "\$\\chi_s^{\\mathrm{iso}}(0, 0)\$"),
    "",
    ddlabel,
    "FM Spin Susceptibility",
    outpath;
    title_svg="01-log2-",
    title_empty=true,
    label_empty=true,
    log_x=true,
    log_y=true,
    marg=8.0,
    legend = :topleft,
    titlefontsize = 8.0
)

plt2, title2 = plotMultiLine(
    xxlabel,
    ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi, \\pi)\$"),
    "",
    ddlabel,
    "AFM Spin Susceptibility",
    outpath;
    title_svg="02-log2-",
    title_empty=true,
    log_x=true,
    log_y=true,
    marg=8.0,
    legend = :topleft,
    titlefontsize = 8.0
)


plt = plot(
    plt1, plt2,
    layout = (2, 1),
    size = (1000, 900),
    top_margin = 0.0 * mm,
    bottom_margin = 0.0 * mm,
    right_margin = 0.0 * mm,
    left_margin = 2.0 * mm,
    inset = (2, bbox(0.05, 0.18, 0.35, 0.35, :bottom, :right))
)

for s in pltIn.series_list
    plot!(
        plt,
        s[:x], s[:y];
        subplot = 3,
        label = "",
        color = s[:linecolor],
        linestyle = s[:linestyle],
        linewidth = s[:linewidth]
    )
end

plot!(
    plt[3],
    xscale = pltIn[1][:xaxis][:scale],
    ylims = (-0.2, 5.2)
)

savefig(plt, joinpath(@__DIR__, "fig-02" * ".svg"))