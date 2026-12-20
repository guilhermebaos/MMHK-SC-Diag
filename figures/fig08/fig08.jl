## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag

using Plots
using Plots.Measures


# Aggregated file
outname = "out-agg-n2.hdf5"
outpath = joinpath(@__DIR__, outname)

# Common parameters
xxlabel = ("beta", "out", "\$\\beta\$")
ddlabel = [("U", "in", "\$U\$")]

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
    title_svg="n2-FM-",
    title_empty=true,
    label_empty=true,
    log_x=true,
    log_y=true,
    marg=8.0,
)

plotMultiLine(
    xxlabel,
    ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi)\$"),
    "",
    ddlabel,
    "AFM Spin Susceptibility",
    outpath;
    save_svg=true,
    title_svg="n2-AFM-",
    title_empty=true,
    log_x=true,
    log_y=true,
    marg=8.0,
)


# Aggregated file
outname = "out-agg-n4.hdf5"
outpath = joinpath(@__DIR__, outname)

plotMultiLine(
    xxlabel,
    ("-spinFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\mathbf{0})\$"),
    "",
    ddlabel,
    "FM Spin Susceptibility",
    outpath;
    save_svg=true,
    title_svg="n4-FM-",
    title_empty=true,
    label_empty=true,
    log_x=true,
    marg=8.0,
)

plotMultiLine(
    xxlabel,
    ("-spinAFM", "out", "\$\\chi_s^{\\mathrm{iso}}(\\pi)\$"),
    "",
    ddlabel,
    "AFM Spin Susceptibility",
    outpath;
    save_svg=true,
    title_svg="n4-AFM-",
    title_empty=true,
    log_x=true,
    marg=8.0,
)