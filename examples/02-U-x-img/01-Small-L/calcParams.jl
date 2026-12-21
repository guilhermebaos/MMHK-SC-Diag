## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag

# Calculation Pipeline
includet("./../calcLogic.jl")

using .calcLogic


## --- PARAMETERS ---

# System Parameters
nMMHK = 2
clusterNum = 1
d = 2
L = 64
T = 0.0
tprime = 0.0
g = 0.8
scsym = "d"

delta_conv = 2e-3

# Sweep Parameters
nn = range(0.5, 1.0, 8)
uu = range(0.0, 10.0, 8)


## --- COMPUTE ---

# List of parameters
pp = [systemParameters(physicalParameters(nMMHK, clusterNum, mu, U, d, tprime, L, T), bcsParameters(g, scsym)) for mu in nn for U in uu]

# Number of parameter sets per job: here one job runs all of them
# (see `calcPipeline` for how to split a sweep into several jobs)
runGroups = length(pp)

# Run the pipeline
@time default_calc(;
    mode="local",

    # Directory
    job_dir = @__DIR__,

    # Task Partitioning
    runGroups = runGroups,
    pp = pp,

    # Convergence
    delta_conv = delta_conv,

    # Plotting
    legend = :topleft,
)
