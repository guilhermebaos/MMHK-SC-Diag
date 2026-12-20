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
U = 8.0
mu = 1.0 # Mu is acting as nTarget!
d = 2
tprime = 0.0
g = 0.0
scsym = "s"

# Sweep Parameters
ll = [128, 512]
tt = 1 ./ range(1, 4000, 40)


## --- COMPUTE ---

# List of parameters
pp = [systemParameters(physicalParameters(nMMHK, clusterNum, mu, U, d, tprime, L, T), bcsParameters(g, scsym)) for T in tt for L in ll]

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

    # Plotting
    legend = :topleft,
    titlefontsize = 8.0,
)
