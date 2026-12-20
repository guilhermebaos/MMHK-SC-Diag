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

# SLURM Configs
job_name = "01-01"
slurm_jobs = 1

# Job partitioning
runGroups = div(length(pp), slurm_jobs)

# Make sure all parameters are executed
if length(pp) != runGroups * slurm_jobs
    @warn("Number of parameters: $(length(pp)) | Number of jobs: $(runGroups * slurm_jobs)")
end

# Run the pipeline
@time default_calc(;
    mode="plot",

    # Directory & Naming
    project_name = basename(@__DIR__),
    job_name = job_name,
    job_dir = @__DIR__,
    
    # SLURM Configuration
    slurm_jobs = slurm_jobs,
    
    # Task Partitioning
    runGroups = runGroups,
    pp = pp,

    # Plotting
    legend = :topleft,
    titlefontsize = 8.0,
)
