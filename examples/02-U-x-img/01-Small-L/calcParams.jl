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

# SLURM Configs
job_name = "02-01"
slurm_jobs = 1

# Job partitioning
runGroups = div(length(pp), slurm_jobs)

# Make sure all parameters are executed
if length(pp) != runGroups * slurm_jobs
    @warn("Number of parameters: $(length(pp)) | Number of jobs: $(runGroups * slurm_jobs)")
end

# Run the pipeline
@time default_calc(;
    mode="local",

    # Directory & Naming
    project_name = basename(@__DIR__),
    job_name = job_name,
    job_dir = @__DIR__,
    
    # SLURM Configuration
    slurm_jobs = slurm_jobs,
    
    # Task Partitioning
    runGroups = runGroups,
    pp = pp,

    # Convergence
    delta_conv = delta_conv,

    # Plotting
    legend = :topleft,
)
