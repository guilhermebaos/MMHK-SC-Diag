include("solver/parameters.jl") # Import this first because of the struct definitions


## --- IO ---
include("io/write-agg-read.jl")
include("io/pipeline.jl")


## --- MATH ---
include("math/bissect.jl")
include("math/mymath.jl")


## --- MODELS ---
include("models/hatsugai-kohmoto.jl")
include("models/tight-binding.jl")


## --- PLOTTING ---
include("plotting/plotting.jl")


## --- SOLVER --- 
include("solver/compute.jl")
include("solver/hilbert.jl")
include("solver/hoppings.jl")
include("solver/kpoints.jl")
include("solver/observables.jl")
include("solver/solver.jl")



## --- SETUP ---
using Plots

default(
    guidefontsize = 18,
    legendfontsize = 15,
    tickfontsize = 15,
    titlefontsize = 10
)
