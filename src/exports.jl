## --- IO ---

# include("io/write-agg-read.jl")
export saveDict, saveDict!
export saveSolver, aggSolver, readSolver, joinAgg

# include("io/pipeline.jl")
export calcPipeline


## --- MATH ---

# include("math/bissect.jl")
export bissect

# include("math/mymath.jl")
export lorentzian, linearInterpolation
export totalMemory, dimSubspace
export add_sparse!, add_sparse_adj!


## --- MODELS ---

# include("models/hatsugai-kohmoto.jl")
export tanhOverX, stableFermi
export occupationHK, getOccupationsHK, crossTerms
export dosHKdiscrete, nHKdiscrete, nfillingHK, muHKdiscrete, KtotHKdiscrete, grandHKdiscrete
export spinFMsusHKdiscrete, spinQsusHKdiscrete
export exactTc

# include("models/tight-binding.jl")
export dosDiscrete, idosDiscrete, nDiscrete, muDiscrete, KtotDiscrete
export gapDiscrete, TcDiscrete


## --- PLOTTING ---

# include("plotting/plotting.jl")
export plotImg, plotLine, plotMultiLine, plotMultiLineTwo
export plotSpectral1D, plotSpectral2D

export titleGenerate, titleReplacer, linearInterpolationXX, extractImgData


## --- SOLVER ---

# include("solver/compute.jl")
export computeMu, computeDelta

# include("solver/hilbert.jl")
export fock, fock!, npos, rpos
export quantumNumbers, Subspace
export startSubs, buildOpsSubs!
export buildDelta!
export diagnosticSubs

# include("solver/hoppings.jl")
export buildHamTB!

# include("solver/kpoints.jl")
export kpoints, kpoints1D, kpoints2D
export mixing, mixing1D, mixing2D
export getChunks, getL, getNc

# include("solver/observables.jl")
export thermal_average
export ladderOps
export spectral_function, spinSusceptibility

# include("solver/parameters.jl")
export physicalParameters, bcsParameters
export systemParameters, systemParametersDict
export defBcsParams

# include("solver/solver.jl")
export wrapBZ, getkpoints
export solveNoBCS, solveMain
