## --- DESCRIPTION ---
# In this file we define the structs which hold the parameters of our model.


## --- PARAMETER STRUCTS ---
struct physicalParameters
    # Momentum-Mixing
    nMMHK::Int
    clusterNum::Int
    
    # Hamiltonian Paramters
    mu::Float64
    U::Float64

    # Hopping Parameters
    d::Int64
    tprime::Float64

    # System Paramters
    L::Int64
    T::Float64
end


struct bcsParameters
    # BCS Coupling
    g::Float64

    # SC Symmetry
    scsym::String
end


struct systemParameters
    # MMHK Parameters
    physParams::physicalParameters

    # BCS Parameters
    bcsParams::bcsParameters
end

# Convert to a dictionary for outputing
function systemParametersDict(sysParams::systemParameters)
    return Dict(
        "nMMHK" => sysParams.physParams.nMMHK,
        "clusterNum" => sysParams.physParams.clusterNum,
        "mu" => sysParams.physParams.mu,
        "U" => sysParams.physParams.U,
        "d" => sysParams.physParams.d,
        "tprime" => sysParams.physParams.tprime,
        "L" => sysParams.physParams.L,
        "T" => sysParams.physParams.T,
        "g" => sysParams.bcsParams.g,
        "scsym" => sysParams.bcsParams.scsym,
    )
end


## --- DEFAULTS ---
function defBcsParams(; g::Real=0.0, scsym::String="s")
    return bcsParameters(Float64(g), scsym)
end
