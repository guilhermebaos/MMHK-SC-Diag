## --- DESCRIPTION ---
# In this file we build the k-points of the reduced Brillouin zone.


## ----- K-POINTS -----
"""
Generate the correct k-points for the model.
"""
function kpoints(physParams::physicalParameters, bcs::Bool; kwargs...)
    
    # Extract kwargs
    clusterNum = get(kwargs, :clusterNum, physParams.clusterNum)::Int64
    
    # Unpack data
    d = physParams.d
    L = physParams.L
    nMMHK = physParams.nMMHK

    # Choose the correct function to call
    if d == 1
        return kpoints1D(nMMHK, L, bcs)
    elseif d == 2
        return kpoints2D(nMMHK, L, bcs; clusterNum)
    end
end


function kpoints(nMMHK::Int, L::Int, d::Int, bcs::Bool; clusterNum::Int64=1)

    # Choose the correct function to call
    if d == 1
        return kpoints1D(nMMHK, L, bcs)
    elseif d == 2
        return kpoints2D(nMMHK, L, bcs; clusterNum)
    end
end


"""
Generate the k-points of the folded FBZ in 1D, with the additional folding of ±k from superconductivity.
"""
function kpoints1D(nMMHK::Int, L::Int, bcs::Bool)

    # We have Lk = L/(2 * nMMHK) k-points in the interval (0, pi/(nMMHK))
    Lk = floor(Int, L / (2 * nMMHK))

    # Build the k-points (obtained by changing [0, Lk] into [0, 1] and multiplying by pi / nMMHK)    
    return [((kx / Lk * pi / nMMHK,), bcs ? ((kx == 0 || kx == Lk) ? 0.5 : 1.0) : 1.0) for kx in (bcs ? 0 : -Lk+1):Lk]

    # MMHK+BCS: The interior points represent 2 k-points because of the ±k folding
    # MMHK: All k-points have the same weight
end


"""
Generate the k-points of the folded FBZ in 2D, with the additional folding of ±k from superconductivity.
"""
function kpoints2D(nMMHK::Int, L::Int, bcs::Bool; clusterNum::Int64=1)

    # Two-site clusters are computed explicitly
    if nMMHK == 2

        # This is the √2x√2 cluster
        if clusterNum == 1

            # We have Lk k-points along kx
            Lk = floor(Int, L / 2)

            # Consider only points below the kx + ky = π line
            kk = [((kx / Lk * pi, ky / Lk * pi), bcs ? ((kx == 0 || kx == Lk) ? 0.5 : 1.0) : 1.0) for kx in (bcs ? 0 : -Lk+1):Lk for ky in -(Lk - abs(kx))+1:(Lk - abs(kx))]
        
            # This makes an hourglass rBZ instead of a diamond rBZ, but they are equivalent!
            # That said, we would need to change how we apply C4 symmetry if we use these k-points.
            # kk = [((kx / Lk * pi, ky / Lk * pi), bcs ? ((kx == 0 || kx == Lk) ? 0.5 : 1.0) : 1.0) for kx in (bcs ? 0 : -Lk+1):Lk for ky in -abs(kx)+1:abs(kx)]
        
        # This is the 2x1 cluster
        elseif clusterNum == 2
            # We double the basis vector along x and use the same vector along y
            Lkx = floor(Int, L / (2 * nMMHK))
            Lky = Lkx * nMMHK
            
            kk = [((kx / Lkx * pi / nMMHK, ky / Lky * pi), bcs ? ((kx == 0 || kx == Lkx) ? 0.5 : 1.0) : 1.0) for kx in (bcs ? 0 : -Lkx+1):Lkx for ky in -Lky+1:Lky]
        end
    
    # General square clusters
    else
        # We have Lk = L/(2 * SQRTnMMHK) k-points in the interval (0, pi/SQRTnMMHK)
        SQRTnMMHK = isqrt(nMMHK)
        Lk = floor(Int, L / (2 * SQRTnMMHK))

        # Build the k-points (similar to 1D along x)
        # The only difference is that the ±k only affects the kx direction
        kk = [((kx / Lk * pi / SQRTnMMHK, ky / Lk * pi / SQRTnMMHK), bcs ? ((kx == 0 || kx == Lk) ? 0.5 : 1.0) : 1.0) for kx in (bcs ? 0 : -Lk+1):Lk for ky in -Lk+1:Lk]
    end
    
    return kk
end


## ----- Mixing momenta -----
"""
Generate the correct mixing momenta for the model.
"""
function mixing(physParams::physicalParameters; kwargs...)

    # Extract kwargs
    clusterNum = get(kwargs, :clusterNum, physParams.clusterNum)::Int64
    
    # Unpack data
    d = physParams.d
    nMMHK = physParams.nMMHK

    # Choose the correct function to call
    if d == 1
        return mixing1D(nMMHK)
    elseif d == 2
        return mixing2D(nMMHK; clusterNum)
    end
end


function mixing1D(nMMHK::Int)

    # There are nMMHK mixing momenta
    qq = collect(0:nMMHK - 1)
    qq *= 2π / nMMHK

    # Convert to a tuple for outputing
    return ((q,) for q in qq)
end


function mixing2D(nMMHK::Int; clusterNum::Int64=1)

    if nMMHK == 2
        if clusterNum == 1
            return ((0.0, 0.0), (pi, pi))
        elseif clusterNum == 2
            return ((0.0, 0.0), (pi, 0.0))
        end
    else
        SQRTnMMHK = isqrt(nMMHK)
        qq = collect(0:SQRTnMMHK - 1)
        qq *= 2π / SQRTnMMHK
        return ((qx, qy) for qx in qq for qy in qq)
    end
end




## --- HELPERS ---
"""
Given the k-points and a certain number of threads, get the corresponding chunks.
"""
function getChunks(nMMHK::Int, L::Int, d::Int, numTh::Int, bcs::Bool)

    # Get the k-points
    kk = kpoints(nMMHK, L, d, bcs)

    # Get the chunk size
    NkCompute = length(kk)
    chunk_size = cld(NkCompute, numTh)

    return chunk_size
end


"""
Get the value of `L` which gives `kTarget` k-points per thread
"""
function getL(nMMHK::Int, d::Int, numTh::Int, kTarget::Int, maxiL::Int, bcs::Bool)
    for testL in 1:maxiL
        # Get chunk_size for this L
        chunk_size = getChunks(nMMHK, testL, d, numTh, bcs)

        # If it is above target, then previous L was the desired one
        if chunk_size > kTarget
            return testL - 1
        end
    end

    return -1
end


"""
Get the number of actual unic cells used by the model given a certain L.
"""
function getNc(nMMHK::Int, d::Int, L::Int, bcs::Bool)
    # Get the k-points
    kk = kpoints(nMMHK, L, d, bcs)

    # Compute actual number of k-points, taking into account the weighting
    Nk = floor(Int, sum(weight for (k, weight) in kk))

    # Compute actual number of sites in real space (the 2 comes from the ±k)
    Nc = Nk * (bcs ? 2 : 1) * nMMHK

    return Nc
end
