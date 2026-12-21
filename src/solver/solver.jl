# Use a mutable struct to update observables quickly inside the loops
mutable struct observablesNum
    n::Float64
    Ktot::Float64
    rhoEF::Float64
    spinFM::Float64
    spinAFM::Float64
    grand::Float64
    deltaAbs::Float64
end
observablesNum() = observablesNum(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

# Convert to a dictionary for outputing
function obsNumDict(obs::observablesNum)
    return Dict{String, Float64}(
        "n"        => obs.n,
        "Ktot"     => obs.Ktot,
        "rhoEF"    => obs.rhoEF,
        "spinFM"   => obs.spinFM,
        "spinAFM"  => obs.spinAFM,
        "grand"    => obs.grand,
        "deltaAbs" => obs.deltaAbs
    )
end


# Wrap coordinates of the full Brillouin zone into (-π, π]
function wrapBZ(kvalue::Real; ktol=1e-12)
    wrapped = mod(kvalue + pi, 2pi) - pi

    if isapprox(wrapped, -pi; atol=ktol)
        return pi
    elseif isapprox(wrapped, 0.0; atol=ktol)
        return 0.0
    end

    return Float64(wrapped)
end


# Identify if a given k-point is pseudogap-relevant
function isPseudogapKpoint(k, d::Int, ktol::Float64=1e-12)

    # In 2D we consider the line of points (0, 0) -> (π, 0) -> (π, π)
    if d == 2

        # Check if the kx and ky coordinates are in the line
        kx, ky = k
        lower_path = ((kx >= -ktol && kx <= (pi + ktol)) && isapprox(ky, 0.0, atol=ktol)) ||
                     (isapprox(kx, pi, atol=ktol) && (ky >= -ktol && ky <= (pi + ktol)))

        upper_path = ((ky >= -ktol && ky <= (pi + ktol)) && isapprox(kx, 0.0, atol=ktol)) ||
                     (isapprox(ky, pi, atol=ktol) && (kx >= -ktol && kx <= (pi + ktol)))
        
        return lower_path || upper_path
    
    # In 1D there is no pseudogap, so this filter lets every k-point through
    elseif d == 1
        return true

    else
        return false
    end
end


function getkpoints(physParams::physicalParameters, bcs::Bool; kwargs...)

    # Extract kwargs
    rotsym = get(kwargs, :rotsym, true)::Bool
    axialsym = get(kwargs, :axialsym, true)::Bool

    ktol = get(kwargs, :kpoints_ktol, 1e-12)::Float64
    kpoints_compute_all = get(kwargs, :kpoints_compute_all, true)::Bool

    # Unpack data
    d = physParams.d
    nMMHK = physParams.nMMHK
    clusterNum = physParams.clusterNum

    # Get the k-points
    kk = kpoints(physParams, bcs; kwargs...)

    # Take into account lattice symmetry

    # Check if symmetry is actually broken
    if rotsym

        # In 2D, only square clusters have C4 symmetry
        # In practice, most values are the same even if we enforce C4
        # Only the spinAFM is different (because stripe AFM is different from true AFM)
        if d == 2 && nMMHK == 2 && clusterNum == 2
            rotsym = false
        end
        
    end

    if axialsym

        if !rotsym
            axialsym = false
        end

        if d == 2 && nMMHK == 2 && clusterNum == 2
            axialsym = false
        end
        
    end

    # Apply C2 symmetry in 1D (without BCS)
    if rotsym && !bcs && (d == 1)

        # Compute edge of rBZ
        kmax = pi / nMMHK

        # Filter only the kx >= 0.0
        kk = [(k[1], k[2] * (isapprox(k[1][1], 0.0; atol=ktol) || isapprox(k[1][1], kmax; atol=ktol) ? 1.0 : 2.0)) for k in kk if (k[1][1] >= -ktol)]
    end


    # Apply C4 symmetry (even with BCS)
    if rotsym && d == 2

        # Square cluster (nMMHK along each direction)
        SQRTnMMHK = isqrt(nMMHK)

        kk = [
            begin

                # Get k-vector
                kx, ky = k[1]

                # Upper boundaries of the rBZ along kx and ky for each cluster geometry
                if nMMHK == 2 && clusterNum == 1
                    kmax_x = pi
                    kmax_y = pi - kx
                elseif nMMHK == 2 && clusterNum == 2
                    kmax_x = pi / 2
                    kmax_y = pi
                else
                    kmax_x = pi / SQRTnMMHK
                    kmax_y = pi / SQRTnMMHK
                end

                # Fold along kx only if there is no BCS
                wx = bcs ? 1.0 : ((isapprox(kx, 0.0; atol=ktol) || isapprox(kx, kmax_x; atol=ktol)) ? 1.0 : 2.0)
                
                # Always fold along ky
                wy = (isapprox(ky, 0.0; atol=ktol) || isapprox(ky, kmax_y; atol=ktol)) ? 1.0 : 2.0

                (k[1], k[2] * wx * wy)
            end
            for k in kk if ((k[1][1] >= -ktol) && (k[1][2] >= -ktol))
        ]
    end

    # Apply axial symmetry along kx = ky line
    if axialsym && d == 2

        # Build a map for the k-points and their weights
        kk_map = Dict{Tuple{Float64,Float64},Float64}()
        for (k, weight) in kk
            kk_map[(k[1], k[2])] = weight
        end

        # New k-points
        kk_axial = eltype(kk)[]
        for (k, weight) in kk

            # Extract k-point
            kx, ky = k

            # K-point in the valid zone
            if kx <= ky + ktol

                # For points along the line, they weigh the same
                if isapprox(kx, ky, atol=ktol)
                    push!(kk_axial, (k, weight))

                # Otherwise, sum the weight from their swapped partner
                else

                    # Swapped k-points
                    kswap = (ky, kx)

                    # Partner's weight - default to zero for equivalent vectors
                    kswap_weight = get(kk_map, kswap, 0.0)

                    # Save the k-point
                    push!(kk_axial, (k, weight + kswap_weight))
                end
            end
        end

        kk = kk_axial

        # Select only points where kx <= ky
        # and double the weight of points not along the folding line
        # kk = [(k[1], k[2] * (isapprox(k[1][1], k[1][2]; atol=ktol) ? 1.0 : 2.0)) for k in kk if (k[1][1] <= k[1][2] + ktol)]
    end
    
    # Number of physical k-points, taking into account the weighting
    Nk = round(Int, sum(weight for (k, weight) in kk))

    # Number of physical sites in real space (the 2 comes from the ±k)
    Nc = Nk * (bcs ? 2 : 1) * nMMHK

    # Points relevant to the pseudogap calculation
    kk_pseudo = [kpair for kpair in kk if isPseudogapKpoint(kpair[1], d, ktol)]
    if !kpoints_compute_all
        kk = kk_pseudo
    end
    
    # Number of computational k-points
    NkCompute = length(kk)

    # Chunk the k-points for parallelization
    numTh = Threads.nthreads()
    chunk_size = cld(NkCompute, numTh)
    chunks = collect(Iterators.partition(kk, chunk_size))

    return NkCompute, Nk, Nc, chunks, length(kk_pseudo)
end


function startFock(physParams::physicalParameters, bcs::Bool, scsym::String)

    # Get the number of modes
    modes = (bcs ? 4 : 2) * physParams.nMMHK

    # Initialize the spaces
    fspace = startSubs(modes, bcs)

    # Prepare the operators
    for sub in fspace
        buildOpsSubs!(sub, physParams, bcs, scsym)
    end

    # Build a lookup table for the subspaces
    lookSpace = Dict{quantumNumbers, Subspace}(sub.quantumNum => sub for sub in fspace)

    # Cumulative dimensions of the Fock spaces (used by 1D flattened vectors like bbexp)
    cumdim = Dict{quantumNumbers, Int64}()
    prevNums = fspace[1].quantumNum
    cumdim[prevNums] = 0
    for index in 2:length(fspace)
        sub = fspace[index]
        cumdim[sub.quantumNum] = cumdim[prevNums] + lookSpace[prevNums].dimension
        prevNums = sub.quantumNum
    end

    return fspace, lookSpace, cumdim
end


function omegaRange(physParams::physicalParameters; kwargs...)

    # Extract kwargs
    omega_num = get(kwargs, :omega_num, 1)::Int
    omega_min = get(kwargs, :omega_min, 0.0)::Float64
    omega_max = get(kwargs, :omega_max, 0.0)::Float64

    # Unpack data
    d = physParams.d
    T = physParams.T
    U = physParams.U

    # Array for the values of omega
    oo = zeros(omega_num)
    if omega_num > 1

        # Extrema of the dispersion
        if omega_min == omega_max
            omega_min = -2 * d - T - U/2 - 0.5
            omega_max = -omega_min
        end

        # Make the range
        oo .= collect(range(omega_min, omega_max, length=omega_num))
    end

    return oo
end


# Build and diagonalize the Hamiltonian
function diagonalize!(sub::Subspace, physParams::physicalParameters, bcs::Bool, k, d, hamLocal::Matrix{ComplexF64}; kwargs...)
    
    # Extract kwargs
    scsym = get(kwargs, :scsym, "s")::String
    delta_start = get(kwargs, :delta_start, 0.1)::Float64

    # Debugging: Check if the scalar order parameter became NaN/Inf
    if !isfinite(delta_start)
        @warn "delta_start is NaN/Inf -> it is $(delta_start)! Passed into diagonalize! for k=$k"
    end

    # Unpack data
    nMMHK = physParams.nMMHK
    
    # Number of modes
    modes = (bcs ? 4 : 2) * nMMHK

    # Build the Hamiltonian for this k (this does reset the Hamiltonian to all zeros first)
    buildHamTB!(sub, nMMHK, bcs, k, d, physParams.clusterNum; tprime=physParams.tprime, kwargs...)

    # Build the dense matrix (use copy! to prevent memory allocation)
    copyto!(hamLocal, sub.complexOps["hamTB"])

    add_sparse!(hamLocal, sub.ops["hamMUandHK"])
    if bcs
        if scsym != "s"
            buildDelta!(sub, physParams, scsym, modes, k; kwargs...)
        end
        add_sparse!(hamLocal, sub.ops["delta"], conj(delta_start))
        add_sparse_adj!(hamLocal, sub.ops["delta"], delta_start)
    end
    
    # Skip 1D subspaces
    if sub.dimension == 1
        sub.vals[1] = real(hamLocal[1, 1])
        sub.vecs[1, 1] = 1.0 + 0.0im
        return
    end
    
    # Debugging: Final safety check before LAPACK
    if any(!isfinite, hamLocal)
        error("NaN/Inf introduced during the final broadcast addition!")
    end

    # Solve the Hermitian matrix using DivideAndConquer, with QRIteration fallback
    try

        # Try solving with Divide and Conquer
        eigensolved = eigen!(Hermitian(hamLocal); alg=LinearAlgebra.DivideAndConquer())
        if all(isfinite, eigensolved.values) && all(isfinite, eigensolved.vectors)
            sub.vals .= eigensolved.values
            sub.vecs .= eigensolved.vectors
        else
            @warn "The diagonalization worked, but some numbers were not finite! Retrying..."
            throw(LinearAlgebra.LAPACKException(1))
        end

    catch e
        if !(e isa LinearAlgebra.LAPACKException)
            rethrow(e)
        
        # Use QRIteration intstead
        else

            # Rebuild hamLocal since failed eigen! mutated it in-place
            copyto!(hamLocal, sub.complexOps["hamTB"])
            if bcs
                hamLocal .+= sub.ops["hamMUandHK"] .+ conj(delta_start) .* sub.ops["delta"] .+ delta_start .* sub.ops["delta"]'
            else
                hamLocal .+= sub.ops["hamMUandHK"]
            end

            # Solve using QR
            eigensolved = eigen!(Hermitian(hamLocal); alg=LinearAlgebra.QRIteration())
            if !all(isfinite, eigensolved.values) || !all(isfinite, eigensolved.vectors)
                error("LAPACK QRIteration produced NaN/Inf in eigenvalues/eigenvectors at k=$k")
            end
            sub.vals .= eigensolved.values
            sub.vecs .= eigensolved.vectors
        end
    end
end


function boltzmann!(fspace_local, bbexp_local, T::Float64, Tsmall::Float64, TisZero::Bool)

    # Join all the eigenvalues
    index_vals = 1
    for sub in fspace_local
        newIndex = index_vals + sub.dimension - 1
        bbexp_local[index_vals:newIndex] .= sub.vals
        index_vals = newIndex + 1
    end

    # Scaled energies
    mini = minimum(bbexp_local)

    # Boltzmann exponential
    # If T = 0 then: If E = 0 the exponent is 1 and otherwise is zero
    if TisZero
        @. bbexp_local = ifelse(abs(bbexp_local - mini) < Tsmall, 1.0, 0.0)
    else
        @. bbexp_local = exp(-(bbexp_local - mini) / T)
    end
    
    # Partition function
    Z = sum(bbexp_local)

    # Boltzmann exponential -> Boltzmann factor
    bbexp_local ./= Z

    return mini, Z
end


# Compute observables and save them
function computeOutputs!(fspace_local, bbexp_local, cumdim_local, obs::observablesNum, weight, T; kwargs...)

    # Compute!
    obs.n       += thermal_average(fspace_local, "nk_tk_ts", bbexp_local) * weight
    obs.Ktot    += thermal_average(fspace_local, "hamTB", bbexp_local) * weight
    obs.spinFM  += spinSusceptibility(fspace_local, bbexp_local, T, cumdim_local; kwargs..., fm=true) * weight
    obs.spinAFM += spinSusceptibility(fspace_local, bbexp_local, T, cumdim_local; kwargs...) * weight

    return
end


# Solve the MMHK model (without BCS pairing)
function solveNoBCS!(physParams::physicalParameters, TisZero, ch, fspace, lookSpace, cumdim, ckas, bbexp, obs, qq, oo, aa, aa_mem, aa_local_kk, omegaZero, rhoEF, hamWorkspaces; kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    omega_num = get(kwargs, :omega_num, 1)::Int
    kpoints_save_any = get(kwargs, :kpoints_save_any, false)::Bool
    
    # Unpack data
    d = physParams.d
    T = physParams.T
    nMMHK = physParams.nMMHK

    # Set BCS
    bcs = false

    # Solve the Hamiltonian
    for kindex in eachindex(ch)

        # Get the k-point
        k, weight = ch[kindex]

        # Pass the correct hamiltonian workspace to the diagonalize function
        for (i, sub) in enumerate(fspace)
            diagonalize!(sub, physParams, bcs, k, d, hamWorkspaces[i]; kwargs...)
        end

        # Compute Boltzmann exponential
        mini, Z = boltzmann!(fspace, bbexp, T, Tsmall, TisZero)

        # Compute thermal averages
        computeOutputs!(fspace, bbexp, cumdim, obs, weight, T; kwargs...)

        # Compute q-resolved density of states at the Fermi level
            for (qindex, qvec) in enumerate(qq), signk in (0,)
                rhoEFq = spectral_function(fspace, ckas, bbexp, lookSpace, cumdim, omegaZero, rhoEF, [qvec], signk, nMMHK, d, bcs; kwargs...)[1]
                obs.rhoEF += rhoEFq * weight
                
                if kpoints_save_any
                    aa_local_kk[nMMHK * (kindex - 1) + qindex] = rhoEFq
                end
            end
        # Compute grand potential
        obs.grand += (mini - T * log(Z)) * weight

        if omega_num > 1
            aa .+= spectral_function(fspace, ckas, bbexp, lookSpace, cumdim, oo, aa_mem, qq, 0, nMMHK, d, bcs; kwargs...) * weight
        end
    end

    return obs, aa, aa_local_kk
end



# Solve the MMHK+BCS model (without BCS pairing)
function solveYaBCS!(physParams::physicalParameters, bcsParams::bcsParameters, TisZero, ch, fspace, lookSpace, cumdim, ckas, bbexp, obs, qq, oo, aa, aa_mem, aa_local_kk, omegaZero, rhoEF, hamWorkspaces, last_lap; kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    omega_num = get(kwargs, :omega_num, 1)::Int
    kpoints_save_any = get(kwargs, :kpoints_save_any, false)::Bool
    
    # Unpack data
    d = physParams.d
    T = physParams.T
    nMMHK = physParams.nMMHK

    # Set BCS
    bcs = true

    # Solve the Hamiltonian
    for kindex in eachindex(ch)

        # Get the k-point
        k, weight = ch[kindex]

        # Pass the correct hamiltonian workspace to the diagonalize function
        for (i, sub) in enumerate(fspace)
            diagonalize!(sub, physParams, bcs, k, d, hamWorkspaces[i]; kwargs..., scsym=bcsParams.scsym)
        end

        # Compute Boltzmann exponential
        mini, Z = boltzmann!(fspace, bbexp, T, Tsmall, TisZero)
        
        # Compute new value of Delta
        obs.deltaAbs += thermal_average(fspace, "delta", bbexp) * weight
        
        if last_lap

            # Compute grand potential
            obs.grand += (mini - T * log(Z)) * weight

            # Compute thermal averages
            computeOutputs!(fspace, bbexp, cumdim, obs, weight, T; kwargs...)

            # Compute q-resolved density of states at the Fermi level
            for (qindex, qvec) in enumerate(qq), signk in (0, 1)
                rhoEFq = spectral_function(fspace, ckas, bbexp, lookSpace, cumdim, omegaZero, rhoEF, [qvec], signk, nMMHK, d, bcs; kwargs...)[1]
                obs.rhoEF += rhoEFq * weight
                
                if kpoints_save_any
                    aa_local_kk[2*nMMHK * (kindex - 1) + 2 * (qindex - 1) + (signk + 1)] = rhoEFq
                end
            end

            if omega_num > 1
                for signk in (0, 1,)
                    aa .+= spectral_function(fspace, ckas, bbexp, lookSpace, cumdim, oo, aa_mem, qq, signk, nMMHK, d, bcs; kwargs...) * weight
                end
            end
        end
    end

    return obs, aa, aa_local_kk
end


# Based on previous values of delta, residues, and the free energy and its derivative, obtain the next delta
function getDeltaNext(dd_mem::Vector{Float64}, dd_res::Vector{Float64}, iter::Int; kwargs...)
    
    # Extract kwargs
    delta_mixing = get(kwargs, :delta_mixing, 1.0)::Float64
    delta_step_max_rel = get(kwargs, :delta_step_max_rel, 0.95)::Float64
    delta_step_max_abs = get(kwargs, :delta_step_max_abs, 0.01)::Float64

    delta_conv = get(kwargs, :delta_conv, 1e-3)::Float64
    delta_conv_mult = get(kwargs, :delta_conv_mult, 1e-3)::Float64

    delta_method = get(kwargs, :delta_method, "Secant")::String

    # Get the last delta
    delta_last = dd_mem[iter]

    # Get the residue (free energy derivative)
    free_der = dd_res[iter]

    # By default, do the usual self-consistent step
    delta_step = -free_der

    # Do a secant step instead
    if delta_method == "Secant" && (iter > 1)

        # Get the secant
        delta_secant = (dd_res[iter] - dd_res[iter-1]) / (dd_mem[iter] - dd_mem[iter-1])

        # Do a step only if the denominator is not too small (in which case the step may be too big)
        if isfinite(delta_secant) && (abs(delta_secant) >= delta_conv * delta_conv_mult)
            delta_step = -dd_res[iter] / delta_secant
        end
    end

    # If there was some problem, go back to the normal self-consistent step
    if !isfinite(delta_step)
        @warn "Needed to update delta_step from $(delta_step) into $(free_der)"

        delta_step = -free_der
    end

    # Prevent steps which are too large
    delta_step_max_both = max(delta_step_max_rel * abs(delta_last), delta_step_max_abs)
    delta_step_abs = min(abs(delta_step), delta_step_max_both)
    delta_step = delta_step_abs * (delta_step > 0.0 ? 1.0 : -1.0)

    # Take the step
    delta_new = delta_last + delta_step
    delta_next = (1.0 - delta_mixing) * delta_last + delta_mixing * delta_new

    return delta_next
end


function solveMain(sysParams::systemParameters; kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    max_iter = get(kwargs, :max_iter, 100)::Int

    oneshot = get(kwargs, :oneshot, false)::Bool
    forceBCS = get(kwargs, :forceBCS, false)::Bool

    omega_num = get(kwargs, :omega_num, 1)::Int
    ktol = get(kwargs, :kpoints_ktol, 1e-12)::Float64
    kpoints_save_any = get(kwargs, :kpoints_save_any, false)::Bool
    kpoints_save_all = get(kwargs, :kpoints_save_all, false)::Bool

    delta_start = get(kwargs, :delta_start, 0.1)::Float64
    delta_conv = get(kwargs, :delta_conv, 1e-3)::Float64
    delta_zero_mult = get(kwargs, :delta_zero_mult, 1.0)::Float64

    # Unpack data
    physParams = sysParams.physParams
    bcsParams = sysParams.bcsParams

    d = physParams.d
    T = physParams.T
    mu = physParams.mu
    nMMHK = physParams.nMMHK

    # See if our temperature is approximately zero
    TisZero = T < Tsmall ? true : false

    # Save input delta
    delta_start_in = delta_start

    # Use the BCS solver?
    bcs = forceBCS

    # We must use the BCS solver in this case
    if (bcsParams.g > 0.0) && (delta_start > 0.0)
        bcs = true

    # We force the usage of the BCS solver, for testing or for a single step calculation
    elseif forceBCS
        bcs = true
        if (bcsParams.g <= 0.0) || (delta_start <= 0.0)
            max_iter = 1
        end

    # There is no BCS term, hence we only iterate once
    else
        bcs = false
        max_iter = 1
        delta_start = 0.0
    end

    # Force one iteration only
    if oneshot
        max_iter = 1
    end

    # --- SETUP ---

    # Number of modes
    modes = (bcs ? 4 : 2) * nMMHK

    # Get the k-points
    NkCompute, Nk, Nc, chunks, NkComputePseudo = getkpoints(physParams, bcs; kwargs...)

    # Get the mixing momenta, of which there are nMMHK by construction
    qq = mixing(physParams; kwargs...)
    
    # Setup the Fock space
    fspace, lookSpace, cumdim = startFock(physParams, bcs, bcsParams.scsym)
    
    # Setup c operators between subspaces
    ckas = ladderOps(fspace, lookSpace, nMMHK, bcs)

    # Get the values of omega for the spectral function
    oo = omegaRange(physParams; kwargs...)
    aa = zeros(Float64, omega_num)

    # Setup the list with all k-points and their respective spectral function
    NkComputeSave = kpoints_save_any ? (kpoints_save_all ? NkCompute : NkComputePseudo) : 0

    # Save only the values and not weights because this is only used
    # for plotting and for relative calculations (change in spectral function)
    aa_kk_coords = [Vector{Float64}(undef, (bcs ? 2 : 1) * nMMHK * NkComputeSave) for _ in 1:d]
    aa_kk_values = Vector{Float64}(undef, (bcs ? 2 : 1) * nMMHK * NkComputeSave)

    # Setup memory for order parameter, residues, free energy, and its derivative
    dd_mem = Vector{Float64}(undef, max_iter)
    dd_res = Vector{Float64}(undef, max_iter)

    # Allocate workspaces, one per chunk (as a NamedTuple)
    workspaces = map(chunks) do ch

        # Single deepcopy of the Fock space for this chunk
        # This is necessary to ensure that the lookup table `lookSpace` points to `fspace`
        fspace_local = deepcopy(fspace)

        (;
            fspace      = fspace_local,
            lookSpace   = Dict{quantumNumbers, Subspace}(sub.quantumNum => sub for sub in fspace_local),
            cumdim      = deepcopy(cumdim),
            ckas        = deepcopy(ckas),
            bbexp       = Vector{Float64}(undef, 2^modes),
            qq          = deepcopy(qq),
            oo          = deepcopy(oo),
            aa_local    = Vector{Float64}(undef, omega_num),
            aa_memory   = Vector{Float64}(undef, omega_num),
            aa_local_kk = Vector{Float64}(undef, kpoints_save_any ? ((bcs ? 2 : 1) * nMMHK * length(ch)) : 0),
            omegaZero   = [0.0],
            rhoEF       = [0.0],
            hamWorkspaces = [Matrix{ComplexF64}(undef, sub.dimension, sub.dimension) for sub in fspace]
        )
    end
    
    # --- SOLVE ---
    # We work as follows:
    #   1. (Parallel) Solve the Hamiltonian at each k-point
    #   2. (Parallel) Compute the ground state energy for each k-point, for more stable thermal averages
    #   3. (Parallel) Compute expectation values for all observables at each k-point
    #   4. (Sync) Sum the results.


    # This holds the final outputs
    outputNums = obsNumDict(observablesNum())

    # Iteration-local constants
    delta_eps = delta_conv + 1
    delta_loop = 0.0

    # Main loop
    iter = 0
    last_lap = false
    while !last_lap

        # Update counter
        iter += 1

        # Save absolute value
        dd_mem[iter] = delta_start

        # Reset iteration-local constants
        delta_loop = 0.0

        # Signal that this is the last lap
        if iter == max_iter
            last_lap = true
        end

        # Error in a single step is below specified parameter
        if (delta_eps < delta_conv)
            last_lap = true
        end

        # Delta is too small during a self-consistent loop, meaning it should be considered as zero!
        if bcs && !forceBCS && !oneshot && (delta_start < delta_conv * delta_zero_mult)
            delta_start = 0.0

            # We run the code without the BCS term
            sysParamsNoBCS = @set sysParams.bcsParams.g = 0
            return solveMain(sysParamsNoBCS; kwargs..., forceBCS=false)
        end

        # [PAR] Start paralelization
        tasks = map(enumerate(chunks)) do (i, ch)
            Threads.@spawn begin

                # Grab the workspace for this chunk
                ws = workspaces[i]

                # Reset observables for this iteration
                obs_local = observablesNum()
                ws.aa_local .= 0.0

                # Solve the Hamiltonian
                if bcs
                    solveYaBCS!(physParams, bcsParams, TisZero, ch, ws.fspace, ws.lookSpace, ws.cumdim, ws.ckas, 
                                ws.bbexp, obs_local, ws.qq, ws.oo, ws.aa_local, ws.aa_memory, ws.aa_local_kk, 
                                ws.omegaZero, ws.rhoEF, ws.hamWorkspaces, last_lap; kwargs..., delta_start=delta_start)
                else

                    # One-shot solver
                    solveNoBCS!(physParams, TisZero, ch, ws.fspace, ws.lookSpace, ws.cumdim, ws.ckas, 
                                ws.bbexp, obs_local, ws.qq, ws.oo, ws.aa_local, ws.aa_memory, ws.aa_local_kk, 
                                ws.omegaZero, ws.rhoEF, ws.hamWorkspaces; kwargs...)
                end

                # Return local results back to main thread
                return obs_local, ws.aa_local, ws.aa_local_kk, ch
            end
        end
    
        # [SYNC] Fetch results from all threads
        results = fetch.(tasks)
        
        
        # Add only the values needed for self-consistent loop
        aa_index = 1
        for (obs_local, aa_local, aa_kk, ch) in results

            # Values needed for self-consistent loop
            delta_loop += bcs ? obs_local.deltaAbs : 0.0
            
            # Add all values
            if last_lap

                # General values
                obs_local_dict = obsNumDict(obs_local)
                for name in keys(outputNums)
                    outputNums[name] += obs_local_dict[name]
                end

                # Total spectral function
                aa .+= aa_local

                # Momentum-resolved spectral function at ω = 0
                if kpoints_save_any
                    for local_index in eachindex(ch)

                        # Get the k-point
                        k, weight = ch[local_index]

                        # Save the k-point and its q-resolved unforling
                        # if the rBZ k-point is relevant for pseudogap detection
                        if !kpoints_save_all && !isPseudogapKpoint(k, d, ktol)
                            continue
                        end

                        # Save the k-points
                        for (qindex, qvec) in enumerate(qq), signk in (bcs ? (0, 1,) : (0,))

                            # Index for saving
                            for dim in 1:d
                                aa_kk_coords[dim][aa_index] = wrapBZ((signk == 0 ? 1 : -1) * k[dim] + qvec[dim])
                            end

                            # Save the spectral function
                            aa_kk_values[aa_index] = aa_kk[(bcs ? 2 : 1)*nMMHK * (local_index - 1) + (bcs ? 2 : 1) * (qindex - 1) + (signk + 1)]
                            aa_index += 1
                        end
                    end
                end
            end
        end

        # Update delta for next iteration
        if bcs

            # Normalize
            delta_loop *= -(bcsParams.g / Nc)

            # Compute residue
            delta_res = delta_loop - delta_start

            # Save residue
            dd_res[iter] = -delta_res

            if !last_lap

                # Get the new delta
                delta_next = getDeltaNext(dd_mem, dd_res, iter; kwargs...)

                # Compute error
                delta_eps = abs(delta_start - delta_next)

                # Update
                delta_start = delta_next
                
            end
        end
    end

    # Did the self-consistent loop for Δ reach the tolerance delta_conv?
    # Runs with a single step (no BCS term, oneshot, or a forced single step) have nothing to converge.
    deltaConverged = (max_iter == 1) || (delta_eps < delta_conv)
    if !deltaConverged
        @warn "Δ did not converge in max_iter = $max_iter iterations: the last step was $delta_eps, above delta_conv = $delta_conv. The returned Δ = $delta_start may be wrong."
    end

    # NORMALIZE by the number of unit cells
    for name in keys(outputNums)
        outputNums[name] /= Nc
    end
    aa ./= Nc

    # Normalization for spin susceptibility
    outputNums["spinFM"] /= 4
    outputNums["spinAFM"] /= 4

    # Fill the remaining outputs
    outputNums["NkCompute"] = Float64(NkCompute)
    outputNums["NkSaved"] = Float64(length(aa_kk_values))
    outputNums["Nk"] = Float64(Nk)
    outputNums["Nc"] = Float64(Nc)

    outputNums["T"] = T
    outputNums["beta"] = TisZero ? 1/Tsmall : 1/T

    outputNums["x"] = 1 - outputNums["n"]
    if bcsParams.g > 0.0
        outputNums["grand"] += abs2(delta_start) / bcsParams.g
    end
    outputNums["free"] = outputNums["grand"] + mu * outputNums["n"]

    outputNums["deltaAbsIn"] = delta_start_in
    outputNums["deltaAbs"] = delta_start
    # Residual of the gap equation at the returned Δ (computed in the last iteration)
    outputNums["deltaRes"] = bcs ? dd_res[iter] : 0.0
    outputNums["deltaIter"] = iter
    outputNums["deltaConverged"] = deltaConverged ? 1.0 : 0.0

    outputNums["-spinFM"] = -1.0 * outputNums["spinFM"]
    outputNums["-spinAFM"] = -1.0 * outputNums["spinAFM"]

    # Fill the spectral function outputs
    outputVecs = Dict{String, Vector{Float64}}(
        "oo" => oo,
        "aa" => aa,
    )

    # Save the k-points used
    if kpoints_save_any
        outputVecs["aaValues"] = aa_kk_values
        for i in 1:d
            outputVecs["k$i"] = aa_kk_coords[i]
        end
    end

    return outputNums, outputVecs
end
