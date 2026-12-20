## ----- OBSERVABLES -----
"""
Compute the thermal average of an operator `opcode`.

# Arguments
- `fspace::Array{Subspace}`: The list with the subspaces.
- `opcode`: String that indicates which operator we are averaging.
- `bbexp`: Boltzmann exponential in the form exp(-βε) / Z.
"""
function thermal_average(fspace, opcode::String, bbexp::Vector{Float64})

    # Compute average via a trace
    result = 0.
    vecnum = 1
    for sub in fspace
        
        # Choose operator for this subspace
        op = opcode == "hamTB" ? sub.complexOps[opcode] : sub.ops[opcode]

        # Average = < n | O | n > = O(i, j) n*(i) n(j)
        # Then we multiply it by the weight exp(-En / T)
        # Finally we take the trace by summing over all eigenstates n
        for n in 1:sub.dimension 
            # Do the average
            # Only keep the real part to prevent type instability
            # Valid because expectation values of observables are real
            staten = @view sub.vecs[:, n]
            average = real(dot(staten, op, staten))

            result += average * bbexp[vecnum]
            vecnum += 1
        end
    end

    return result
end


## ----- LADDER OPERATORS -----
function getbraQ(ketQ::quantumNumbers, signk::Int, sigma::Int, bcs::Bool)

    # Unpack ket space
    ketSpin = ketQ.spin
    ketNum = ketQ.number

    # Get the spin of the braSpace
    braSpin = ketSpin + ((sigma == 0) ? -1 : 1)

    # Get the number of the braSpace
    if bcs

        # If we delete a +k electron, the quantum number decreases by 1
        # Otherwise it increases by 1
        braNum = ketNum + ((signk == 0) ? -1 : 1)

    else

        # We are just deleting a particle
        braNum = ketNum - 1
    end
    braQ = quantumNumbers(braSpin, braNum)

    return braQ
end


"""
Compute the ladder operators between all subspaces.

# Arguments
- `fspace::Array{Subspace}`: The list with the subspaces.
- `nMMHK::Int64`: Parameter nMMHK for the problem.
"""
function ladderOps(fspace, lookSpace::Dict{quantumNumbers, Subspace}, nMMHK::Int64, bcs::Bool)

    # Number of modes
    modes = nMMHK * (bcs ? 4 : 2)

    # Where we store the operators (described below inside the loop)
    ckas = Dict{Tuple, SparseMatrixCSC{ComplexF64, Int64}}()

    # Compute the c_{kas} operators using the fact that we know into which spin subspace each state is sent
    # Compute for < braSpace | c_{kas} | ketSpace >
    for ketSpace in fspace
        ketQ = ketSpace.quantumNum
        
        # Chose ±k, α, σ
        for signk in (bcs ? (0, 1) : (0,)), alpha in 1:nMMHK, sigma in 0:1
            # To create an operator we write its rows, cols and values
            cc = Vector{Int64}()
            rr = Vector{Int64}()

            # We need this to be complex later
            # Therefore we allocate the memory and do the conversions now
            vv = Vector{ComplexF64}()

            # Position of the electron we are annihilating
            pos_kas = npos(signk, alpha, sigma, nMMHK)

            # Get the quantum numbers of the braSpace
            braQ = getbraQ(ketQ, signk, sigma, bcs)

            if !haskey(lookSpace, braQ)
                continue
            end
            braSpace = lookSpace[braQ]

            # Build the operators
            st_list = fock(0, modes)
            for st in ketSpace.states

                # Position of the state
                ket = ketSpace.lookup[st]

                # Binary decomposition, by mutating st_list
                fock!(st, modes, st_list)

                # Check that this state does have an electron at the desired position
                if st_list[pos_kas] == 1
                    # Find the bra state in the braSpace
                    bra = braSpace.lookup[st - (1 << (modes - pos_kas))]

                    # Add the value to the operator
                    push!(cc, ket)
                    push!(rr, bra)
                    push!(vv, iseven(sum(@view st_list[1:(pos_kas - 1)]; init=0)) ? 1 : -1)
                end
            end

            # Build the operator
            ckas[(signk, alpha, sigma, braQ, ketQ)] = sparse(rr, cc, vv, braSpace.dimension, ketSpace.dimension)
        end
    end

    return ckas
end


## ----- SPECTRAL FUNCTION -----

# Compute the momentum and orbital-resolved spectral function 
function spectral_function(fspace, ckas::Dict{Tuple, SparseMatrixCSC{ComplexF64, Int64}}, bbexp::Vector{Float64}, lookSpace::Dict{quantumNumbers, Subspace}, cumdim::Dict{quantumNumbers, Int64}, oo::Vector{Float64}, aa::Vector{Float64}, qq, signk::Int, nMMHK::Int, d::Int, bcs::Bool; kwargs...)

    # Extract kwargs
    eta = get(kwargs, :eta, 0.1)::Float64
    
    # Reset temporary array
    fill!(aa, 0.0)

    # Compute average via a trace
    for ketSpace in fspace
        ketQ = ketSpace.quantumNum
        ketCumDim = cumdim[ketQ]

        # Choose ±k, σ and also q ∈ n * 2π/nMMHK
        for sigma in 0:1
                
            # Get the quantum numbers of the braSpace
            braQ = getbraQ(ketQ, signk, sigma, bcs)

            # Make sure this subspace exists
            if !haskey(lookSpace, braQ)
                continue
            end
            braSpace = lookSpace[braQ]
            braCumDim = cumdim[braQ]

            for qvec in qq

                # Get the operator
                alpha = 1
                cks_op = ckas[(signk, alpha, sigma, braQ, ketQ)]

                for alpha in 2:nMMHK
                    pos = rpos(d, nMMHK, alpha)
                    phase = cis(-dot(qvec, pos))
                    cks_op += phase * ckas[(signk, alpha, sigma, braQ, ketQ)]
                end

                # Go through all ketSpace Eigenvectors
                for m in 1:ketSpace.dimension
                    # Get the state |m>
                    statem = @view ketSpace.vecs[:, m]

                    # Boltzmann weight for the ket term
                    bbexpm = bbexp[ketCumDim + m]

                    # Go through all braSpace Eigenvectors
                    for n in 1:braSpace.dimension

                        # Boltzmann weight for the bra term
                        bbexpn = bbexp[braCumDim + n]

                        # First term are the Boltzmann exponentials
                        term1 = bbexpn + bbexpm
                        
                        # If the first term is zero, stop!
                        if isapprox(term1, 0.0, atol=1e-12)
                            continue
                        end

                        # Compute the second term |<n|ckas|m>|^2
                        staten = @view braSpace.vecs[:, n]
                        term2 = abs(dot(staten, cks_op, statem))^2
                        
                        # Pre-factor to the Lorentzian
                        prefactor = term1 * term2
                        
                        # If the prefactor is zero, stop!
                        if isapprox(prefactor, 0.0, atol=1e-12)
                            continue
                        end

                        # Third term is Dirac delta centered at Em - En
                        En = braSpace.vals[n]
                        Em = ketSpace.vals[m]
                        for (indexo, omega) in enumerate(oo)
                            aa[indexo] += prefactor * lorentzian(omega - (Em - En), eta)
                        end
                    end
                end
            end
        end
    end

    # Multiply by 1/nMMHK
    aa ./= nMMHK

    return aa
end


## --- SPIN SUSCEPTIBILITY ---
function spinSusceptibility(fspace, bbexp::Vector{Float64}, T::Float64, cumdim::Dict{quantumNumbers, Int64}, omega::Float64=0.0; fm::Bool=false, kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    Tmin_correlations = get(kwargs, :Tmin_correlations, Tsmall)::Float64

    # Compute beta
    beta = 1.0 / max(abs(T), Tmin_correlations, Tsmall)

    # Check if omega is zero
    omega_is_small = abs(omega) < Tsmall

    # Compute average via a trace
    result = 0.
    for sub in fspace

        # Get cumulative dimension for this space in the bbexp vector
        spaceCumDim = cumdim[sub.quantumNum]
        
        # Get S(0)
        S0 = sub.ops["fmk"]

        # Get S(π)
        Spi = sub.ops["afmk"]

        # Average = < n | O | m > = O(i, j) n*(i) m(j)
        # Then we multiply it by the weight [exp(-En / T) - exp(-Em / T)] * δ(ω - (Em - En))
        for n in 1:sub.dimension 

            # Get the n state
            staten = @view sub.vecs[:, n]
            bbexpn = bbexp[spaceCumDim + n]

            for m in 1:sub.dimension 
                # Get the m state
                statem = @view sub.vecs[:, m]
                bbexpm = bbexp[spaceCumDim + m]
                
                # Get the eigenenergies
                En = sub.vals[n]
                Em = sub.vals[m]

                # Compute the full correlation function
                # We use Tsmall as the minimum energy scale
                if isapprox(En - Em, 0.0, atol=Tmin_correlations) && omega_is_small
                    
                    # Isothermal contribution
                    # Use average of Boltzmann weights to make results smoother
                    prefactor = -beta * 0.5 * (bbexpn + bbexpm)

                else

                    # Adiabatic contribution
                    prefactor = (bbexpn - bbexpm) / (omega + En - Em)
                end

                # If the prefactor is small, continue
                if isapprox(prefactor, 0.0, atol=Tsmall)
                    continue
                end
                
                # Compute FM susceptibility
                if fm
                    average = abs(dot(staten, S0, statem))^2

                # Compute AFM susceptibility
                else
                    average = abs(dot(staten, Spi, statem))^2
                end

                # Add to the total
                result += prefactor * average
            end
        end
    end

    # NOTE: This result is only valid above the finite discretization energy
    # That is, this calculation only works for T > 1/Nc

    return result
end

