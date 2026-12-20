## --- DESCRIPTION ---
# In this file we implement the hopping terms of the Hamiltonian.


"""
General function building the hopping matrix.
"""
function buildHamTB!(sub::Subspace, nMMHK::Int, bcs::Bool, k::Tuple, d::Int, clusterNum::Int; kwargs...)

    # Call the correct function
    if d == 1
        return buildHamTB1D!(sub, nMMHK, bcs, k; kwargs...)
    elseif d == 2
        return buildHamTB2D!(sub, nMMHK, bcs, k, clusterNum; kwargs...)
    end
end


"""
Create the 1D tight-binding Hamiltonian for any cluster size.
"""
function buildHamTB1D!(sub::Subspace, nMMHK::Int, bcs::Bool, k::Tuple{Float64}; kwargs...)

    # In this case the tight-binding term is just the usual dispersion
    if nMMHK == 1
        sub.complexOps["hamTB"] = ComplexF64.(-2 .* cos(k[1]) .* sub.ops["nk_tk_ts"])
        return
    end

    # To create an operator we write its rows, cols and values
    cc = Vector{Int64}()
    rr = Vector{Int64}()
    vv = Vector{ComplexF64}()

    # Number of modes
    modes = (bcs ? 4 : 2) * nMMHK

    # Fock 
    st_list = fock(0, modes)

    # Precompute the exponential phases
    exp_plus  = exp(im * k[1])
    exp_minus = exp(-im * k[1])

    for st in sub.states

        # Position of the state
        ket = sub.lookup[st]

        # Binary decomposition
        fock!(st, modes, st_list)

        # Tight-binding operator H = t(α, β)c†(k, α, σ)c(k, β, σ)
        for alpha in 1:nMMHK

            # Nearest-neighbor to the right
            beta = alpha == nMMHK ? 1 : alpha + 1

            for ksign in (bcs ? (0, 1) : (0,))

                # Use our precomputed phase based on ksign
                pk_phase = (ksign == 0) ? exp_plus : exp_minus

                for sigma in (0, 1)

                    # Get the positions
                    nkas_pos = npos(ksign, alpha, sigma, nMMHK)
                    nkbs_pos = npos(ksign, beta, sigma, nMMHK)

                    # Get the filling
                    nkas = st_list[nkas_pos]
                    nkbs = st_list[nkbs_pos]

                    # Check if this state allows a particle to be created at alpha and destroyed at beta
                    if nkas == 0 && nkbs == 1
                        bra = sub.lookup[st + (1 << (modes - nkas_pos)) - (1 << (modes - nkbs_pos))]
                        
                        # Add the element to the matrix
                        push!(cc, ket)
                        push!(rr, bra)

                        # In this case beta < alpha hence we count the number of commutations from beta to alpha
                        if alpha == nMMHK
                            fermion_sign = iseven(sum(@views st_list[(nkbs_pos + 1):(nkas_pos - 1)]; init=0)) ? 1 : -1
                            push!(vv, -fermion_sign * pk_phase)

                        # In this case alpha < beta hence we count the number of commutations from alpha to beta 
                        else
                            fermion_sign = iseven(sum(@views st_list[(nkas_pos + 1):(nkbs_pos - 1)]; init=0)) ? 1 : -1
                            push!(vv, -fermion_sign * pk_phase)
                        end
                    end
                end
            end
        end
    end

    # We copy rr, cc and vv and complex transpose them
    rrt = copy(cc)
    cct = copy(rr)
    vvt = copy(vv)
    vvt .= conj.(vvt)

    # Build the Hamiltonian (already with the adjoint part)
    hamTB = sparse([rr; rrt], [cc; cct], [vv; vvt], sub.dimension, sub.dimension)

    # Save it in the subspace
    sub.complexOps["hamTB"] = hamTB

    return
end



"""
Create the 2D tight-binding Hamiltonian for some cluster shapes.
"""
function buildHamTB2D!(sub::Subspace, nMMHK::Int, bcs::Bool, k::Tuple{Float64, Float64}, clusterNum::Int; kwargs...)

    # Extract kwargs
    tprime = get(kwargs, :tprime, 0.)::Float64

    # In this case the tight-binding term is just the usual dispersion
    if nMMHK == 1
        sub.complexOps["hamTB"] = ComplexF64.((-2 * cos(k[1]) -2 * cos(k[2]) -4 * tprime * cos(k[1]) * cos(k[2])) .* sub.ops["nk_tk_ts"])
        return
    end

    # To create an operator we write its rows, cols and values
    cc = Vector{Int64}()
    rr = Vector{Int64}()
    vv = Vector{ComplexF64}()

    # Number of modes
    modes = (bcs ? 4 : 2) * nMMHK

    # Pre-compute the cosines
    cosk1 = cos(k[1])
    cosk2 = cos(k[2])

    # Pre-compute the coefficients
    coeff1 = -2 * cosk1
    coeff2 = -2 * cosk2
    coeff3 = -4 * tprime * cosk1 * cosk2

    # Fock 
    st_list = fock(0, modes)
    for st in sub.states

        # Position of the state
        ket = sub.lookup[st]

        # Binary decomposition
        fock!(st, modes, st_list)

        # Build the tight-binding matrix for a 2x2 cluster
        # Where 1 means εx, 2 means εy and 3 means ε'
        hopps = Dict{Tuple{Int64, Int64}, Int64}()

        # Write the hoppings explicitly, only for the upper-right block of the matrix:
        # 1 -> εx
        # 2 -> εy
        # 3 -> ε'
        # 4 -> εx + εy
        # 5 -> εx + ε'
        if nMMHK == 2
            if clusterNum == 1
                hopps = Dict(
                    (1, 1) => 3,
                    (1, 2) => 4,
                    (2, 2) => 3,
                )
            else
                # Using the alternative k-points
                hopps = Dict(
                    (1, 1) => 2,
                    (1, 2) => 5,
                    (2, 2) => 2,
                )
            end
        
        elseif nMMHK == 4
            hopps = Dict(
                (1, 2) => 1,
                (1, 3) => 2,
                (1, 4) => 3,
                (2, 3) => 3,
                (2, 4) => 2,
                (3, 4) => 1,
            )
        end

        # Tight-binding operator H = t(α, β)c†(k, α, σ)c(k, β, σ)
        for (key, value) in hopps
            
            # Get orbitals
            alpha, beta = key

            for ksign in (bcs ? (0, 1) : (0,))
                for sigma in (0, 1)

                    # Get the positions
                    nkas_pos = npos(ksign, alpha, sigma, nMMHK)
                    nkbs_pos = npos(ksign, beta, sigma, nMMHK)

                    # Get the filling
                    nkas = st_list[nkas_pos]
                    nkbs = st_list[nkbs_pos]

                    # Check if this state allows a particle to be created at alpha and destroyed at beta
                    bra = -1
                    phase = 0
                    if nkas == 0 && nkbs == 1
                        bra = sub.lookup[st + (1 << (modes - nkas_pos)) - (1 << (modes - nkbs_pos))]

                        # Get the phase using the fact that the position of alpha is smaller then that of beta
                        phase = iseven(sum(@views st_list[(nkas_pos + 1):(nkbs_pos - 1)]; init=0)) ? 1 : -1
                    
                    elseif (alpha == beta) && nkas == 1
                        bra = ket

                        # The phase is 1, but we put 0.5 so when we sum the cojugate transpose we get the correct value
                        phase = 0.5
                    end

                    if bra != -1
                        # Add the correct term to the matrix element
                        push!(cc, ket)
                        push!(rr, bra)
                        if value == 1
                            push!(vv, phase * coeff1)
                        elseif value == 2
                            push!(vv, phase * coeff2)
                        elseif value == 3
                            push!(vv, phase * coeff3)
                        elseif value == 4
                            push!(vv, phase * (coeff1 + coeff2))
                        elseif value == 5
                            push!(vv, phase * (coeff1 + coeff3))
                        end
                    end
                end
            end
        end
    end

    # We copy rr, cc and vv and complex transpose them
    rrt = copy(cc)
    cct = copy(rr)
    vvt = copy(vv)
    vvt .= conj.(vvt)

    # Build the Hamiltonian (already with the adjoint part)
    hamTB = sparse([rr; rrt], [cc; cct], [vv; vvt], sub.dimension, sub.dimension)

    # Save it in the subspace
    sub.complexOps["hamTB"] = hamTB

    return
end
