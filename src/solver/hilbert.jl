## --- DESCRIPTION ---
# In this file we build the Hilbert space of our system.


## --- FOCK SPACE ---
"""
Convert a decimal integer into a binary vector corresponding to its Fock state representation.

Each entry represents whether the mode is occupied (1) or empty (0),
meaning the bitstring has length `modes`.

# Arguments
- `decimal::Int`: The integer value to convert.
- `modes::Int`: The number of modes (bits) to include.

# Returns
- `Vector{Int}`: A list of bits representing the Fock state.
"""
function fock(decimal::Int, modes::Int)::Vector{Int}
    return digits(decimal, base=2, pad=modes)[end:-1:1]
end

function fock!(decimal::Int, modes::Int, output::Vector{Int})
    @inbounds for index in eachindex(output)
        output[index] = (decimal >> (modes - index)) % 2
    end
end


#=
MMHK FOCK SPACE

This Fock space will contain 2^(2n) states, due to each k-point having 2n states, where:
- 2 comes from the 2-element fermionic Fock basis per state
- 2n is the number of states (2 spins * n orbitals)

We organize it as follows, for any number of mixed momenta n, in order of decreasing priority:
1. First the lower-indexed orbitals.
2. First the up-spin then the down-spin.

For nMMHK = 1 we have (where n(k, α, σ) is the occupation number):
|n(+k, 1, ↑), n(+k, 1, ↓)>

And for nMMHK = 2:
|n(+k, 1, ↑), n(+k, 1, ↓), n(+k, 2, ↑), n(+k, 2, ↓)>
=#


#=
MMHK+BCS FOCK SPACE

This Fock space will contain 2^(4n) states, due to each k-point having 2n states plus the +k mixing with -k, where:
- 2 comes from the 2-element fermionic Fock basis per state
- 4n is the number of states (2 k-points * 2 spins * n orbitals)

We organize it as follows, for any number of mixed momenta n, in order of decreasing priority:
1. First the +k states then the -k states.
2. First the lower-indexed orbitals.
3. First the up-spin then the down-spin.

For nMMHK = 1 we have (where n(k, α, σ) is the occupation number):
|n(+k, 1, ↑), n(+k, 1, ↓), n(-k, 1, ↑), n(-k, 1, ↓)>

And for nMMHK = 2:
|n(+k, 1, ↑), n(+k, 1, ↓), n(+k, 2, ↑), n(+k, 2, ↓), n(-k, 1, ↑), n(-k, 1, ↓), n(-k, 2, ↑), n(-k, 2, ↓)>
=#

"""
Returns the position of the occupation number for state (k, α, σ).

# Arguments
- `k::Int`: Use k = 0 for +k and k = 1 for -k (this means it works with and without BCS).
- `alpha::Int`: Use 1, ..., n to select the orbital.
- `sigma::Int`: Use sigma = 0 for ↑ and sigma = 1 for ↓

# Returns
- `Int`: The position of the desired mode on the Fock state according to our convention.
"""
function npos(k::Int, alpha::Int, sigma::Int, nMMHK::Int)::Int
    return 1 + k * (2 * nMMHK) + (alpha - 1) * 2 + sigma
end

#=
ORBITAL ORDERING IN 2D

In 2D we order the orbitals as follows:
- First along the x direction, then along the y direction.
- So for a p x p cluster with nMMHK = p*p we have [1 = (0, 0), 2 = (1, 0), ..., p = (p-1, 0), p+1 = (0, 1), ..., p*p = (p-1, p-1)].
- For example for 2D we have [1 = (0, 0), 2 = (1, 0), 3 = (0, 1), 4 = (1, 1)].
=#


"""
Get the orbital position in a 1D cluster.
"""
function rpos(d::Int, nMMHK::Int, alpha::Int)
    if d == 1
        return rpos1D(alpha)
    elseif d == 2
        return rpos2D(nMMHK, alpha)
    end
end


"""
Get the orbital position in a 1D cluster.
"""
function rpos1D(alpha::Int)
    return (alpha - 1,)
end

"""
Get the orbital position in a 2D cluster.
"""
function rpos2D(nMMHK::Int, alpha::Int)
    if nMMHK == 4
        return [(0, 0), (1, 0), (0, 1), (1, 1)][alpha]
    elseif nMMHK == 2
        return [(0, 0), (1, 0)][alpha]
    else
        return (0, 0)
    end
end



## --- SUBSPACES ---

struct quantumNumbers
    # Total spin
    spin::Int64

    # If BCS, then this is N(+k) - N(-k), if not, then it is Nk
    number::Int64
end

struct Subspace

    # Quantum numbers (total spin + g = 0 ? Nk : N(+k) - N(-k))
    quantumNum::quantumNumbers

    # States in the subspace
    states::Vector{Int64}

    # Lookup table for states
    # Keys are the states in the integer representation
    # Values are their position on the list "states"
    lookup::Dict{Int64, Int64}
    
    # Dimension of the space
    dimension::Int64

    # Operators
    ops::Dict{String, SparseMatrixCSC{Float64, Int64}}

    # Hamiltonian is the only complex-valued operator
    complexOps::Dict{String, SparseMatrixCSC{ComplexF64, Int64}}

    # Eigenvalues (they are real because the Hamiltonian is Hermitian)
    vals::Vector{Float64}

    # Eigenvectors
    vecs::Matrix{ComplexF64}
end


"""
Initialize the subspaces by determining where each Fock state belongs in.
"""
function startSubs(modes::Int, bcs::Bool)

    # Dimension of the full Fock space
    dim = 1 << modes

    # Each subspace needs a list of states and a lookup table
    sub_states = Dict{Tuple{Int, Int}, Vector{Int}}()
    sub_lookup = Dict{Tuple{Int, Int}, Dict{Int, Int}}()

    # Separate states according to two quantum numbers
    st_list = fock(0, modes)
    for st in 0:dim-1

        # Change state into binary representation, by mutating st_list
        fock!(st, modes, st_list)

        # Compute total spin (same with and without BCS)
        spin = sum(@view st_list[1:2:end]) - sum(@view st_list[2:2:end])

        # Compute N(+k) - N(-k) for BCS, or N(k) for normal MMHK
        if bcs
            number = sum(@view st_list[1:div(modes, 2)]) - sum(@view st_list[div(modes, 2)+1:end])
        else
            number = sum(st_list)
        end

        # Save this state and add it to the lookup table
        subKey = (spin, number)
        if haskey(sub_states, subKey)
            push!(sub_states[subKey], st)
            sub_lookup[subKey][st] = length(sub_states[subKey])
        else
            sub_states[subKey] = [st]
            sub_lookup[subKey] = Dict(st => 1) 
        end
    end
    
    # Build the subspaces
    fspace = Vector{Subspace}()
    for key in keys(sub_states)

        # Save the quantum numbers
        quantumNum = quantumNumbers(key[1], key[2])
        
        # Get the dimension of this specific substate
        sub_dim = length(sub_states[key])
        
        # Allocate memory for each subspace
        ops = Dict{String, SparseMatrixCSC{Float64, Int64}}()
        complexOps = Dict{String, SparseMatrixCSC{ComplexF64, Int64}}()
        vals = Vector{Float64}(undef, sub_dim)
        vecs = Matrix{ComplexF64}(undef, sub_dim, sub_dim)

        # Create the subspace
        sub = Subspace(quantumNum, sub_states[key], sub_lookup[key], sub_dim, ops, complexOps, vals, vecs)

        # Save the subspace
        push!(fspace, sub)
    end

    return Tuple(fspace)
end


# Get the properties of the problem 
function diagnosticSubs(nMMHK::Int, bcs::Bool; kwargs...)

    # Extract kwargs
    diag_print = get(kwargs, :diag_print, true)::Bool
    diag_fast = get(kwargs, :diag_fast, true)::Bool

    diag_base = get(kwargs, :diag_base, 2000)::Int
    diag_comp_exp = get(kwargs, :diag_comp_exp, 3)::Int
    diag_comp_dim2 = get(kwargs, :diag_comp_dim2, 2.0)::Float64
    diag_comp_const = get(kwargs, :diag_comp_const, 500)::Int

    # Number of modes
    modes = (bcs ? 4 : 2) * nMMHK

    # Show diagnostics
    diag_print && println("\n\nDIAGNOSTICS FOR nMMHK = $(nMMHK) $(bcs ? "with BCS" : "without BCS")")
    diag_print && println("Modes = $modes, Total Hilbert Space Dimension = 2^$modes = $(BigInt(1) << modes)")
    diag_print && println("\n--- Subspaces ---")

    # Use BigInt to prevent overflow for large nMMHK
    largestDim = BigInt(0)
    largestMem = BigInt(0)
    totalMem = BigInt(0)
    totalComp = BigInt(diag_base)

    
    if diag_fast

        # Number of modes for each spin
        modes_spin = div(modes, 2)

        # Compute subspace dimensions directly without building Fock states
        # If !bcs: i = N(↑) and j = N(↓)
        # Then spin = i-j and number = i+j

        # If bcs: i = N(+k, ↑) - N(-k, ↓) + nMMHK and j = N(+k, ↓) - N(-k, ↑) + nMMHK
        # Then spin = i-j and number = i+j-2*nMMHK
        for i in 0:modes_spin, j in 0:modes_spin

            # Get quantum numbers
            spin = i - j
            number = bcs ? (i + j - modes_spin) : (i + j)

            # Exact dimension of the (spin, number) subspace
            dimSub = binomial(BigInt(modes_spin), i) * binomial(BigInt(modes_spin), j)
            diag_print && println("Built subspace spin = $spin and number = $number | dim = $dimSub")

            # Estimate total number of bytes needed to store a ComplexF64 Hamiltonian of size dimSub x dimSub
            largestDim = max(dimSub, largestDim)
            largestMem = max(16*dimSub^2, largestMem)
            totalMem += 16 * dimSub^2

            # Estimate total compute with custom scaling and constant
            totalComp += dimSub^diag_comp_exp + diag_comp_const
        end
        
    else
        # Create full subspaces in memory
        fspace = startSubs(modes, bcs)

        for sub in fspace
            # Get the dimension for each subspace
            dimSub = BigInt(sub.dimension)
            diag_print && println("Built subspace spin = $(sub.quantumNum.spin) and number = $(sub.quantumNum.number) | dim = $dimSub")
            
            # Estimate total number of bytes needed to store a ComplexF64 Hamiltonian of size dimSub x dimSub
            # ComplexF64 takes 16 bytes per entry (2 * 8 bytes for real and imaginary parts)
            largestDim = max(dimSub, largestDim)
            largestMem = max(16*dimSub^2, largestMem)
            totalMem += 16 * dimSub^2

            # Estimate total compute with custom scaling and constant
            totalComp += dimSub^diag_comp_exp + diag_comp_const
        end
    end

    # Estimate the compute needed to allocate memory
    # In general, this can be seen as assuming there is a dim^2 terms in the operations formula
    totalComp += round(BigInt, diag_comp_dim2 * totalMem)
    
    # Convert total to GB
    largestMemGB = Float64(largestMem ) / (1024^3)
    totalMemGB = Float64(totalMem) / (1024^3)

    # Print the memory and compute estimates
    diag_print && println("\n--- Summary ---")
    diag_print && println("Memory needed for largest Hamiltonian is $(round(largestMemGB, digits=2)) GB")
    diag_print && println("Total memory needed for the Hamiltonian is $(round(totalMemGB, digits=2)) GB per k-point")
    diag_print && println("Total compute using O(N^$(diag_comp_exp)) scaling is $(totalComp) per k-point")

    return largestDim, largestMemGB, totalMemGB, totalComp
end



## ----- OPERATORS -----
"""
Build the operators of this subspace which are independent of k and of any order parameters.
"""
function buildOpsSubs!(sub::Subspace, physParams::physicalParameters, bcs::Bool, scsym::String)
    
    # Extract relevant parameters
    nMMHK = physParams.nMMHK
    mu = physParams.mu
    U = physParams.U
    d = physParams.d

    # Extract needed properties of the subspace
    states = sub.states
    lookup = sub.lookup

    # Number of modes
    modes = nMMHK * (bcs ? 4 : 2)

    # Compute dimension
    dimension = length(sub.states)
    
    # Shortcut for storing the operators (described below inside the loop)
    ops = sub.ops

    # To create an operator we write its rows, cols and values
    # We only actually create it at the end
    cc = Dict{String, Vector{Int64}}()
    rr = Dict{String, Vector{Int64}}()
    vv = Dict{String, Vector{Float64}}()

    # Pre-compute the formated strings
    nk_tk_up_alpha = collect("nk_tk_up_$alpha" for alpha in 1:nMMHK)
    nk_tk_dw_alpha = collect("nk_tk_dw_$alpha" for alpha in 1:nMMHK)

    # Operator names
    opNames = [ "nk_tk_ts", "nk_tk_up", "nk_tk_dw",
                nk_tk_up_alpha..., nk_tk_dw_alpha...,
                "hamMU", "hamHK", "bk_tk"
              ]
    
    # Create arrays
    for key in opNames
        cc[key] = Vector{Int64}()
        rr[key] = Vector{Int64}()
        vv[key] = Vector{Float64}()
    end


    # Create the operators
    # We write in the comment the command for a dense matrix
    # Then we translate it to the column, row, value notation in the code
    st_list = fock(0, modes)
    for st in states

        # Position of the state
        ket = lookup[st]

        # Binary decomposition, by mutating st_list
        fock!(st, modes, st_list)

        # Number of particles
        # ops["nk_tk_ts"][ket, ket] = sum(st_list)
        push!(cc["nk_tk_ts"], ket)
        push!(rr["nk_tk_ts"], ket)
        push!(vv["nk_tk_ts"], sum(st_list))

        # Number of particles with a given spin (odds are spin up, evens are spin down)
        # ops["nk_tk_up"][ket, ket] = sum(@view st_list[1:2:end])
        push!(cc["nk_tk_up"], ket)
        push!(rr["nk_tk_up"], ket)
        push!(vv["nk_tk_up"], sum(@view st_list[1:2:end]))

        # ops["nk_tk_dw"][ket, ket] = sum(@view st_list[2:2:end])
        push!(cc["nk_tk_dw"], ket)
        push!(rr["nk_tk_dw"], ket)
        push!(vv["nk_tk_dw"], sum(@view st_list[2:2:end]))

    
        # Same as before, but working per particle
         for alpha in 1:nMMHK
            # ops["nk_tk_up_$alpha"][ket, ket] = sum(@view st_list[2*alpha-1:2*nMMHK:end])
            push!(cc[nk_tk_up_alpha[alpha]], ket)
            push!(rr[nk_tk_up_alpha[alpha]], ket)
            push!(vv[nk_tk_up_alpha[alpha]], sum(@view st_list[2*alpha-1:2*nMMHK:end]))

            # ops["nk_tk_dw_$alpha"][ket, ket] = sum(@view st_list[2*alpha:2*nMMHK:end])
            push!(cc[nk_tk_dw_alpha[alpha]], ket)
            push!(rr[nk_tk_dw_alpha[alpha]], ket)
            push!(vv[nk_tk_dw_alpha[alpha]], sum(@view st_list[2*alpha:2*nMMHK:end]))
        end

        # Chemical Potential H = -μN
        # ops["hamMU"][ket, ket] = -mu * sum(st_list)
        push!(cc["hamMU"], ket)
        push!(rr["hamMU"], ket)
        push!(vv["hamMU"], -mu * sum(st_list))

        # Hatugai-Kohmoto Interaction H = U n(k, α, ↑)n(k, α, ↓) (we use the fact that up and down spins are next to each other on the list)
        # ops["hamHK"][ket, ket] = U * sum(st_list[2*index - 1] * st_list[2*index] for index in 1:(2*nMMHK))
        push!(cc["hamHK"], ket)
        push!(rr["hamHK"], ket)
        push!(vv["hamHK"], U * sum(st_list[2*index - 1] * st_list[2*index] for index in 1:((bcs ? 2 : 1) * nMMHK)))
    end

    # Build the actual operators, indicating their total size
    for (key, values) in vv
        cols = cc[key]
        rows = rr[key]
        ops[key] = sparse(rows, cols, values, dimension, dimension)
    end

    # Magnetization per orbital
    for alpha in 1:nMMHK
        ops["fmk_$alpha"] = ops[nk_tk_up_alpha[alpha]] - ops[nk_tk_dw_alpha[alpha]]
    end

    # Magnetization in A (odd) and B (even)
    ops["spinAz"] = copy(ops["fmk_1"])
    if nMMHK >= 2
        ops["spinBz"] = copy(ops["fmk_2"])

        if d == 1
            for alpha in 3:2:nMMHK
                ops["spinAz"] += ops["fmk_$alpha"]
            end
            for alpha in 4:2:nMMHK
                ops["spinBz"] += ops["fmk_$alpha"]
            end
            
        elseif d == 2 && nMMHK == 4
            ops["spinAz"] += ops["fmk_4"]
            ops["spinBz"] += ops["fmk_3"]
        end
    else
        ops["spinBz"] = copy(ops["fmk_1"])
    end
    ops["spinABz"] = ops["spinAz"] * ops["spinBz"]


    # Total FM magnetization
    ops["fmk"] = copy(ops["fmk_1"])
    for alpha in 2:nMMHK
        ops["fmk"] += ops["fmk_$alpha"]
    end

    # Staggered magnetization
    ops["afmk"] = copy(ops["fmk_1"])
    for alpha in 2:nMMHK
        if d == 1
            # Odds minus the evens (works for nMMHK even)
            plusminus = (alpha % 2 == 1) ? 1 : -1
        elseif d == 2
            # Diagonal minus off diagonal (works for nMMHK == 2 and nMMHK == 4)
            plusminus = (alpha == 4) ? 1 : -1
        end
        ops["afmk"] += plusminus * ops["fmk_$alpha"]
    end

    # Constant terms of the Hamiltonian
    ops["hamMUandHK"] = ops["hamMU"] + ops["hamHK"]

    # Notice that s-wave pairing is independent of k
    if bcs && scsym == "s"
        buildDeltaS!(sub, physParams, modes)
    end
end



## ----- SUPERCONDUCTIVITY -----
function buildDelta!(sub::Subspace, physParams::physicalParameters, scsym::String, modes::Int, k::Tuple; kwargs...)

    Vk = if scsym == "s"
        buildDeltaS!(sub, physParams, modes; kwargs...)
    else
        buildDeltaD!(sub, physParams, modes, k; kwargs...)
    end

    return Vk
end


function buildDeltaS!(sub::Subspace, physParams::physicalParameters, modes::Int; kwargs...)
    
    # Unpack data
    nMMHK = physParams.nMMHK
    
    # To create an operator we write its rows, cols and values
    cc = Vector{Int64}()
    rr = Vector{Int64}()
    vv = Vector{Float64}()
    
    st_list = fock(0, modes)
    for st in sub.states

        # Position of the state
        ket = sub.lookup[st]

        # Binary decomposition, by mutating st_list
        fock!(st, modes, st_list)

        # Applying bk to this state for each alpha (st is the ket, we find the bra)
        # The operator is given by bk = c(-k, α, ↓)c(k, α, ↑)
        # Then we sum all the operators to obtain the s-wave Hamiltonian
        for alpha in 1:nMMHK
            # Applying bk for +k
            # if nk_mk_ds * nk_pk_ds for this orbital
            pos_pk_us = npos(0, alpha, 0, nMMHK)
            pos_mk_ds = npos(1, alpha, 1, nMMHK)
            if (st_list[pos_pk_us] * st_list[pos_mk_ds]) != 0
                # The bra is the state without those two particles
                bra_pk = sub.lookup[st - (1 << (modes - pos_pk_us)) - (1 << (modes - pos_mk_ds))]

                # The phase is given by the states between the destroyed particles
                # We use iseven(x) instead of (-1)^x
                # ops["bk_tk"][bra_pk, ket] += iseven(sum(st_list[(pos_pk_us + 1):(pos_mk_ds - 1)]; init=0)) ? 1 : -1
                push!(cc, ket)
                push!(rr, bra_pk)
                push!(vv, iseven(sum(@view st_list[(pos_pk_us + 1):(pos_mk_ds - 1)]; init=0)) ? 1 : -1)
            end

            # Applying bk for -k
            # if nk_pk_ds * nk_mk_ds for this orbital
            pos_pk_ds = npos(0, alpha, 1, nMMHK)
            pos_mk_us = npos(1, alpha, 0, nMMHK)
            if (st_list[pos_pk_ds] * st_list[pos_mk_us]) != 0
                # The bra is the state without those two particles (the -1 is because Julia is 1-indexed)
                bra_mk = sub.lookup[st - (1 << (modes - pos_pk_ds)) - (1 << (modes - pos_mk_us))]

                # The phase is given by the states between the destroyed particles
                # The +1 is from the fact that now we destroy the -k first, which has to commute with the filled +k state
                # ops["bk_tk"][bra_mk, ket] += iseven(sum(st_list[(pos_pk_ds + 1):(pos_mk_us - 1)]; init=0) + 1) ? 1 : -1
                push!(cc, ket)
                push!(rr, bra_mk)
                push!(vv, iseven(sum(@view st_list[(pos_pk_ds + 1):(pos_mk_us - 1)]; init=0) + 1) ? 1 : -1)
            end
        end
    end
    
    # Build the matrix
    delta = sparse(rr, cc, vv, sub.dimension, sub.dimension)

    # Save it in the subspace
    sub.ops["delta"] = delta
end


"""
Build the d-wave operator.
"""
function buildDeltaD!(sub::Subspace, physParams::physicalParameters, modes::Int, k::Tuple; kwargs...)
    
    # Unpack data
    nMMHK = physParams.nMMHK

    # To create an operator we write its rows, cols and values
    cc = Vector{Int64}()
    rr = Vector{Int64}()
    vv = Vector{Float64}()

    # Fock 
    st_list = fock(0, modes)

    # Get the mixing momenta
    qq = mixing(physParams; kwargs...)

    # Build Δ &= 1/n ∑k ∑''q 2(cos(kx + qx) - cos(ky + qy)) ∑(αβ)e^{-iq ⋅ (rα - rβ)}c_{-kβ↓} c_{kα↑}
    kx, ky = k
    for ksign in 0:1
        
        # Go through all mixing momenta (we always have d = 2)
        for (qx, qy) in qq

            # Cosines
            ks = (ksign == 0) ? 1.0 : -1.0
            cosxx = cos(ks * kx + qx)
            cosyy = cos(ks * ky + qy)

            # Full prefactor
            prefactor = (cosxx - cosyy) / nMMHK

            for alpha in 1:nMMHK

                # Position of the alpha orbital
                ralpha = rpos2D(nMMHK, alpha)
                for beta in 1:nMMHK
                    
                    # Position of beta orbital
                    rbeta = rpos2D(nMMHK, beta)

                    # Displacement vector
                    rdiss = (ralpha[1] - rbeta[1], ralpha[2] - rbeta[2])

                    # Exponential sign
                    expvalue = real(cis(-(qx * rdiss[1] + qy * rdiss[2])))

                    for st in sub.states
                        # Position of the state
                        ket = sub.lookup[st]

                        # Binary decomposition
                        fock!(st, modes, st_list)

                        # Check that we can destroy particles at c_{-kβ↓} c_{kα↑}
                        if ksign == 0
                            pos_us = npos(0, alpha, 0, nMMHK)
                            pos_ds = npos(1, beta, 1, nMMHK)
                            
                        # Check that we can destroy particles at c_{kβ↓} c_{-kα↑}
                        else
                            pos_us = npos(1, alpha, 0, nMMHK)
                            pos_ds = npos(0, beta, 1, nMMHK)
                        end
                        
                        if (st_list[pos_us] * st_list[pos_ds]) != 0
                            # The bra is the state without those two particles
                            bra = sub.lookup[st - (1 << (modes - pos_us)) - (1 << (modes - pos_ds))]
                            push!(cc, ket)
                            push!(rr, bra)

                            # In this case up spin is to the left of down spin
                            if ksign == 0
                                phase = iseven(sum(@view st_list[(pos_us + 1):(pos_ds - 1)]; init=0)) ? 1 : -1

                            # In this case down spin is to the right of up spin
                            # The +1 is similar to s-wave, it appears because the -k has to commute past the +k
                            else
                                phase = iseven(sum(@view st_list[(pos_ds + 1):(pos_us - 1)]; init=0) + 1) ? 1 : -1
                            end

                            # Save to the operator
                            push!(vv, prefactor * expvalue * phase)
                        end
                    end
                end
            end
        end
    end

    # Build the matrix
    delta = sparse(rr, cc, vv, sub.dimension, sub.dimension)

    # Save it in the subspace
    sub.ops["delta"] = delta
end

