"""
Compute a nascent Dirac delta using the Lorentzian approximation
"""
function lorentzian(x::Float64, eta::Float64)
    return (eta / (x^2 + eta^2)) / pi
end


"""
Linearly interpolate between two values.
"""
function linearInterpolation(mini::Real, maxi::Real, posMini::Real, posNow::Real, posMaxi::Real)
    return (maxi - mini) * ((posNow - posMini) / (posMaxi - posMini)) + mini
end


"""
Memory usage in GB needed to store all blocks of our Hamiltonian.
"""
function totalMemory(n::Int)
    return 16 * sum(dimSubspace(n, spin)^2 for spin in -2n:2n) / (1024^3)
end


"""
Dimension of the subspace with total spin Sz (technically Sz is 2*(total spin) because total spin is in [-n, n] and Sz is in [-2n, +2n])
"""
function dimSubspace(n::Int, Sz::Int)
    return sum([binomial(2n, filling) * binomial(2n, filling + Sz) for filling in 0:2n])
end


function add_sparse!(LHS::Matrix{ComplexF64}, RHS::SparseMatrixCSC, alpha=1.0)
    rows = rowvals(RHS)
    vals = nonzeros(RHS)
    @inbounds for col in 1:size(RHS, 2)
        for idx in nzrange(RHS, col)
            LHS[rows[idx], col] += alpha * vals[idx]
        end
    end
end

function add_sparse_adj!(LHS::Matrix{ComplexF64}, RHS::SparseMatrixCSC, alpha=1.0)
    rows = rowvals(RHS)
    vals = nonzeros(RHS)
    @inbounds for col in 1:size(RHS, 2)
        for idx in nzrange(RHS, col)
            LHS[col, rows[idx]] += alpha * conj(vals[idx])
        end
    end
end