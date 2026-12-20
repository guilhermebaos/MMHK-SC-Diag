## --- DESCRIPTION ---
# Exact results for non-interacting tight-binding models.


function myfloor(x)
    # Compute floor and ceiling
    fx = floor(Int, x)
    cx = fx + 1

    # Probably just a rounding error
    if abs(x - cx) < 1e-14
        return cx
    end
    return fx
end


# Get k-points for the full FBZ
function getFBZkpoints(physParams::physicalParameters; kwargs...)

    # Unpack data
    d = physParams.d
    L = physParams.L
    nMMHK = physParams.nMMHK

    if d == 1
        return vec(collect(1:L) .* (2π / L))
    
    elseif (d == 2) && (nMMHK == isqrt(nMMHK)^2)
        return vec([(kx, ky) for kx in (1:L) .* (2π / L), ky in (1:L) .* (2π / L)])
        
    # For d == 2 and nMMHK == 2 we have to start from the rBZ k-points
    else
        # Get k-points in rBZ
        kk = kpoints(physParams, false; kwargs...)
        
        # Get the mixing momenta
        qq = mixing(physParams; kwargs...)

        return vec([k[1] .+ q for k in kk for q in qq])
    end
end


# Generate the dispersion function for a TB lattice
function dispersionGenerator(physParams::physicalParameters; kwargs...)
    
    # Unpack data
    d = physParams.d
    tprime = physParams.tprime

    if d == 1
        return (k) -> -2 * cos(k)
    elseif d == 2
        return (k) -> -2 * (cos(k[1]) + cos(k[2])) - 4*tprime * (cos(k[1]) * cos(k[2]))
    end
end


function getEnergies(physParams::physicalParameters; kwargs...)

    # Get the flat list of k-points
    kk = getFBZkpoints(physParams; kwargs...)

    # Get the dispersion
    disp = dispersionGenerator(physParams; kwargs...)

    # Get the energies
    ee = disp.(kk)
    
    return ee
end


# Compute the DOS for a tight-binding lattice
function dosDiscrete(epsilon::Real, physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    eta = get(kwargs, :eta, 0.1)::Float64
    
    # Unpack data
    d = physParams.d
    L = physParams.L

    # Get the energies
    ee = getEnergies(physParams; kwargs...)

    # Calculate DOS at epsilon
    dos = sum(lorentzian.(epsilon .- ee, eta))

    # Take into account spin degeneracy of 2 and normalization L^2
    return 2.0 * dos / length(ee)
end


# Compute the band minimum and maximum for a tight-binding model
function bandEdges(physParams::physicalParameters)

    # Unpack data
    d = physParams.d
    tprime = physParams.tprime

    if d == 1
        return (-2.0, +2.0)
    elseif d == 2
        # ε(k) = -2(cos kx + cos ky) - 4t' cos kx cos ky is a straight line in cos kx (and in cos ky),
        # so its lowest and highest values are at the corners cos kx = ±1, cos ky = ±1:
        # (1, 1) gives -4 - 4t', (-1, -1) gives 4 - 4t', and (1, -1) or (-1, 1) give 4t'.
        # This holds for both signs of t'.
        corners = (-4.0 - 4.0 * tprime, 4.0 - 4.0 * tprime, 4.0 * tprime)
        return (minimum(corners), maximum(corners))
    end
end


# Compute the integrated density of states up to some energy fermi
function idosDiscrete(fermi::Real, physParams::physicalParameters; kwargs...)

    # Extract kwargs
    miniSafe = get(kwargs, :miniSafe, 2.0)::Float64

    # Band minimum
    mini = bandEdges(physParams)[1]

    # quadgk returns a tuple: (integral_result, error_estimate)
    # Multiplying by 2 creates a safe lower bound for the Lorentzian tails
    result, err = quadgk(epsilon -> dosDiscrete(epsilon, physParams; kwargs...), miniSafe * mini, fermi)
    return result
end


# Compute the chemical potential for filling n by bisecting the occupied levels
function nDiscrete(mu::Real, physParams::physicalParameters; kwargs...)

    # Unpack data
    d = physParams.d
    L = physParams.L

    # Check for empty or completely full bands
    mini, maxi = bandEdges(physParams)
    if mu <= mini return 0.0 end
    if mu >= maxi return 2.0 end

    # Get the energies
    ee = getEnergies(physParams; kwargs...)

    # Get the number of filled states (boolean array summed)
    n = sum(ee .<= mu) * 2.0 / length(ee)
    return n
end


# Compute the chemical potential for filling n by bisecting the occupied levels
function muDiscrete(n, physParams::physicalParameters; kwargs...)

    # Unpack data
    d = physParams.d
    L = physParams.L

    # Check for empty or completely full bands
    mini, maxi = bandEdges(physParams)
    if n <= 0.0 return mini end
    if n >= 2.0 return maxi end

    # Get the energies
    ee = getEnergies(physParams; kwargs...)

    # Sort the energies
    eeSorted = sort(ee)

    # Find the highest filled energy
    # Note: Added +1 to account for Julia's 1-based indexing
    idx = myfloor((n / 2) * length(ee)) + 1
    idx = min(idx, length(ee)) # Safety bounds
    
    return eeSorted[idx]
end


# Compute the kinetic energy exactly
function KtotDiscrete(x, physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    inputType = get(kwargs, :inputType, "mu")::String
    
    # Unpack data
    d = physParams.d
    L = physParams.L

    if inputType == "n"
        # Get the chemical potential
        fermi = muDiscrete(x, physParams; kwargs...)

    elseif inputType == "mu"

        # This is just the Fermi energy
        fermi = x
    else
        throw(ArgumentError("inputType must be 'n' or 'mu'"))
    end
    
    # Get the energies
    ee = getEnergies(physParams; kwargs...)

    # Sum the energies below the Fermi energy, normalized by L^d
    return 2.0 * sum(ee[ee .< fermi]) / length(ee)
end



## --- DISCRETE GAP ---
function gapEquation(Delta, beta, xi, Vk, Tiszero, g, Nc)

    # Accumulator for all k-points
    sum_val = 0.0
    for i in 1:Nc

        # Quasiparticle energy
        Ek = sqrt(xi[i]^2 + (Delta * Vk[i])^2)
        
        # Handle Ek -> 0 limits to avoid division by zero
        if Ek < 1e-12

            # Node of the pairing, at the Fermi surface (Vk=0 and xi=0)
            if abs(Vk[i]) < 1e-12
                continue
            end
            
            # Divergence at the Fermi surface for T=0
            if Tiszero
                return Inf 
            else
                # Limit of tanh(x)/x as x->0
                sum_val += (Vk[i]^2 * beta) / 4.0
            end
        else

            if Tiszero
                sum_val += (Vk[i]^2) / (2.0 * Ek)
            else
                sum_val += (Vk[i]^2 / (2.0 * Ek)) * tanh(beta * Ek / 2.0)
            end
        end
    end

    return (g / Nc) * sum_val - 1.0
end


# Solve the self-consistent gap equation for a discrete lattice
function gapDiscrete(physParams::physicalParameters, bcsParams::bcsParameters; kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    delta_conv = get(kwargs, :delta_conv, 1e-3)::Float64

    # Unpack data
    T = physParams.T
    mu = physParams.mu

    g = bcsParams.g
    scsym = bcsParams.scsym

    # Get beta
    Tiszero = T < Tsmall
    beta = Tiszero ? 1/Tsmall : 1/T
    
    # Get k-points and normal state energies
    kk = getFBZkpoints(physParams; kwargs...)
    ee = getEnergies(physParams; kwargs...)
    
    # Determine the pairing form factor V_k based on symmetry
    Vk = if scsym == "s"
        ones(length(kk))
    elseif scsym == "d"
        [cos(k[1]) - cos(k[2]) for k in kk]
    end
    
    # Dispersion relative to chemical potential
    xi = ee .- mu
    Nc = length(kk)
    
    # Check if a non-zero superconducting solution exists
    # The RHS is monotonically decreasing with Delta. 
    # If gap_eq(0) <= 0, the coupling is too weak to gap the system at this temperature
    if gapEquation(Tsmall, beta, xi, Vk, Tiszero, g, Nc) <= 0.0
        return 0.0
    end
    
    # Range of possible deltas
    delta_min = Tsmall
    delta_max = 2.0 * g
    
    # Expand the upper bound until we bracket the root
    while gapEquation(delta_max, beta, xi, Vk, Tiszero, g, Nc) > 0.0
        delta_max *= 2.0
    end
    
    # Find the correct delta via bissection function
    return bissect(delta_min, delta_max, delta_conv; mult=false) do deltaTest
        return gapEquation(deltaTest, beta, xi, Vk, Tiszero, g, Nc)
    end
end


# Compute the critical temperature for a discrete lattice
function TcDiscrete(physParams::physicalParameters, bcsParams::bcsParameters; kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    Tc_conv = get(kwargs, :Tc_conv, 1e-4)::Float64

    # Unpack data
    T = physParams.T
    mu = physParams.mu

    g = bcsParams.g
    scsym = bcsParams.scsym
    
    # Get k-points and normal state energies
    kk = getFBZkpoints(physParams; kwargs...)
    ee = getEnergies(physParams; kwargs...)
    
    # Determine the pairing form factor V_k based on symmetry
    Vk = if scsym == "s"
        ones(length(kk))
    elseif scsym == "d"
        [cos(k[1]) - cos(k[2]) for k in kk]
    end
    
    # Dispersion relative to chemical potential
    xi = ee .- mu
    Nc = length(kk)

    # Check if a non-zero superconducting solution exists at T=0. 
    # If the gap equation evaluates to <= 0 at T=0, the critical temperature is 0.
    if gapEquation(0.0, Inf, xi, Vk, true, g, Nc) <= 0.0
        return 0.0
    end
    
    # Range of possible critical temperatures
    Tc_min = Tsmall
    Tc_max = max(0.1, g) # Safe initial guess for the upper bound
    
    # Expand the upper bound until we bracket the root.
    # gapEquation monotonically decreases with T, so we expand until it is negative.
    while gapEquation(0.0, 1.0 / Tc_max, xi, Vk, false, g, Nc) > 0.0
        Tc_max *= 2.0
    end
    
    # Find the correct Tc via your custom bissection function
    return bissect(Tc_min, Tc_max, Tc_conv; mult=false) do TcTest
        # We solve for T where the gap is exactly 0.0
        betaTest = 1.0 / TcTest
        return gapEquation(0.0, betaTest, xi, Vk, false, g, Nc)
    end
end





## --- EXACT DOS ---

# TODO: Review and update this code

# Compute the DOS for the 1D lattice
function dos1Dlattice(eps, t)
    # DOS is zero outside the band
    mini = -2 * t
    maxi = +2 * t
    if eps <= mini || eps >= maxi
        return 0.0
    end

    # Calculate DOS
    return 1 / (π * t * sqrt(1 - eps^2 / (4 * t^2)))
end


# Compute the DOS for the 2D square lattice
function dos2Dlattice(eps, t, tp)
    # DOS is zero outside the band
    mini = -4 * t - 4 * tp
    maxi = 4 * t - 4 * tp
    if eps <= mini || eps >= maxi
        return 0.0
    end

    # Compute the roots
    x1 = -1.0
    x2 = 1.0
    x3 = (eps - 2 * t) / (4 * tp - 2 * t)
    x4 = -(eps + 2 * t) / (4 * tp + 2 * t)

    # Sort the roots
    r1, r2, r3, r4 = sort([x1, x2, x3, x4])

    # Compute m = k^2
    m = ((r3 - r2) * (r4 - r1)) / ((r4 - r2) * (r3 - r1))

    # Calculate DOS
    prefactor = 2 / (π^2 * sqrt((t^2 - 4 * tp^2) * (r4 - r2) * (r3 - r1)))
    
    # Avoid exact division by zero if eps lands perfectly on the singularity
    if m >= 1.0
        return Inf
    end
        
    return prefactor * Elliptic.K(m)
end


## --- EXACT GAP ---

# Return band edges for t = 1.0
function dosBoundExact(params::physicalParameters)
    t = 1.0
    if params.d == 1
        return (-2.0 * t, 2.0 * t)
    elseif params.d == 2
        return (-4.0 * t - 4.0 * params.tprime, 4.0 * t - 4.0 * params.tprime)
    else
        error("Unsupported dimension d = $(params.d). Must be 1 or 2.")
    end
end


# Evaluates DOS at bare energy epsilon
function dosExact(epsilon::Real, params::physicalParameters)
    t = 1.0
    if params.d == 1
        return dos1Dlattice(epsilon, t)
    elseif params.d == 2
        return dos2Dlattice(epsilon, t, params.tprime)
    else
        return 0.0
    end
end

# Computes residual of the gap equation integrated over bare band energy
function gapResidualExact(delta, params::physicalParameters, bcsParams::bcsParameters; rtol=1e-8)
    mini, maxi = dosBoundExact(params)
    beta = 1.0 / params.T
    
    integrand(epsilon) = begin
        xi = epsilon - params.mu
        E = sqrt(xi^2 + delta^2)

        if E == 0.0
            return 0.0
        end

        dos_val = dosExact(epsilon, params)
        return (dos_val / E) * tanh(beta * E / 2.0)
    end
    
    val, _ = quadgk(integrand, mini, maxi, rtol=rtol)
    return (bcsParams.g / 4.0) * val - 1.0
end

# Solves for superconducting gap delta > 0
function gapExact(params::physicalParameters, bcsParams::bcsParameters; rtol=1e-7, max_iter=200)
    
    # Return 0 if we are above Tc (notice that RHS of self-consistent equation is decreasing with Δ)
    if gapResidualExact(1e-10, params, bcsParams; rtol=rtol) <= 0.0
        return 0.0
    end

    # Dynamically bracket the root using bandwidth as initial scale
    mini, maxi = dosBoundExact(params)
    delta_upper = 0.1 * (maxi - mini)
    while gapResidualExact(delta_upper, params, bcsParams; rtol=rtol) > 0.0
        delta_upper *= 2.0
        delta_upper > 100.0 * (maxi - mini) && error("Failed to bracket root: gap is unphysically large.")
    end

    # Root finding via bisection
    f(delta) = gapResidualExact(delta, params, bcsParams; rtol=rtol)
    return bissect(f, 1e-10, delta_upper, rtol; maxI=max_iter, mult=false)
end
