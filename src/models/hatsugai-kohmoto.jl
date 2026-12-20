## --- DESCRIPTION ---
# Exact results for the interacting Hatsugai-Kohmoto (HK) model.


## --- HELPER FUNCTIONS ---

# Compute the average occupation of a single state for the HK model
function occupationHK(x::Real, U::Real, beta::Real; kwargs...)
    
    # Extract kwargs
    cutoff = get(kwargs, :cutoff, 50.0)::Float64
    mult = get(kwargs, :mult, 1.0)::Float64

    # Zero temperature limit
    if beta > 1e12
        n = 0.0

        # Single-electron occupation
        if mult == 1.0
            n += 0.5 * (x <= 0.0)
            n += 0.5 * ((x + U) <= 0.0)

        # Doublon occupation
        else
            n += 1.0 * ((x + U) <= 0.0)
        end
        return n
    end

    # Arguments of exponentials
    arg_zk = -beta * x
    arg_zk1U = -beta * (x + U)
    arg_zk2U = -beta * (2.0 * x + U)

    # Clip to prevent overflow errors
    arg_zk = clamp(arg_zk, -700.0, 700.0)
    arg_zk1U = clamp(arg_zk1U, -700.0, 700.0)
    arg_zk2U = clamp(arg_zk2U, -700.0, 700.0)

    # Use the approximate formula for large arguments, otherwise exact
    if arg_zk > cutoff
        return 1.0 - mult / (2.0 + exp(arg_zk1U))
    else
        ezk = exp(arg_zk)
        return 1.0 - exp(log1p(mult * ezk) - log1p(2.0 * ezk + exp(arg_zk2U)))
    end
end


# Evaluate tanh(beta * x / 2) / (2x) safely for analytic limits
function tanhOverX(beta::Real, x::Real)
    if abs(x) < 1e-6
        return beta / 4.0
    else
        return tanh(beta * x / 2.0) / (2.0 * x)
    end
end


# Numerically stable Fermi-Dirac distribution
function stableFermi(beta::Real, x::Real)
    if x < 0.0
        return 1.0 / (1.0 + exp(beta * x))
    else
        return exp(-beta * x) / (1.0 + exp(-beta * x))
    end
end


# Compute cross terms for exact Tc calculations
function crossTerms(beta::Real, U::Real, xi::Real)

    # Difference (the singularity is at xi = -U/2)
    dif = xi - (-U / 2.0)

    if abs(dif) < 1e-6
        if beta * U / 2.0 > 50.0
            return 0.0
        else
            temp = exp(beta * U / 2.0)
            return beta * temp / (temp + 1.0)^2
        end
    else
        return (1.0 - stableFermi(beta, xi) - stableFermi(beta, xi + U)) / (2.0 * xi + U)
    end
end


## --- HK MODEL OBSERVABLES ---

# Compute the occupations for the Hatsugai-Kohmoto model
function getOccupationsHK(physParams::physicalParameters; kwargs...)

    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-10)::Float64

    # Unpack data
    U = physParams.U
    T = physParams.T
    mu = physParams.mu

    # Compute beta
    beta = abs(T) < Tsmall ? 1.0 / Tsmall : 1.0 / T

    # Get the energies from the non-interacting base
    ee = getEnergies(physParams; kwargs...)

    # Get the dispersion shifted by chemical potential
    xx = ee .- mu

    # Compute occupations efficiently using broadcasting
    nn = occupationHK.(xx, U, beta; kwargs...)

    return ee, nn
end


# Compute the DOS for the Hatsugai-Kohmoto model
function dosHKdiscrete(epsilon::Real, physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    eta = get(kwargs, :eta, 0.01)::Float64

    # Unpack data
    U = physParams.U
    mu = physParams.mu

    # Compute occupations
    ee, nn = getOccupationsHK(physParams; kwargs...)

    # Calculate DOS at epsilon
    dos = sum((1.0 .- nn) .* lorentzian.(epsilon .- ee, eta) .+ nn .* lorentzian.(epsilon .- (ee .+ U), eta))

    # Take into account spin degeneracy of 2 and normalization length(ee) (replaces L^d)
    return 2.0 * dos / length(ee)
end


# Compute the particle filling n for the HK model
function nHKdiscrete(physParams::physicalParameters; kwargs...)
    
    # Compute occupations
    ee, nn = getOccupationsHK(physParams; kwargs...)

    # Get the number of filled states
    return 2.0 * sum(nn) / length(ee)
end


# Compute the exact filling over a pre-defined mesh
function nfillingHK(U::Real, beta::Real, V::Int64, mesh_xk::AbstractArray; kwargs...)
    
    # Get the occupations
    nn = occupationHK.(mesh_xk, U, beta; kwargs...)

    return 2.0 * sum(nn) / V
end


# Compute the chemical potential for filling n by bisection
function muHKdiscrete(n::Real, physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    muHKtol = get(kwargs, :muHKtol, 1e-8)::Float64

    # If the band is completely empty or filled, return extreme chemical potentials
    if n <= 1e-14
        return -100.0
    elseif n >= 2.0 - 1e-14
        return 100.0
    end

    # Unpack data
    U = physParams.U
    T = physParams.T

    # Calculate the non-interacting extreme band edges
    mini, maxi = bandEdges(physParams)
    W = max(abs(mini), abs(maxi))
    
    # Estimate chemical potential range bounds
    mu_min = -W - 10.0 * abs(T) - 0.1
    mu_max =  W + U + 10.0 * abs(T) + 0.1

    # Find the correct delta via bissection function
    return bissect(mu_min, mu_max, muHKtol; mult=false) do muTest

        # Create test parameters
        physParamsTest = @set physParams.mu = muTest

        return nHKdiscrete(physParamsTest; kwargs...) - n
    end
end


# Compute the kinetic energy exactly for the HK model
function KtotHKdiscrete(x::Real, physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    inputType = get(kwargs, :inputType, "mu")::String

    if inputType == "n"
        # Get the chemical potential
        mu = muHKdiscrete(x, physParams; kwargs...)

    elseif inputType == "mu"
        # In this case x is the chemical potential
        mu = x
    else
        throw(ArgumentError("inputType must be 'n' or 'mu'"))
    end

    # Compute occupations
    ee, nn = getOccupationsHK(physParams; kwargs...)

    # Sum the kinetic energies weighted by occupation, normalized appropriately
    return 2.0 * sum(nn .* ee) / length(ee)
end


# Compute the grand potential and free energy for the HK model
function grandHKdiscrete(physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-10)::Float64

    # Unpack data
    U = physParams.U
    T = physParams.T
    mu = physParams.mu

    # Get temperature
    beta = abs(T) < Tsmall ? 1.0 / Tsmall : 1.0 / T

    # Compute occupations
    ee, nn = getOccupationsHK(physParams; kwargs...)

    # Get dispersion shifted by chemical potential
    xx = ee .- mu

    # Calculate grand energy
    grand = 0.0
    for xi in xx
        mini = min(0.0, xi, 2.0 * xi + U)
        grand += mini - T * log(exp(-beta * (0.0 - mini)) + 2.0 * exp(-beta * (xi - mini)) + exp(-beta * (2.0 * xi + U - mini)))
    end

    # Add back the chemical potential term for the free energy
    free = grand + mu * 2.0 * sum(nn)

    # Normalize by the number of k-points
    grand /= length(ee)
    free /= length(ee)

    return grand, free
end



# Compute the single-particle factor e^{-beta * xi} / Z_k for FM susceptibility safely
function spinFMsusTermHKdiscrete(xi::Real, U::Real, beta::Real)
    
    # Zero temperature limit (beta -> +∞)
    if beta > 1e12
        # Returns 1/2 for strictly singly occupied states
        if xi < 0.0 && (xi + U) > 0.0
            return 0.5
        else
            return 0.0
        end
    end
    
    # Arguments of exponentials
    arg1 = beta * xi
    arg2 = -beta * (xi + U)

    # Clip to prevent overflow errors
    arg1 = clamp(arg1, -700.0, 700.0)
    arg2 = clamp(arg2, -700.0, 700.0)

    # Return the exact numerically stable fraction
    return 1.0 / (exp(arg1) + 2.0 + exp(arg2))
end


# Compute the FM spin susceptibility for the Hatsugai-Kohmoto model
function spinFMsusHKdiscrete(physParams::physicalParameters; kwargs...)
    
    # Extract kwargs
    Tsmall = get(kwargs, :Tsmall, 1e-10)::Float64

    # Unpack data
    U = physParams.U
    T = physParams.T
    mu = physParams.mu

    # Compute beta
    beta = abs(T) < Tsmall ? 1.0 / Tsmall : 1.0 / T

    # Get the energies from the non-interacting base
    ee = getEnergies(physParams; kwargs...)

    # Get the dispersion shifted by chemical potential (xi_k)
    xx = ee .- mu

    # Compute the single-particle terms safely using broadcasting
    ss = spinFMsusTermHKdiscrete.(xx, U, beta)

    # Multiply by - β / 2Nc
    return -(beta / 2.0) * sum(ss) / length(ee)
end


# Helper to compute the thermal probabilities for empty, single, and double occupations
function spinQhelper(xi::Real, U::Real, beta::Real)

    # Exponent arguments
    arg0 = 0.0
    arg1 = -beta * xi
    arg2 = -beta * (2.0 * xi + U)
    
    # Shift by the maximum argument to prevent overflow errors in exp()
    m = max(arg0, arg1, arg2)
    
    w0 = exp(arg0 - m)
    w1 = exp(arg1 - m)
    w2 = exp(arg2 - m)
    
    # Note: the single-particle state is doubly degenerate (spin up/down)
    Z = w0 + 2.0 * w1 + w2
    
    # Return probabilities (e_k, s_k, d_k). 
    # Note: w1/Z represents a *single* spin species occupation.
    return w0/Z, w1/Z, w2/Z
end


# Compute the static spin susceptibility for the HK model for some finite momentum Q 
function spinQsusHKdiscrete(physParams::physicalParameters, Q::Tuple; kwargs...)
    
    # Extract kwargs
    tol = get(kwargs, :tol, 1e-8)::Float64
    Tsmall = get(kwargs, :Tsmall, 1e-12)::Float64
    
    # Unpack data
    d = physParams.d
    U = physParams.U
    T = physParams.T
    mu = physParams.mu

    # Compute beta safely for zero/low temperatures
    beta = abs(T) < Tsmall ? 1.0 / Tsmall : 1.0 / T

    # Get k-points and dispersion
    kk = getFBZkpoints(physParams; kwargs...)
    disp = dispersionGenerator(physParams; kwargs...)

    # Helper function to consistently shift k by Q depending on dimensionality
    function shift_k(k, Q, d)
        if d == 1
            return k + Q[1]
        elseif d == 2
            return (k[1] + Q[1], k[2] + Q[2])
        else
            throw(ArgumentError("Only d=1 and d=2 are supported."))
        end
    end

    # Accumulator
    sus = 0.0

    # Perform the sum over k-points
    for k in kk
        
        # Shifted k-point
        kQ = shift_k(k, Q, d)
        
        # Energy at k and k+Q
        xi1 = disp(k) - mu
        xi2 = disp(kQ) - mu
        
        # Thermal probabilities for k and k+Q
        e1, s1, d1 = spinQhelper(xi1, U, beta)
        e2, s2, d2 = spinQhelper(xi2, U, beta)
        
        # --- Term 1: Pole at xi1 - xi2 = 0 ---
        den1 = xi1 - xi2
        
        # Adiabatic contribution
        if abs(den1) > tol
            num1 = s1 * e2 - s2 * e1 + d1 * s2 - s1 * d2
            sus += num1 / den1
            
        # Isothermal correction
        else
            sus += -beta * s1 * (e1 + d1)
        end
        
        # --- Term 2: Pole at xi2 - xi1 = U  =>  xi1 - xi2 + U = 0 ---
        den2 = xi1 - xi2 + U
        
        # Adiabatic contribution
        if abs(den2) > tol
            num2 = d1 * e2 - s1 * s2
            sus += num2 / den2

        # Isothermal correction
        else
            sus += -beta * s1 * s2
        end
        
        # --- Term 3: Pole at xi2 - xi1 = -U  =>  xi1 - xi2 - U = 0 ---
        den3 = xi1 - xi2 - U
        
        # Adiabatic contribution
        if abs(den3) > tol
            num3 = s1 * s2 - e1 * d2
            sus += num3 / den3

        # Isothermal correction
        else
            sus += -beta * s1 * s2
        end
    end

    # Finally, apply the intensive 1/(2*Nc) normalization prefactor 
    return sus / (2.0 * length(kk))
end


# Compute the non-interacting susceptibility (chi0) for the HK model
function chi0HK(T::Real, physParams::physicalParameters, bcsParams::bcsParameters, mesh_xk::AbstractArray, mesh_kk::AbstractArray; kwargs...)
    
    # Unpack data
    U = physParams.U
    d = physParams.d
    scsym = bcsParams.scsym
    dwave = scsym == "d"

    # Get beta
    beta = 1.0 / T

    # Occupation numbers using the broadcasted scalar function
    mesh_nk = occupationHK.(mesh_xk, U, beta; kwargs...)

    # Compute l and u terms
    mesh_nu = mesh_nk
    mesh_nl = 1.0 .- mesh_nk

    mesh_xl = mesh_xk
    mesh_xu = mesh_xk .+ U

    # Compute form factor based on pairing symmetry
    if dwave && d == 2
        # mesh_kk contains tuples (kx, ky) in 2D
        Vk = map(k -> cos(k[1]) - cos(k[2]), mesh_kk)
    else
        Vk = ones(Float64, length(mesh_xk))
    end

    # Compute direct terms
    chi_ll = (Vk.^2) .* mesh_nl .* mesh_nl .* tanhOverX.(beta, mesh_xl)
    chi_uu = (Vk.^2) .* mesh_nu .* mesh_nu .* tanhOverX.(beta, mesh_xu)

    # Compute cross terms
    chi_ul = (Vk.^2) .* 2.0 .* mesh_nl .* mesh_nu .* crossTerms.(beta, U, mesh_xl)
    
    # Sum and normalize by the number of k-points (replaces V)
    return (sum(chi_ll) + sum(chi_uu) + sum(chi_ul)) / length(mesh_xk)
end


# Compute Tc for pair susceptibility
"""
    exactTc(physParams, bcsParams; kwargs...)

Computes Tc using finite temperature values of nk.

Optional kwargs:
- `Tc_eps`: The multiplicative error on the critical temperature (default: 1e-2)
- `Tc_min`: Lower bound for Tc search (default: 1e-7)
- `Tc_max`: Upper bound for Tc search (default: 1e-1)
"""
function exactTc(physParams::physicalParameters, bcsParams::bcsParameters; kwargs...)
    
    # Extract kwargs
    Tc_eps = get(kwargs, :Tc_eps, 1e-2)::Float64
    Tc_min = get(kwargs, :Tc_min, 1e-7)::Float64
    Tc_max = get(kwargs, :Tc_max, 1e-1)::Float64

    # Unpack data
    mu = physParams.mu
    U = physParams.U
    d = physParams.d
    g = bcsParams.g

    # Get the k-points mesh
    mesh_kk = getFBZkpoints(physParams; kwargs...)

    # Get the dispersion shifted by chemical potential
    mesh_xk = getEnergies(physParams; kwargs...) .- mu
    
    # Compute Tc using the package's bissect method with multiplicative error
    Tc = 0.0
    try
        Tc = bissect(Tc_min, Tc_max, Tc_eps; mult=true) do Ttest
            return chi0HK(Ttest, physParams, bcsParams, mesh_xk, mesh_kk; kwargs...) - 1.0 / g
        end
    catch e
        # bissect throws an ArgumentError when it cannot find a root (e.g. no SC phase): then Tc = 0.
        # Any other error is a real bug, so we let it through instead of hiding it.
        e isa ArgumentError || rethrow()
        Tc = 0.0
    end

    # Get corresponding beta
    betaTc = Tc == 0.0 ? 1e14 : 1.0 / Tc

    # Get total occupation at Tc
    nfill = nfillingHK(U, betaTc, length(mesh_xk), mesh_xk; kwargs...)

    # Construct and return the output dictionary
    outputs = Dict{String, Float64}(
        "n"  => nfill,
        "x"  => 1.0 - nfill,
        "Tc" => Tc 
    )

    return outputs
end
