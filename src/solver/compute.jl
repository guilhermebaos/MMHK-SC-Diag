## --- FIND MU ---
function boundMu(physParams::physicalParameters)
    
    # Unpack data
    U = physParams.U
    T = physParams.T
    
    # Boundaries for nMMHK = 1, assuming U > 0
    mu_min, mu_max = bandEdges(physParams)
    mu_max += U

    # Safety margin for finite T
    mu_safe = (T < 1e-2 ? 10*T : 2*T)
    mu_min -= mu_safe
    mu_max += mu_safe

    return mu_min, mu_max
end

function computeMu(nTarget::Float64, sysParams::systemParameters; kwargs...)
    
    # Extract kwargs
    zerog = get(kwargs, :zerog, false)::Bool

    mu_eps = get(kwargs, :compute_mu_eps, 1e-3)::Float64
    mu_min = get(kwargs, :compute_mu_min, 0.0)::Float64
    mu_max = get(kwargs, :compute_mu_max, 0.0)::Float64
    
    # Unpack data
    physParams = sysParams.physParams
    bcsParams = sysParams.bcsParams

    # Automatically set boundaries for mu
    if mu_min == mu_max
        mu_min, mu_max = boundMu(physParams)
    end

    # Compute for g = 0
    zerog = bcsParams.g == 0 ? true : zerog
    if zerog
        sysParams = @set sysParams.bcsParams.g = 0.0
    end

    # Bissect for mu
    mu_target = bissect(mu_min, mu_max, mu_eps) do mu_test
                    # Update parameters
                    sysParamsTest = @set sysParams.physParams.mu = mu_test

                    # Get the filling at this mu
                    res, res_arr = if zerog
                        solveMain(sysParamsTest; kwargs...)
                    else
                        computeDelta(sysParamsTest; kwargs...)
                    end

                    return res["n"] - nTarget

                end


    # Return mu
    return mu_target
end


## --- FIND DELTA ---

# The free energy can have two minima, one at Δ = 0 and one at larger delta,
# therefore we compare the free energy for a converged delta starting from a large Δ₀
# to the free energy of Δ = 0, and pick the lowest of the two.
function computeDelta(sysParams::systemParameters; kwargs...)
    
    # Extract kwargs
    delta_large = get(kwargs, :delta_large, 0.1)::Float64

    # Run the solver starting with a large Δ
    output_large, out_arr_large = solveMain(sysParams; kwargs..., delta_start=delta_large)

    # Run the solver for Δ = 0
    output_zero, out_arr_zero = solveMain(sysParams; kwargs..., delta_start=0.0, forceBCS=false)

    # Compare grand potentials
    grand_large = output_large["grand"]
    grand_zero = output_zero["grand"]

    if grand_large < grand_zero
        return output_large, out_arr_large
    else
        return output_zero, out_arr_zero
    end
end
