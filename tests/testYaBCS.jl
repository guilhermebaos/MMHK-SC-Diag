## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag


## --- OTHER IMPORTS ---
using Accessors
using Test


# Skip most tests
fastTest = false


@testset "Momentum-Mixing SC with U = 0" begin
            
    # Number of tests
    numTests = fastTest ? 5 : 200

    # Parameters
    U = 0.0
    omega_num = 100
    
    dmin = 1
    dmax = 2

    Tmin = 0.0
    Tmax = 1e-12

    gmin = 1.0
    gmax = 2.0

    Ncmin = 200
    Ncmax = 500

    nMMmin = 1
    nMMmax = 2

    clusterNumMin = 1
    clusterNumMax = 2
    
    tprimemin = 0.0
    tprimemax = 0.4

    # Error tolerances
    delta_start = 0.3
    delta_conv = 1e-4
    delta_err = 1 * delta_conv

    for _ in 1:numTests
        # Generate a random chemical potential in [-2.0, 2.0]
        mu = (rand() - 0.5) * 4

        # Pick a random d
        d = Int(floor(rand() * (dmax - dmin + 1))) + dmin

        # Generate a random T
        T = rand() * (Tmax - Tmin) + Tmin

        # Generate a random tprime
        tprime = rand() * (tprimemax - tprimemin) + tprimemin
        
        # Generate a random BCS coupling
        g = rand() * (gmax - gmin) + gmin

        # Choose a random symmetry
        scsym = d == 1 ? "s" : (rand() < 0.5 ? "s" : "d")

        # Pick a random nMMHK
        nMMHK = Int(floor(rand() * (nMMmax - nMMmin + 1))) + nMMmin
        if d == 2 && nMMHK == 3
            nMMHK = 2
        end
        
        # Pick a random clusterNum
        clusterNum = (d == 1 || nMMHK != 2) ? 1 : Int(floor(rand() * (clusterNumMax - clusterNumMin + 1))) + clusterNumMin

        # Generate a random lattice size
        Nc = Int(floor(rand() * (Ncmax - Ncmin + 1))) + Ncmin
        L = floor(Nc^(1/d))
        eta = 10 / L

        # Create the parameters for this problem
        physParams = physicalParameters(nMMHK, clusterNum, mu, U, d, tprime, L, T)
        bcsParams = bcsParameters(g, scsym)
        sysParams = systemParameters(physParams, bcsParams)

        # Use the solver
        output, output_arr = solveMain(sysParams; eta=eta, omega_num=omega_num, delta_conv=delta_conv, delta_start=delta_start)

        # Debugging
        # println("\n\nTest for scsym=$scsym, d=$d, n=$nMMHK, T=$T, cluster=$clusterNum and g=$g:")
        # println("Delta on last iter: $(output["deltaAbs"])")
        # println("Residue on last iter: $(output["deltaRes"])")
        # println("Number of iterations: $(output["deltaIter"])")

        # Get the correct number of cells
        Nc_out = output["Nc"]
        physParamsTest = @set physParams.L = if d == 1
            Nc_out
        else
            if nMMHK == 2
                L
            else
                floor(Nc_out^(1/d))
            end
        end

        # Get the discrete gap
        delta_exact = gapDiscrete(physParamsTest, bcsParams; delta_conv=delta_conv)

        # Show results
        # println("\ndelta_exact = $(delta_exact)")
        # println("output[deltaAbs] = $(output["deltaAbs"])")

        # Test that the gap matches within the convergence tolerance
        @test isapprox(output["deltaAbs"], delta_exact, atol=delta_err)
    end
end
