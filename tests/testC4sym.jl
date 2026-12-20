## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag


## --- OTHER IMPORTS ---
using Accessors
using Test


# Skip most tests
fastTest = false


for forceBCS in [false, true]

    @testset "Checking symmetry $(forceBCS ? "with BCS" : "without BCS")" begin
                
        # Number of tests
        numTests = fastTest ? 5 : 100

        # Parameters
        omega_num = 100
        
        dmin = 1
        dmax = 2

        Tmin = 0.0
        Tmax = 1e-12

        Umin = 0.0
        Umax = 10.0

        gmin = forceBCS ? 1.0 : 0.0
        gmax = forceBCS ? 2.0 : 0.0

        Ncmin = 200
        Ncmax = 500

        nMMmin = 1
        nMMmax = forceBCS ? 2 : 4

        clusterNumMin = 1
        clusterNumMax = 2
        
        tprimemin = 0.0
        tprimemax = 0.4

        # SC Error tolerances
        delta_start = 0.3
        delta_conv = 1e-4
        delta_err = 1 * delta_conv
        
        # Error tolerances
        eps_n = 1e-10
        eps_mu = 1e-10
        eps_kTot = 1e-10
        eps_dos = 1e-10
        eps_spin = 1e-6
        eps_free = 1e-10
        eps_delta = 1e-10

        for _ in 1:numTests
            # Generate a random chemical potential in [-2.0, 2.0]
            mu = (rand() - 0.5) * 4

            # Pick a random d
            d = Int(floor(rand() * (dmax - dmin + 1))) + dmin

            # Generate a random T
            T = rand() * (Tmax - Tmin) + Tmin

            # Generate a random U
            U = rand() * (Umax - Umin) + Umin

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
            outputNOsym, output_arrNOsym = solveMain(sysParams; eta=eta, omega_num=omega_num, delta_conv=delta_conv, delta_start=delta_start, rotsym=false)

            # println("\nnMMHK=$(nMMHK) and clusterNum=$(clusterNum) and d=$(d) and L=$(L)")

            # Check that the chemical potential and kinetic energy match
            @test isapprox(output["n"], outputNOsym["n"], atol=eps_n)
            @test isapprox(output["Ktot"], outputNOsym["Ktot"], atol=eps_kTot)
            
            # Check the DOS
            @test isapprox(output_arr["aa"], output_arrNOsym["aa"], atol=eps_dos)

            # Check the spin susceptibility
            @test (abs(output["spinFM"]) > 1e6) || isapprox(output["spinFM"], outputNOsym["spinFM"], rtol=eps_spin)
            @test (abs(output["spinAFM"]) > 1e6) || isapprox(output["spinAFM"], outputNOsym["spinAFM"], rtol=eps_spin)

            # Just send warnings
            !isapprox(output["spinFM"], outputNOsym["spinFM"], rtol=eps_spin) && @warn "Fail for large spinFM!"
            !isapprox(output["spinAFM"], outputNOsym["spinAFM"], rtol=eps_spin) && @warn "Fail for large spinAFM!"

            # Check free energy
            @test isapprox(output["grand"], outputNOsym["grand"], atol=eps_free)
            @test isapprox(output["free"], outputNOsym["free"], atol=eps_free)

            # Check Delta
            @test isapprox(output["deltaAbs"], outputNOsym["deltaAbs"], atol=delta_err)
        end
    end
end
