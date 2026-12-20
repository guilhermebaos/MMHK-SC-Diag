## --- IMPORT THE MODULE ---
using Revise
using MMHKDiag


## --- OTHER IMPORTS ---
using Accessors
using Test


# Skip most tests
fastTest = false

for forceBCS in [false, true]

    @testset "Non-Interacting Models $(forceBCS ? "with BCS" : "without BCS")" begin
            
        # Number of tests
        numTests = forceBCS ? 25 : 200
        numTests = fastTest ? 4 : numTests

        # Parameters
        U = 0.0
        T = 0.0
        omega_num = 100
        bcsParams = bcsParameters(0.0, "s")
        
        dmin = 2
        dmax = 2

        Ncmin = 40
        Ncmax = 400

        nMMmin = 1
        nMMmax = forceBCS ? 2 : 4

        clusterNumMin = 1
        clusterNumMax = 2
        
        tprimemin = 0.0
        tprimemax = 0.4

        # Error tolerances
        eps_n = 1e-10
        eps_kTot = 1e-10
        eps_dos = 1e-10
        eps_spin = 1e-10

        for _ in 1:numTests
            # Generate a random chemical potential in [-2.0, 2.0]
            mu = (rand() - 0.5) * 4

            # Pick a random d
            d = Int(floor(rand() * (dmax - dmin + 1))) + dmin

            # Pick a random nMMHK
            nMMHK = Int(floor(rand() * (nMMmax - nMMmin + 1))) + nMMmin
            
            # Generate a random tprime
            tprime = rand() * (tprimemax - tprimemin) + tprimemin

            # Pick a random clusterNum
            clusterNum = (d == 1 || nMMHK != 2) ? 1 : Int(floor(rand() * (clusterNumMax - clusterNumMin + 1))) + clusterNumMin

            if d == 2 && nMMHK == 3
                nMMHK = 2
            end
            
            # Generate a random lattice size
            Nc = Int(floor(rand() * (Ncmax - Ncmin + 1))) + Ncmin
            L = floor(Nc^(1/d))
            eta = 10 / L

            # Create the parameters for this problem
            physParams = physicalParameters(nMMHK, clusterNum, mu, U, d, tprime, L, T)
            sysParams = systemParameters(physParams, bcsParams)

            # Use the solver
            output, output_arr = solveMain(sysParams; eta=eta, omega_num=omega_num, forceBCS=forceBCS, delta_start=0.0)

            # Get the correct number of cells
            Nc = output["Nc"]
            physParams = @set physParams.L = if d == 1
                Nc
            else
                if nMMHK == 2
                    L
                else
                    floor(Nc^(1/d))
                end
            end

            # Compute DOS
            dd = [dosDiscrete(omega + mu, physParams; eta=eta) for omega in output_arr["oo"]]

            # Check that the chemical potential and kinetic energy are correct
            @test isapprox(output["n"], nDiscrete(mu, physParams), atol=eps_n)
            @test isapprox(output["Ktot"], KtotDiscrete(mu, physParams; inputType="mu"), atol=eps_kTot)
            
            # Check the DOS
            @test isapprox(output_arr["aa"], dd, atol=eps_dos)
        end
    end


    @testset "HK Models $(forceBCS ? "with BCS" : "without BCS")" begin
            
        # Number of tests
        numTests = forceBCS ? 50 : 50
        numTests = fastTest ? 4 : numTests

        # Parameters
        nMMHK = 1
        clusterNum = 1
        U = 0.0
        omega_num = 100
        bcsParams = bcsParameters(0.0, "s")
        
        dmin = 1
        dmax = 2

        Umin = 0
        Umax = 9

        Tmin = 1e-14
        Tmax = 0.1

        Ncmin = 40
        Ncmax = 400
        
        tprimemin = 0.0
        tprimemax = 0.4

        # Error tolerances
        eps_n = 1e-10
        eps_mu = 1e-10
        eps_kTot = 1e-10
        eps_dos = 1e-10
        eps_spin = 1e-10

        for _ in 1:numTests
            # Generate a random chemical potential in [-2.0, 2.0]
            mu = (rand() - 0.5) * 4

            # Pick a random d
            d = Int(floor(rand() * (dmax - dmin + 1))) + dmin

            # Generate a random U
            U = rand() * (Umax - Umin) + Umin
            
            # Generate a random T
            T = rand() * (Tmax - Tmin) + Tmin

            # Generate a random tprime
            tprime = rand() * (tprimemax - tprimemin) + tprimemin
            
            # Generate a random lattice size
            Nc = Int(floor(rand() * (Ncmax - Ncmin + 1))) + Ncmin
            L = floor(Nc^(1/d))
            eta = 10 / L

            # Create the parameters for this problem
            physParams = physicalParameters(nMMHK, clusterNum, mu, U, d, 0.0, L, T)
            sysParams = systemParameters(physParams, bcsParams)

            # Use the solver
            output, output_arr = solveMain(sysParams; eta=eta, omega_num=omega_num, forceBCS=forceBCS, delta_start=0.0)

            # Get the correct number of cells
            Nc = output["Nc"]
            physParams = @set physParams.L = if d == 1
                Nc
            else
                if nMMHK == 2
                    L
                else
                    floor(Nc^(1/d))
                end
            end

            # Compute DOS
            dd = [dosHKdiscrete(omega + mu, physParams; eta=eta) for omega in output_arr["oo"]]

            # Check that the chemical potential and kinetic energy are correct
            @test isapprox(output["n"], nHKdiscrete(physParams), atol=eps_n)
            @test isapprox(output["Ktot"], KtotHKdiscrete(mu, physParams; inputType="mu"), atol=eps_kTot)
            
            # Check the DOS
            @test isapprox(output_arr["aa"], dd, atol=eps_dos)

            # Check the FM spin susceptibility
            @test isapprox(output["spinFM"], spinFMsusHKdiscrete(physParams), atol=eps_spin)

            # Check that our mu-finder gives the correct result
            mu_test = computeMu(output["n"], sysParams, compute_mu_eps=eps_mu/10)
            physParamsTest = @set physParams.mu = mu_test
            @test isapprox(output["n"], nHKdiscrete(physParamsTest), atol=eps_n)

            # Check free energy
            grand, free = grandHKdiscrete(physParams)
            @test isapprox(output["grand"], grand)
            @test isapprox(output["free"], free)
        end
    end


    @testset "Momentum-Mixing $(forceBCS ? "with BCS" : "without BCS")" begin
            
        # Number of tests
        numTests = forceBCS ? 40 : 200
        numTests = fastTest ? 5 : numTests

        # Parameters
        nMMHK = forceBCS ? 2 : 4
        clusterNum = 1
        U = 0.0
        omega_num = 100
        bcsParams = bcsParameters(0.0, "s")
        
        dmin = 1
        dmax = 2

        Tmin = 1e-14
        Tmax = 0.1

        Ncmin = 80
        Ncmax = 600

        nMMmin = 1
        nMMmax = 3

        clusterNumMin = 1
        clusterNumMax = 2
        
        tprimemin = 0.0
        tprimemax = 0.4

        # Error tolerances
        eps_n = 1e-10
        eps_mu = 1e-10
        eps_kTot = 1e-10
        eps_dos = 1e-10
        eps_spin = 1e-10

        for _ in 1:numTests
            # Generate a random chemical potential in [-2.0, 2.0]
            mu = (rand() - 0.5) * 4

            # Pick a random d
            d = Int(floor(rand() * (dmax - dmin + 1))) + dmin
            
            # Generate a random T
            T = rand() * (Tmax - Tmin) + Tmin

            # Generate a random tprime
            tprime = rand() * (tprimemax - tprimemin) + tprimemin
            
            # Generate a random lattice size
            Nc = Int(floor(rand() * (Ncmax - Ncmin + 1))) + Ncmin
            L = floor(Nc^(1/d))
            eta = 10 / L

            # Create the parameters for this problem
            physParams = physicalParameters(nMMHK, clusterNum, mu, U, d, tprime, L, T)
            sysParams = systemParameters(physParams, bcsParams)
            

            # Create parameters for run2

            # Pick a random nMMHK
            nMMHK2 = Int(floor(rand() * (nMMmax - nMMmin + 1))) + nMMmin

            # Pick a random clusterNum
            clusterNum2 = (d == 1 || nMMHK2 != 2) ? 1 : Int(floor(rand() * (clusterNumMax - clusterNumMin + 1))) + clusterNumMin

            if d == 2 && nMMHK2 == 3
                nMMHK2 = 2
            end

            # Ensure Nc is a multiple of both nMMHK
            Nc = floor(Nc / (nMMHK * nMMHK2)) * (nMMHK * nMMHK2)

            # Setup run2
            sysParams2 = @set sysParams.physParams.L = floor(Nc^(1/d))
            sysParams2 = @set sysParams2.physParams.nMMHK = nMMHK2
            sysParams2 = @set sysParams2.physParams.clusterNum = clusterNum2

            # Compute run2 first because it is cheaper
            output2, output_arr2 = solveMain(sysParams2; eta=eta, omega_num=omega_num, forceBCS=forceBCS, delta_start=0.0)


            # Make sure that run1 gives the same Nc
            sysParams = @set sysParams.physParams.L = floor(output2["Nc"]^(1/d))
            NkCompute, Nk, Nc, chunks = getkpoints(sysParams.physParams, forceBCS)

            if Nc != output2["Nc"]
                continue
            end

            # Use the solver
            output, output_arr = solveMain(sysParams; eta=eta, omega_num=omega_num, forceBCS=forceBCS, delta_start=0.0)
            
            # println("\nnMMHK=$(nMMHK) and clusterNum=$(clusterNum)")
            # println("nMMHK2=$(nMMHK2) and clusterNum2=$(clusterNum2)")

            # Check that the chemical potential and kinetic energy match
            @test isapprox(output["n"], output2["n"], atol=eps_n)
            @test isapprox(output["Ktot"], output2["Ktot"], atol=eps_kTot)
            
            # Check the DOS
            @test isapprox(output_arr["aa"], output_arr2["aa"], atol=eps_dos)

            # Check the FM spin susceptibility
            @test isapprox(output["spinFM"], output2["spinFM"], atol=eps_spin)

            # Check the AFM spin susceptibility
            if nMMHK2 == 2 && (clusterNum2 == clusterNum)
                @test isapprox(output["spinAFM"], output2["spinAFM"], atol=eps_spin)
            end

            # Check free energy
            @test isapprox(output["grand"], output2["grand"])
            @test isapprox(output["free"], output2["free"])
        end
    end
end


@testset "Does forceBCS=true equal forceBCS=false" begin
        
    # Number of tests
    numTests = fastTest ? 5 : 100

    # Parameters
    omega_num = 100
    bcsParams = bcsParameters(0.0, "s")
    
    dmin = 1
    dmax = 2
    
    Umin = 0
    Umax = 9

    Tmin = 1e-14
    Tmax = 0.1

    Ncmin = 80
    Ncmax = 800

    nMMmin = 1
    nMMmax = 2

    clusterNumMin = 1
    clusterNumMax = 2
    
    tprimemin = 0.0
    tprimemax = 0.4

    # Error tolerances
    eps_n = 1e-10
    eps_mu = 1e-10
    eps_kTot = 1e-10
    eps_dos = 1e-10
    eps_spin = 1e-10
    eps_free = 1e-12

    for _ in 1:numTests
        
        # Pick a random nMMHK
        nMMHK = Int(floor(rand() * (nMMmax - nMMmin + 1))) + nMMmin

        # Generate a random chemical potential in [-2.0, 2.0]
        mu = (rand() - 0.5) * 4

        # Pick a random d
        d = Int(floor(rand() * (dmax - dmin + 1))) + dmin

        # Pick a random clusterNum
        clusterNum = (d == 1 || nMMHK != 2) ? 1 : Int(floor(rand() * (clusterNumMax - clusterNumMin + 1))) + clusterNumMin
        
        # Generate a random U
        U = rand() * (Umax - Umin) + Umin

        # Generate a random T
        T = rand() * (Tmax - Tmin) + Tmin

        # Generate a random tprime
        tprime = rand() * (tprimemax - tprimemin) + tprimemin
        
        # Generate a random lattice size
        Nc = Int(floor(rand() * (Ncmax - Ncmin + 1))) + Ncmin
        L = floor(Nc^(1/d))
        eta = 10 / L

        # Create the parameters for this problem
        physParams = physicalParameters(nMMHK, clusterNum, mu, U, d, tprime, L, T)
        sysParams = systemParameters(physParams, bcsParams)

        # Use the solver
        output, output_arr = solveMain(sysParams; eta=eta, omega_num=omega_num, forceBCS=false, delta_start=0.0)
        output2, output_arr2 = solveMain(sysParams; eta=eta, omega_num=omega_num, forceBCS=true, delta_start=0.0)

        # Check that the chemical potential and kinetic energy match
        @test isapprox(output["n"], output2["n"], atol=eps_n)
        @test isapprox(output["Ktot"], output2["Ktot"], atol=eps_kTot)
        
        # Check the DOS
        @test isapprox(output_arr["aa"], output_arr2["aa"], atol=eps_dos)

        # Check the FM spin susceptibility
        @test isapprox(output["spinFM"], output2["spinFM"], atol=eps_spin)

        # Check the AFM spin susceptibility
        @test isapprox(output["spinAFM"], output2["spinAFM"], atol=eps_spin)

        # Check free energy
        @test isapprox(output["grand"], output2["grand"], atol=eps_free)
        @test isapprox(output["free"], output2["free"], atol=eps_free)
    end
end
