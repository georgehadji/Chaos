# Criteria 6 to 10: conservation of the truncated modified Hamiltonian

@testset "AC6 change in one step" begin
    setprecision(BigFloat, SH_BITS) do
        T = BigFloat; f = ForcedPendulum((sqrt(big"5") - 1) / 2, big"0.1"); rng = StableRNG(sh_seed(6))
        Z = [SVector{4, T}((6 .* rand(rng, 3) .- 3)..., 0) for _ in 1:20]
        for (m, orders) in ((SymplecticEuler(T, :DK), 2:6), (Leapfrog(T, :DKD), (3, 3, 5, 5, 7)), (Leapfrog(T, :KDK), (3, 3, 5, 5, 7)), (SABA(T, 2), (3, 3, 5, 5, 7)),
                            (ForestRuth(T), (5, 5, 5, 5, 7)), (SABAC(T, 2), (5, 5, 5, 5, 7)))
            for power in 0:4
                errs = map((big"0.0625", big"0.03125")) do h
                    S = ModifiedHamiltonian(m, f, h; power = power)
                    maximum(abs(modified_hamiltonian(S, advance(m, f, z, h)) - modified_hamiltonian(S, z)) for z in Z)
                end
                @test abs(log2(errs[1] / errs[2]) - orders[power + 1]) <= 0.3
            end
        end
    end
end

@testset "AC7 exact flow of the truncated modified Hamiltonian" begin
    setprecision(BigFloat, SH_BITS) do
        T = BigFloat; f = ForcedPendulum((sqrt(big"5") - 1) / 2, big"0.1"); z = SVector(big"1.3", big"0.7", big"0.9", big"0.2")
        for (m, orders) in ((Leapfrog(T, :DKD), (3, 5, 7)), (Leapfrog(T, :KDK), (3, 5, 7)), (ForestRuth(T), (5, 5, 7)), (SABAC(T, 2), (5, 5, 7)))
            for (j, power) in enumerate((0, 2, 4))
                errs = map((big"0.125", big"0.0625")) do h
                    S = ModifiedHamiltonian(m, f, h; power = power)
                    maximum(abs, advance(m, f, z, h) - sh_flow(y -> modified_hamiltonian(S, y), z, h))
                end
                @test abs(log2(errs[1] / errs[2]) - orders[j]) <= 0.2
            end
        end
    end
end

@testset "AC8 long orbits: order of the largest deviation" begin
    f = ForcedPendulum(3.0, 0.2); z = Float64.(sh_z0())
    for (m, orders) in ((Leapfrog(Float64, :DKD), (2, 4, 6)), (Leapfrog(Float64, :KDK), (2, 4, 6)), (SABAC(Float64, 2), (4, 4, 6)), (ForestRuth(Float64), (4, 4, 6)))
        for (j, power) in enumerate((0, 2, 4))
            errs = [energy_deviation(ModifiedHamiltonian(m, f, 2pi / (3 * N); power = power), z, 100 * N).largest for N in (32, 64)]
            @test abs(log2(errs[1] / errs[2]) - orders[j]) <= 0.15
        end
    end
end

@testset "AC9, AC10 no drift, and the gain in the stochastic layer" begin
    f = ForcedPendulum(3.0, 0.2); h = 2pi / 48
    for m in (Leapfrog(Float64, :KDK), SABAC(Float64, 2))
        dev = [energy_deviation(ModifiedHamiltonian(m, f, h; power = power), z, 16 * per).largest for power in (0, 2, 4), z in sh_layer_starts(), per in (200, 2000)]
        @test all(dev[:, :, 2] .<= 1.5 .* dev[:, :, 1])
        if m isa SplittingMethod                                                   # criterion 10, the orbit in the layer
            @test dev[1, 2, 2] >= 50 * dev[2, 2, 2] && dev[1, 2, 2] >= 2000 * dev[3, 2, 2]
        end
    end
end

@testset "AC9 the deviation is read at the ends of steps" begin
    f = ForcedPendulum(3.0, 0.2); m = Leapfrog(Float64, :KDK); h = 0.1; S = ModifiedHamiltonian(m, f, h); z = SVector(0.5, 0.3, 0.2, 0.0)
    y = z; big_dev = 0.0; last_dev = 0.0
    for _ in 1:50
        y = advance(m, f, y, h); last_dev = abs(modified_hamiltonian(S, y) - modified_hamiltonian(S, z)); big_dev = max(big_dev, last_dev)
    end
    r = energy_deviation(S, z, 50)
    @test keys(r) === (:largest, :last)
    @test abs(r.largest - big_dev) <= 32 * eps() && abs(r.last - last_dev) <= 32 * eps()
end
