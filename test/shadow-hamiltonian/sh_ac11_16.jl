# Criteria 11 to 16: invariant part, effective system, rounding, contracts

@testset "AC11 invariant coefficients" begin
    r = shadow_coefficients([1 // 2, 1 // 2], [1 // 1, 0 // 1]); s = shadow_coefficients([0 // 1, 1 // 1, 0 // 1], [1 // 2, 1 // 2, 0 // 1])
    @test r.b + r.w == s.b + s.w == 1 // 24
    @test invariant_part(Leapfrog(Float64, :DKD)).power == 2 && abs(invariant_part(Leapfrog(Float64, :KDK)).beta - 1 / 24) <= 4 * eps()
    setprecision(BigFloat, SH_BITS) do
        @test abs(invariant_part(SABA(BigFloat, 2)).beta - (2 - sqrt(big"3")) / 24) <= 1e-70
        for m in (ForestRuth(BigFloat), PEFRL(BigFloat), SABAC(BigFloat, 2), ABA864(BigFloat))
            i = invariant_part(m); c = shadow_coefficients(m)
            @test keys(i) === (:power, :beta, :g2, :g3) && i.power == 4 && i.beta == 0
            @test abs(i.g2 - (3 * c.e1 + c.e2 + c.e4)) <= 1e-70 && abs(i.g3 - (c.e3 + c.e4)) <= 1e-70
        end
        for m in (SymplecticEuler(BigFloat, :DK), Ruth3(BigFloat))                  # odd orders: the leading term is a total derivative
            i = invariant_part(m); @test i.power == nominal_order(m) && i.beta == i.g2 == i.g3 == 0
        end
    end
end

@testset "AC12 the two leapfrogs are conjugate" begin
    setprecision(BigFloat, SH_BITS) do
        T = BigFloat; f = ForcedPendulum(big"3.0", big"0.2"); phi = big"0.3"
        for N in (16, 32), q in (big"0.0", T(pi))
            half = T(pi) / N                                                       # omega h / 2
            @test abs(sh_trace(PeriodMap(Leapfrog(T, :KDK), f, phi, N), q) - sh_trace(PeriodMap(Leapfrog(T, :DKD), f, phi + half, N), q)) <= 1e-25
        end
    end
end

@testset "AC13 effective system: period map" begin
    setprecision(BigFloat, SH_BITS) do
        T = BigFloat; f = ForcedPendulum(big"3.0", big"0.2"); ref = SofroniouSpaletta10(T); m = Leapfrog(T, :KDK); phi = big"0.0"
        for q in (big"0.0", T(pi))
            exact = sh_trace(PeriodMap(ref, f, phi, 40), q)
            r = map((16, 32, 64)) do N
                eff = effective_flow(m, f, 2 * T(pi) / (3 * N))
                a = sh_trace(PeriodMap(m, f, phi, N), q); b = sh_trace(PeriodMap(ref, eff, phi, 40), q)
                (err = Float64(abs(a - b)), gain = Float64((a - exact) / (b - exact)))
            end
            @test all(abs.(sh_slopes([x.err for x in r]) .- 4) .<= 0.1)
            @test abs(r[1].gain - 1) <= 0.005
        end
    end
end

@testset "AC13 effective system: a separable flow like the others" begin
    rng = StableRNG(sh_seed(13)); h = 0.2
    for (f, D) in ((ForcedPendulum(3.0, 0.2), 4), (Pendulum(0.7), 2), (HarmonicOscillator(SVector(1.3)), 2)), m in (Leapfrog(Float64, :KDK), SABA(Float64, 2))
        g = effective_flow(m, f, h); s = h^2 * invariant_part(m).beta; n = D ÷ 2
        @test g isa AbstractSeparableFlow && isbitstype(typeof(g)) && dimension(g) == D
        for _ in 1:50
            z = SVector{D}(6 .* rand(rng, D) .- 3); x = z[SVector{n}(1:n)]
            @test abs(hamiltonian(g, z) - hamiltonian(f, z) - s * shadow_functions(f, z).W) <= 16 * eps() * max(1, abs(hamiltonian(f, z)))
            @test maximum(abs, hamiltonian_gradient(g, z) - ForwardDiff.gradient(y -> hamiltonian(g, y), z)) <= 64 * eps()
            @test maximum(abs, force_jacobian(g, x) - ForwardDiff.jacobian(y -> force(g, y), x)) <= 64 * eps()
            @test drift(g, z, 0.1) == drift(f, z, 0.1)
        end
    end
end

@testset "AC14 pendulum: centre frequency and saddle rate" begin
    setprecision(BigFloat, SH_BITS) do
        f = Pendulum(big"1.0")
        for m in (Leapfrog(BigFloat, :DKD), Leapfrog(BigFloat, :KDK))
            errs = map((big"0.2", big"0.1")) do h
                g = effective_flow(m, f, h)
                (abs(sqrt(force_jacobian(g, SVector(big"0.0"))[1]) - 2 * asin(h / 2) / h), abs(sqrt(-force_jacobian(g, SVector(BigFloat(pi)))[1]) - 2 * asinh(h / 2) / h))
            end
            @test all(abs(log2(errs[1][j] / errs[2][j]) - 4) <= 0.1 for j in 1:2)
        end
    end
end

@testset "AC15 rounding of the correction" begin
    f = ForcedPendulum(3.0, 0.2); m = Leapfrog(Float64, :KDK); S = ModifiedHamiltonian(m, f, 0.25); rng = StableRNG(sh_seed(15)); worst = 0.0
    setprecision(BigFloat, SH_BITS) do
        c = sh_leapfrog(BigFloat, :KDK); h = big"0.25"; e = big(0.2)
        for _ in 1:3000
            z = SVector{4}(6 .* rand(rng, 4) .- 3)
            r = shadow_functions(ForcedPendulum(big(3.0), e), big.(z))
            ref = h^2 * (c.b * r.B1 + c.w * r.W) + h^4 * (c.e1 * r.E1 + c.e2 * r.E2 + c.e3 * r.E3 + c.e4 * r.E4)
            worst = max(worst, Float64(abs(shadow_correction(S, z) - ref)))
        end
    end
    @test worst <= 4 * eps()
end

@testset "AC16 symmetries and the action I (invariants I4, I5)" begin
    rng = StableRNG(sh_seed(16))
    for m in (Leapfrog(Float64, :KDK), ForestRuth(Float64), SABAC(Float64, 2))
        S = ModifiedHamiltonian(m, ForcedPendulum(3.0, 0.2), 0.25)
        for _ in 1:50
            z = SVector{4}(6 .* rand(rng, 4) .- 3); d = shadow_correction(S, z)
            @test shadow_correction(S, SVector(z[1], z[2], z[3], 0.0)) === d
            for y in (SVector(-z[1], z[2], -z[3], z[4]), SVector(z[1], -z[2], -z[3], z[4]), SVector(z[1] + 2pi, z[2] - 2pi, z[3], z[4]))
                @test abs(shadow_correction(S, y) - d) <= 16 * eps()
            end
            @test abs(modified_hamiltonian(S, z) - hamiltonian(S.flow, z) - d) <= 8 * eps() * max(1, abs(hamiltonian(S.flow, z)))
        end
    end
end

@testset "AC16 allocation, arguments, non-finite states" begin
    f = ForcedPendulum(3.0, 0.2); m = Leapfrog(Float64, :KDK); S = ModifiedHamiltonian(m, f, 0.1); z = SVector(0.5, 0.3, 0.2, 0.0); g = effective_flow(m, f, 0.1)
    @test isbitstype(typeof(S))
    @test sh_alloc(shadow_correction, S, z) == 0 && sh_alloc(modified_hamiltonian, S, z) == 0 && sh_alloc(shadow_functions, f, z) == 0
    @test sh_alloc(energy_deviation, S, z, 100) == 0 && sh_alloc(advance, m, g, z, 0.1) == 0
    for bad in (Yoshida(Float64, 6), KahanLi(Float64, 6), SofroniouSpaletta10(Float64), Gauss(Float64, 2))
        @test_throws ArgumentError shadow_coefficients(bad)
        @test_throws ArgumentError invariant_part(bad)
        @test_throws ArgumentError ModifiedHamiltonian(bad, f, 0.1)
    end
    for power in (-1, 5)
        @test_throws ArgumentError ModifiedHamiltonian(m, f, 0.1; power = power)
    end
    @test_throws ArgumentError ModifiedHamiltonian(m, f, NaN)
    @test_throws ArgumentError ModifiedHamiltonian(m, f, Inf)
    @test_throws ArgumentError ModifiedHamiltonian(Leapfrog(Double64, :KDK), f, 0.1)                                # element types of method and flow
    for flow in (Kepler(), HenonHeilesFlow(), TaoNonseparable())
        @test_throws ArgumentError ModifiedHamiltonian(m, flow, 0.1)
    end
    for bad in (ForestRuth(Float64), SABAC(Float64, 2), SymplecticEuler(Float64, :DK))                             # the effective system exists at order 2 only
        @test_throws ArgumentError effective_flow(bad, f, 0.1)
    end
    @test_throws ArgumentError energy_deviation(S, z, 0)
    @test_throws ArgumentError shadow_coefficients([1 // 2], [1 // 2, 1 // 2])
    for y in (SVector(NaN, 0.3, 0.2, 0.0), SVector(0.5, Inf, 0.2, 0.0), SVector(0.5, 0.3, Inf, 0.0))
        @test !isfinite(shadow_correction(S, y)) && !isfinite(modified_hamiltonian(S, y))
        r = energy_deviation(S, y, 10); @test isnan(r.largest) && isnan(r.last)
    end
end

@testset "AC17 tables that are not what they declare" begin
    @test_throws ArgumentError shadow_coefficients([2 // 1], [1 // 1])                         # the weights must sum to 1
    @test_throws ArgumentError shadow_coefficients([0.5, 0.5], [1.0, 0.1])
    @test_throws ArgumentError shadow_coefficients(Float64[], Float64[])
    m = SplittingMethod((0.3, 0.7), (1.0, 0.0); order = 2, palindromic = false, source = :test, name = :declared2)                  # it has order 1
    @test abs(shadow_coefficients(m).n) > 0.1
    for T in (Float32, BigFloat), k in vcat(sh_tables(T), sh_corrected(T))                      # no table of the library is refused, in any precision
        @test invariant_part(k).power == nominal_order(k)
    end
    @test_throws ArgumentError invariant_part(m)
    @test_throws ArgumentError effective_flow(m, ForcedPendulum(3.0, 0.2), 0.1)
end
