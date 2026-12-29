# Criteria 1 to 5: coefficients and functions

@testset "AC1 leapfrog coefficients (Equation 7)" begin
    h = 1 // 2
    for (order, c, d) in ((:DKD, [h, h], [1 // 1, 0 // 1]), (:KDK, [0 // 1, 1 // 1, 0 // 1], [h, h, 0 // 1]))
        co = shadow_coefficients(c, d)
        @test eltype(values(co)) === Rational{Int} && keys(co) === SH_NAMES
        @test co == sh_leapfrog(Rational{Int}, order)
        for T in (Float64, Double64)
            r = shadow_coefficients(Leapfrog(T, order)); ref = sh_leapfrog(BigFloat, order)
            @test all(abs(sh_big(r[k]) - ref[k]) <= 4 * sh_eps(T) for k in SH_NAMES)
        end
    end
end

@testset "AC2 corrector coefficients (LaskarRobutel2001 Table II)" begin
    setprecision(BigFloat, SH_BITS) do
        for n in 1:10, (base, corr) in ((SABA(BigFloat, n), SABAC(BigFloat, n)), (SBAB(BigFloat, n), SBABC(BigFloat, n)))
            @test abs(shadow_coefficients(base).w - corr.c) <= 1e-34
        end
    end
end

@testset "AC3 functions against automatic differentiation" begin
    M = SMatrix{2, 2}(1.0, 0, 0, 0); V(e) = x -> sh_V(e, x)
    setprecision(BigFloat, SH_BITS) do
        for (sub, T, n) in ((0, Float64, 1000), (1, Double64, 200))
            rng = StableRNG(sh_seed(3, sub)); bad = 0
            for _ in 1:n
                omega, e, z = sh_point(rng); f = ForcedPendulum(T(omega), T(e)); zt = T.(z)
                r = shadow_functions(f, zt); zb = sh_big.(zt)
                ref = sh_functions(V(big(e)), SVector(zb[1], zb[2]), SVector(zb[3], big(omega)), BigFloat.(M))
                lim = 64 * sh_eps(T) * max(1, Float64(maximum(abs, values(ref))))
                bad += !(keys(r) === keys(ref) && all(abs(sh_big(r[k]) - ref[k]) <= lim for k in keys(ref)))
            end
            @test bad == 0
        end
        # F4 with an amplitude, and the harmonic oscillator in two dimensions
        rng = StableRNG(sh_seed(3, 2)); w = SVector(1.3, 0.7)
        for _ in 1:100
            z = SVector{2}(6 .* rand(rng, 2) .- 3); r = shadow_functions(Pendulum(0.4), z)
            ref = sh_functions(x -> -big(0.4) * cos(x[1]), SVector(big(z[1])), SVector(big(z[2])), SMatrix{1, 1}(big(1.0)))
            @test all(abs(r[k] - ref[k]) <= 64 * eps() * max(1, maximum(abs, values(ref))) for k in keys(ref))
            z = SVector{4}(6 .* rand(rng, 4) .- 3); r = shadow_functions(HarmonicOscillator(w), z)
            ref = sh_functions(x -> (big(w[1])^2 * x[1]^2 + big(w[2])^2 * x[2]^2) / 2, big.(z[SVector(1, 2)]), big.(z[SVector(3, 4)]), SMatrix{2, 2, BigFloat}(I))
            @test all(abs(r[k] - ref[k]) <= 64 * eps() * max(1, maximum(abs, values(ref))) for k in keys(ref))
        end
    end
end

@testset "AC3 action of the two operators (Equation 5)" begin
    rng = StableRNG(sh_seed(3, 3)); bad = 0
    for _ in 1:200
        omega, e, z = sh_point(rng); f = ForcedPendulum(omega, e); r = shadow_functions(f, z)
        x = SVector(z[1], z[2]); y = SVector(z[3], z[4]); v = SVector(z[3], omega); g = force(f, x)
        LK(k) = ForwardDiff.derivative(s -> shadow_functions(f, vcat(x + s * v, y))[k], 0.0)
        LV(k) = ForwardDiff.derivative(s -> shadow_functions(f, vcat(x, y - s * g))[k], 0.0)
        lim = 256 * eps() * max(1, maximum(abs, values(r))) * (1 + omega)
        for (k, lk, lv) in ((:N1, r.B1, -r.W), (:B1, r.C1, -2 * r.C2), (:W, 2 * r.C2, 0.0), (:C1, r.E1, -3 * r.E2), (:C2, r.E2 + r.E3, -r.E4))
            bad += !(abs(LK(k) - lk) <= lim && abs(LV(k) - lv) <= lim)
        end
    end
    @test bad == 0
end

@testset "AC4 consistency, order, palindromic tables" begin
    setprecision(BigFloat, SH_BITS) do
        for T in (Float64, BigFloat), m in vcat(sh_tables(T), sh_corrected(T))
            # the corrector constants of LaskarRobutel2001 Table II have 36 decimals; the tables of the base methods have the digits of their metadata
            r = shadow_coefficients(m); d = min(table_digits(m), m isa SplittingMethod ? Inf : 36, floor(-log10(sh_eps(T)))); lim = 10.0^(2 - d); p = nominal_order(m)
            c, k = coefficients(m)
            @test abs(sum(c) - 1) <= lim && abs(sum(k) - 1) <= lim
            low = (p > 1 ? (r.n,) : (), p > 2 ? (r.b, r.w) : (), p > 3 ? (r.c1, r.c2) : ())
            @test all(abs(x) <= lim for t in low for x in t)
            is_palindromic(m) && @test all(abs(x) <= lim for x in (r.n, r.c1, r.c2))
        end
        # a corrector changes w and the terms of h^4, never b (invariant I7)
        for n in 1:4
            r = shadow_coefficients(SABA(BigFloat, n)); s = shadow_coefficients(SABAC(BigFloat, n))
            @test abs(r.b - s.b) <= 1e-70 && abs(s.w) <= 1e-34
        end
    end
end

@testset "AC5 harmonic oscillator against the matrix logarithm" begin
    setprecision(BigFloat, SH_BITS) do
        f = HarmonicOscillator(SVector(big"1.0")); T = BigFloat
        e1 = SVector(big"1.0", big"0.0"); e2 = SVector(big"0.0", big"1.0")
        for (m, order) in ((SymplecticEuler(T, :DK), 5), (Leapfrog(T, :DKD), 6), (Leapfrog(T, :KDK), 6), (ForestRuth(T), 6), (SABA(T, 2), 6), (SABAC(T, 2), 6))
            errs = map((big"0.125", big"0.0625")) do h
                M = hcat(advance(m, f, e1, h), advance(m, f, e2, h)); c = (M[1, 1] + M[2, 2]) / 2; th = acos(c)
                L = th / sin(th) * (M - c * I) / h                        # the logarithm of a matrix of determinant 1, divided by h; z' = L z
                S = ModifiedHamiltonian(m, f, h); Q(z) = modified_hamiltonian(S, z)
                max(abs(2 * Q(e2) - L[1, 2]), abs(2 * Q(e1) + L[2, 1]), abs(Q(e1 + e2) - Q(e1) - Q(e2) - L[1, 1]))
            end
            @test abs(log2(errs[1] / errs[2]) - order) <= 0.1
        end
    end
end
