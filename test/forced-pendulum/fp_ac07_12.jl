@testset "AC7 Jacobian of the period map" begin
    f = ForcedPendulum(3.0, 0.2); m = PEFRL(Float64); N = 100; P = PeriodMap(m, f, 0.3, N); tau = 2pi / (3.0 * N)
    @test P isa AbstractMap && dimension(P) == 2
    for (q, p) in ((0.5, 0.3), (3.1, 0.0))                       # regular, chaotic
        s = fp_section(q, p); worst = 0.0; diff = 0.0
        for k in 1:1000
            J = tangent(P, s); worst = max(worst, abs(det(J) - 1) / max(1, opnorm(J)^2))
            if k % 100 == 1
                h = 1e-5; F(dq, dp) = (t = forward(P, s + SVector(dq, dp, 0.0, 0.0)); SVector(fp_lift(t), t[2]))
                D = hcat((F(h, 0.0) - F(-h, 0.0)) / 2h, (F(0.0, h) - F(0.0, -h)) / 2h); diff = max(diff, opnorm(D - J) / opnorm(J))
            end
            s = forward(P, s)
        end
        @test worst <= 64 * eps() && diff <= 1e-6
    end
    z = SVector(3.1, 0.3, 0.2, 0.1); W = one(SMatrix{4, 4, Float64})
    for _ in 1:N
        z, W = tangent_advance(m, f, z, W, tau)
    end
    @test all(iszero, (W[2, 1], W[2, 3], W[2, 4], W[1, 4], W[3, 4])) && W[2, 2] == 1 && W[4, 4] == 1    # invariant I4
    @test isapprox(tangent(P, SVector(3.1, 0.2, 0.0, 0.1)), fp_qp(W); rtol = 64 * eps())     # the compiler rounds the 2- and 4-column frames differently on some processors
end

@testset "AC7 inverse of the period map" begin
    P = PeriodMap(PEFRL(Float64), ForcedPendulum(3.0, 0.2), 0.3, 100)
    for s in (SVector(0.5, 0.3, 0.0, 0.0), SVector(6.2, 3.5, 2.0, 0.1))
        t = forward(P, s); r = inverse(P, t)
        @test abs(fp_lift(r) - fp_lift(s)) <= 1e-12 && abs(r[2] - s[2]) <= 1e-12 && abs(r[4] - s[4]) <= 1e-12
        @test norm(inverse_tangent(P, t) * tangent(P, s) - I) <= 1e-12
    end
end

@testset "AC8 phase at the end of a period" begin
    f = ForcedPendulum(3.0, 0.2)
    for m in (Leapfrog(Float64), PEFRL(Float64), KahanLi(Float64, 8)), N in (40, 100, 400)
        k = count(!iszero, m.c); z = advance_n(m, f, SVector(0.5, 0.3, 0.3, 0.0), 2pi / (3.0 * N), N)
        @test abs(z[2] - 0.3 - 2pi) <= 4 * k * N * eps()
    end
    # the reset: every period starts from phi0 exactly (Algorithm 3), so the map is the same map each time (the test reduces q with `mod`, hence 1e-13)
    m = PEFRL(Float64); P = PeriodMap(m, f, 0.3, 100); s = SVector(0.5, 0.3, 0.0, 0.0); q, p, w = 0.5, 0.3, 0.0
    for _ in 1:50
        s = forward(P, s); z = advance_n(m, f, SVector(q, 0.3, p, w), 2pi / (3.0 * 100), 100); q, p, w = mod(z[1], 2pi), z[3], z[4]
    end
    @test abs(rem2pi(s[1] - q, RoundNearest)) <= 1e-13 && abs(s[2] - p) <= 1e-13 && abs(s[4] - w) <= 1e-13
end

@testset "AC9 exact orbits and the saddle rate" begin
    s = fp_iterate(PeriodMap(PEFRL(Float64), ForcedPendulum(3.0, 0.2), 0.3, 100), fp_section(0.0, 0.0), 10_000)
    @test s[1] == 0 && s[2] == 0 && s[3] == 0
    rate(omega, e) = fp_rate(tr(tangent(PeriodMap(KahanLi(Float64, 8), ForcedPendulum(omega, e), 0.0, 400), fp_section(Float64(pi), 0.0))), 2pi / omega)
    for omega in (2.0, 3.0, 5.0)
        @test abs(rate(omega, 0.0) - 1) <= 1e-12
    end
    for (omega, e) in ((3.0, 0.2), (5.0, 0.5), (2.0, 0.2))
        @test abs(rate(omega, e) - (1 - e^2 / (4 * (omega^2 + 4)))) <= 5e-3 * e^4
    end
end

@testset "AC10 centre and parametric resonance" begin
    trace(omega, e, N) = tr(tangent(PeriodMap(KahanLi(Float64, 8), ForcedPendulum(omega, e), 0.0, N), fp_section(0.0, 0.0)))
    for omega in (2.0, 3.0, 5.0)
        @test abs(trace(omega, 0.0, 400) - 2 * cos(2pi / omega)) <= 1e-12
    end
    for e in (0.1, 0.02)
        g(omega) = abs(trace(omega, e, 200)) - 2
        @test g(2.0) > 0 && g(2 - e) < 0 && g(2 + e) < 0
        @test abs(fp_bisect(g, 2 - e, 2.0) - (2 - e / 2)) <= 0.1 * e^2
        @test abs(fp_bisect(g, 2.0, 2 + e) - (2 + e / 2)) <= 0.1 * e^2
    end
end

@testset "AC11 splitting of the separatrix" begin
    m = KahanLi(Float64, 8)
    for omega in (2.0, 3.0, 5.0)
        worst = map((0.01, 0.001)) do e
            f = ForcedPendulum(omega, e)
            on(phi0, s) = fp_bisect(p -> fp_passes(m, f, p, phi0, s) ? 1.0 : -1.0, 1.8, 2.2)          # p of the manifold at q = 0
            maximum(abs((on(phi0, -1)^2 - on(phi0, 1)^2) / 2 + fp_A(omega, e) * sin(phi0)) for phi0 in (0:7) .* (pi / 4))
        end
        @test worst[1] <= 0.02 * fp_A(omega, 0.01)
        @test 80 <= worst[1] / worst[2] <= 120
    end
end

@testset "AC12 leapfrog rate at the saddle" begin
    f = ForcedPendulum(3.0, 0.0)
    for tau in (0.2, 0.05)
        _, W = tangent_advance(Leapfrog(Float64), f, SVector(Float64(pi), 0.0, 0.0, 0.0), one(SMatrix{4, 4, Float64}), tau)
        @test abs(fp_rate(W[1, 1] + W[3, 3], tau) - 2 * asinh(tau / 2) / tau) <= 1e-11
    end
end
