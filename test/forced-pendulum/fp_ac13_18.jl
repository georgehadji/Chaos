@testset "AC13 no forcing: the pendulum F4" begin
    f = ForcedPendulum(3.0, 0.0); m = PEFRL(Float64); N = 100; n = 1000 * N; tau = 2pi / (3.0 * N)
    z = advance_n(m, f, SVector(1.0, 0.3, 0.2, 0.7), tau, n); y = advance_n(m, Pendulum(1.0), SVector(1.0, 0.2), tau, n)
    @test z[4] === 0.7
    @test max(abs(z[1] - y[1]), abs(z[3] - y[2])) <= 16 * eps() * 1.0 * n * (1 + n * tau)               # B(n) of integrator-catalog-spec, M = 1
    # Equation 14: half a libration ends at q = 0, one rotation at q = 2 pi; the last step is closed linearly (the force is 0 there)
    m8 = KahanLi(Float64, 8); h = 0.01
    for (w, target) in ((-1e-4, 0.0), (1e-4, 2pi))
        z, status = energy_start(f, w, 0.0, 0.0); @test status === :ok
        k = 0
        while true
            zn = advance(m8, f, z, h)
            ((w < 0 && zn[3] < 0 && zn[1] <= 0) || zn[1] >= 2pi || k > 10_000) && break
            z = zn; k += 1
        end
        @test abs((k * h + (target - z[1]) / z[3]) / log(32 / abs(w)) - 1) <= 1e-3
    end
end

@testset "AC14 starts at a given relative energy" begin
    _ = (ForcedPendulum, energy_start, relative_energy)
    setprecision(BigFloat, FP_BITS) do
        for (T, n, sub) in ((Float64, 20_000, 1), (Double64, 1000, 2))
            rng = StableRNG(fp_seed(14, sub)); f = ForcedPendulum(T(3), T(1) / 5); bad = 0; made = 0
            for _ in 1:n
                w = T(rand(rng, (-1, 1)) * 10.0^(-12 * rand(rng))); q = T(2pi * rand(rng)); phi = T(rand(rng)); branch = rand(rng, (-1, 1))
                room = 2 * fp_big(w) + 4 * cos(fp_big(q) / 2)^2; abs(room) < 1e-14 && continue            # too close to the border to decide in T
                z, status = energy_start(f, w, q, phi; branch = branch)
                if room < 0
                    bad += !(z === nothing && status === :outside)
                else
                    made += 1; lim = 8 * fp_eps(T) * max(1, abs(Float64(w)))
                    bad += !(status === :ok && z[1] == q && z[2] == phi && z[4] == 0 && sign(z[3]) == branch &&
                             abs(Float64(fp_w(fp_big(q), fp_big(z[3])) - fp_big(w))) <= lim && abs(Float64(relative_energy(f, z) - w)) <= lim)
                end
            end
            @test bad == 0 && made > n ÷ 2
        end
    end
    f = ForcedPendulum(3.0, 0.2)
    for z in (SVector(pi - 1e-6, 0.0, 3e-6, 0.0), SVector(pi + 1e-4, 0.0, 3e-5, 0.0))                       # no cancellation beside the saddle (Equation 7)
        ref = fp_w(BigFloat(z[1]), BigFloat(z[3])); @test abs(relative_energy(f, z) - ref) <= 8 * eps() * abs(ref)
    end
    for args in ((NaN, 0.0, 0.0), (0.1, Inf, 0.0), (0.1, 0.0, NaN))
        @test energy_start(f, args...) === (nothing, :nonfinite)
    end
    @test_throws ArgumentError energy_start(f, 0.1, 0.0, 0.0; branch = 2)
end

@testset "AC15, AC16 stochastic layer and the bound of I" begin
    for (omega, e) in ((3.0, 0.1), (5.0, 0.1), (5.0, 0.5), (7.0, 0.5))
        r = fp_layer(PEFRL(Float64), ForcedPendulum(omega, e), omega, 100_000); est = omega * fp_A(omega, e)
        @test 1 / 3 <= r.rot / est <= 3 && 1 / 3 <= -r.lib / est <= 3
        @test r.mI <= (r.hi - r.lo + 2e) / omega
    end
end

@testset "AC18 allocation, arguments, non-finite states" begin
    f = ForcedPendulum(3.0, 0.2); m = PEFRL(Float64); P = PeriodMap(m, f, 0.3, 100); s = fp_section(0.5, 0.3)
    @test isbitstype(typeof(P))
    @test fp_alloc(advance, m, f, SVector(0.5, 0.3, 0.3, 0.0), 0.01) == 0
    @test fp_alloc(forward, P, s) == 0 && fp_alloc(tangent, P, s) == 0
    for (omega, e) in ((0.0, 0.1), (-1.0, 0.1), (NaN, 0.1), (Inf, 0.1), (3.0, -0.1), (3.0, 1.0), (3.0, NaN))
        @test_throws ArgumentError ForcedPendulum(omega, e)
    end
    @test_throws ArgumentError PeriodMap(m, f, 0.3, 0)
    @test_throws ArgumentError PeriodMap(m, f, NaN, 100)
    for bad in (SVector(NaN, 0.3, 0.0, 0.0), SVector(0.5, Inf, 0.0, 0.0))
        @test !all(isfinite, forward(P, bad))
        @test_throws NumericalHealthError propagate(P, [bad], 4; k = 1, tau = 1, seed = 1, reducers = (Benettin(),))     # the status of a run (Algorithm 5)
    end
end

@testset "AC18 the library estimators on the period map, any chunk size" begin
    P = PeriodMap(PEFRL(Float64), ForcedPendulum(3.0, 0.2), 0.0, 40); xs = [fp_section(pi - 0.01 * j, 0.0) for j in 1:24]
    run(chunk) = propagate(P, xs, 200; k = 2, tau = 1, seed = fp_seed(18), reducers = (QRSpectrum(RGS()),), chunk = chunk)
    a = run(24)
    for chunk in (1, 7)
        b = run(chunk); @test a.x == b.x && a.W == b.W && [r[1].lambda for r in a.finals] == [r[1].lambda for r in b.finals]
    end
    @test all(abs(sum(r[1].lambda)) <= 1e-10 for r in a.finals)       # determinant 1
    @test maximum(r[1].lambda[1] for r in a.finals) > 0.1             # chaotic layer; a regular orbit gives about log(200)/200 = 0.03
end
