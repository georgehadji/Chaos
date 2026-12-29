@testset "AC1 gradient, Hessian and corrector pair" begin
    _ = ForcedPendulum
    setprecision(BigFloat, FP_BITS) do
        for (T, sub) in ((Float64, 1), (Double64, 2))
            rng = StableRNG(fp_seed(1, sub)); worst = zeros(6)
            for _ in 1:1000
                omega = T(1 + 5 * rand(rng)); e = T(rand(rng)); q = SVector{2, T}(6 .* rand(rng, 2) .- 3); z = vcat(q, SVector{2, T}(4 .* rand(rng, 2) .- 2))
                f = ForcedPendulum(omega, e); qb = fp_big.(q); zb = fp_big.(z); eb = fp_big(e); ob = fp_big(omega)
                worst = max.(worst, [fp_err(force(f, q), ForwardDiff.gradient(x -> fp_V(eb, x), qb)), fp_err(force_jacobian(f, q), ForwardDiff.hessian(x -> fp_V(eb, x), qb)),
                                     fp_err(corrector_force(f, z), ForwardDiff.gradient(x -> fp_W(eb, x), qb)), fp_err(corrector_hessian(f, z), ForwardDiff.hessian(x -> fp_W(eb, x), qb)),
                                     fp_err(hamiltonian_gradient(f, z), ForwardDiff.gradient(x -> fp_H(ob, eb, x), zb)), abs(Float64(fp_big(hamiltonian(f, z)) - fp_H(ob, eb, zb)))])
            end
            @test all(worst .<= 16 * fp_eps(T))
        end
    end
end

@testset "AC2 partial flows, their Jacobians and the vector field" begin
    _ = ForcedPendulum
    setprecision(BigFloat, FP_BITS) do
        for (T, sub) in ((Float64, 1), (Double64, 2))
            rng = StableRNG(fp_seed(2, sub)); bad = 0
            for _ in 1:200
                omega = T(1 + 5 * rand(rng)); e = T(rand(rng)); z = SVector{4, T}(4 .* rand(rng, 4) .- 2); t = T(2 * rand(rng) - 1)
                f = ForcedPendulum(omega, e); zb = fp_big.(z); ob = fp_big(omega); eb = fp_big(e); tb = fp_big(t)
                d = fp_drift(ob, zb, tb); k = fp_kick(eb, zb, tb); lim = 16 * fp_eps(T) * Float64(max(1, maximum(abs, zb), maximum(abs, d), maximum(abs, k)))
                field(x) = [x[3], ob + zero(x[1]), -sin(x[1]) * (1 - eb * cos(x[2])), eb * cos(x[1]) * sin(x[2])]
                ok = fp_err(drift(f, z, t), d) <= lim && fp_err(kick(f, z, t), k) <= lim &&
                     fp_err(drift_increment(f, z, t), d .- zb) <= lim && fp_err(kick_increment(f, z, t), k .- zb) <= lim &&
                     fp_err(drift(f, drift(f, z, t), -t), zb) <= lim && fp_err(kick(f, kick(f, z, t), -t), zb) <= lim &&
                     fp_err(drift_jacobian(f, z, t), ForwardDiff.jacobian(x -> fp_drift(ob, x, tb), zb)) <= lim &&
                     fp_err(kick_jacobian(f, z, t), ForwardDiff.jacobian(x -> fp_kick(eb, x, tb), zb)) <= lim &&
                     fp_err(vector_field(f, z), field(zb)) <= lim && fp_err(vector_field_jacobian(f, z), ForwardDiff.jacobian(field, zb)) <= lim
                bad += !ok
            end
            @test bad == 0
        end
        @test dimension(ForcedPendulum(3.0, 0.2)) == 4
    end
end

@testset "AC3 orders of the methods" begin
    f = ForcedPendulum(3.0, 0.2); fd = ForcedPendulum(Double64(3.0), Double64(0.2)); z0 = SVector(0.7, 0.3, 1.1, 0.0)
    ref = advance_n(SofroniouSpaletta10(Double64), fd, Double64.(z0), Double64(8) / 1600, 1600)     # package reference; the Taylor reference O1 is stage 04
    for (m, order, ns) in ((Leapfrog(Float64), 2.0, (160, 320, 640)), (ForestRuth(Float64), 4.0, (160, 320, 640)), (PEFRL(Float64), 4.0, (80, 160, 320)),
                           (SABAC(Float64, 2), 4.0, (160, 320, 640)), (Yoshida(Float64, 6), 6.0, (80, 160, 320)))
        errs = [fp_err(advance_n(m, f, z0, 8.0 / n, n), ref) for n in ns]
        @test all(errs .> 1e-12)                                                                     # above the round-off floor
        @test all(abs.(fp_slopes(errs) .- order) .<= 0.15)
    end
end

@testset "AC4 energy over 1000 periods" begin
    f = ForcedPendulum(3.0, 0.2); z0 = SVector(0.5, 0.3, 0.3, 0.0); tau = 2pi / (3.0 * 40); h0 = fp_H(3.0, 0.2, z0)
    for (m, lim) in ((PEFRL(Float64), 1e-6), (KahanLi(Float64, 8), 1e-10))
        z = z0; worst = 0.0
        for _ in 1:40_000
            z = advance(m, f, z, tau); worst = max(worst, abs(fp_H(3.0, 0.2, z) - h0))
        end
        @test worst <= lim
    end
end

@testset "AC5 symmetry S and reversor R" begin
    f = ForcedPendulum(3.0, 0.2); m = PEFRL(Float64); N = 100; tau = 2pi / (3.0 * N)
    for (q, p) in ((0.5, 0.3), (1.0, -0.7), (0.2, 3.5))
        a = advance_n(m, f, SVector(q, 0.3, p, 0.0), tau, 1000 * N); b = advance_n(m, f, SVector(-q, 0.3, -p, 0.0), tau, 1000 * N)
        @test b == SVector(-a[1], a[2], -a[3], a[4])
        for phi0 in (0.0, Float64(pi))
            P = PeriodMap(m, f, phi0, N); s = fp_iterate(P, fp_section(q, p), 200); r = fp_iterate(P, fp_section(s[1], -s[2]), 200)
            @test abs(rem2pi(r[1] - q, RoundNearest)) <= 1e-10 && abs(r[2] + p) <= 1e-10
        end
    end
end

@testset "AC6 period map against a reference orbit" begin
    f = ForcedPendulum(3.0, 0.2); fd = ForcedPendulum(Double64(3.0), Double64(0.2)); phi0 = 0.3
    lifted(P, q, p) = (s = fp_iterate(P, fp_section(q, p), 10); (fp_lift(s), s[2], s[4]))
    refs = Dict(p => advance_n(SofroniouSpaletta10(Double64), fd, SVector{4, Double64}(q, phi0, p, 0), 2 * Double64(pi) / (3 * 400), 4000) for (q, p) in ((0.5, 0.3), (0.2, 3.5)))
    err(m, N, q, p) = (r = refs[p]; fp_err(lifted(PeriodMap(m, f, phi0, N), q, p), (r[1], r[3], r[4])))
    @test err(KahanLi(Float64, 8), 40, 0.5, 0.3) <= 1e-12
    for (m, order) in ((Leapfrog(Float64), 2.0), (ForestRuth(Float64), 4.0))
        @test abs(last(fp_slopes([err(m, N, 0.5, 0.3) for N in (80, 160, 320)])) - order) <= 0.1
    end
    # a rotating orbit: q is reduced to one turn and the turns are counted, in both directions
    P = PeriodMap(KahanLi(Float64, 8), f, phi0, 100)
    @test err(P.method, 100, 0.2, 3.5) <= 1e-11
    s = fp_iterate(P, fp_section(0.2, 3.5), 10); b = fp_iterate(P, fp_section(-0.2, -3.5), 10)
    @test 0 <= s[1] < 2pi && s[3] == floor(Float64(refs[3.5][1]) / 2pi) && s[3] > 5
    @test 0 <= b[1] < 2pi && isinteger(b[3]) && abs(fp_lift(b) + fp_lift(s)) <= 1e-11
end
