# Tangent dynamics of the spin axis (spec Amendment D158, criteria 18 to 23; criterion 24 needs the La2010a file: verify/spin-precession.jl).

const SP_PAIR = (SP_CASES[1], SP_CASES[3])                      # the two constant sets: with the Moon; without it at spin 1.22
const SP_I3 = SVector(1, 2, 3)

"dT/dX of Equation 12, written out here from the constants, not taken from the module."
sp_dT(f, X, e2) = f.c1 + f.c4 * ((1 - e2)^(-1.5) / 2 - 0.522e-6) + 12f.c3 * X + f.c2 * X * (3 - 2X^2) / (1 - X^2)^1.5
sp_map(f, h = -1000.0) = IntegratorMap(PEFRL(Float64), f, h)
"Column `c` of the one-step tangent by central differences of order 4."
function sp_fd(f, z, c, d; h = -1000.0)
    e = SVector(ntuple(i -> i == c ? d : 0.0, 4)); F(w) = advance(PEFRL(Float64), f, w, h)
    return (8 * (F(z + e) - F(z - e)) - (F(z + 2e) - F(z - 2e))) / 12d
end

@testset "AC18 one-step tangent" begin
    table = TabulatedOrbit(-4.0e6, 1000.0, [orbit_elements(la2004_orbit(Float64), -4.0e6 + 1000.0j) for j in 0:4000])
    for orb in (la2004_orbit(Float64), table), case in SP_PAIR, eps in (5.0, 23.4, 60.0, 90.0, 130.0, 175.0), j in 0:3
        f = SpinPrecession(Float64, orb; case...); z = spin_start(f, deg2rad(eps), 1.3j, -3.0e6 + 137.0j)
        J = tangent(sp_map(f), z)
        @test all(norm(J[:, c] - sp_fd(f, z, c, 1.0e-5)) < 1e-9 for c in 1:3)
        @test norm(J[:, 4] - sp_fd(f, z, 4, 10.0)) < 1e-7 * norm(J[SP_I3, 4])
    end
    for case in SP_PAIR, eps in (0.0, 180.0)                    # the pole of the c2 term
        f = SpinPrecession(Float64, sp_orbit(); case...)
        @test all(isfinite, tangent(sp_map(f), spin_start(f, deg2rad(eps), 0.0, 0.0)))
    end
    g = SpinPrecession(Double64, sp_orbit(Double64); moon = true)
    @test eltype(kick_jacobian(g, spin_start(g, Double64(0.4), Double64(0), Double64(0)), Double64(1000))) === Double64
end

"Fixed orbit: start, frame (obliquity, precession) and the shear per year of Equation 16."
function sp_fixed(case, eps)
    orb = sp_line(0.0, 3.0; ecc = 0.03); f = SpinPrecession(Float64, orb; case...); n, e2 = orbit_normal(orb, 0.0)
    z = spin_start(f, deg2rad(eps), 0.4, 0.0); s = sp_axis(z); X = dot(s, n)
    W = SMatrix{4, 2}(normalize(n - X * s)..., 0.0, normalize(cross(n, s))..., 0.0)
    return f, z, W, sp_dT(f, X, e2) * (1 - X^2)
end

@testset "AC19 fixed orbit" begin
    for case in SP_PAIR, eps in (23.4, 60.0, 110.0)
        f, z, W, a = sp_fixed(case, eps)
        for _ in 1:18_000
            z, W = tangent_advance(PEFRL(Float64), f, z, W, -1000.0)
        end
        @test norm(W[:, 1]) ≈ hypot(1, a * 18e6) rtol = 1e-10
        @test norm(W[:, 2]) ≈ 1 rtol = 1e-10
    end
end

"Stationary axes on one forcing line: (axis, rate^2) of Equation 17, by bisection in the plane of the pole and the orbit normal."
function sp_stationary(f, orb, nu)
    n, e2 = orbit_normal(orb, 0.0); zz = SVector(0.0, 0.0, 1.0); nx = normalize(SVector(n[1], n[2], 0.0)); ny = cross(zz, nx)
    axis(th) = sin(th) * nx + cos(th) * zz
    G(th) = (s = axis(th); dot(cross(s, precession_rate(f, dot(s, n), e2) * n + nu * zz), ny))
    ths = range(-pi + 1e-3, pi - 1e-3, 4001); out = Tuple{SVector{3, Float64}, Float64}[]
    for i in 1:4000
        lo, hi = ths[i], ths[i + 1]
        G(lo) * G(hi) < 0 || continue
        for _ in 1:80
            c = (lo + hi) / 2; G(lo) * G(c) <= 0 ? (hi = c) : (lo = c)
        end
        s = axis(lo); X = dot(s, n); mu = precession_rate(f, X, e2) * X + nu * s[3]
        push!(out, (s, mu * sp_dT(f, X, e2) * (1 - X^2) - mu^2))
    end
    return out
end
"Relative error of the rate read from one step in the frame that turns with the line."
function sp_rate_error(f, s, r2, nu, h)
    J = tangent(sp_map(f, h), SVector(s..., 0.0))[SP_I3, SP_I3]; S, C = sincos(nu * h); R = SMatrix{3, 3}(C, S, 0, -S, C, 0, 0, 0, 1)
    a = normalize(cross(s, SVector(1.0, 0.0, 0.0))); F = hcat(a, cross(s, a)); c = tr(F' * R' * J * F) / 2
    return (r2 > 0 ? acosh(max(c, 1.0)) : acos(clamp(c, -1.0, 1.0))) / (h * sqrt(abs(r2))) - 1
end

@testset "AC20 saddle and centres of one line" begin
    for (case, rate) in ((SP_CASES[1], -26.33), (SP_CASES[1], -18.85), (SP_CASES[3], -10.0), (SP_CASES[3], -5.0)), inc in (1.5, 4.0)
        orb = sp_line(rate, inc); f = SpinPrecession(Float64, orb; case...); nu = rate * sp_as; st = sp_stationary(f, orb, nu)
        @test length(st) == 4 && count(x -> x[2] > 0, st) == 1       # one saddle, three centres
        for (s, r2) in st
            e1, e2 = abs(sp_rate_error(f, s, r2, nu, 1000.0)), abs(sp_rate_error(f, s, r2, nu, 500.0))
            @test e1 < 1e-6
            case.moon && @test log2(e1 / e2) > 3.7
        end
    end
end

@testset "AC21 plane, area, inverse" begin
    rng = StableRNG(SP_SEED + 158)
    for case in SP_PAIR, _ in 1:20
        f = SpinPrecession(Float64, sp_orbit(); case...); sys = sp_map(f)
        z = spin_start(f, acos(2rand(rng) - 1), 2pi * rand(rng), -1.0e6 * rand(rng)); z1 = forward(sys, z); J = tangent(sys, z)
        W = J * spin_frame(f, z); W1 = spin_frame(f, z1)
        @test maximum(abs, sp_axis(z1)' * W[SP_I3, :]) < 1e-14
        @test abs(abs(det(W1' * W)) - 1) < 1e-14
        @test norm(inverse_tangent(sys, z1) * J - I) < 1e-13
    end
end

@testset "AC22 library indicators on a fixed orbit" begin
    N = 18_000
    for case in SP_PAIR, eps in (23.4, 60.0, 110.0)
        f, z, W, a = sp_fixed(case, eps); L = [log(hypot(1, a * 1000k)) for k in 0:N]
        ms = 0.0; Y = 0.0
        for k in 1:N
            ms += k * (L[k + 1] - L[k]); Y += 2ms / k
        end
        run(r) = propagate(sp_map(f), [z], N; k = 2, tau = 1, seed = SP_SEED, reducers = (r,), W0 = [W]).finals[1][1]
        @test run(FLI()).fli1 ≈ maximum(L) atol = 1e-9
        @test run(MEGNO()).Ybar[1] ≈ Y / N atol = 1e-9
    end
end

function sp_tangent_alloc(f, z, W)
    m = PEFRL(Float64); tangent_advance(m, f, z, W, -1000.0)
    return @allocated tangent_advance(m, f, z, W, -1000.0)
end

@testset "AC23 start frame" begin
    f = SpinPrecession(Float64, sp_orbit(); moon = true)
    for eps in 0:2.5:180, psi in 0:0.7:6.2
        z = spin_start(f, deg2rad(eps), psi, 0.0); W = spin_frame(f, z)
        @test size(W) == (4, 2) && iszero(W[4, :])
        @test norm(W' * W - I) < 1e-14 && norm(sp_axis(z)' * W[SP_I3, :]) < 1e-14
    end
    z = spin_start(f, 0.4, 0.0, 0.0); W = spin_frame(f, z)
    sp_tangent_alloc(f, z, W)
    @test sp_tangent_alloc(f, z, W) == 0
end
