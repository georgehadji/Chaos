# spin-precession suite (module-build stage 02). Spec: workspaces/module-build/stages/01-spec/output/spin-precession-spec.md
# API: workspaces/module-build/stages/02-tests/output/spin-precession-test-plan.md. Criteria 14 to 17 need the La2010a file and run at stage 04
# (verify/spin-precession.jl). Steps and times are in years, rates in rad/yr; sp_as converts from arcsec/yr.
using Test, Chaoslab, StaticArrays, StableRNGs, DoubleFloats, LinearAlgebra

const SP_SEED = 20261012                  # _config/numerics-defaults.toml key `seed`
const sp_as = pi / 648000
const SP_CASES = ((moon = true, spin_ratio = 1.0), (moon = false, spin_ratio = 1.0), (moon = false, spin_ratio = 1.22), (moon = false, spin_ratio = 1.6))

"Synthetic orbit: five nodal lines and two lines of the eccentricity (test values, not a source)."
sp_orbit(T = Float64) = QuasiperiodicOrbit(T; zeta = ([-26.33, -18.85, -17.75, -7.0, -5.6], [0.0025, 0.0095, 0.008, 0.004, 0.0055], [17.0, 97.0, 229.0, 126.0, 292.0]),
                                           z = ([4.26, 7.46], [0.019, 0.016], [31.0, -158.0]))
"One nodal line, constant eccentricity; `rate` in arcsec/yr, inclination in deg."
sp_line(rate, inc; ecc = 0.0167) = QuasiperiodicOrbit(Float64; zeta = ([rate], [sind(inc / 2)], [40.0]), z = ([0.0], [ecc], [0.0]))
sp_axis(z) = SVector(z[1], z[2], z[3])
sp_angle(a, b) = (u = sp_axis(a); v = sp_axis(b); atan(norm(cross(u, v)), dot(u, v)))

@testset "AC1 fixed orbit" begin
    for case in SP_CASES, eps in (0.3, 1.2, 2.5)
        orb = sp_line(0.0, 3.0); f = SpinPrecession(Float64, orb; case...)
        z0 = spin_start(f, eps, 0.4, 0.0); n, e2 = orbit_normal(orb, 0.0)
        z1 = advance_n(PEFRL(Float64), f, z0, 1000.0, 18_000)
        th = rem2pi(-precession_rate(f, dot(n, sp_axis(z0)), e2) * 18e6, RoundNearest); s = sp_axis(z0)
        ex = cos(th) * s + sin(th) * cross(n, s) + (1 - cos(th)) * dot(n, s) * n
        @test norm(sp_axis(z1) - ex) < 1e-9
        @test z1[4] ≈ 18e6
    end
end

@testset "AC2 norm" begin
    f = SpinPrecession(Float64, sp_orbit(); moon = true)
    z = advance_n(PEFRL(Float64), f, spin_start(f, 0.4, 0.0, 0.0), -1000.0, 36_000)
    @test abs(norm(sp_axis(z)) - 1) < 1e-12
end

@testset "AC3 one line: invariant and order" begin
    rate = -26.33; f = SpinPrecession(Float64, sp_line(rate, 1.5); moon = true)
    K(z) = precession_potential(f, spin_cosine(f, z), 0.0167^2) + rate * sp_as * z[3]
    alpha = 54.94 * sp_as
    for eps in (0.4, 1.0, 2.2)
        z0 = spin_start(f, eps, 1.0, 0.0)
        err(h) = maximum(z -> abs(K(z) - K(z0)), advance_to(PEFRL(Float64), f, z0, h, 1:round(Int, 18e6 / h))) / alpha
        @test err(1000.0) < 1e-7           # D150
        @test log2(err(8000.0) / err(4000.0)) > 3.7
    end
end

"Equations 6 of the spec by the classical Runge-Kutta method; `sgn = 1` corrected, `-1` as printed. Returns the obliquity at every step."
function sp_canonical(f, orb, eps, psi, t1, h, sgn)
    lines(t) = sum(a * cis(r * t + p) for (r, a, p) in zip(orb.zeta_rate, orb.zeta_amplitude, orb.zeta_phase))
    dlines(t) = sum(im * r * a * cis(r * t + p) for (r, a, p) in zip(orb.zeta_rate, orb.zeta_amplitude, orb.zeta_phase))
    function rhs(t, y)
        q, p = reim(lines(t)); dq, dp = reim(dlines(t)); X, ps = y
        g = q * dp - p * dq; w = sqrt(1 - p^2 - q^2); A = 2 * (dq + p * g) / w; B = 2 * (dp - q * g) / w; S = sqrt(1 - X^2)
        return SVector(S * (sgn * B * sin(ps) - A * cos(ps)), precession_rate(f, X, orbit_normal(orb, t)[2]) - 2g - X / S * (A * sin(ps) + B * cos(ps)))
    end
    y = SVector(cos(eps), psi); t = 0.0; out = [eps]
    for _ in 1:round(Int, t1 / h)
        a = rhs(t, y); b = rhs(t + h / 2, y + h / 2 * a); c = rhs(t + h / 2, y + h / 2 * b); d = rhs(t + h, y + h * c)
        y += h / 6 * (a + 2b + 2c + d); t += h; push!(out, acos(y[1]))
    end
    return out
end

@testset "AC4 canonical equations" begin
    orb = sp_orbit(); f = SpinPrecession(Float64, orb; moon = true); z0 = spin_start(f, deg2rad(40), 0.7, 0.0)
    e = [obliquity(f, z) for z in advance_to(PEFRL(Float64), f, z0, 250.0, 0:8000)]
    @test maximum(abs, e - sp_canonical(f, orb, deg2rad(40), 0.7, 2e6, 250.0, 1)) < deg2rad(1e-4)
    @test maximum(abs, e - sp_canonical(f, orb, deg2rad(40), 0.7, 2e6, 250.0, -1)) > deg2rad(1)
end

@testset "AC5 PEFRL against Gauss" begin
    for case in SP_CASES[1:2]
        f = SpinPrecession(Float64, sp_orbit(); case...); z0 = spin_start(f, deg2rad(23.44), 0.7, 0.0)
        a = advance_n(PEFRL(Float64), f, z0, 1000.0, 18_000); b = advance_n(Gauss(Float64, 3), f, z0, 500.0, 36_000)
        @test sp_angle(a, b) < deg2rad(1e-4)
    end
end

@testset "AC6 spline" begin
    cub(t) = SVector(1e-2, 2e-2, 3e-2, 4e-2) .* (1 + 0.3t - 0.2t^2 + 0.05t^3)
    ts = -3.0:0.5:2.0; tab = TabulatedOrbit(-3.0, 0.5, collect(cub.(ts)))
    @test all(t -> norm(orbit_elements(tab, t) - cub(t)) < 1e-12 * norm(cub(t)) + 1e-17, -3.0:0.037:2.0)
    @test all(t -> orbit_elements(tab, t) == cub(t), ts)
    wave(t) = SVector(sin(t), cos(t), sin(2t), cos(2t)) .* 0.1
    function err(h)
        g = TabulatedOrbit(0.0, h, [wave(k * h) for k in 0:round(Int, 8 / h)])
        return maximum(t -> norm(orbit_elements(g, t) - wave(t)), 0.0:0.0137:8.0)
    end
    @test log2(err(0.2) / err(0.1)) > 3.7
    @test all(isnan, orbit_elements(tab, 2.01)) && all(isnan, orbit_elements(tab, -3.01)) && all(isnan, orbit_elements(tab, NaN))
end

@testset "AC7 vectors and starts" begin
    rng = StableRNG(SP_SEED); f = SpinPrecession(Float64, sp_orbit(); moon = true)
    for _ in 1:200
        t = 1e6 * randn(rng); eps = pi * rand(rng); psi = 2pi * rand(rng) - pi
        n, _ = orbit_normal(f.orbit, t); z = spin_start(f, eps, psi, t)
        @test abs(norm(n) - 1) < 1e-14 && abs(norm(sp_axis(z)) - 1) < 1e-14
        @test abs(obliquity(f, z) - eps) < 1e-12
        @test abs(precession_signal(f, z) - sin(eps) * cis(psi)) < 1e-12
    end
    @test obliquity(f, spin_start(f, 0.0, 0.0, 0.0)) < 1e-15 && obliquity(f, spin_start(f, Float64(pi), 0.0, 0.0)) ≈ pi
    M = la2010_frame(Float64); @test norm(M * M' - I) < 1e-14 && det(M) ≈ 1
    # the pole of the equator J2000, (0, sin eps, cos eps) in the ecliptic, is normal to the first axis (spec Equation 11)
    e = earth_obliquity(Float64); @test abs(dot(M[1, :], SVector(0.0, sin(e), cos(e)))) < 1e-15 && M[1, 1] > 0
end

@testset "AC8 precession constant" begin
    # benchmarks.md: "Precession constant alpha of the Earth", 54.93 arcsec/yr (NerondeSurgyLaskar1997)
    f = SpinPrecession(Float64, sp_orbit(); moon = true)
    @test abs((f.c1 + spin_s0(0.0167^2) * f.c4) / sp_as - 54.93) < 0.02
    g = SpinPrecession(Float64, sp_orbit(); moon = false, spin_ratio = 1.6)
    @test g.c1 == g.c2 == g.c3 == 0 && g.c4 ≈ 1.6 * f.c4
end

@testset "review: rate, potential, frame, table ends" begin
    # Equation 4 evaluated with 40 digits outside Julia (Moon, X = 0.5; no Moon, X = -0.25; e^2 = 0.0004), arcsec/yr
    f = SpinPrecession(Float64, sp_orbit(); moon = true); g = SpinPrecession(Float64, sp_orbit(); moon = false)
    @test precession_rate(f, 0.5, 0.0004) / sp_as ≈ 27.454929370827534029 rtol = 1e-14
    @test precession_rate(g, -0.25, 0.0004) / sp_as ≈ -4.3741234088281261323 rtol = 1e-14
    for X in (-0.9, -0.2, 0.3, 0.95), h in 1e-5
        d = (precession_potential(f, X + h, 0.0004) - precession_potential(f, X - h, 0.0004)) / 2h
        @test abs(d - precession_rate(f, X, 0.0004)) < 1e-7 * sp_as
    end
    @test la2010_frame(Float64)[3, :] ≈ [sind(1.5787) * sind(107.5823), -sind(1.5787) * cosd(107.5823), cosd(1.5787)]
    for h in (300.0, 1000.0, 1800.0)          # a run that ends on the first or the last knot stays finite
        tab = TabulatedOrbit(-18e6, 1000.0, [orbit_elements(sp_orbit(), 1000.0j) for j in -18_000:0]); s = SpinPrecession(Float64, tab; moon = true)
        a = advance_n(PEFRL(Float64), s, spin_start(s, 0.4, 0.0, 0.0), -h, round(Int, 18e6 / h))
        @test isfinite(obliquity(s, a)) && isfinite(obliquity(s, advance_n(PEFRL(Float64), s, a, h, round(Int, 18e6 / h))))
    end
    @test all(isnan, orbit_elements(sp_orbit(), Inf))
    @test_throws ArgumentError drift_jacobian(f, spin_start(f, 0.4, 0.0, 0.0), 1.0)
    @test_throws ArgumentError kick_jacobian(f, spin_start(f, 0.4, 0.0, 0.0), 1.0)
end

@testset "AC9 one Myr without the Moon" begin
    # benchmarks.md: "Obliquity range without the Moon", 15 to 32 deg in 1 Myr (LaskarJoutelRobutel1993); tolerance 1 deg (D148)
    f = SpinPrecession(Float64, la2004_orbit(Float64); moon = false); eps0 = deg2rad(23 + 26 / 60 + 21.448 / 3600)
    z0 = SVector(0.0, sin(eps0), cos(eps0), 0.0)            # equator of J2000 in the ecliptic J2000
    e = rad2deg.([obliquity(f, z) for z in advance_to(PEFRL(Float64), f, z0, 1000.0, 1:1000)])
    @test abs(minimum(e) - 15) < 1 && abs(maximum(e) - 32) < 1
end

@testset "AC10 frequency of the signal" begin
    f = SpinPrecession(Float64, sp_orbit(); moon = true); N = 8192; h = 2000.0
    z = advance_to(PEFRL(Float64), f, spin_start(f, deg2rad(23.44), 0.0, 0.0), 1000.0, 0:2:(2 * N))
    w = [precession_signal(f, x) for x in z]
    adv = sum(angle(w[i + 1] / w[i]) for i in 1:N) / (N * h) / sp_as
    @test abs(window_frequency(w[1:N]).nu * 2pi / h / sp_as - adv) < 1e-3
end

@testset "AC11 reversible" begin
    f = SpinPrecession(Float64, sp_orbit(); moon = true); z0 = spin_start(f, deg2rad(23.44), 0.0, 0.0); m = PEFRL(Float64)
    @test sp_angle(advance_n(m, f, advance_n(m, f, z0, -1000.0, 18_000), 1000.0, 18_000), z0) < 1e-9
end

@testset "AC12 Double64" begin
    f = SpinPrecession(Float64, sp_orbit(); moon = true); g = SpinPrecession(Double64, sp_orbit(Double64); moon = true)
    a = advance_n(PEFRL(Float64), f, spin_start(f, 0.4, 0.0, 0.0), 1000.0, 2000)
    b = advance_n(PEFRL(Double64), g, spin_start(g, Double64(0.4), Double64(0), Double64(0)), Double64(1000), 2000)
    @test eltype(b) === Double64
    @test sp_angle(a, Float64.(b)) < deg2rad(1e-8)
end

@testset "AC13 allocations, errors, non-finite" begin
    k = [SVector(0.01, 0.0, 0.01, 0.0) for _ in 1:10]; tab = TabulatedOrbit(0.0, 1000.0, k)
    f = SpinPrecession(Float64, tab; moon = true); m = PEFRL(Float64); z0 = spin_start(f, 0.4, 0.0, 0.0)
    run(m, f, z) = advance_n(m, f, z, 1000.0, 5)
    run(m, f, z0); @test (@allocated run(m, f, z0)) == 0
    @test all(isnan, sp_axis(advance_n(m, f, z0, 1000.0, 20)))
    @test all(isnan, sp_axis(run(m, f, SVector(NaN, 0.0, 1.0, 0.0))))
    @test_throws ArgumentError TabulatedOrbit(0.0, 1000.0, k[1:3])
    @test_throws ArgumentError TabulatedOrbit(0.0, 0.0, k)
    @test_throws ArgumentError QuasiperiodicOrbit(Float64; zeta = ([1.0], [0.1, 0.2], [0.0]), z = ([0.0], [0.1], [0.0]))
    @test_throws ArgumentError SpinPrecession(Float64, tab; moon = false, spin_ratio = 0.0)
    @test_throws ArgumentError SpinPrecession(Float64, tab; moon = true, spin_ratio = 1.22)
    # criterion 14, the part without the real file
    mktempdir() do d
        path = joinpath(d, "x.dat"); write(path, "0 1 0 0.01 0 0.01 0\n")
        @test_throws ArgumentError la2010_orbit(path)
        open(io -> foreach(j -> println(io, -j, " 1.0 0.0 0.01 ", 0.001j, " 0.02 0.03"), 0:9), path, "w")
        @test_throws ArgumentError la2010_orbit(path; sha256 = nothing, every = 0)
        o = la2010_orbit(path; sha256 = nothing)
        @test orbit_elements(o, -3000.0) ≈ SVector(0.01, 0.003, 0.02, 0.03)
        @test orbit_elements(la2010_orbit(path; sha256 = nothing, every = 3), -9000.0) ≈ SVector(0.01, 0.009, 0.02, 0.03)
    end
end
