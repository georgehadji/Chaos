# Elements from a state and refinement of coarse samples (spec Amendment D178, criteria 25 to 29; criterion 30 needs a published archive: stage 04).

"State (r, v) of a two-body orbit from classical elements (angles in rad), by the rotations node, inclination, pericentre; written out here, not taken from the module."
function sp_state(a, e, inc, node, peri, anomaly, mu)
    c = cos(anomaly); s = sin(anomaly); par = a * (1 - e^2); d = par / (1 + e * c); w = sqrt(mu / par)
    rz(x) = SMatrix{3, 3}(cos(x), sin(x), 0, -sin(x), cos(x), 0, 0, 0, 1); rx(x) = SMatrix{3, 3}(1, 0, 0, 0, cos(x), sin(x), 0, -sin(x), cos(x))
    R = rz(node) * rx(inc) * rz(peri)
    return R * SVector(d * c, d * s, 0.0), R * SVector(-w * s, w * (e + c), 0.0)
end
sp_khqp(e, inc, node, peri) = SVector(e * cos(node + peri), e * sin(node + peri), sin(inc / 2) * cos(node), sin(inc / 2) * sin(node))

@testset "AC25 elements from a state" begin
    rng = StableRNG(SP_SEED + 178)
    for mu in (1.0, 4pi^2, 0.01), e in (0.0, 0.0167, 0.2, 0.4), inc in (0.0, 1e-6, 0.03, 0.8, pi / 2), _ in 1:10
        node, peri, f = 2pi * rand(rng, 3); a = 0.3 + 30 * rand(rng)
        y = orbit_from_state(sp_state(a, e, inc, node, peri, f, mu)..., mu)
        @test y isa SVector{4, Float64}
        @test norm(y - sp_khqp(e, inc, node, peri), Inf) < 1e-13
    end
    y = orbit_from_state(sp_state(1.0, 0.1, 0.3, 1.0, 2.0, 0.5, 1.0)..., 1.0)          # the normal of the module's own Equation 2
    r, v = sp_state(1.0, 0.1, 0.3, 1.0, 2.0, 0.5, 1.0); o = TabulatedOrbit(0.0, 1.0, fill(y, 4))
    @test orbit_normal(o, 1.5)[1] ≈ normalize(cross(r, v)) atol = 1e-14
end

@testset "AC26 the place on the orbit does not matter" begin
    ref = sp_khqp(0.25, 0.4, 5.0, 1.3)
    @test all(norm(orbit_from_state(sp_state(5.2, 0.25, 0.4, 5.0, 1.3, 2pi * j / 24, 1.001)..., 1.001) - ref, Inf) < 1e-13 for j in 0:23)
end

@testset "AC27 refinement: constant, samples, ends" begin
    y = SVector(0.3, -0.01, 0.02, 1.0); o = refined_orbit(-1.0e6, 9999.98, fill(y, 60), 10)
    @test all(k -> norm(k - y, Inf) < 1e-14, o.knots)
    rng = StableRNG(SP_SEED + 179); s = [SVector{4}(rand(rng, 4)) for _ in 1:80]
    for m in (1, 4, 10)
        o = refined_orbit(-1.0e6, 9999.98, s, m)
        @test o.knots[1:m:end] == s[25:56]                  # 24 samples are lost at each end
        @test o.dt ≈ 9999.98 / m rtol = 1e-14
        @test abs(o.t0 - (-1.0e6 + 24 * 9999.98)) < 1e-9 * 9999.98
        @test abs(o.t0 + (length(o.knots) - 1) * o.dt - (-1.0e6 + 55 * 9999.98)) < 1e-9 * 9999.98
    end
end

@testset "AC28 La2004 series from samples every 10 000 years" begin
    la = la2004_orbit(Float64); o = refined_orbit(-14.3e6, 1.0e4, [orbit_elements(la, -14.3e6 + 1.0e4 * j) for j in 0:1460], 10)
    worst = maximum(t -> norm(orbit_elements(o, t) - orbit_elements(la, t), Inf), -14.0e6:3700.0:0.0)
    @test worst < 1e-6
end

@testset "AC29 wrong input" begin
    y = SVector(0.01, 0.0, 0.01, 0.0); s = fill(y, 60)
    @test_throws ArgumentError refined_orbit(0.0, 1.0e4, s[1:48], 10)
    @test_throws ArgumentError refined_orbit(0.0, 1.0e4, s, 0)
    @test_throws ArgumentError refined_orbit(0.0, 0.0, s, 10)
    @test_throws ArgumentError refined_orbit(0.0, 1.0e4, setindex!(copy(s), SVector(NaN, 0.0, 0.0, 0.0), 30), 10)
    @test_throws ArgumentError refined_orbit(0.0, 1.0e4, setindex!(copy(s), SVector(0.01, 0.0, Inf, 0.0), 60), 10)      # the last sample enters no knot
    @test !any(isfinite, orbit_from_state(SVector(NaN, 0.0, 0.0), SVector(0.0, 1.0, 0.0), 1.0))
    @test !any(isfinite, orbit_from_state(SVector(1.0, 0.0, 0.0), SVector(0.0, Inf, 0.0), 1.0))
end
