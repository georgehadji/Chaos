# lyap-wolf suite (stage 02). Spec: workspaces/module-build/stages/01-spec/output/lyap-wolf-spec.md
# Assumed API: workspaces/module-build/stages/02-tests/output/lyap-wolf-test-plan.md. Indices are 1-based: i here is i - 1 there.
# Criteria 12 to 14 are stage 04. E = 1, w = 9, d_min = 0, d_max = 0.05 R are test settings of the spec.
using Test, Chaoslab, StaticArrays, StableRNGs, DoubleFloats

const LW_SEED = 20261012                  # base seed, _config/numerics-defaults.toml key `seed`

lw_range(s) = maximum(s) - minimum(s)
lw_wolf(s, k; tau = 1, evolve = 1, w = 9, dmin = 0, dmax = 0.05 * lw_range(s), kw...) =
    wolf_exponent(s, k; tau, evolve, w, dmin, dmax, kw...)

"Direct evaluation of A1 to A6 in 256-bit arithmetic: vector of (i, j, d, g, kind), and whether the run ended early."
function lw_direct(s, k, tau, E, w, dmin, dmax)
    b, L = BigFloat.(s), length(s) - (k - 1) * tau - E
    vec(i, j) = [b[i+m*tau] - b[j+m*tau] for m in 0:k-1]
    len(u) = sqrt(sum(abs2, u))
    d, j = minimum((len(vec(1, m)), m) for m in 1:L if m - 1 > w && len(vec(1, m)) >= dmin)
    i, kind, out = 1, :first, []
    while true
        v = vec(i + E, j + E)
        push!(out, (i, j, d, log(len(v) / d), kind))
        i += E
        i > L && return out, false
        candidates = map(m for m in 1:L if abs(i - m) > w) do m
            u = vec(i, m)
            angle = k == 1 ? big(0.0) : acos(min(big(1.0), abs(sum(u .* v)) / (len(u) * len(v))))
            (angle, len(u), m)
        end
        found = nothing
        for limit in (0.3, 0.6, 1.2, 2.4), z in 1:5
            near = filter(c -> dmin <= c[2] <= z * dmax, candidates)
            isempty(near) && continue
            best = minimum(near)
            best[1] < limit && (found = (best, limit == 0.3 && z == 1); break)
        end
        if found === nothing
            j, d, kind = j + E, len(v), :kept
            j > L && return out, true
        else
            (_, d, j), strict = found
            kind = strict ? :direct : :relaxed
        end
    end
end

"I1 to I3 of the spec on the step records of a run."
function lw_invariants(r, s, k, tau, E, w, dmin)
    L = length(s) - (k - 1) * tau - E
    new = r.kind .!= :kept
    ok = all(abs.(r.i .- r.j)[new] .> w) && all(r.distance[new] .>= dmin) && all(r.distance .> 0)
    ok &= all(n -> new[n] || r.j[n] - r.i[n] == r.j[n-1] - r.i[n-1], eachindex(new))
    ok &= r.early || length(r.i) == cld(L, E)
    ok &= all(n -> new[n] || isapprox(r.growth[n-1], log(r.distance[n] / r.distance[n-1]); atol = 1e-12), eachindex(new))
    return ok && r.exponent ≈ sum(r.growth) / (length(r.growth) * E)
end

"Henon recursion in one variable, 200 samples discarded, and its exponent from the tangent recursion."
function lw_henon(N)
    a, b, da, db = 0.1, 0.1, 0.0, 1.0
    out, total = Float64[], 0.0
    for n in 1:N+200
        a, b, da, db = b, 1 - 1.4 * b^2 + 0.3 * a, db, -2.8 * b * db + 0.3 * da
        r = hypot(da, db)
        da, db = da / r, db / r
        n > 200 && (push!(out, b); total += log(r))
    end
    return out, total / N
end

function lw_standard(K, x, p, N)
    z, out = SVector(x, p), Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

function lw_logistic(N)
    x, out = 0.3, Float64[]
    for _ in 1:N
        x = 4 * x * (1 - x)
        push!(out, x)
    end
    return out
end

const LW_HENON, LW_LAMBDA = lw_henon(10^4)
lw_uniform(N, offset = 0) = rand(StableRNG(LW_SEED + offset), N)

@testset "AC1 geometric series, exact exponent" begin
    for sign in (1, -1), k in 1:3, E in (1, 3)
        s = 2.0 .^ (sign .* (0:59))
        all_in = lw_wolf(s, k; tau = 2, evolve = E, w = 2, dmax = Inf)
        none_in = lw_wolf(s, k; tau = 2, evolve = E, w = 2, dmax = 1e-30)
        @test abs(all_in.exponent - sign * log(2)) <= 4eps()
        @test abs(none_in.exponent - sign * log(2)) <= 4eps()
        @test !all_in.early && !(:kept in all_in.kind)
        @test none_in.early && all(==(:kept), none_in.kind[2:end])
    end
end

@testset "AC2 case worked out by hand" begin
    r = lw_wolf([6, 0, 1, 2, 1, 0, 12, 0], 2; w = 1, dmax = 1.5)
    @test r.i == 1:6
    @test r.j == [4, 5, 5, 1, 2, 3]
    @test r.kind == [:first, :direct, :relaxed, :relaxed, :direct, :kept]
    @test r.distance ≈ sqrt.([17, 2, 4, 17, 2, 101]) rtol = 4eps()
    @test r.growth ≈ log.([2 / 17, 101 / 2, 125 / 4, 2 / 17, 101 / 2, 101 / 101]) ./ 2 atol = 4eps()
    @test !r.early
end

@testset "AC3 every step equals the direct evaluation" begin
    s = lw_uniform(300)
    dmax = 0.05 * lw_range(s)
    for (tau, w, dmin) in ((1, 0, 0.0), (1, 9, 0.0), (2, 9, 0.4 * dmax)), k in 1:3, E in 1:2
        r = lw_wolf(s, k; tau, evolve = E, w, dmin)
        direct, early = lw_direct(s, k, tau, E, w, dmin, dmax)
        @test r.early == early
        @test collect(zip(r.i, r.j, r.kind)) == [(c[1], c[2], c[5]) for c in direct]
        @test all(isapprox.(r.distance, [c[3] for c in direct]; rtol = 1e-12))
        @test all(isapprox.(r.growth, [c[4] for c in direct]; atol = 1e-12))
        @test lw_invariants(r, s, k, tau, E, w, dmin)
    end
end

@testset "AC4 logistic recursion" begin
    s = lw_logistic(10^4)
    for E in 1:2
        @test abs(lw_wolf(s, 1; evolve = E).exponent - log(2)) <= 0.005
    end
end

@testset "AC5 Henon recursion" begin
    for k in 2:3
        @test lw_wolf(LW_HENON, k).exponent ≈ LW_LAMBDA rtol = 0.05
    end
end

@testset "AC6 regular orbits of the standard map" begin
    for (K, x) in ((0.5, pi + 1), (1.0, pi + 1), (2.0, pi + 0.3))
        s = lw_standard(K, x, 0.0, 10^4)
        for k in (2, 3, 5), E in (1, 4)
            @test abs(lw_wolf(s, k; evolve = E).exponent) <= 0.001
        end
    end
end

@testset "AC7 noise gives a positive value" begin
    @test lw_wolf(lw_uniform(10^4), 3).exponent >= 1
end

@testset "AC8 scaling by a power of two" begin
    s = LW_HENON[1:2000]
    dmin, dmax = 0.001, 0.05 * lw_range(LW_HENON)
    r = lw_wolf(s, 2; dmin, dmax)
    @test lw_invariants(r, s, 2, 1, 1, 9, dmin)
    for c in (2.0^-20, 2.0^20, 2.0^-600, 2.0^600)                                    # the last two: squares leave the range
        q = lw_wolf(c .* s, 2; dmin = c * dmin, dmax = c * dmax)
        @test (q.i, q.j, q.kind, q.growth, q.exponent, q.early) == (r.i, r.j, r.kind, r.growth, r.exponent, r.early)
        @test q.distance == c .* r.distance
    end
end

@testset "AC9 input errors" begin
    s = lw_uniform(100)
    bad(x, k = 2; kw...) = @test_throws ArgumentError lw_wolf(x, k; dmax = 0.05, kw...)
    for x in (NaN, Inf, -Inf)
        bad([s; x])
    end
    bad(Float64[])
    bad(s, 0)
    bad(s, 101)
    for big in (2^62, typemax(Int), typemax(UInt))
        bad(s, big)
        bad(s; tau = big)
        bad(s; evolve = big)
        bad(s; w = big)
    end
    bad(s; tau = 0)
    bad(s; evolve = 0)
    bad(s; evolve = 99)                                                             # L = 0
    bad(s; w = -1)
    bad(s; dmin = -0.1)
    bad(s; dmin = 0.05)                                                             # d_min = d_max
    bad(s; dmin = NaN)
    @test_throws ArgumentError lw_wolf(s, 2; dmax = NaN)
    for theta in (0, -0.1, 1.6, NaN)
        bad(s; theta)
    end
    bad(fill(0.5, 100))                                                             # every distance is 0
    @test_throws ArgumentError lw_wolf(s, 2; dmin = 10, dmax = 20)                  # no first partner
    @test_throws ArgumentError lw_wolf([1, 5, 2, 5, 9, 7], 1; w = 0, dmax = 1)      # 1 and 2 are both followed by 5
    @test_throws UndefKeywordError wolf_exponent(s, 2; evolve = 1, w = 9, dmin = 0, dmax = 1)
    @test_throws UndefKeywordError wolf_exponent(s, 2; tau = 1, w = 9, dmin = 0, dmax = 1)
    @test_throws UndefKeywordError wolf_exponent(s, 2; tau = 1, evolve = 1, dmin = 0, dmax = 1)
    @test_throws UndefKeywordError wolf_exponent(s, 2; tau = 1, evolve = 1, w = 9, dmax = 1)
    @test_throws UndefKeywordError wolf_exponent(s, 2; tau = 1, evolve = 1, w = 9, dmin = 0)
    @test lw_wolf(s, 2; theta = 0.3) == lw_wolf(s, 2)                               # the only default
    @test lw_wolf(s, UInt(2); tau = UInt(1), evolve = UInt(1), w = UInt(9)) == lw_wolf(s, 2)
end

@testset "AC10 result independent of threads" begin
    s = LW_HENON[1:2000]
    r = lw_wolf(s, 2)
    @test all(==(r), fetch.([Threads.@spawn(lw_wolf(s, 2)) for _ in 1:4]))
end

@testset "AC11 element types" begin
    for T in (Float64, Double64, BigFloat), sign in (1, -1), k in 1:3
        r = lw_wolf(T(2) .^ (sign .* (0:59)), k; tau = 2, w = 2, dmax = Inf)
        @test r.exponent isa T
        @test abs(r.exponent - sign * log(T(2))) <= 4eps(T)
    end
    t = Float32.(lw_uniform(300))
    @test lw_wolf(t, 2; dmax = 0.05) == lw_wolf(Float64.(t), 2; dmax = 0.05)
end
