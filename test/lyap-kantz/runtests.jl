# lyap-kantz suite (stage 02). Spec: workspaces/module-build/stages/01-spec/output/lyap-kantz-spec.md
# Assumed API: workspaces/module-build/stages/02-tests/output/lyap-kantz-test-plan.md. Vectors are 1-based, steps count
# from 0 as in the spec: divergence[i+1] is S(i). Criteria 12 to 14 are stage 04. Parameters and ranges are test settings.
using Test, Chaoslab, StaticArrays, StableRNGs, DoubleFloats

const LK_SEED = 20261012                  # base seed, _config/numerics-defaults.toml key `seed`

lk_curve(s, k; tau = 1, w = 9, n = 14, radius = 0.1, min_neighbours = 1, kw...) =
    kantz_curve(s, k; tau, w, n, radius, min_neighbours, kw...)
lk_slope(s, k, steps; kw...) = curve_slope(lk_curve(s, k; kw...).divergence, steps)
lk_uniform(N, offset = 0) = rand(StableRNG(LK_SEED + offset), N)
lk_range(s) = maximum(s) - minimum(s)

"Direct evaluation of E1 to E3 in 256-bit arithmetic: neighbour sets, curve and counts."
function lk_direct(s, k, tau, w, n, radius, least)
    b, L, last = BigFloat.(s), length(s) - (k - 1) * tau - n, (k - 1) * tau
    near(a, c) = abs(a - c) > w && maximum(m -> abs(b[a+m*tau] - b[c+m*tau]), 0:k-1) <= radius
    sets = [[c for c in 1:L if near(a, c)] for a in 1:L]
    used = [a for a in 1:L if length(sets[a]) >= least]
    D = [sum(abs(b[a+last+i] - b[c+last+i]) for c in sets[a]) / length(sets[a]) for a in used, i in 0:n]
    logs = [log.(filter(>(0), column)) for column in eachcol(D)]
    return sets, [sum(x) / length(x) for x in logs], length.(logs)
end

"Henon recursion in one variable, 200 samples discarded, and its exponent from the tangent recursion."
function lk_henon(N)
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

function lk_standard(K, x, p, N)
    z, out = SVector(x, p), Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

function lk_logistic(N)
    x, out = 0.3, Float64[]
    for _ in 1:N
        x = 4 * x * (1 - x)
        push!(out, x)
    end
    return out
end

const LK_HENON, LK_LAMBDA = lk_henon(10^4)

@testset "AC1 geometric series, exact slope" begin
    for (sign, radii) in ((1, (2.0^40, 2.0^57)), (-1, (2.0^-20, 2.0^-3))), radius in radii, k in 1:3, w in (0, 2)
        c = lk_curve(2.0 .^ (sign .* (0:59)), k; tau = 2, w, n = 10, radius)
        @test abs(curve_slope(c.divergence, 0:10) - sign * log(2)) <= 32eps()
        @test c.count == fill(count(>=(1), c.neighbours), 11)
    end
end

@testset "AC2 case worked out by hand" begin
    s = [0, 1, 2, 3, 1, 1, 2, 2, 5]
    c = lk_curve(s, 2; w = 1, n = 2, radius = 1, min_neighbours = 2)
    @test c.neighbours == [2, 2, 1, 0, 2, 3]
    @test c.count == [4, 3, 4]
    @test c.divergence ≈ [log(1 / 12) / 4, log(1 / 3) / 3, log(12.5) / 4] atol = 4eps()
    c = lk_curve(s, 2; w = 1, n = 2, radius = 1, min_neighbours = 1)
    @test c.neighbours == [2, 2, 1, 0, 2, 3]
    @test c.count == [5, 4, 5]
    @test c.divergence ≈ [log(1 / 12) / 5, log(1 / 3) / 4, log(50) / 5] atol = 4eps()
end

@testset "AC3 equal to the direct evaluation" begin
    s = lk_uniform(300)
    for k in 1:3, tau in 1:2, w in (0, 9), least in (1, 3)
        c = lk_curve(s, k; tau, w, n = 6, radius = 0.15, min_neighbours = least)
        sets, S, count, = lk_direct(s, k, tau, w, 6, 0.15, least)
        @test c.neighbours == length.(sets) && c.count == count
        @test all(abs.(c.divergence .- S) .<= 1e-12)
        @test all(a in sets[b] && abs(a - b) > w for a in eachindex(sets) for b in sets[a])   # I1, of the direct evaluation
        @test maximum(c.count) <= sum(>=(least), c.neighbours)                      # I2
        @test exp(c.divergence[1]) <= 0.15 * (1 + 4eps())                           # I3
        smaller = lk_curve(s, k; tau, w, n = 6, radius = 0.1, min_neighbours = 1)
        @test all(smaller.neighbours .<= c.neighbours)                              # I2
    end
end

@testset "AC4 logistic recursion" begin
    for k in 1:3
        @test abs(lk_slope(lk_logistic(10^4), k, 1:4; radius = 0.001) - log(2)) <= 0.01
    end
end

@testset "AC5 Henon recursion" begin
    for k in 2:3
        @test lk_slope(LK_HENON, k, 1:6; n = 20, radius = 0.003 * lk_range(LK_HENON)) ≈ LK_LAMBDA rtol = 0.04
    end
end

@testset "AC6 regular orbits of the standard map" begin
    for (K, x) in ((0.5, pi + 1), (1.0, pi + 1), (2.0, pi + 0.3))
        s = lk_standard(K, x, 0.0, 10^4)
        for k in (2, 3, 5), share in (0.01, 0.003)
            @test abs(lk_slope(s, k, 1:100; n = 100, radius = share * lk_range(s))) <= 1e-4
        end
    end
end

@testset "AC7 noise rises in the first step only" begin
    S = lk_curve(lk_uniform(10^4), 3; radius = 0.03).divergence
    @test S[2] - S[1] >= 2.5
    @test abs(curve_slope(S, 1:14)) <= 0.01
end

@testset "AC8 scaling by a power of two" begin
    s = LK_HENON[1:2000]
    c = lk_curve(s, 2; radius = 0.03)
    for e in (-600, -20, 20, 600, 1023)                                             # at 1023 differences leave the range
        q = lk_curve(2.0^e .* s, 2; radius = 2.0^e * 0.03)
        @test q.neighbours == c.neighbours && q.count == c.count
        @test q.divergence ≈ c.divergence .+ e * log(2) atol = 1e-12
        @test curve_slope(q.divergence, 1:6) ≈ curve_slope(c.divergence, 1:6) atol = 1e-12
    end
end

struct LKOffset <: AbstractVector{Float64}
    parent::Vector{Float64}
end
Base.size(v::LKOffset) = size(v.parent)
Base.axes(v::LKOffset) = (Base.IdentityUnitRange(0:length(v.parent)-1),)
Base.getindex(v::LKOffset, i::Int) = v.parent[i+1]

@testset "AC9 input errors" begin
    s = lk_uniform(100)
    bad(x, k = 2; kw...) = @test_throws ArgumentError lk_curve(x, k; radius = 0.3, kw...)
    for x in (NaN, Inf, -Inf)
        bad([s; x])
    end
    bad(Float64[])
    bad(LKOffset(s))
    bad(s, 0)
    bad(s, 101)
    for big in (2^62, typemax(Int), typemax(UInt))
        bad(s, big)
        bad(s; tau = big)
        bad(s; w = big)
        bad(s; n = big)
        bad(s; min_neighbours = big)
    end
    bad(s; tau = 0)
    bad(s; w = -1)
    bad(s; n = 0)
    bad(s; n = 99)                                                                  # L = 0
    bad(s; min_neighbours = 0)
    bad(s; ntasks = 0)
    for radius in (0, -0.1, NaN, Inf, big"1e-400", big"1e400")                      # the last two leave Float64
        @test_throws ArgumentError lk_curve(s, 2; radius)
    end
    @test length(lk_curve(s, 2; n = 79, radius = 1).neighbours) == 20               # L = 2w + 2
    bad(s; n = 80, radius = 1)                                                      # L = 2w + 1
    @test_throws ArgumentError lk_curve(s, 2; radius = 1e-9)                        # no vector has a neighbour
    @test_throws ArgumentError lk_curve([0, 5, 1, 5, 1], 1; w = 1, n = 1, radius = 1)  # every mean separation is 0 at step 1
    for missing_one in (:tau, :w, :n, :radius, :min_neighbours)
        all_given = (; tau = 1, w = 9, n = 14, radius = 0.3, min_neighbours = 1)
        @test_throws UndefKeywordError kantz_curve(s, 2; Base.structdiff(all_given, NamedTuple{(missing_one,)})...)
    end
    @test lk_curve(s, UInt(2); tau = UInt(1), w = UInt(9), n = UInt(14), min_neighbours = UInt(1)) == lk_curve(s, 2)
end

@testset "AC10 result independent of threads" begin
    s = LK_HENON[1:2000]
    c = lk_curve(s, 2; radius = 0.03)
    @test all(lk_curve(s, 2; radius = 0.03, ntasks) == c for ntasks in (1, 3, 4, 3000))
end

@testset "AC11 element types" begin
    for T in (Float64, Double64, BigFloat), (sign, radius) in ((1, T(2)^57), (-1, T(2)^-3)), k in 1:3
        slope = lk_slope(T(2) .^ (sign .* (0:59)), k, 0:10; tau = 2, w = 2, n = 10, radius)
        @test slope isa T
        @test abs(slope - sign * log(T(2))) <= 32eps(T)
    end
    s = big.(lk_uniform(100))
    @test lk_curve(s, 2; n = 6, radius = big"0.3").divergence ≈ lk_direct(s, 2, 1, 9, 6, big"0.3", 1)[2] atol = 1e-70
    t = Float32.(lk_uniform(300))
    @test lk_curve(t, 2) == lk_curve(Float64.(t), 2)
    @test lk_curve(t, 2; radius = 0.1f0) == lk_curve(t, 2; radius = Float64(0.1f0))
end

@testset "views, input unchanged" begin
    s = lk_uniform(300)
    before = copy(s)
    @test lk_curve(view(s, 1:200), 2) == lk_curve(s[1:200], 2)
    @test lk_curve(s, 2).count[1] > 0 && s == before
end
