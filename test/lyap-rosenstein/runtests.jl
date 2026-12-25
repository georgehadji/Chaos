# lyap-rosenstein suite (stage 02). Spec: workspaces/module-build/stages/01-spec/output/lyap-rosenstein-spec.md
# Assumed API: workspaces/module-build/stages/02-tests/output/lyap-rosenstein-test-plan.md. Vectors are 1-based, steps count
# from 0 as in the spec: divergence[i+1] is S(i). Criteria 12 to 14 are stage 04. w = 9 and the ranges are test settings.
using Test, Chaoslab, StaticArrays, StableRNGs, DoubleFloats

const LR_SEED = 20261012                  # base seed, _config/numerics-defaults.toml key `seed`

lr_curve(s, k; tau = 1, w = 9, n = 14, kw...) = rosenstein_curve(s, k; tau, w, n, kw...)
lr_slope(s, k, steps; kw...) = curve_slope(lr_curve(s, k; kw...).divergence, steps)
lr_uniform(N, offset = 0) = rand(StableRNG(LR_SEED + offset), N)

"Direct evaluation of E1 to E3 in 256-bit arithmetic: neighbours, mean logarithms, counts, and all separations by step."
function lr_direct(s, k, tau, w, n)
    b, L = BigFloat.(s), length(s) - (k - 1) * tau - n
    dist(a, c) = sqrt(sum(m -> (b[a+m*tau] - b[c+m*tau])^2, 0:k-1))
    index = [minimum((dist(a, c), c) for c in 1:L if abs(a - c) > w)[2] for a in 1:L]
    d = [dist(a + i, index[a] + i) for a in 1:L, i in 0:n]
    logs = [log.(filter(>(0), column)) for column in eachcol(d)]
    return index, [sum(x) / length(x) for x in logs], length.(logs), d
end

"Least-squares slope from its definition: the line through (i, S_i) that solves the normal equations."
function lr_fit(S, steps)
    A = [ones(BigFloat, length(steps)) big.(collect(steps))]
    return ((A' * A) \ (A' * big.(S[steps.+1])))[2]
end

"Henon recursion in one variable, 200 samples discarded, and its exponent from the tangent recursion."
function lr_henon(N)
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

function lr_standard(K, x, p, N)
    z, out = SVector(x, p), Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

function lr_logistic(N)
    x, out = 0.3, Float64[]
    for _ in 1:N
        x = 4 * x * (1 - x)
        push!(out, x)
    end
    return out
end

const LR_HENON, LR_LAMBDA = lr_henon(10^4)

@testset "AC1 geometric series, exact slope" begin
    for sign in (1, -1), k in 1:3, w in (0, 2)
        s = 2.0 .^ (sign .* (0:59))
        c = lr_curve(s, k; tau = 2, w, n = 10)
        @test abs(curve_slope(c.divergence, 0:10) - sign * log(2)) <= 16eps()
        @test c.count == fill(60 - 2 * (k - 1) - 10, 11)
    end
end

@testset "AC2 case worked out by hand" begin
    c = lr_curve([2, 0, 2, 0, 5, 0, 3, 3], 2; w = 1, n = 2)
    @test c.index == [3, 4, 1, 2, 1]
    @test c.count == [3, 5, 5]
    S = [log(3), 4 * log(3) / 5, log(9^2 * 4^2 * 10) / 10]
    @test c.divergence ≈ S atol = 4eps()
    @test curve_slope(c.divergence, 0:2) ≈ (S[3] - S[1]) / 2 atol = 4eps()
    @test curve_slope(c.divergence, 1:2) ≈ S[3] - S[2] atol = 4eps()
end

@testset "AC3 equal to the direct evaluation" begin
    s = lr_uniform(300)
    for k in 1:3, tau in 1:2, w in (0, 9)
        c = lr_curve(s, k; tau, w, n = 6)
        index, S, count, d = lr_direct(s, k, tau, w, 6)
        @test c.index == index && c.count == count
        @test all(abs.(c.divergence .- S) .<= 1e-12)
        @test all(abs(curve_slope(c.divergence, r) - lr_fit(S, r)) <= 1e-12 for r in (0:6, 1:4, 2:3))
        @test all(abs.(c.index .- eachindex(c.index)) .> w)                         # I1
        @test all(==(length(s) - (k - 1) * tau - 6), c.count)                       # I2, no separation is 0 here
        @test (c.divergence[5] - c.divergence[2]) / 3 ≈ sum(log.(d[:, 5] ./ d[:, 2])) / (3 * size(d, 1)) atol = 1e-12   # I3
    end
end

@testset "AC4 logistic recursion" begin
    for k in 1:3
        @test abs(lr_slope(lr_logistic(10^4), k, 1:6) - log(2)) <= 0.002
    end
end

@testset "AC5 Henon recursion" begin
    for k in 2:3
        @test lr_slope(LR_HENON, k, 1:8; n = 20) ≈ LR_LAMBDA rtol = 0.02
    end
end

@testset "AC6 regular orbits of the standard map" begin
    for (K, x) in ((0.5, pi + 1), (1.0, pi + 1), (2.0, pi + 0.3))
        s = lr_standard(K, x, 0.0, 10^4)
        for k in (2, 3, 5)
            @test abs(lr_slope(s, k, 0:100; n = 100)) <= 1e-5
        end
    end
end

@testset "AC7 noise rises at first, then stays flat" begin
    c = lr_curve(lr_uniform(10^4), 3)
    @test curve_slope(c.divergence, 0:3) >= 0.9
    @test abs(curve_slope(c.divergence, 4:14)) <= 0.01
end

@testset "AC8 scaling by a power of two" begin
    s = LR_HENON[1:2000]
    c = lr_curve(s, 2)
    for e in (-600, -20, 20, 600)                                                   # at 600 squares leave the range
        q = lr_curve(2.0^e .* s, 2)
        @test q.index == c.index && q.count == c.count
        @test q.divergence ≈ c.divergence .+ e * log(2) atol = 1e-12
        @test curve_slope(q.divergence, 1:8) ≈ curve_slope(c.divergence, 1:8) atol = 1e-12
    end
end

@testset "AC9 input errors" begin
    s = lr_uniform(100)
    bad(x, k = 2; kw...) = @test_throws ArgumentError lr_curve(x, k; kw...)
    for x in (NaN, Inf, -Inf)
        bad([s; x])
    end
    bad(Float64[])
    bad(s, 0)
    bad(s, 101)
    for big in (2^62, typemax(Int), typemax(UInt))
        bad(s, big)
        bad(s; tau = big)
        bad(s; w = big)
        bad(s; n = big)
    end
    bad(s; tau = 0)
    bad(s; w = -1)
    bad(s; n = 0)
    bad(s; n = 99)                                                                  # L = 0
    bad(s; ntasks = 0)
    @test length(lr_curve(s, 2; n = 79).index) == 20                                # L = 2w + 2
    bad(s; n = 80)                                                                  # L = 2w + 1
    bad(repeat([0, 0, 1], 20), 1; w = 2, n = 3)                                     # every separation is 0
    bad([0, 5, 1, 5, 1], 1; w = 1, n = 1)                                            # none left at step 1 only
    @test_throws UndefKeywordError rosenstein_curve(s, 2; w = 9, n = 14)
    @test_throws UndefKeywordError rosenstein_curve(s, 2; tau = 1, n = 14)
    @test_throws UndefKeywordError rosenstein_curve(s, 2; tau = 1, w = 9)
    @test lr_curve(s, UInt(2); tau = UInt(1), w = UInt(9), n = UInt(14)) == lr_curve(s, 2)
    S = lr_curve(s, 2).divergence
    for steps in (3:3, 5:3, -1:4, 0:15, 14:15, 0:typemax(Int), typemin(Int):3)
        @test_throws ArgumentError curve_slope(S, steps)
    end
    @test curve_slope(S, UInt(1):UInt(6)) == curve_slope(S, 1:6)
end

@testset "AC10 result independent of threads" begin
    s = LR_HENON[1:2000]
    @test lr_curve(s, 2; ntasks = 1) == lr_curve(s, 2; ntasks = 4) == lr_curve(s, 2; ntasks = 3000) == lr_curve(s, 2)
end

@testset "AC11 element types" begin
    for T in (Float64, Double64, BigFloat), sign in (1, -1), k in 1:3
        slope = lr_slope(T(2) .^ (sign .* (0:59)), k, 0:10; tau = 2, w = 2, n = 10)
        @test slope isa T
        @test abs(slope - sign * log(T(2))) <= 16eps(T)
    end
    t = Float32.(lr_uniform(300))
    @test lr_curve(t, 2) == lr_curve(Float64.(t), 2)
end

@testset "separations too small to square count as 0" begin
    # s_a = 2^a, a = 0 .. 539: pair a >= 3 has separation 7/8 2^a at step 0. The limit is 2^-485 of the scale 2^539, that is 2^54.
    s = 2.0 .^ (0:539)
    @test lr_curve(s, 1; w = 2, n = 1).count == [484, 485]
    c = lr_curve(big.(s), 1; w = 2, n = 1)
    @test c.count == [539, 539] && abs(curve_slope(c.divergence, 0:1) - log(big(2.0))) <= 1e-70
end

@testset "D143a slope of narrow element types" begin
    for (S, steps, slope) in ((Int8[-128, 127], 0:1, 255), (UInt8[10, 5, 0], 0:2, -5), (UInt[3, 2, 1], 0:2, -1),
                              (Int32[0, 2 * 10^9, -2 * 10^9], 1:2, -4 * 10^9), (Float16.(0:99), 0:99, 1))
        @test curve_slope(S, steps) === Float64(slope)
    end
    t = Float32.(lr_uniform(15))
    @test curve_slope(t, 1:9) === curve_slope(Float64.(t), 1:9)
    @test curve_slope(big.(1:5), 0:4) isa BigFloat
end

struct LROffset <: AbstractVector{Float64}
    parent::Vector{Float64}
end
Base.size(v::LROffset) = size(v.parent)
Base.axes(v::LROffset) = (Base.IdentityUnitRange(0:length(v.parent)-1),)
Base.getindex(v::LROffset, i::Int) = v.parent[i+1]

@testset "D143b views, offset indices, input unchanged" begin
    s = lr_uniform(300)
    before = copy(s)
    r = lr_curve(s, 2)
    @test s == before
    @test lr_curve(view(s, 1:200), 2) == lr_curve(s[1:200], 2)
    @test curve_slope(view(r.divergence, 1:8), 1:6) == curve_slope(r.divergence, 1:6)
    @test_throws ArgumentError lr_curve(LROffset(s), 2)
    @test_throws ArgumentError curve_slope(LROffset(r.divergence), 1:6)
end
