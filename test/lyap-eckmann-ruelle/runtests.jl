# lyap-eckmann-ruelle suite (stage 02). Spec: workspaces/module-build/stages/01-spec/output/lyap-eckmann-ruelle-spec.md
# Assumed API: workspaces/module-build/stages/02-tests/output/lyap-eckmann-ruelle-test-plan.md. `k` is the matrix
# dimension d and `neighbours` the number q of the spec. Criteria 14 to 16 are stage 04. Parameters are test settings.
using Test, Chaoslab, LinearAlgebra, StaticArrays, StableRNGs, DoubleFloats

const LE_SEED = 20261012                  # base seed, _config/numerics-defaults.toml key `seed`

le_fit(s, k; tau = 1, w = 9, neighbours = k + 4, kw...) = eckmann_ruelle_spectrum(s, k; tau, w, neighbours, kw...)
le_uniform(N, offset = 0) = rand(StableRNG(LE_SEED + offset), N)
le_median(v) = sort(v)[cld(length(v), 2)]
le_std(s) = sqrt(sum(abs2, s .- sum(s) / length(s)) / length(s))

"Recursion E6 and E7 over the last rows `rows` of the companion matrices, by Gram-Schmidt, without left out entries."
function le_recursion(rows, tau = 1)
    k, T = length(first(rows)), eltype(first(rows))
    Q, total = Matrix{T}(I, k, k), zeros(T, k)
    for alpha in rows
        Q = [Q[2:end, :]; alpha' * Q]
        for j in 1:k
            for i in 1:j-1
                Q[:, j] -= dot(Q[:, i], Q[:, j]) * Q[:, i]
            end
            r = norm(Q[:, j])
            Q[:, j] /= r
            total[j] += log(r)
        end
    end
    return total / (length(rows) * tau)
end

"Direct evaluation of E1 to E4 and E8 in 256-bit arithmetic: radius, neighbours, last row and residual per reference."
function le_direct(s, k, tau, w, q)
    b, L = BigFloat.(s), length(s) - k * tau
    return map(1:tau:L) do a
        D = [maximum(abs(b[a+j] - b[c+j]) for j in 0:(k-1)*tau) for c in 1:L]
        candidates = [c for c in 1:L if abs(a - c) > w && D[c] > 0]
        radius = sort(D[candidates])[q]
        set = filter(c -> D[c] <= radius, candidates)
        A = [b[c+m*tau] - b[a+m*tau] for c in set, m in 0:k-1]
        y = [b[c+k*tau] - b[a+k*tau] for c in set]
        alpha = (A' * A) \ (A' * y)
        return (; a, radius, set, alpha, residual = sqrt(sum(abs2, A * alpha - y) / length(set)))
    end
end

"Henon recursion in one variable, 200 samples discarded, and its largest exponent from the tangent recursion."
function le_henon(N)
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

function le_standard(K, x, p, N)
    z, out = SVector(x, p), Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

function le_logistic(N)
    x, out = 0.3, Float64[]
    for _ in 1:N
        x = 4 * x * (1 - x)
        push!(out, x)
    end
    return out
end

const LE_HENON, LE_LAMBDA = le_henon(10^4)

@testset "AC1 exact linear recursion" begin
    c = le_fit(2.0 .^ (0:31) .+ 3.0 .^ (0:31), 2; w = 0, neighbours = 5)
    @test c.exponents ≈ le_recursion(fill([-6.0, 5.0], 30)) atol = 1e-9
    @test c.count == [30, 30] && c.rank == fill(2, 30)
    @test le_fit(2.0 .^ (0:31) .+ 1e-10 .* 3.0 .^ (0:31), 2; w = 0, neighbours = 5).rank == fill(2, 30)    # a weak second direction
end

@testset "AC2 geometric series, fits of rank 1" begin
    for sign in (1, -1)
        c = le_fit(2.0 .^ (sign .* (0:59)), 1; w = 0, neighbours = 3)
        @test only(c.exponents) ≈ sign * log(2) atol = 1e-14
    end
    for (k, total) in ((2, log(4 / 5)), (3, log(8 / 21)))
        v = 2.0 .^ (0:k-1)
        c = le_fit(2.0 .^ (0:59), k; w = 0, neighbours = k + 2)
        @test c.rank == fill(1, 60 - k)
        @test c.exponents ≈ le_recursion(fill(2.0^k * v / sum(abs2, v), 60 - k)) atol = 1e-12
        @test sum(c.exponents) ≈ total atol = 1e-12
    end
end

@testset "AC3 cases worked out by hand" begin
    c = le_fit([1, 2, 0, 0, 3, 1, 2, 4], 1; w = 1, neighbours = 2)                  # ties and distances of 0
    @test c.radius == ones(7) && c.rank == ones(7) && c.count == [7]
    @test c.residual ≈ [sqrt(2), 3 / 2, 0, 0, 2, sqrt(26) / 3, 5 / 2] atol = 1e-13
    @test only(c.exponents) ≈ log(1 / 6) / 7 atol = 1e-13
    c = le_fit([1, 2, 2, 0, 2, 1, 0, 3], 1; w = 1, neighbours = 2)                  # slopes -1, 0, -1, -1, -1, 0, -1
    @test c.radius == [1, 2, 1, 1, 2, 1, 2] && c.count == [5]
    @test c.residual ≈ [sqrt(1 / 2), sqrt(5 / 3), 1, 1, 0, sqrt(8 / 3), sqrt(1 / 2)] atol = 1e-13
    @test only(c.exponents) ≈ 0 atol = 1e-13
    c = le_fit([4, 2, 4, 4, 2, 4, 4], 1; w = 0, neighbours = 2)                     # slopes -1, -1/2, 0, -1, -1/2, 0
    @test c.count == [4]
    @test only(c.exponents) ≈ log(1 / 4) / 4 atol = 1e-13
    c = le_fit([1, 1, 1, 1, 2, 0, 1, 1, 2, 0], 2; tau = 2, w = 0, neighbours = 2)   # vector 5 excludes 4 and 6 by the sample between
    @test c.radius == ones(3) && c.rank == fill(2, 3) && c.count == [3, 3]
    @test c.residual ≈ [1, sqrt(1 / 2), sqrt(2 / 3)] atol = 1e-13
    @test c.exponents ≈ [0, 0] atol = 1e-13
end

@testset "AC4 equal to the direct evaluation" begin
    s = le_uniform(300)
    for k in 1:3, tau in 1:2, w in (0, 9)
        c, d = le_fit(s, k; tau, w), le_direct(s, k, tau, w, k + 4)
        @test c.radius == [Float64(r.radius) for r in d]
        @test c.residual ≈ [r.residual for r in d] atol = 1e-9 norm = v -> maximum(abs, v)
        @test c.exponents ≈ le_recursion([r.alpha for r in d], tau) atol = 1e-9 norm = v -> maximum(abs, v)
        @test c.rank == fill(k, length(d)) && c.count == fill(length(d), k)
        @test all(abs(r.a - b) > w for r in d for b in r.set)                       # I1, of the direct evaluation
        @test sum(c.exponents) ≈ sum(log(abs(r.alpha[1])) for r in d) / (length(d) * tau) atol = 1e-10    # I2
        @test all(le_fit(s, k; tau, w, neighbours = k + 5).radius .>= c.radius)     # I1
        @test all(le_fit(s, k; tau, w = w + 3).radius .>= c.radius)                 # I1
    end
end

@testset "AC5 logistic recursion" begin
    s = le_logistic(10^4)
    @test only(le_fit(s, 1; neighbours = 20).exponents) ≈ log(2) atol = 0.005
    spurious, true_one = le_fit(s, 2; neighbours = 20).exponents
    @test true_one ≈ log(2) atol = 0.015
    @test spurious ≈ 2log(2) atol = 0.015
end

@testset "AC6 Henon recursion" begin
    c = le_fit(LE_HENON, 2; neighbours = 5)
    @test c.exponents[1] ≈ LE_LAMBDA rtol = 0.01
    @test c.exponents[2] ≈ log(0.3) - LE_LAMBDA rtol = 0.06
    @test le_median(c.residual) <= 1e-4 * le_std(LE_HENON)                          # AC8
    c = le_fit(LE_HENON, 3)
    @test 0.7 <= c.exponents[1] <= 0.9                                              # spurious
    @test c.exponents[2] ≈ LE_LAMBDA rtol = 0.02
    @test c.exponents[3] ≈ log(0.3) - LE_LAMBDA rtol = 0.02
end

@testset "AC7 regular orbits of the standard map" begin
    for (K, x) in ((0.5, pi + 1), (1.0, pi + 1), (2.0, pi + 0.3)), k in 2:4
        @test abs(le_fit(le_standard(K, x, 0.0, 10^4), k).exponents[1]) <= 0.002
    end
end

@testset "AC8 noise gives positive exponents and a large residual" begin
    s = le_uniform(10^4)
    for (k, neighbours) in ((2, 5), (3, 7))
        c = le_fit(s, k; neighbours)
        @test c.exponents[1] > 1
        @test le_median(c.residual) > 0.5 * le_std(s)
    end
end

@testset "AC9 rounded data" begin
    c = le_fit(trunc.(5000 .* (1 .- 2 .* le_logistic(10^4))), 2; w = 0, neighbours = 20)
    @test minimum(c.count) < length(c.radius)
    @test c.exponents[1] ≈ log(2) atol = 0.02
end

@testset "AC10 scaling by a power of two" begin
    s = LE_HENON[1:2000]
    c = le_fit(s, 3)
    for e in (-300, -20, 20, 300, 1022)                                             # at 1022 the squares and sums leave the range
        d = le_fit(2.0^e .* s, 3)
        @test d.exponents == c.exponents && d.count == c.count && d.rank == c.rank
        @test d.radius == 2.0^e .* c.radius && d.residual == 2.0^e .* c.residual
    end
end

struct LEOffset <: AbstractVector{Float64}
    parent::Vector{Float64}
end
Base.size(v::LEOffset) = size(v.parent)
Base.axes(v::LEOffset) = (Base.IdentityUnitRange(0:length(v.parent)-1),)
Base.getindex(v::LEOffset, i::Int) = v.parent[i+1]

@testset "AC11 input errors" begin
    s = le_uniform(100)
    bad(x, k = 2; kw...) = @test_throws ArgumentError le_fit(x, k; neighbours = 6, kw...)
    for x in (NaN, Inf, -Inf)
        bad([s; x])
    end
    bad(Float64[])
    bad(LEOffset(s))
    bad(s, 0)
    bad(s, 100)                                                                     # L = 0
    for big in (2^62, typemax(Int), typemax(UInt))
        bad(s, big)
        bad(s; tau = big)
        bad(s, 1; tau = big)
        bad(s; w = big)
        bad(s; neighbours = big)
    end
    bad(s; tau = 0)
    bad(s; w = -1)
    bad(s; neighbours = 1)                                                          # q < d
    bad(s; ntasks = 0)
    @test length(le_fit(s[1:27], 2; neighbours = 6).radius) == 25                   # L = 2w + 1 + q
    bad(s[1:26])
    bad(ones(50); w = 0)                                                            # every distance is 0
    bad(repeat([0, 1, 3, 2], 20); w = 0, neighbours = 60)                           # too few distances above 0
    bad([0, 0, 0, 0, 0, 0, 1, 2], 1; w = 0, neighbours = 2)                         # too few for some references only
    bad([3, 2, 3, 4, 3, 3], 1; w = 0, neighbours = 2)                               # every fitted slope is 0
    for missing_one in (:tau, :w, :neighbours)
        all_given = (; tau = 1, w = 9, neighbours = 6)
        @test_throws UndefKeywordError eckmann_ruelle_spectrum(s, 2; Base.structdiff(all_given, NamedTuple{(missing_one,)})...)
    end
    @test le_fit(s, UInt(2); tau = UInt(1), w = UInt(9), neighbours = UInt(6)) == le_fit(s, 2; neighbours = 6)
end

@testset "AC12 result independent of threads" begin
    s = LE_HENON[1:2000]
    c = le_fit(s, 3)
    @test all(le_fit(s, 3; ntasks) == c for ntasks in (1, 3, 4, 3000))
end

@testset "AC13 element types" begin
    for T in (Double64, BigFloat)
        c = le_fit(T(2) .^ (0:31) .+ T(3) .^ (0:31), 2; w = 0, neighbours = 5)
        @test eltype(c.exponents) == eltype(c.radius) == eltype(c.residual) == T
        @test c.exponents ≈ le_recursion(fill(T[-6, 5], 30)) atol = 1e-20
        weak = le_fit(T(2) .^ (0:31) .+ T(3) .^ (0:31) ./ T(10)^20, 2; w = 0, neighbours = 5)
        @test weak.rank == fill(2, 30)                                              # below the resolution of Float64
        rank_one = le_fit(T(2) .^ (0:59), 2; w = 0, neighbours = 4)
        @test rank_one.rank == fill(1, 58)
        @test sum(rank_one.exponents) ≈ log(T(4) / 5) atol = 1e-20
    end
    t = Float32.(le_uniform(300))
    @test le_fit(t, 2) == le_fit(Float64.(t), 2)
end

@testset "views, input unchanged" begin
    s = le_uniform(300)
    before = copy(s)
    @test le_fit(view(s, 1:200), 2) == le_fit(s[1:200], 2)
    @test only(le_fit(s, 1).count) == 299 && s == before
end

@testset "AC17 extreme ranges and the rank limit (D163)" begin
    c = le_fit([0, 1e-160, 3e-160, 7e-160, 1], 1; w = 0, neighbours = 1)            # one slope of 2.5e159
    @test c.count == [4]
    @test only(c.exponents) ≈ (3 * log(2) + log(big"2.5e159")) / 4 atol = 1e-12
    s = [1e-200 .* le_uniform(40); 1.0]
    c, d = le_fit(s, 1; w = 0, neighbours = 4), le_fit(big.(s), 1; w = 0, neighbours = 4)
    @test all(isapprox.(c.residual[1:30], d.residual[1:30]; rtol = 1e-9))           # one by one: most are near 1e-201, some near 1
    bits = le_uniform(150) .> 0.5
    for (e, rank) in ((42, 1), (36, 2))                                             # pivot ratio 11 to 42 eps and 705 to 2700 eps
        s = (0:149) .+ 2.0^-e .* bits
        @test le_fit(s, 2; w = 0, neighbours = 100).rank == fill(rank, 148)
    end
    huge = floatmax() .* (2 .* le_uniform(20) .- 1)
    @test_throws ArgumentError le_fit(huge, 1; w = 0, neighbours = 17)              # radii above the largest number
end
