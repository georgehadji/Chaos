# Embedding suite (stage 02). Spec: workspaces/module-build/stages/01-spec/output/embedding-spec.md
# Assumed API: workspaces/module-build/stages/02-tests/output/embedding-test-plan.md. Indices are 1-based: i here is i - 1 there.
# Criteria 12 and 13 are stage 04. R_tol = 15, A_tol = 2, p = 0.01 are test settings of the spec.
using Test, Chaoslab, StaticArrays, StableRNGs, DoubleFloats

const EM_SEED = 20261012                  # base seed, _config/numerics-defaults.toml key `seed`

em_fnn(s; tau = 1, w = 0, kmax = 6, r_tol = 15, a_tol = 2, p = 0.01, kw...) =
    false_neighbours(s; tau, w, kmax, r_tol, a_tol, p, kw...)

"Direct evaluation of E2 and E3 in 256-bit arithmetic: smallest index among the minima."
function em_direct(s, k, tau, w, L)
    b = BigFloat.(s)
    index, distance = zeros(Int, L), zeros(BigFloat, L)
    for i in 1:L
        best = BigFloat(Inf)
        for j in 1:L
            abs(i - j) > w || continue
            d2 = sum((b[i+m*tau] - b[j+m*tau])^2 for m in 0:k-1)
            d2 < best && ((best, index[i]) = (d2, j))
        end
        distance[i] = sqrt(best)
    end
    return index, distance
end

"Largest D_i / d_i at dimension k (delay 1, no window), with 0/0 = 0."
function em_max_ratio(s, k)
    L = length(s) - k
    nb = nearest_neighbours(s, k; tau = 1, w = 0, L)
    return maximum(1:L) do i
        D = abs(s[i+k] - s[nb.index[i]+k])
        iszero(D) ? zero(D) : D / nb.distance[i]
    end
end

function em_quadratic(N)
    a, b = 0.1, 0.1
    out = Float64[]
    for i in 1:N+200
        a, b = b, 1 - 1.4 * b^2 + 0.3 * a
        i > 200 && push!(out, b)
    end
    return out
end

function em_standard(K, N)
    z, out = SVector(0.3, 0.2), Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

const EM_QUAD = em_quadratic(10^4)
const EM_PERIODIC = [repeat([0.0, 0.0, 1.0], 100); 0.0]
em_uniform(N, offset = 0) = rand(StableRNG(EM_SEED + offset), N)

@testset "AC1 delay vectors" begin
    y = delay_vectors(0.0:19.0, 3, 4)
    @test size(y) == (3, 12)
    @test all(y[:, i+1] == [i, i + 4, i + 8] for i in 0:11)
    @test delay_vectors(0.0:19.0, 1, 7) == reshape(0.0:19.0, 1, 20)
end

@testset "AC2 neighbours equal the direct evaluation" begin
    s = em_uniform(500)
    for tau in (1, 3), k in 1:3, w in (0, 1, 10)
        L = 500 - k * tau
        nb = nearest_neighbours(s, k; tau, w, L)
        index, distance = em_direct(s, k, tau, w, L)
        @test nb.index == index
        @test all(abs.(nb.distance .- distance) .<= 4 * eps() .* distance)
        @test all(abs(i - j) > w for (i, j) in pairs(nb.index))                     # I1
    end
    near(k, w) = nearest_neighbours(s, k; tau = 1, w, L = 497).distance
    @test all(near(2, 0) .<= near(2, 1) .<= near(2, 10))                            # I2, window
    @test all(near(1, 1) .<= near(2, 1) .<= near(3, 1))                             # I2, dimension
    @test nearest_neighbours(s, 3; tau = 2, w = 1).index == nearest_neighbours(s, 3; tau = 2, w = 1, L = 496).index   # default L
    c = nearest_neighbours(fill(0.7, 30), 2; tau = 1, w = 2)                        # ties: smallest admissible index
    @test all(iszero, c.distance)
    @test c.index == [i > 3 ? 1 : i + 3 for i in 1:29]
end

@testset "AC3 periodic series, exact shares" begin
    f = em_fnn(EM_PERIODIC; kmax = 2)
    @test f.n == [300, 299]
    @test f.share == [101 / 300, 0.0]
    @test f.share_ratio == [101 / 300, 0.0]                                         # E5: x/0 = Inf, 0/0 = 0
    @test f.dimension == 2
    @test all(iszero, em_fnn(fill(0.5, 50); kmax = 3).share)                        # E5 with R_A = 0
    # E4, second condition: R_A = 1/2 with divisor N, so D / R_A is 0 or exactly 2; five of seven neighbours have D = 1
    square = [0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]
    @test em_fnn(square; kmax = 1, a_tol = 1.99).share_size == [5 / 7]
    @test em_fnn(square; kmax = 1, a_tol = 2).share_size == [0.0]
end

@testset "AC4 quadratic recursion" begin
    f = em_fnn(EM_QUAD)
    @test f.share[1] >= 0.5
    @test all(iszero, f.share[2:6])
    @test f.dimension == 2
    @test em_max_ratio(EM_QUAD, 2) <= sqrt((2.8 * maximum(abs, EM_QUAD))^2 + 0.09) * (1 + 1e-6)
end

@testset "AC5 quasi-periodic series" begin
    omega = 2pi * (sqrt(5) - 1) / 2
    s = cos.(omega .* (0:10^4-1) .+ 0.4)
    f = em_fnn(s; r_tol = 2)
    @test f.share[1] >= 0.9
    @test all(iszero, f.share[2:6])
    @test em_max_ratio(s, 2) <= sqrt(1 + 4 * cos(omega)^2) * (1 + 1e-6)
end

@testset "AC6 noise is not accepted" begin
    s = em_uniform(10^4, 6)
    f = em_fnn(s)
    @test all(>=(0.1), f.share)
    @test f.dimension === nothing
    # the first condition alone: the same numbers as A_tol = Inf
    @test f.share_ratio[6] <= 0.01
    short = s[1:1000]
    off = em_fnn(short; a_tol = Inf)
    @test off.share == off.share_ratio == em_fnn(short).share_ratio
    @test all(iszero, off.share_size)
end

@testset "AC7 chaotic standard map" begin
    f = em_fnn(em_standard(2.0, 10^4); kmax = 5)
    @test f.share[1] >= 0.95
    @test f.share[5] <= 0.01
end

@testset "AC8 scaling by a power of two" begin
    f = em_fnn(EM_QUAD; kmax = 3)
    nb = nearest_neighbours(EM_QUAD, 2; tau = 1, w = 0)
    for c in (2.0^-20, 2.0^20)
        @test nearest_neighbours(c .* EM_QUAD, 2; tau = 1, w = 0).index == nb.index
        @test em_fnn(c .* EM_QUAD; kmax = 3) == f
    end
end

@testset "AC9 input errors" begin
    s = em_uniform(100)
    for bad in (NaN, Inf, -Inf)
        t = copy(s); t[50] = bad
        @test_throws ArgumentError delay_vectors(t, 2, 1)
        @test_throws ArgumentError nearest_neighbours(t, 2; tau = 1, w = 0)
        @test_throws ArgumentError em_fnn(t)
    end
    @test_throws ArgumentError delay_vectors(s, 0, 1)
    @test_throws ArgumentError delay_vectors(s, 2, 0)
    @test_throws ArgumentError delay_vectors(s, 101, 1)                             # no vector left
    @test_throws ArgumentError nearest_neighbours(s, 0; tau = 1, w = 0)
    @test_throws ArgumentError nearest_neighbours(s, 2; tau = 0, w = 0)
    @test_throws ArgumentError nearest_neighbours(s, 2; tau = 1, w = -1)
    @test_throws ArgumentError nearest_neighbours(s, 2; tau = 1, w = 0, L = 100)    # only 99 vectors
    @test length(nearest_neighbours(s, 2; tau = 1, w = 5, L = 12).index) == 12      # L = 2w + 2
    @test_throws ArgumentError nearest_neighbours(s, 2; tau = 1, w = 5, L = 11)
    for kw in ((; tau = 0), (; w = -1), (; kmax = 0), (; r_tol = 0), (; r_tol = NaN), (; a_tol = 0), (; a_tol = NaN),
               (; p = 0), (; p = 1), (; p = NaN), (; kmax = 99))                    # kmax = 99 leaves L = 1
        @test_throws ArgumentError em_fnn(s; kw...)
    end
    @test_throws UndefKeywordError nearest_neighbours(s, 2; w = 0)                  # no defaults (spec, Algorithm)
    @test_throws UndefKeywordError nearest_neighbours(s, 2; tau = 1)
    @test_throws UndefKeywordError false_neighbours(s; tau = 1, w = 0, kmax = 2, a_tol = 2, p = 0.01)
    @test_throws UndefKeywordError false_neighbours(s; tau = 1, w = 0, kmax = 2, r_tol = 15, p = 0.01)
end

@testset "AC10 result independent of the number of tasks" begin
    s = EM_QUAD[1:3000]
    a, b = (nearest_neighbours(s, 3; tau = 1, w = 5, ntasks) for ntasks in (1, 4))
    @test a.index == b.index && a.distance == b.distance
    @test em_fnn(s; ntasks = 1) == em_fnn(s; ntasks = 4)
end

@testset "AC11 element types" begin
    nb, f = nearest_neighbours(EM_PERIODIC, 1; tau = 1, w = 0), em_fnn(EM_PERIODIC; kmax = 2)
    for T in (Double64, BigFloat)
        t = T.(EM_PERIODIC)
        @test nearest_neighbours(t, 1; tau = 1, w = 0).index == nb.index
        @test nearest_neighbours(t, 1; tau = 1, w = 0).distance isa Vector{T}
        @test eltype(delay_vectors(t, 2, 1)) == T
        @test em_fnn(t; kmax = 2) == f
    end
end

# Amendment D141 (findings of the stage 04 review).
"Series whose first index is 0."
struct EMOffset <: AbstractVector{Float64}
    parent::Vector{Float64}
end
Base.size(v::EMOffset) = size(v.parent)
Base.axes(v::EMOffset) = (Base.IdentityUnitRange(0:length(v.parent)-1),)
Base.getindex(v::EMOffset, i::Int) = v.parent[i+1]

@testset "D141a shares with delay and window equal the direct evaluation" begin
    s = [cos(0.11 * i) + 0.3 * cos(0.11 * sqrt(2) * i) for i in 1:400]
    R_A = sqrt(sum((BigFloat.(s) .- sum(BigFloat.(s)) / 400) .^ 2) / 400)
    function direct(tau, w, k)
        L = 400 - k * tau
        index, distance = em_direct(s, k, tau, w, L)
        gap = [abs(BigFloat(s[i+k*tau]) - s[index[i]+k*tau]) for i in 1:L]
        return count(gap .> 1.5 .* distance .|| gap .> 0.5 .* R_A) / L
    end
    shares(tau, w) = em_fnn(s; tau, w, kmax = 3, r_tol = 1.5, a_tol = 0.5).share
    for (tau, w) in ((3, 0), (1, 20), (3, 20))
        @test shares(tau, w) == [direct(tau, w, k) for k in 1:3]
        @test shares(tau, w) != shares(1, 0)                                        # the case can tell the parameters apart
    end
end

@testset "D141b strict limits" begin
    powers = 2.0 .^ (0:7)                                                           # every D / d is exactly 2 at k = 1
    @test em_fnn(powers; kmax = 1, r_tol = 2).share_ratio == [0.0]
    @test em_fnn(powers; kmax = 1, r_tol = prevfloat(2.0)).share_ratio == [1.0]
    @test em_fnn(EM_PERIODIC; kmax = 1, p = 101 / 300).dimension === nothing
    @test em_fnn(EM_PERIODIC; kmax = 1, p = nextfloat(101 / 300)).dimension == 1
end

@testset "D141c range and input type of the series" begin
    s = em_uniform(1000)
    nb, f = nearest_neighbours(s, 2; tau = 1, w = 0), em_fnn(s; kmax = 2)
    for c in (2.0^-900, 2.0^-600, 2.0^600, 2.0^1000)                                # the squares leave the Float64 range
        scaled = nearest_neighbours(c .* s, 2; tau = 1, w = 0)
        @test scaled.index == nb.index
        @test scaled.distance == c .* nb.distance
        @test em_fnn(c .* s; kmax = 2) == f
    end
    for T in (Float16, Float32)
        t = T.(100 .* s)
        @test em_fnn(t; kmax = 2) == em_fnn(Float64.(t); kmax = 2)
        @test nearest_neighbours(t, 2; tau = 1, w = 0) == nearest_neighbours(Float64.(t), 2; tau = 1, w = 0)
    end
end

@testset "D141d extreme arguments" begin
    s = em_uniform(100)
    @test nearest_neighbours(s, UInt(2); tau = UInt(1), w = UInt(2), L = UInt(90)) == nearest_neighbours(s, 2; tau = 1, w = 2, L = 90)
    @test em_fnn(s; tau = UInt(1), w = UInt(2), kmax = UInt(2)) == em_fnn(s; w = 2, kmax = 2)
    for big in (2^62, typemax(Int), typemax(UInt))
        @test_throws ArgumentError nearest_neighbours(s, 2; tau = 1, w = big)
        @test_throws ArgumentError nearest_neighbours(s, 2; tau = 1, w = 0, L = big)
        @test_throws ArgumentError em_fnn(s; w = big)
        @test_throws ArgumentError em_fnn(s; tau = big)
        @test_throws ArgumentError em_fnn(s; kmax = big)
        @test_throws ArgumentError delay_vectors(s, 3, big)
        @test_throws ArgumentError delay_vectors(s, 5, big)
        @test_throws ArgumentError delay_vectors(s, big, 1)
        @test delay_vectors(s, 1, big) == reshape(s, 1, 100)
    end
    for L in (0, 1, UInt(0), UInt(1), -1)
        @test_throws ArgumentError nearest_neighbours(s, 2; tau = 1, w = 0, L)
    end
    @test_throws ArgumentError delay_vectors(Float64[], 1, 1)
    offset = EMOffset(s)
    @test_throws ArgumentError delay_vectors(offset, 2, 1)
    @test_throws ArgumentError nearest_neighbours(offset, 2; tau = 1, w = 0)
    @test_throws ArgumentError em_fnn(offset)
end
