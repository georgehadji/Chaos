# Delay embedding (spec embedding-spec.md, E1 to E6). Indices are 1-based; the spec counts from 0.

_require(ok, message) = ok || throw(ArgumentError(message))

# Checked arguments: a dense copy of the series in Float64 or wider, and `k`, `tau` as Int. The checks come before the
# conversions, so no large or unsigned argument can wrap around.
function _checked(s, k, tau)
    Base.require_one_based_indexing(s)
    N = length(s)
    _require(k >= 1, "the embedding dimension must be at least 1, got $k")
    _require(tau >= 1, "the delay must be at least 1 sample, got $tau")
    _require(N >= 1 && k - 1 <= (N - 1) ÷ tau, "the series has $N samples: no delay vector for k = $k, tau = $tau")
    _require(all(isfinite, s), "the series has a non-finite sample")
    return collect(promote_type(Float64, float(eltype(s))), s), Int(k), Int(min(tau, N))   # tau >= N only at k = 1, where it has no effect
end

# Checked window as Int for L vectors.
function _window(w, L)
    _require(L >= 2 && 0 <= w <= (L - 2) ÷ 2, "the exclusion window must lie between 0 and (L - 2) / 2, got w = $w for L = $L vectors")
    return Int(w)
end

# Exponent e with max |x| in [2^e, 2^(e+1)); the search runs on x / 2^e, so that no square leaves the range.
function _exponent(x)
    top = maximum(abs, x)
    return iszero(top) ? 0 : Int(exponent(top))
end

"""
    delay_vectors(s, k, tau)

Delay vectors `(s[i], s[i+tau], ..., s[i+(k-1)tau])` of the series `s`, one per column of a `k` by
`length(s) - (k-1)tau` matrix, in `Float64` or the wider type of `s`. Throws `ArgumentError` on a non-finite sample or when no vector fits.
"""
function delay_vectors(s::AbstractVector{<:Real}, k::Integer, tau::Integer)
    x, k, tau = _checked(s, k, tau)
    return [x[i+m*tau] for m in 0:k-1, i in 1:length(x)-(k-1)*tau]
end

# Smallest squared distance from vector i to the vectors in `range`, starting from the pair (best, index).
# The strict comparison keeps the smallest index among ties, because the ranges are read in increasing order.
function _scan(x, i, range, k, tau, best, index)
    @inbounds for j in range
        d2 = zero(best)
        for m in 0:k-1
            d2 += (x[i+m*tau] - x[j+m*tau])^2
            d2 < best || break
        end
        d2 < best && ((best, index) = (d2, j))
    end
    return best, index
end

# Neighbours of the vectors 1:length(index), cut into `ntasks` contiguous parts; each task writes its own entries.
function _search!(index, distance, x, k, tau, w, ntasks)
    # shortcut: direct O(L^2) search, a tree search when a study needs series well above 10^4 samples
    @sync for part in Iterators.partition(eachindex(index), cld(length(index), ntasks))
        Threads.@spawn for i in part
            best, j = _scan(x, i, 1:i-w-1, k, tau, typemax(eltype(x)), 0)
            best, j = _scan(x, i, i+w+1:length(index), k, tau, best, j)
            index[i], distance[i] = j, sqrt(best)
        end
    end
    return nothing
end

"""
    nearest_neighbours(s, k; tau, w, L = length(s) - (k-1)tau, ntasks = Threads.nthreads())

Exact Euclidean nearest neighbour of each of the first `L` delay vectors of `s` among the same `L` vectors,
leaving out the pairs with `|i - j| <= w`. Returns `(; index, distance)`; among equal distances `index` is the
smallest one, so the result does not depend on `ntasks`. Needs `L >= 2w + 2`. Direct search, cost `L^2 k`.
Equal means equal computed squared distance. Integers above 2^53 are rounded to `Float64`.
"""
function nearest_neighbours(s::AbstractVector{<:Real}, k::Integer; tau::Integer, w::Integer,
                            L::Union{Integer, Nothing} = nothing, ntasks::Integer = Threads.nthreads())
    x, k, tau = _checked(s, k, tau)
    vectors = length(x) - (k - 1) * tau
    _require(L === nothing || L <= vectors, "L = $L is more than the $vectors delay vectors")
    L = L === nothing ? vectors : Int(L)
    w = _window(w, L)
    _require(ntasks >= 1, "ntasks must be at least 1, got $ntasks")
    e = _exponent(x)
    x .= ldexp.(x, -e)
    index, distance = zeros(Int, L), similar(x, L)
    _search!(index, distance, x, k, tau, w, ntasks)
    distance .= ldexp.(distance, e)
    _require(all(isfinite, distance), "a distance is larger than the largest $(eltype(x))")
    return (; index, distance)
end

# Ratio with 0/0 = 0; x/0 = Inf for x > 0 is the floating-point rule.
_ratio(a, b) = iszero(a) ? zero(a) : a / b

"""
    false_neighbours(s; tau, w, kmax, r_tol, a_tol, p, ntasks = Threads.nthreads())

Share of false nearest neighbours of the series `s` for the embedding dimensions `1:kmax`. The neighbour of a
delay vector is false when the next coordinates differ by more than `r_tol` times the distance of the vectors,
or by more than `a_tol` times the standard deviation of the series; `a_tol = Inf` switches the second test off.

Returns `(; share, share_ratio, share_size, n, dimension)`: the share, the shares of the first and of the second
test alone, the number of vectors (each a vector over `1:kmax`), and the smallest dimension with `share < p`, or
`nothing`. The thresholds have no default; a small share is not proof of an embedding (spec, G1 to G3).
"""
function false_neighbours(s::AbstractVector{<:Real}; tau::Integer, w::Integer, kmax::Integer, r_tol::Real,
                          a_tol::Real, p::Real, ntasks::Integer = Threads.nthreads())
    x, kmax, tau = _checked(s, kmax, tau)
    _require(r_tol > 0 && a_tol > 0, "r_tol and a_tol must be positive, got $r_tol and $a_tol")
    _require(0 < p < 1, "p must lie between 0 and 1, got $p")
    N = length(x)
    w = _window(w, N - kmax * tau)
    x .= ldexp.(x, -_exponent(x))
    mean = sum(x) / N
    size = sqrt(sum(v -> (v - mean)^2, x) / N)
    n = [N - k * tau for k in 1:kmax]
    share, share_ratio, share_size = zeros(kmax), zeros(kmax), zeros(kmax)
    for k in 1:kmax
        index, distance = nearest_neighbours(x, k; tau, w, L = n[k], ntasks)
        gap = [abs(x[i+k*tau] - x[index[i]+k*tau]) for i in 1:n[k]]
        by_ratio = _ratio.(gap, distance) .> r_tol
        by_size = _ratio.(gap, size) .> a_tol
        share[k], share_ratio[k], share_size[k] = (count(b) / n[k] for b in (by_ratio .| by_size, by_ratio, by_size))
    end
    return (; share, share_ratio, share_size, n, dimension = findfirst(<(p), share))
end
