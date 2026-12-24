# Delay embedding (spec embedding-spec.md, E1 to E6). Indices are 1-based; the spec counts from 0.

_require(ok, message) = ok || throw(ArgumentError(message))

# Checked dense copy of the series in its floating-point type.
function _series(s, k, tau)
    _require(k >= 1, "the embedding dimension must be at least 1, got $k")
    _require(tau >= 1, "the delay must be at least 1 sample, got $tau")
    _require(all(isfinite, s), "the series has a non-finite sample")
    _require(length(s) > (k - 1) * tau, "the series has $(length(s)) samples: no delay vector for k = $k, tau = $tau")
    return collect(float(eltype(s)), s)
end

"""
    delay_vectors(s, k, tau)

Delay vectors `(s[i], s[i+tau], ..., s[i+(k-1)tau])` of the series `s`, one per column of a `k` by
`length(s) - (k-1)tau` matrix. Throws `ArgumentError` on a non-finite sample or when no vector fits.
"""
function delay_vectors(s::AbstractVector{<:Real}, k::Integer, tau::Integer)
    x = _series(s, k, tau)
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

"""
    nearest_neighbours(s, k; tau, w, L = length(s) - (k-1)tau, ntasks = Threads.nthreads())

Exact Euclidean nearest neighbour of each of the first `L` delay vectors of `s` among the same `L` vectors,
leaving out the pairs with `|i - j| <= w`. Returns `(; index, distance)`; among equal distances `index` is the
smallest one, so the result does not depend on `ntasks`. Needs `L >= 2w + 2`. Direct search, cost `L^2 k`.
"""
function nearest_neighbours(s::AbstractVector{<:Real}, k::Integer; tau::Integer, w::Integer,
                            L::Integer = length(s) - (k - 1) * tau, ntasks::Integer = Threads.nthreads())
    x = _series(s, k, tau)
    _require(w >= 0, "the exclusion window must not be negative, got $w")
    _require(L <= length(x) - (k - 1) * tau, "L = $L is more than the $(length(x) - (k - 1) * tau) delay vectors")
    _require(L >= 2w + 2, "L = $L vectors are too few for the window w = $w: at least $(2w + 2) are needed")
    _require(ntasks >= 1, "ntasks must be at least 1, got $ntasks")
    index, distance = zeros(Int, L), similar(x, L)
    # shortcut: direct O(L^2) search, a tree search when a study needs series well above 10^4 samples
    @sync for part in Iterators.partition(1:L, cld(L, ntasks))
        Threads.@spawn for i in part
            best, j = _scan(x, i, 1:i-w-1, k, tau, typemax(eltype(x)), 0)
            best, j = _scan(x, i, i+w+1:L, k, tau, best, j)
            index[i], distance[i] = j, sqrt(best)
        end
    end
    _require(all(>(0), index), "the squared distances overflow: rescale the series")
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
    x = _series(s, kmax, tau)
    _require(r_tol > 0 && a_tol > 0, "r_tol and a_tol must be positive, got $r_tol and $a_tol")
    _require(0 < p < 1, "p must lie between 0 and 1, got $p")
    N = length(x)
    _require(w >= 0 && N - kmax * tau >= 2w + 2, "the series has $N samples: too few for kmax = $kmax, tau = $tau, w = $w")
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
