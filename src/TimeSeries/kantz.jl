# Largest exponent of a series from the mean separation of all neighbours in a ball, the method of Kantz1994 as stated
# in HeggerKantzSchreiber1999 (spec lyap-kantz-spec.md, E1 to E4, A1 to A3). Steps count from 0: S[i+1] is S(i).

# E1: whether the vectors a and b are at most `radius` apart in every coordinate.
function _in_ball(x, a, b, k, tau, radius)
    for m in 0:k-1
        @inbounds abs(x[a+m*tau] - x[b+m*tau]) <= radius || return false
    end
    return true
end

# E1 and E2 for the vector a: writes D_a(0), D_a(1), ... to `separation` and returns the number of neighbours.
function _follow!(separation, x, a, L, k, tau, w, radius)
    last_sample = (k - 1) * tau
    neighbours = 0
    for range in (1:a-w-1, a+w+1:L), b in range
        _in_ball(x, a, b, k, tau, radius) || continue
        neighbours += 1
        @inbounds for i in eachindex(separation)
            separation[i] += abs(x[a+last_sample+i-1] - x[b+last_sample+i-1])
        end
    end
    neighbours > 0 && (separation ./= neighbours)
    return neighbours
end

# E3 at step i: mean logarithm of the mean separations that are not 0, and their number.
function _mean_log(separation::AbstractVector{T}, used, i) where {T}
    sum_log, count = CompensatedSum{T}(), 0
    for a in used
        separation[a] > 0 && ((sum_log, count) = (add(sum_log, log(separation[a])), count + 1))
    end
    _require(count > 0, "every mean separation is 0 at step $i: the series repeats itself or does not resolve the separations")
    return total(sum_log) / count, count
end

"""
    kantz_curve(s, k; tau, w, n, radius, min_neighbours, ntasks = Threads.nthreads())

Divergence curve of the series `s` by the method of Kantz (1994), as stated by Hegger, Kantz and Schreiber (1999),
Eq. (18). The neighbours of each of the first `L` delay vectors of dimension `k` and delay `tau`,
`L = length(s) - (k-1)tau - n`, are all of these vectors that differ from it by at most `radius` in every coordinate,
leaving out the pairs with `|a - b| <= w`. For `n` samples the last coordinate of the vector is compared with that of
its neighbours; the logarithm of the mean absolute difference is averaged over the vectors with at least
`min_neighbours` neighbours.

Returns `(; divergence, count, neighbours)`: `divergence[i+1]` is the average natural logarithm after `i` samples,
`count[i+1]` the number of vectors in it, `neighbours[a]` the number of neighbours of vector `a`. A mean difference of 0
is left out of the average. `radius` is in the units of `s`. Needs `L >= 2w + 2`. The computation runs in `Float64` or
wider, so integers above 2^53 are rounded; differences more than about 1e285 times smaller than the largest sample
(in `Float64`) lose digits or vanish. Direct search, cost `L^2 k` plus `n` times the number of pairs.

The largest exponent per sample is the slope of the linear part of the curve, see [`curve_slope`](@ref), when it is the
same for several `k` and `radius`. There may be no linear part. The first step rises for noise too, and correlated noise
keeps rising over its correlation time: compare with a control series that has the same correlations. A small `radius`
leaves few vectors and a large `min_neighbours` keeps only the dense regions, which biases the slope (spec, L1 to L7).
"""
function kantz_curve(s::AbstractVector{<:Real}, k::Integer; tau::Integer, w::Integer, n::Integer, radius::Real,
                     min_neighbours::Integer, ntasks::Integer = Threads.nthreads())
    x, k, tau = _checked(s, k, tau)
    vectors = length(x) - (k - 1) * tau
    _require(1 <= n < vectors, "n must lie between 1 and $(vectors - 1), got $n")
    n = Int(n)
    L = vectors - n
    w = _window(w, L)
    T, e = eltype(x), _exponent(x)
    _require(isfinite(T(radius)) && T(radius) > 0, "radius must be positive and finite in $T, got $radius")
    _require(min_neighbours >= 1, "min_neighbours must be at least 1, got $min_neighbours")
    _require(ntasks >= 1, "ntasks must be at least 1, got $ntasks")
    x .= ldexp.(x, -e)                                       # no difference leaves the range
    ball = ldexp(T(radius), -e)
    separation, neighbours = zeros(T, n + 1, L), zeros(Int, L)
    # shortcut: direct O(L^2) search, a tree search when a study needs series well above 10^4 samples
    @sync for part in Iterators.partition(1:L, cld(L, ntasks))
        Threads.@spawn for a in part
            neighbours[a] = _follow!(view(separation, :, a), x, a, L, k, tau, w, ball)
        end
    end
    used = findall(>=(min_neighbours), neighbours)
    _require(!isempty(used), "no vector has $min_neighbours neighbours within $radius, the most is $(maximum(neighbours))")
    steps = [_mean_log(view(separation, i + 1, :), used, i) for i in 0:n]
    return (; divergence = first.(steps) .+ e * log(T(2)), count = last.(steps), neighbours)
end
