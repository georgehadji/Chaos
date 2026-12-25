# Largest exponent of a series from the mean logarithmic separation of nearest neighbours, Rosenstein1993
# (spec lyap-rosenstein-spec.md, E1 to E4, A1 to A3). Steps count from 0 as in the spec: S[i+1] is S(i).

# E3 at step i: mean logarithm of the separations that are not 0, and their number.
function _mean_log(x::Vector{T}, index, i, k, tau) where {T}
    sum_log, count = CompensatedSum{T}(), 0
    for a in eachindex(index)
        d = _distance(x, a + i, index[a] + i, k, tau)
        d > _tiny(T) && ((sum_log, count) = (add(sum_log, log(d)), count + 1))
    end
    _require(count > 0, "every pair has separation 0 at step $i: the series repeats itself or does not resolve the separations")
    return total(sum_log) / count, count
end

"""
    rosenstein_curve(s, k; tau, w, n, ntasks = Threads.nthreads())

Divergence curve of the series `s` after Rosenstein, Collins and De Luca (1993). Each of the first `L` delay vectors
of dimension `k` and delay `tau`, `L = length(s) - (k-1)tau - n`, is paired with its nearest neighbour among them,
leaving out the pairs with `|a - b| <= w`, and all pairs are followed for `n` samples.

Returns `(; divergence, count, index)`: `divergence[i+1]` is the mean natural logarithm of the separations after `i`
samples, `count[i+1]` the number of pairs in that mean, `index[a]` the neighbour of vector `a`. A separation of 0, or
more than about 1e146 times smaller than the largest sample (in `Float64`), is left out of the mean. Needs `L >= 2w + 2`.
The computation runs in `Float64` or wider, so integers above 2^53 are rounded.

The largest exponent per sample is the slope of the linear part of the curve, see [`curve_slope`](@ref). There may be
no linear part, and the first `(k-1)tau + 1` steps rise for noise too, because the vectors still share samples with the
pair that the search made close (spec, L1 to L3): look at the curve and compare it with that of noise.
"""
function rosenstein_curve(s::AbstractVector{<:Real}, k::Integer; tau::Integer, w::Integer, n::Integer,
                          ntasks::Integer = Threads.nthreads())
    x, k, tau = _checked(s, k, tau)
    vectors = length(x) - (k - 1) * tau
    _require(1 <= n < vectors, "n must lie between 1 and $(vectors - 1), got $n")
    T, e = eltype(x), _exponent(x)
    x .= ldexp.(x, -e)
    index = nearest_neighbours(x, k; tau, w, L = vectors - Int(n), ntasks).index
    steps = [_mean_log(x, index, i, k, tau) for i in 0:Int(n)]
    return (; divergence = first.(steps) .+ e * log(T(2)), count = last.(steps), index)
end

"""
    curve_slope(S, steps)

Slope of the least-squares line through the points `(i, S[i+1])` for `i` in the range `steps`, for example `1:8`.
The steps count from 0. On the `divergence` of [`rosenstein_curve`](@ref) this is the largest exponent per sample when
the curve is linear over `steps`; the range has no default and the result says nothing about how straight the curve is.
The computation runs in `Float64` or wider.
"""
function curve_slope(S::AbstractVector{<:Real}, steps::AbstractUnitRange{<:Integer})
    Base.require_one_based_indexing(S)
    a, b = first(steps), last(steps)
    _require(0 <= a < b < length(S), "the steps must be at least two of 0:$(length(S) - 1), got $steps")
    a, b = Int(a), Int(b)
    T = promote_type(Float64, float(eltype(S)))   # narrow integers would wrap, Float16 squares overflow
    middle, S_a = T(a + b) / 2, T(S[a+1])
    return sum(i -> (i - middle) * (T(S[i+1]) - S_a), a:b) / sum(i -> (i - middle)^2, a:b)
end
