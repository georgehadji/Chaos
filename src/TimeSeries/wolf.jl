# Largest exponent of a series by the fixed evolution time program of Wolf1985 (spec lyap-wolf-spec.md, E1 to E4, A1 to A6).

const RELAX = 5                           # the distance limit is relaxed up to RELAX * dmax (A4)

# Below this the square of a separation loses digits, so it counts as 0 (the series is scaled to largest sample 1 to 2).
_tiny(::Type{T}) where {T} = sqrt(floatmin(T) / eps(T))

_distance(x, i, j, k, tau) = sqrt(sum(m -> (x[i+m*tau] - x[j+m*tau])^2, 0:k-1))

# A2: nearest vector to vector 1 outside the window, at least `lo` away. Index 0 when there is none.
function _first_partner(x::Vector{T}, k, tau, w, L, lo) where {T}
    best, j = typemax(T), 0
    for m in w+2:L
        d = _distance(x, 1, m, k, tau)
        d >= lo && d > _tiny(T) && d < best && ((best, j) = (d, m))
    end
    return best, j
end

# A4 and A6: the vector whose separation from vector i is closest in direction to that of vector `old`, itself `f` away.
# Returns (distance, index, kind), with index 0 when no candidate is accepted. One pass fills `cosine`, `distance` and
# `index` with the best candidate of each shell (z - 1) hi < d <= z hi; the limits are then relaxed on these entries.
# `cosine` holds (u . v)^2 / |u|^2, a single rounded quotient, so that equal angles of an integer series compare equal.
# v is scaled by a power of two to length 1 to 2, which keeps the square in range.
function _replacement!(cosine::Vector{T}, distance, index, x::Vector{T}, i, old, f, k, tau, w, L, lo, hi, theta) where {T}
    unit = ldexp(one(T), -Int(exponent(f)))
    v2 = sum(n -> (unit * (x[i+n*tau] - x[old+n*tau]))^2, 0:k-1)
    better(z, c, d, m) = (c, -d, -m) > (cosine[z], -distance[z], -index[z])
    fill!(cosine, -one(T)); fill!(index, 0)
    for m in 1:L
        abs(i - m) > w || continue
        d = _distance(x, i, m, k, tau)
        lo <= d <= RELAX * hi && d > _tiny(T) || continue
        dot = sum(n -> (x[i+n*tau] - x[m+n*tau]) * (unit * (x[i+n*tau] - x[old+n*tau])), 0:k-1)
        u2 = sum(n -> (x[i+n*tau] - x[m+n*tau])^2, 0:k-1)
        c = k == 1 ? v2 : min(v2, dot^2 / u2)
        z = findfirst(z -> d <= z * hi, 1:RELAX)::Int
        better(z, c, d, m) && ((cosine[z], distance[z], index[z]) = (c, d, m))
    end
    for z in 2:RELAX                      # shells to balls: the best within z hi
        better(z, cosine[z-1], distance[z-1], index[z-1]) &&
            ((cosine[z], distance[z], index[z]) = (cosine[z-1], distance[z-1], index[z-1]))
    end
    limit = theta
    while limit < pi
        for z in 1:RELAX
            index[z] > 0 && acos(sqrt(cosine[z] / v2)) < limit &&
                return distance[z], index[z], limit == theta && z == 1 ? :direct : :relaxed
        end
        limit *= 2
    end
    return f, 0, :kept
end

"""
    wolf_exponent(s, k; tau, evolve, w, dmin, dmax, theta = 0.3)

Largest Lyapunov exponent of the series `s`, per sample and in natural logarithm, by the fixed evolution time
program of Wolf et al. (1985). A pair of delay vectors of dimension `k` and delay `tau` is followed for `evolve`
samples; then the partner is replaced by a vector at a distance between `dmin` and `dmax` that changes the direction
of the separation least, by less than `theta` radians. Without one, `dmax` is relaxed up to five times and `theta` is
doubled; if this fails too, the pair is kept. Pairs with `|i - j| <= w` are not used.

Returns `(; exponent, early, i, j, distance, growth, kind)`. The vectors hold one entry per step: the pair, its
distance, the logarithm of its growth, and how it was found (`:first`, `:direct`, `:relaxed`, `:kept`). `early` tells
that a kept pair reached the end of the data. Noise also gives a positive value, and in strong chaos the result depends
on the parameters (spec, L1 to L4): look at several settings. Separations more than about 1e146 times smaller than the
largest sample (in `Float64`) count as 0.
"""
function wolf_exponent(s::AbstractVector{<:Real}, k::Integer; tau::Integer, evolve::Integer, w::Integer,
                       dmin::Real, dmax::Real, theta::Real = 0.3)
    x, k, tau = _checked(s, k, tau)
    vectors = length(x) - (k - 1) * tau
    _require(1 <= evolve < vectors, "evolve must lie between 1 and $(vectors - 1), got $evolve")
    E = Int(evolve)
    L = vectors - E
    _require(0 <= w <= L - 2, "the exclusion window must lie between 0 and L - 2, got w = $w for L = $L vectors")
    w = Int(w)
    _require(0 <= dmin < dmax, "the distances must satisfy 0 <= dmin < dmax, got $dmin and $dmax")
    T, e = eltype(x), _exponent(x)
    _require(0 < theta <= oftype(float(theta), pi) / 2 && T(theta) > 0, "theta must lie in (0, pi/2], got $theta")
    x .= ldexp.(x, -e)
    lo, hi = ldexp(T(dmin), -e), ldexp(T(dmax), -e)
    d, j = _first_partner(x, k, tau, w, L, lo)
    _require(j > 0, "no first partner: every vector outside the window is closer than dmin or equal to the first")
    i, kind, early, sum_g = 1, :first, false, CompensatedSum{T}()
    is, js, distance, growth, kinds = Int[], Int[], T[], T[], Symbol[]
    buffers = (fill(zero(T), RELAX), fill(zero(T), RELAX), fill(0, RELAX))
    while i <= L && !early
        f = _distance(x, i + E, j + E, k, tau)
        _require(f > _tiny(T), "a separation became 0 after $E samples: the series does not resolve it, raise dmin")
        g = log(f / d)
        push!(is, i); push!(js, j); push!(distance, d); push!(growth, g); push!(kinds, kind)
        sum_g = add(sum_g, g)
        i += E
        i <= L || break
        d, new, kind = _replacement!(buffers..., x, i, j + E, f, k, tau, w, L, lo, hi, T(theta))
        j = new > 0 ? new : j + E
        early = j > L
    end
    distance .= ldexp.(distance, e)
    _require(all(isfinite, distance), "a distance is larger than the largest $T")
    return (; exponent = total(sum_g) / (length(growth) * E), early, i = is, j = js, distance, growth, kind = kinds)
end
