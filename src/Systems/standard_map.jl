"""
    StandardMap(K)

Chirikov-Taylor standard map on lifted coordinates, state `SVector(x, p)`:
`p' = p + K sin x`, `x' = x + p'` (spec item 1). Tangent `[[1 + c, 1], [c, 1]]` with `c = K cos x`.
`K` must be built in the state's element type (use [`exact`](@ref Chaoslab.Foundation.exact)).
"""
struct StandardMap{T} <: AbstractMap
    K::T
end

# sin(Inf) and cos(Inf) throw DomainError; non-finite input must give non-finite output (spec Scope).
_sin(x) = isfinite(x) ? sin(x) : x - x
_cos(x) = isfinite(x) ? cos(x) : x - x
_sincos(x) = isfinite(x) ? sincos(x) : (x - x, x - x)   # the values of _sin and _cos, one argument reduction

dimension(::StandardMap) = 2

forward(m::StandardMap, z::SVector{2}) = _step(m, z, _sin(z[1]))
function _step(m::StandardMap, z, s)   # s = sin x
    p = z[2] + m.K * s
    return SVector(z[1] + p, p)
end

# spec item 4: x = x' - p', p = p' - K sin x
function inverse(m::StandardMap, z::SVector{2})
    x = z[1] - z[2]
    return SVector(x, z[2] - m.K * _sin(x))
end

# DT at x (spec item 3); shared with the wrapped system
_dt(K, x) = _dt_cos(K, _cos(x))
function _dt_cos(K, cosx)
    c = K * cosx
    o = one(c)
    return SMatrix{2, 2}(o + c, c, o, o)
end

# c at the preimage x; spec item 4: DT^-1 = [[1, -1], [-c, 1 + c]]
function _dtinv(K, x)
    c = K * _cos(x)
    o = one(c)
    return SMatrix{2, 2}(o, -c, -o, o + c)
end

tangent(m::StandardMap, z::SVector{2}) = _dt(m.K, z[1])
function tangent_forward(m::StandardMap, z::SVector{2})
    s, c = _sincos(z[1])
    return _dt_cos(m.K, c), _step(m, z, s)
end
inverse_tangent(m::StandardMap, z::SVector{2}) = _dtinv(m.K, z[1] - z[2])

# pi in the element type of x (BigFloat at the precision of x). hi + lo is pi to 106 bits: Float64 gives pi itself and
# Double64 the correctly rounded double-double pi, without the allocating BigFloat detour of `oftype(x, pi)`.
_pi(x) = oftype(x, 3.141592653589793) + oftype(x, 1.2246467991473532e-16)
_pi(x::BigFloat) = BigFloat(pi; precision = precision(x))   # keyword form: the positional one is deprecated on Julia 1.10

# x mod 2pi in [0, 2pi), spec item 2; a result that rounds up to 2pi is the torus point 0.
# BigFloat: arithmetic uses the global precision, so callers wrap in `setprecision`.
function _wrap1(x)
    tp = 2 * _pi(x)
    y = x - tp * floor(x / tp)
    y < 0 && (y += tp)
    return y >= tp ? zero(y) : y
end

"""
    wrap(z)

Each component of `z` modulo 2pi into [0, 2pi), computed in the element type (2pi built in that type). For
display: the absolute error is about `|x| eps_T`, meaningless above `|x| ~ 1/eps_T`.
"""
wrap(z::SVector) = map(_wrap1, z)
