# Helpers of the forced-pendulum suite (prefix fp_). Definitions only: no top-level call of a new Chaoslab name. The physics below is written out from the
# spec equations, independent of the module. State (q, phi, p, I); section state (q, p, turns, I).
using Test, Chaoslab, StaticArrays, LinearAlgebra, StableRNGs, DoubleFloats, ForwardDiff

const FP_SEED = 20261012                  # _config/numerics-defaults.toml, key `seed`
const FP_BASE = FP_SEED + 49000           # this slug uses 20261012 + 49000 .. 49999; testset AC<n> uses 40 n + sub (sub < 40)
fp_seed(ac::Integer, sub::Integer = 0) = FP_BASE + 40 * ac + sub
const FP_BITS = 256                       # numerics-defaults.toml, key `bigfloat_bits`

fp_eps(::Type{T}) where {T} = Float64(effective_eps(T))
fp_big(x::Double64) = BigFloat(x.hi) + BigFloat(x.lo)
fp_big(x::Real) = BigFloat(x)
fp_err(a, b) = Float64(maximum(abs.(fp_big.(a) .- fp_big.(b))))

fp_V(eps, q) = -cos(q[1]) * (1 - eps * cos(q[2]))                                  # Equation 1
fp_H(omega, eps, z) = z[3]^2 / 2 + omega * z[4] + fp_V(eps, z)
fp_W(eps, q) = (sin(q[1]) * (1 - eps * cos(q[2])))^2                               # Equation 5
fp_w(q, p) = p^2 / 2 - 2 * cos(q / 2)^2                                            # Equation 7, second form
fp_A(omega, eps) = 2pi * eps * omega^2 / sinh(pi * omega / 2)                      # Equation 13
fp_drift(omega, z, t) = [z[1] + t * z[3], z[2] + omega * t, z[3], z[4]]            # Equation 3
fp_kick(eps, z, t) = [z[1], z[2], z[3] - t * sin(z[1]) * (1 - eps * cos(z[2])), z[4] + t * eps * cos(z[1]) * sin(z[2])]

fp_section(q, p) = SVector(q, p, zero(q), zero(q))                                 # section state at the start
fp_lift(s) = s[1] + 2 * oftype(s[1], pi) * s[3]
fp_iterate(P, s, n) = (for _ in 1:n; s = forward(P, s); end; s)
fp_rate(tr, time) = acosh(tr / 2) / time                                           # growth rate from the trace of a 2 x 2 map of determinant 1
fp_qp(W) = SMatrix{2, 2}(W[1, 1], W[3, 1], W[1, 3], W[3, 3])                       # rows and columns of q and p

# root of g on [lo, hi], where g changes sign once
function fp_bisect(g, lo, hi; n = 60)
    up = g(hi) > 0
    for _ in 1:n
        mid = (lo + hi) / 2
        (g(mid) > 0) == up ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

# errors of a method at step counts ns over the time `time` against the state `ref`, and the slopes of the halvings
fp_slopes(errs) = [log2(errs[j] / errs[j + 1]) for j in 1:(length(errs) - 1)]

# does the orbit from (0, phi0, p, 0), forward (s = 1) or backward (s = -1), pass |q| = pi before p changes sign?
function fp_passes(m, flow, p, phi0, s)
    z = SVector(0.0, phi0, p, 0.0)
    for _ in 1:4000
        z = advance(m, flow, z, s * 0.05)
        abs(z[1]) > pi && return true
        z[3] < 0 && return false
    end
    return false
end

# criteria 15 and 16: an orbit from 1e-7 beside the saddle orbit; w at the crossings of q = pi and of p = 0, extremes of w and of I
function fp_layer(m, flow, omega, periods)
    N = ceil(Int, 2pi / omega / 0.05); tau = 2pi / (omega * N); z = SVector(pi - 1e-7, 0.0, 0.0, 0.0)
    rot = 0.0; lib = 0.0; lo = hi = fp_w(z[1], z[3]); mI = 0.0
    for _ in 1:periods
        for _ in 1:N
            zn = advance(m, flow, z, tau); w = fp_w(zn[1], zn[3])
            floor((zn[1] - pi) / 2pi) == floor((z[1] - pi) / 2pi) || (rot = max(rot, w))
            zn[3] * z[3] < 0 && (lib = min(lib, w))
            lo = min(lo, w); hi = max(hi, w); mI = max(mI, abs(zn[4])); z = zn
        end
        z = SVector(rem2pi(z[1], RoundNearest), 0.0, z[3], z[4])
    end
    return (rot = rot, lib = lib, lo = lo, hi = hi, mI = mI)
end

fp_alloc(f, args...) = (f(args...); f(args...); @allocated f(args...))
