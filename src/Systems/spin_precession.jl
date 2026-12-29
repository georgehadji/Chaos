# Averaged precession of the spin axis of a planet on a given orbit (catalog F8, spin-precession spec): ds/dt = -T(X, t) n x s, X = s . n.
# State SVector(s1, s2, s3, t). The flow splits into the advance of t (`drift`) and the exact rotation of s about the frozen normal (`kick`), so the table methods
# of Integrators apply unchanged.

"""
    SpinPrecession(T, orbit; moon, spin_ratio = 1)

Spin axis of the Earth on `orbit` with the constants of LaskarJoutelRobutel1993 Box 1 (rad/yr). Without the Moon c1 = c2 = c3 = 0 and c4 is proportional to
`spin_ratio`, the spin rate over the present one; with the Moon only `spin_ratio = 1` is allowed. Times in years. No `hamiltonian`: the orbit moves, so no energy is
conserved.
"""
struct SpinPrecession{T, F} <: AbstractFlow
    c1::T
    c2::T
    c3::T
    c4::T
    pg::T
    orbit::F
end

function SpinPrecession(::Type{T}, orbit; moon::Bool, spin_ratio::Real = 1) where {T <: AbstractFloat}
    spin_ratio > 0 || throw(ArgumentError("spin_ratio must be positive, got $spin_ratio"))
    moon && spin_ratio != 1 && throw(ArgumentError("with the Moon only the present spin rate is defined, got spin_ratio = $spin_ratio"))
    c(s) = parse(T, s) * T(pi) / 648000
    m = moon ? one(T) : zero(T)
    return SpinPrecession(m * c("37.526603"), m * c("-0.001565"), m * c("0.000083"), T(spin_ratio) * c("34.818618"), c("0.019188"), orbit)
end

dimension(::SpinPrecession) = 4

"`spin_s0(e2)`: S0 = (1 - e^2)^(-3/2)/2 - 0.522e-6 (LaskarJoutelRobutel1993 Box 1)."
@inline spin_s0(e2) = 1 / (2 * (1 - e2) * sqrt(1 - e2)) - oftype(e2, 522) / 10^9

"`precession_rate(flow, X, e2)`: T(X, t) without the frame term -2 C(t) (spec Equation 4). The c2 term is 0 where sin(eps) is below 1e-6."
@inline function precession_rate(f::SpinPrecession, X, e2)
    s2 = 1 - X * X
    t2 = s2 > 1e-12 ? f.c2 * (2X * X - 1) / sqrt(s2) : zero(s2)
    return (f.c1 + f.c4 * spin_s0(e2)) * X + t2 + f.c3 * (6X * X - 1) - f.pg
end

"`precession_potential(flow, X, e2)`: the function W with dW/dX = T (spec Equation 5)."
precession_potential(f::SpinPrecession, X, e2) =
    (f.c1 + f.c4 * spin_s0(e2)) * X * X / 2 - f.c2 * X * sqrt(max(1 - X * X, zero(X))) + f.c3 * (2X^3 - X) - f.pg * X

@inline _axis(z::SVector{4}) = SVector(z[1], z[2], z[3])

"`spin_cosine(flow, z)`: X = cos(eps) = s . n."
spin_cosine(f::SpinPrecession, z::SVector{4}) = dot(_axis(z), first(orbit_normal(f.orbit, z[4])))

# `sincos` of the turn, NaN for a non-finite angle. A select and not a branch: the branch of `_sincos` changes the last bits of the kick, and with them every chaotic orbit (D176).
@inline _turn(a) = sincos(ifelse(isfinite(a), a, oftype(a, NaN)))

@inline drift(::SpinPrecession, z::SVector{4}, t) = SVector(z[1], z[2], z[3], z[4] + t)
@inline function kick(f::SpinPrecession, z::SVector{4}, t)
    s = _axis(z); n, e2 = orbit_normal(f.orbit, z[4]); X = dot(s, n)
    S, C = _turn(-precession_rate(f, X, e2) * t)
    r = C * s + S * cross(n, s) + (1 - C) * X * n
    return SVector(r[1], r[2], r[3], z[4])
end
@inline function vector_field(f::SpinPrecession, z::SVector{4})
    s = _axis(z); n, e2 = orbit_normal(f.orbit, z[4]); d = -precession_rate(f, dot(s, n), e2) * cross(n, s)
    return SVector(d[1], d[2], d[3], one(d[1]))
end

# (dT/dX, dT/d(e^2)) of `precession_rate` (spec Equation 12).
@inline function _rate_slopes(f::SpinPrecession, X, e2)
    s2 = 1 - X * X; w = 1 - e2
    t2 = s2 > 1e-12 ? f.c2 * X * (3 - 2X * X) / (s2 * sqrt(s2)) : zero(s2)
    return f.c1 + f.c4 * spin_s0(e2) + t2 + 12 * f.c3 * X, 3 * f.c4 * X / (4 * w * w * sqrt(w))
end

drift_jacobian(::SpinPrecession, ::SVector{4, T}, t) where {T} = one(SMatrix{4, 4, T})
# Spec Equation 13: the image of the change (ds, dn, d(e^2)), here for the three axis directions and for the time.
function kick_jacobian(f::SpinPrecession, z::SVector{4, T}, t) where {T}
    s = _axis(z); n, e2, nt, et = _normal_rates(f.orbit, z[4]); X = dot(s, n); TX, TE = _rate_slopes(f, X, e2)
    S, C = _turn(-precession_rate(f, X, e2) * t); m = cross(n, C * s + S * cross(n, s))      # n x (rotated axis)
    image(ds, dn, de) = (dX = dot(ds, n) + dot(s, dn);
        C * ds + S * (cross(dn, s) + cross(n, ds)) + (1 - C) * (dX * n + X * dn) - t * (TX * dX + TE * de) * m)
    E = one(SMatrix{3, 3, T}); o = zero(s)
    axes = hcat(image(E[:, 1], o, zero(T)), image(E[:, 2], o, zero(T)), image(E[:, 3], o, zero(T)))
    return vcat(hcat(axes, image(o, nt, et)), SMatrix{1, 4, T}(0, 0, 0, 1))
end

"""
`spin_frame(flow, z)`: a 4 x 2 matrix of two orthonormal deviations of the axis in the plane tangent to the sphere, at fixed time.

Give it as the start frame (`W0`) of `propagate`. Without it the start frame is random and contains a deviation in time,
which never decays: over 36 Myr this changed FLI by up to 0.9 on regular orbits.
"""
function spin_frame(::SpinPrecession, z::SVector{4, T}) where {T}
    s = _axis(z); i = argmin(abs.(s)); a = normalize(cross(s, SVector{3, T}(ntuple(j -> j == i, 3)))); b = cross(s, a)
    return SMatrix{4, 2, T}(a[1], a[2], a[3], 0, b[1], b[2], b[3], 0)
end

# Vectors ex, ey of the orbit plane: the first two axes carried by the smallest rotation that takes (0, 0, 1) to n (spec Equation 7).
@inline function _plane_axes(orbit, t)
    _, _, q, p = orbit_elements(orbit, t); c = sqrt(1 - p * p - q * q)
    return SVector(1 - 2p * p, 2p * q, -2p * c), SVector(2p * q, 1 - 2q * q, 2q * c), _normal(q, p)
end

"`spin_start(flow, eps, psi, t)`: the state at the time `t` with obliquity `eps` and precession angle `psi` (rad)."
function spin_start(f::SpinPrecession, eps, psi, t)
    ex, ey, n = _plane_axes(f.orbit, t); se, ce = sincos(eps); sp, cp = sincos(psi)
    s = normalize(ce * n + se * (sp * ex + cp * ey))
    return SVector(s[1], s[2], s[3], oftype(s[1], t))
end

"`obliquity(flow, z)`: the angle between the spin axis and the orbit normal, in rad, accurate at 0 and pi."
function obliquity(f::SpinPrecession, z::SVector{4})
    s = _axis(z); n = first(orbit_normal(f.orbit, z[4]))
    return atan(norm(cross(n, s)), dot(n, s))
end

"`precession_signal(flow, z)`: sin(eps) exp(i psi), the series for the frequency analysis of the precession."
function precession_signal(f::SpinPrecession, z::SVector{4})
    ex, ey, _ = _plane_axes(f.orbit, z[4]); s = _axis(z)
    return complex(dot(s, ey), dot(s, ex))
end
