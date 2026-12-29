# The orbit of a planet as a function of time (spin-precession spec, Equations 1, 2, 10, 11): elements (k, h, q, p) from a table or from a quasiperiodic series.
# Times in years, rates in rad/yr. A forcing supplies `orbit_elements(orbit, t)`, and `orbit_rates(orbit, t)` for tangent dynamics; everything else follows from them.

"`orbit_elements(orbit, t) -> SVector(k, h, q, p)`: k + i h = e exp(i varpi), q + i p = sin(i/2) exp(i Omega) at the time `t` in years."
function orbit_elements end

"`orbit_rates(orbit, t)`: the time derivative of [`orbit_elements`](@ref), per year."
function orbit_rates end

"""
    TabulatedOrbit(t0, dt, knots)

Cubic spline (continuous second derivative, not-a-knot ends) through `knots[j] = SVector(k, h, q, p)` at the times `t0 + (j - 1) dt` in years. More than
1e-6 `dt` outside the table the elements are NaN. `ArgumentError` for fewer than 4 knots, a non-finite knot or `dt <= 0`.
"""
struct TabulatedOrbit{T}
    t0::T
    dt::T
    knots::Vector{SVector{4, T}}
    slopes::Vector{SVector{4, T}}      # derivative times dt
end

function TabulatedOrbit(t0::Real, dt::Real, knots::AbstractVector{SVector{4, T}}) where {T <: AbstractFloat}
    n = length(knots)
    n >= 4 || throw(ArgumentError("a tabulated orbit needs at least 4 knots, got $n"))
    dt > 0 || throw(ArgumentError("the knot spacing must be positive, got $dt"))
    all(y -> all(isfinite, y), knots) || throw(ArgumentError("the table has a non-finite knot"))
    return TabulatedOrbit{T}(T(t0), T(dt), Vector(knots), _spline_slopes(knots))
end

# Slopes m (in units of 1/dt): m[i-1] + 4 m[i] + m[i+1] = 3 (y[i+1] - y[i-1]) inside, m[1] + 2 m[2] = (-5 y[1] + 4 y[2] + y[3])/2 and its mirror at the ends
# (third derivative continuous at the second and the last but one knot). Forward elimination and back substitution.
function _spline_slopes(y::AbstractVector{SVector{4, T}}) where {T}
    n = length(y); up = Vector{T}(undef, n); r = Vector{SVector{4, T}}(undef, n)
    up[1] = 2; r[1] = (-5y[1] + 4y[2] + y[3]) / 2
    for i in 2:(n - 1)
        piv = 4 - up[i - 1]
        up[i] = 1 / piv; r[i] = (3 * (y[i + 1] - y[i - 1]) - r[i - 1]) / piv
    end
    r[n] = ((5y[n] - 4y[n - 1] - y[n - 2]) / 2 - 2r[n - 1]) / (1 - 2up[n - 1])
    for i in (n - 1):-1:1
        r[i] -= up[i] * r[i + 1]
    end
    return r
end

# Position in the knot interval that holds t, with the values and slopes at its two ends (NaN outside the table).
@inline function _segment(o::TabulatedOrbit{T}, t) where {T}
    x = (t - o.t0) / o.dt; n = length(o.knots)
    if !(-1e-6 <= x <= n - 1 + 1e-6)          # the margin takes the rounding of a time summed over a run
        w = SVector{4, T}(NaN, NaN, NaN, NaN)
        return x, w, w, w, w
    end
    j = clamp(floor(Int, x), 0, n - 2)
    return @inbounds x - j, o.knots[j + 1], o.knots[j + 2], o.slopes[j + 1], o.slopes[j + 2]
end

@inline function orbit_elements(o::TabulatedOrbit, t)
    u, a, b, ma, mb = _segment(o, t); d = b - a
    return u == 1 ? b : a + u * (ma + u * ((3d - 2ma - mb) + u * (ma + mb - 2d)))
end
@inline function orbit_rates(o::TabulatedOrbit, t)
    u, a, b, ma, mb = _segment(o, t); d = b - a
    return (ma + u * (2 * (3d - 2ma - mb) + 3u * (ma + mb - 2d))) / o.dt
end

"""
    refined_orbit(t0, dt, samples, m) -> TabulatedOrbit

Table with `m` knots per interval from coarse `samples[j] = SVector(k, h, q, p)` at `t0 + (j - 1) dt` in years, by a sinc of 24 samples on each side under a Kaiser
window (spec Equation 19). It keeps the samples and is 24 intervals shorter than them at each end. A line below 0.42 cycles per sample is
carried with an error of a few 1e-6 of its amplitude. `ArgumentError` for fewer than 50 samples, `m < 1`, a non-finite sample, `dt <= 0` or a table below 4 knots.
"""
function refined_orbit(t0::Real, dt::Real, samples::AbstractVector{SVector{4, T}}, m::Integer) where {T <: AbstractFloat}
    L = 24; n = length(samples)
    n >= 2L + 2 || throw(ArgumentError("the refinement needs at least $(2L + 2) samples, got $n"))
    m >= 1 || throw(ArgumentError("m must be at least 1, got $m"))
    all(y -> all(isfinite, y), samples) || throw(ArgumentError("the samples must be finite"))
    weights = [_kaiser_sinc(T, T(s) / T(m), L) for s in 0:(m - 1)]
    knots = [sum(w[i + L + 1] * samples[j + i] for i in (-L):L) for j in (L + 1):(n - L - 1) for w in weights]
    push!(knots, samples[n - L])
    return TabulatedOrbit(T(t0) + L * T(dt), T(dt) / T(m), knots)
end

# Weights of the samples -L:L for the value at the place 0 <= x < 1 between two samples; their sum is 1.
function _kaiser_sinc(::Type{T}, x, L; beta = T(12)) where {T}
    bessel0(y) = (s = a = one(T); for k in 1:60; a *= (y / 2k)^2; s += a; end; s)      # series of I0, converged for y <= 12
    w = [abs(x - i) <= L ? bessel0(beta * sqrt(1 - ((x - i) / (L + T(1) / 2))^2)) * sinc(x - i) : zero(T) for i in (-L):L]
    return w ./ sum(w)
end

"""
    orbit_from_state(r, v, mu) -> SVector(k, h, q, p)

Elements of the two-body orbit through the relative position `r` and velocity `v` with the gravitational parameter `mu` (spec Equation 18), in the frame of `r`
and `v`. Not defined for an inclination of 180 deg, and it loses digits within 1e-3 rad of it. A non-finite state gives NaN.
"""
function orbit_from_state(r::SVector{3}, v::SVector{3}, mu::Real)
    l = cross(r, v); n = normalize(l); e = cross(v, l) / mu - normalize(r)
    c = sqrt((1 + n[3]) / 2); p = n[1] / 2c; q = -n[2] / 2c
    return SVector(dot(e, SVector(1 - 2p^2, 2p * q, -2p * c)), dot(e, SVector(2p * q, 1 - 2q^2, 2q * c)), q, p)
end

"""
    QuasiperiodicOrbit(T; zeta, z)

Series q + i p = sum a_j exp(i (nu_j t + phi_j)) from `zeta = (rates, amplitudes, phases)` and k + i h from `z`, rates in arcsec/yr, phases in degrees.
The given numbers are converted to `T` as they are. `ArgumentError` for columns of unequal length.
"""
struct QuasiperiodicOrbit{T, M, N}
    zeta_rate::SVector{M, T}
    zeta_amplitude::SVector{M, T}
    zeta_phase::SVector{M, T}
    z_rate::SVector{N, T}
    z_amplitude::SVector{N, T}
    z_phase::SVector{N, T}
end

function QuasiperiodicOrbit(::Type{T}; zeta, z) where {T <: AbstractFloat}
    (allequal(length.(zeta)) && allequal(length.(z))) || throw(ArgumentError("rates, amplitudes and phases need equal lengths"))
    as = T(pi) / 648000; dg = T(pi) / 180
    col(s, ::Val{K}) where {K} = (SVector{K, T}(T.(s[1]) .* as), SVector{K, T}(T.(s[2])), SVector{K, T}(T.(s[3]) .* dg))
    return QuasiperiodicOrbit(col(zeta, Val(length(zeta[1])))..., col(z, Val(length(z[1])))...)
end

@inline function _line_sum(rate, amplitude, phase, t)
    isfinite(t) || return oftype(t, NaN), oftype(t, NaN)
    x = zero(t); y = zero(t)
    for j in eachindex(rate)
        s, c = sincos(rate[j] * t + phase[j])
        x += amplitude[j] * c; y += amplitude[j] * s
    end
    return x, y
end
@inline orbit_elements(o::QuasiperiodicOrbit, t) =
    SVector(_line_sum(o.z_rate, o.z_amplitude, o.z_phase, t)..., _line_sum(o.zeta_rate, o.zeta_amplitude, o.zeta_phase, t)...)
@inline function orbit_rates(o::QuasiperiodicOrbit, t)
    x, y = _line_sum(o.z_rate, o.z_rate .* o.z_amplitude, o.z_phase, t); v, w = _line_sum(o.zeta_rate, o.zeta_rate .* o.zeta_amplitude, o.zeta_phase, t)
    return SVector(-y, x, -w, v)
end

"`orbit_normal(orbit, t) -> (n, e^2)`: the unit normal of the orbit plane (spec Equation 2) and the squared eccentricity."
@inline function orbit_normal(orbit, t)
    k, h, q, p = orbit_elements(orbit, t)
    return _normal(q, p), k * k + h * h
end
@inline _normal(q, p) = (w = p * p + q * q; c = sqrt(max(1 - w, zero(w))); SVector(2p * c, -2q * c, 1 - 2w))

# The results of `orbit_normal` and their time derivatives (spec Equation 14), with one evaluation of the elements.
@inline function _normal_rates(orbit, t)
    k, h, q, p = orbit_elements(orbit, t); dk, dh, dq, dp = orbit_rates(orbit, t)
    c = sqrt(1 - p * p - q * q); g = p * dp + q * dq; dc = -g / c
    return _normal(q, p), k * k + h * h, SVector(2 * (dp * c + p * dc), -2 * (dq * c + q * dc), -4g), 2 * (k * dk + h * dh)
end

# Laskar2004a Table 5 with Eq. (26) (zeta) and Table 4 with Eq. (25) (z): rate in arcsec/yr, amplitude, phase in deg; ecliptic and equinox J2000.
const LA2004_ZETA = (
    [-0.000001, -18.845166, -5.605919, -7.050665, -17.758310, -18.300842, -7.178497, -6.940312, -6.817771, -19.389947, -5.481324, -26.347880,
     -19.111118, -2.992612, -6.679492, -5.835373, -0.691879, -6.125755, -5.684257, -18.976417, -7.290771, -5.189414, -50.336259, -47.144010],
    [0.01377449, 0.00870353, 0.00479813, 0.00350477, 0.00401601, 0.00262820, 0.00189297, 0.00164641, 0.00155131, 0.00144918, 0.00154505, 0.00133215,
     0.00097602, 0.00088810, 0.00079348, 0.00073058, 0.00064133, 0.00049598, 0.00054320, 0.00040739, 0.00041850, 0.00033868, 0.00000206, 0.00000023],
    [107.581, -111.310, 4.427, 130.826, -77.666, -93.287, -65.292, -66.106, -46.436, 50.158, 23.486, 127.306,
     159.658, 140.098, -43.800, -160.927, 23.649, 143.759, 138.236, -105.209, 106.192, 50.827, -150.693, -167.522])
const LA2004_Z = (
    [4.257564, 7.456665, 17.910194, 17.366595, 5.579378, 17.112064, 17.654560, 6.954694, 16.822731, 28.244959, 18.452681, 5.446730, 18.203535,
     7.325741, 7.060100, 7.587926, 5.723726, 16.564805, 16.278532, 18.999613, 3.087424, 17.223297, 6.778196, 6.032715, 6.878659, 5.315656],
    [0.018986, 0.016354, 0.013055, 0.008849, 0.004248, 0.002742, 0.002386, 0.001796, 0.001908, 0.001496, 0.001325, 0.001266, 0.001165,
     0.001304, 0.001071, 0.000970, 0.001002, 0.000936, 0.000781, 0.000687, 0.000575, 0.000577, 0.000651, 0.000416, 0.000497, 0.000392],
    [30.739, -157.801, 140.577, -55.885, 77.107, 47.965, 61.025, -159.137, 105.698, 127.609, 156.113, -124.155, -92.112,
     -175.144, 2.423, 34.169, 112.564, 24.637, -90.999, 0.777, 120.376, -113.456, 117.184, 174.987, 95.424, 33.255])

"`la2004_orbit(T)`: the quasiperiodic orbit of the Earth of Laskar2004a (Tables 4, 5), fitted over -15 to +5 Myr, in the ecliptic and equinox J2000."
la2004_orbit(::Type{T}) where {T} = QuasiperiodicOrbit(T; zeta = LA2004_ZETA, z = LA2004_Z)

const LA2010A_SHA256 = "aced84ff3c43a48d697475ce192fc3c6ead1a8fdbe07a3ce7c91d5c60053e8b9"

"""
    la2010_orbit(path; sha256, every = 1)

Orbit from a file `La2010X_alkhqp3L.dat` (Laskar2011; columns t in kyr, a, l, k, h, q, p, one line per 1000 years from 0 into the past), in the invariant frame of the
file ([`la2010_frame`](@ref)). `sha256` defaults to the hash of solution a; `nothing` skips the test. `every` keeps one line in `every`.
"""
function la2010_orbit(path::AbstractString; sha256 = LA2010A_SHA256, every::Integer = 1)
    every >= 1 || throw(ArgumentError("every must be at least 1, got $every"))
    raw = read(path)
    sha256 === nothing || bytes2hex(SHA.sha256(raw)) == sha256 || throw(ArgumentError("$path does not have the SHA-256 $sha256"))
    times = Float64[]; knots = SVector{4, Float64}[]
    for (j, line) in enumerate(eachline(IOBuffer(raw)))
        (j - 1) % every == 0 || continue
        c = split(line)
        length(c) == 7 || throw(ArgumentError("line $j of $path has $(length(c)) columns, not 7"))
        push!(times, parse(Float64, c[1])); push!(knots, SVector{4}(parse.(Float64, c[4:7])))
    end
    all(j -> times[j] == -(j - 1) * every, eachindex(times)) || throw(ArgumentError("the times of $path do not run from 0 backward by 1 kyr"))
    return TabulatedOrbit(1000times[end], 1000.0 * every, reverse!(knots))
end

"""
    la2010_frame(T) -> SMatrix{3, 3, T}

Rotation from the ecliptic and equinox J2000 to the frame of the La2010 files (spec Equation 11, decision D148): rows are the axes of that frame.
"""
function la2010_frame(::Type{T}) where {T}
    dg = T(pi) / 180
    si, ci = sincos(T(15787) / 10000 * dg); so, co = sincos(T(1075823) / 10000 * dg); se, ce = sincos(earth_obliquity(T))
    pole = SVector(si * so, -si * co, ci)
    x = normalize(cross(SVector(zero(T), se, ce), pole))      # ascending node on the equator: equator pole x pole of the plane
    return vcat(x', cross(pole, x)', pole')
end

"`earth_obliquity(T)`: the obliquity at J2000, 23 deg 26' 21.448\" (NerondeSurgyLaskar1997 p. 985), in rad."
earth_obliquity(::Type{T}) where {T} = T(84381448) / 1000 * T(pi) / 648000
