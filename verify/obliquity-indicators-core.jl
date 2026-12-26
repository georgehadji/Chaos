# Records of study obliquity-indicators: tangent growth and frequency diffusion of the same orbits (definitions: preregistration, "Metrics").
using Chaoslab, StaticArrays, Printf
const SAMPLE = 2000.0                             # years between samples of the frequency method
const TIMES = (2.25, 4.5, 9.0, 18.0, 36.0)        # Myr, observation times; the run `long` adds LONG
const LONG = 180.0
const CASES = (("moon", (moon = true,)), ("1.0", (moon = false,)), ("1.22", (moon = false, spin_ratio = 1.22)), ("1.6", (moon = false, spin_ratio = 1.6)))

"The orbit of a run and the rotation from the ecliptic and equinox J2000 to its frame. `:series` is the La2004 series, whose lines never change, on a table over `(t0 - 36.1 Myr, t0 + 0.1 Myr)`."
function forcing(kind, path, t0)
    kind == :series || return la2010_orbit(path; every = kind == :thin ? 2 : 1), la2010_frame(Float64)
    o = la2004_orbit(Float64); a = min(t0, 0.0) - 36.1e6
    return TabulatedOrbit(a, 1000.0, [orbit_elements(o, a + 1000.0j) for j in 0:36200]), one(SMatrix{3, 3, Float64})
end
const METHOD = PEFRL(Float64)

"Start at `t0` years: obliquity and precession angle (deg) in the ecliptic and equinox J2000 at t = 0, to the moving orbit plane at any other time."
function start(f, eps, psi, t0, frame)
    t0 == 0 || return spin_start(f, deg2rad(eps), deg2rad(psi), t0)
    s = frame * SVector(sind(eps) * sind(psi), sind(eps) * cosd(psi), cosd(eps))
    return SVector(s[1], s[2], s[3], 0.0)
end

"Frequency (arcsec/yr) of the largest line in the two halves of every observation time, and the extremes of the obliquity (deg) over the first 36 Myr and over the whole run."
function frequency_record(f, z0, h, times)
    per = round(Int, SAMPLE / h); half(T) = floor(Int, T * 1e6 / SAMPLE / 2); unit = -2pi / SAMPLE / (pi / 648000)
    zs = advance_to(METHOD, f, z0, -h, 0:per:(2half(last(times)) * per))
    w = [precession_signal(f, z) for z in zs]; e = [rad2deg(obliquity(f, z)) for z in zs]; m = min(2half(36.0) + 1, length(e))
    p = [(window_frequency(w[1:half(T)]).nu * unit, window_frequency(w[(half(T) + 1):(2half(T))]).nu * unit) for T in times]
    return (p..., (extrema(view(e, 1:m))..., extrema(e)...))
end

"One row per start: FLI at every time, mean MEGNO at every time of TIMES, then the record of the frequency method. Also the seconds of the two parts on all threads."
function scan(f, starts, h, t0, times, frame)
    z0 = [start(f, s..., t0, frame) for s in starts]; W0 = [spin_frame(f, z) for z in z0]; map1 = IntegratorMap(METHOD, f, -h)
    go(r, T) = [x[1] for x in propagate(map1, z0, round(Int, T * 1e6 / h); k = 2, tau = round(Int, 1000 / h), seed = 1, reducers = (r,), W0).finals]
    tangent = @elapsed fli = [[x.fli for x in go(FLI(), T)] for T in times]
    meg = [[maximum(x.Ybar) for x in go(MEGNO(), T)] for T in TIMES]
    out = Vector{Vector{Float64}}(undef, length(starts))
    frequency = @elapsed Threads.@threads :dynamic for j in eachindex(starts)
        out[j] = collect(Iterators.flatten(frequency_record(f, z0[j], h, times)))
    end
    return [vcat([x[j] for x in fli], [x[j] for x in meg], out[j]) for j in eachindex(starts)], tangent, frequency
end
columns(times) = (("fli_$T" for T in times)..., ("meg_$T" for T in TIMES)..., Iterators.flatten((("p1_$T", "p2_$T") for T in times))..., "min36", "max36", "min", "max")
