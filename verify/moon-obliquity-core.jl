# Orbits of study moon-obliquity: one record per start (definitions: preregistration, "Metrics"). Included by verify/moon-obliquity.jl.
using Chaoslab, StaticArrays, LinearAlgebra, Printf
const AS = pi / 648000
const WINDOW = 9000                 # samples per window of 18 Myr
const SAMPLE = 2000.0               # years between samples
const CASES = (("moon", (moon = true,)), ("1.0", (moon = false,)), ("1.22", (moon = false, spin_ratio = 1.22)), ("1.6", (moon = false, spin_ratio = 1.6)))
const FRAME = la2010_frame(Float64)

"Start at t = 0: obliquity and precession angle (deg) in the ecliptic and equinox J2000."
function j2000_start(eps, psi)
    s = FRAME * SVector(sind(eps) * sind(psi), sind(eps) * cosd(psi), cosd(eps))
    return SVector(s[1], s[2], s[3], 0.0)
end

"""
Two windows of 18 Myr backward from `z0` with the step `h` (years, positive): obliquity min, mean, max in window 1 (deg), the frequency of each window by the largest
line (`p1`, `p2`) and by the weighted phase advance (`f1`, `f2`), arcsec/yr, and `t50`, the time
in Myr of the first sample of window 1 with an obliquity above 50 deg (NaN if none).
"""
function record(f, z0, h)
    per = round(Int, SAMPLE / h)
    zs = advance_to(PEFRL(Float64), f, z0, -h, 0:per:(2 * WINDOW * per))
    e = [rad2deg(obliquity(f, zs[i])) for i in 1:(WINDOW + 1)]
    w = [precession_signal(f, z) for z in zs]
    unit = -2pi / SAMPLE / AS
    p1 = window_frequency(w[1:WINDOW]).nu * unit; p2 = window_frequency(w[(WINDOW + 1):(2WINDOW)]).nu * unit
    f1, f2 = weighted_phase_frequency(phase_increments(w), WINDOW) .* unit
    return (min = minimum(e), mean = sum(e) / length(e), max = maximum(e), t50 = first_above(e, 50.0), p1 = p1, p2 = p2, f1 = f1, f2 = f2)
end

"Time in Myr of the first sample of `e` (one per `SAMPLE` years) above `level`, NaN if none."
first_above(e, level) = (i = findfirst(>(level), e); i === nothing ? NaN : (i - 1) * SAMPLE / 1e6)

"Records of all starts (`eps`, `psi` in deg) on the threads; `start(eps, psi)` gives the state."
function scan(f, starts, h; start = j2000_start, rec = record)
    out = Vector{Any}(undef, length(starts))
    Threads.@threads :dynamic for j in eachindex(starts)
        out[j] = rec(f, start(starts[j]...), h)
    end
    return [x for x in out]
end

"Long orbit, 249.9 Myr backward: largest obliquity (deg), times (Myr) of the first samples above 60 and above 85 deg."
function long_record(f, z0, h)
    per = round(Int, SAMPLE / h)
    e = [rad2deg(obliquity(f, z)) for z in advance_to(PEFRL(Float64), f, z0, -h, 0:per:round(Int, 249.9e6 / h))]
    return (max = maximum(e), t60 = first_above(e, 60.0), t85 = first_above(e, 85.0))
end
