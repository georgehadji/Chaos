# Stage 04 of module spin-precession: criteria 14 to 17 on the real La2010a file, step and sampling checks, timing.
#   julia --project=verify verify/spin-precession.jl <La2010a_alkhqp3L.dat> <output directory>
# Writes a table for verify/spin-precession-oracle.py (criterion 17) into the output directory.
using Chaoslab, StaticArrays, LinearAlgebra, Printf
const AS = pi / 648000
path, out = ARGS
orb = la2010_orbit(path); thin = la2010_orbit(path; every = 2); M = la2010_frame(Float64); m = PEFRL(Float64)
say(c, ok, s) = println(ok ? "PASS " : "FAIL ", c, ": ", s)
axis(z) = SVector(z[1], z[2], z[3])
start(eps, psi = 0.0) = (s = M * SVector(sin(eps) * sin(psi), sin(eps) * cos(psi), cos(eps)); SVector(s..., 0.0))

inc = rad2deg(norm(cross(M' * orbit_normal(orb, 0.0)[1], SVector(0.0, 0.0, 1.0))))
bad = try la2010_orbit(path; sha256 = "0"^64); false catch e; e isa ArgumentError end
say("AC14", inc < 1e-3 && bad, @sprintf("inclination at t = 0: %.6f deg; wrong hash rejected: %s", inc, bad))

e0 = earth_obliquity(Float64); moon = SpinPrecession(Float64, orb; moon = true)
# dn/dt at 0 from the one-sided end of the spline, by differences of order 2
nrm(t) = M' * orbit_normal(orb, t)[1]
h = 10.0; dn = (3nrm(0.0) - 4nrm(-h) + nrm(-2h)) / 2h
rate, node = norm(dn) / AS, mod(rad2deg(atan(dn[1], -dn[2])), 360)
X = cos(e0); psid = precession_rate(moon, X, orbit_normal(orb, 0.0)[2]) / AS - X / sin(e0) * rate * sind(node)
say("AC15", abs(psid - 50.290966) < 1e-2, @sprintf("psi_dot(0) = %.6f arcsec/yr (letter 50.290966); pole rate %.4f, node %.2f deg", psid, rate, node))

function orbit_run(f, z0; hh = -1000.0, n = 18_000)
    zs = advance_to(m, f, z0, hh, 0:n)
    w = [precession_signal(f, z) for z in zs]
    adv = sum(angle(w[i + 1] / w[i]) for i in 1:n) / (n * hh) / AS
    return zs, rad2deg.([obliquity(f, z) for z in zs]), adv
end
zs, eps, adv = orbit_run(moon, start(e0))
say("AC16", minimum(eps) > 21.9 && maximum(eps) < 24.7 && abs(adv - 50.4712) < 0.02,
    @sprintf("obliquity %.3f to %.3f deg (letter 23.3 +/- 1.3); mean precession %.4f arcsec/yr (letter 50.4712)", extrema(eps)..., adv))

println("\ncase, eps0: obliquity min max, precession rate, step 500 against 1000 yr, knots 2000 against 1000 yr (deg, end of 18 Myr)")
open(joinpath(out, "spin-precession-oracle-input.txt"), "w") do io
    for (name, kw) in (("moon", (moon = true,)), ("1.0", (moon = false,)), ("1.22", (moon = false, spin_ratio = 1.22)), ("1.6", (moon = false, spin_ratio = 1.6))),
        deg in (rad2deg(e0), 40.0, 100.0, 120.0)
        f = SpinPrecession(Float64, orb; kw...); g = SpinPrecession(Float64, thin; kw...); z0 = start(deg2rad(deg))
        zs, eps, adv = orbit_run(f, z0); a = zs[end]
        b = advance_n(m, f, z0, -500.0, 36_000); c = advance_n(m, g, z0, -1000.0, 18_000)
        d(u, v) = rad2deg(norm(axis(u) - axis(v)))
        @printf("%-5s %8.4f: %8.4f %8.4f %9.4f  %.1e  %.1e\n", name, deg, extrema(eps)..., adv, d(a, b), d(a, c))
        println(io, join((name, f.c1, f.c2, f.c3, f.c4, f.pg, z0[1:3]..., a[1:3]...), ' '))
    end
end
n = 200_000; advance_n(m, moon, start(e0), -1000.0, 10)
@printf("\ncost: %.0f ns per step (PEFRL, table forcing)\n", 1e9 * (@elapsed advance_n(m, moon, start(e0), -1000.0, n)) / n)

# figure: difference of the axis after 18 Myr from the run at 125 years per step; the knots every 1000 years are steps of the runs up to 1000 years
using CairoMakie
steps = [250, 500, 1000, 2000, 4000]; fig = Figure(size = (460, 340))
ax = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "step (yr)", ylabel = "axis difference after 18 Myr (deg)", xticks = (Float64.(steps), string.(steps)))
println("\ncase, eps0: difference from 125 yr at steps ", steps)
for (name, kw, deg) in (("Moon, 23.4", (moon = true,), rad2deg(e0)), ("Moon, 100", (moon = true,), 100.0), ("no Moon 1.0, 23.4", (moon = false,), rad2deg(e0)), ("no Moon 1.6, 23.4", (moon = false, spin_ratio = 1.6), rad2deg(e0)))
    f = SpinPrecession(Float64, orb; kw...); z0 = start(deg2rad(deg)); ref = advance_n(m, f, z0, -125.0, 144_000)
    y = [rad2deg(norm(axis(advance_n(m, f, z0, -Float64(s), 18_000_000 ÷ s)) - axis(ref))) for s in steps]
    println(rpad(name, 18), join((@sprintf("%.1e", v) for v in y), "  ")); scatterlines!(ax, Float64.(steps), y; label = name)
end
lines!(ax, [500.0, 4000.0], 1e-6 .* [1.0, 8.0^4]; color = :gray, linestyle = :dash, label = "order 4")
axislegend(ax; position = :rb, framevisible = false, labelsize = 10)
save(joinpath(out, "spin-precession-step.png"), fig)
