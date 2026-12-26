# Stage 04 of module spin-precession, Amendment D158: criterion 24 on the real La2010a file, step dependence of the indicators, order plot of criterion 20, timing.
#   julia -t 4 --project=verify verify/spin-precession-tangent.jl <La2010a_alkhqp3L.dat> <output directory>
# Every run on the file starts 36 Myr before present and goes back; the interval 0 to 36 Myr is not used (D157).
using Chaoslab, StaticArrays, LinearAlgebra, Printf, CairoMakie
path, out = ARGS
const Y0 = -36.0e6
orb = la2010_orbit(path); m = PEFRL(Float64); I3 = SVector(1, 2, 3)
cases = (("Moon", (moon = true,)), ("no Moon 1.22", (moon = false, spin_ratio = 1.22)))
starts = Dict("Moon" => (23.4, 40.0, 58.0, 75.0), "no Moon 1.22" => (23.4, 75.0, 95.0, 120.0))
worst = 0.0
println("case, eps0: growth over 0.5 Myr; relative difference from central differences of nearby orbits")
for (name, kw) in cases, deg in starts[name]
    f = SpinPrecession(Float64, orb; kw...); z = spin_start(f, deg2rad(deg), 0.3, Y0); W = spin_frame(f, z); y = z; w = W; d = 1.0e-5
    for _ in 1:500
        y, w = tangent_advance(m, f, y, w, -1000.0)
    end
    run(j, a) = (s = z[I3]; e = W[I3, j]; r = cos(a) * s + sin(a) * e; advance_n(m, f, SVector(r[1], r[2], r[3], z[4]), -1000.0, 500))
    fd = hcat(((8 * (run(j, d) - run(j, -d)) - (run(j, 2d) - run(j, -2d))) / 12d for j in 1:2)...)
    err = norm(fd - w) / norm(w); global worst = max(worst, err)
    @printf("%-13s %6.1f: %8.3f  %.1e\n", name, deg, opnorm(Matrix(w)), err)
end
println(worst < 1e-6 ? "PASS" : "FAIL", @sprintf(" AC24: worst relative difference %.1e", worst))

println("\ncase, eps0, 36 to 72 Myr before present: FLI and mean MEGNO at 1000 and at 500 years per step; radial part of the final frame")
for (name, kw) in cases
    f = SpinPrecession(Float64, orb; kw...); z0 = [spin_start(f, deg2rad(e), 0.0, Y0) for e in starts[name]]; W0 = [spin_frame(f, z) for z in z0]
    go(r, h) = propagate(IntegratorMap(m, f, -h), z0, round(Int, 36.0e6 / h); k = 2, tau = round(Int, 1000 / h), seed = 1, reducers = (r,), W0 = W0)
    a, b, c, e = go(FLI(), 1000.0), go(FLI(), 500.0), go(MEGNO(), 1000.0), go(MEGNO(), 500.0)
    for (i, deg) in enumerate(starts[name])
        rad = maximum(abs, a.x[i][I3]' * a.W[i][I3, :])
        @printf("%-13s %6.1f: FLI %8.4f %8.4f  MEGNO %8.4f %8.4f  radial %.1e\n", name, deg, a.finals[i][1].fli, b.finals[i][1].fli, c.finals[i][1].Ybar[1], e.finals[i][1].Ybar[1], rad)
    end
end

f = SpinPrecession(Float64, orb; moon = true); z = spin_start(f, 0.4, 0.0, Y0); W = spin_frame(f, z)
loop(f, z, W, n) = (for _ in 1:n; z, W = tangent_advance(m, f, z, W, -1000.0); end; W)
loop(f, z, W, 10); @printf("\ncost: %.0f ns per tangent step (two deviations, table forcing)\n", 1e9 * (@elapsed loop(f, z, W, 30_000)) / 30_000)

# Criterion 20: relative error of the rate at the saddle of one forcing line against the step.
const AS = pi / 648000
steps = [250.0, 500.0, 1000.0, 2000.0, 4000.0]; fig = Figure(size = (460, 340))
ax = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "step (yr)", ylabel = "relative error of the rate at the saddle", xticks = (steps, string.(Int.(steps))))
println("\nsaddle of one forcing line: relative error at steps ", Int.(steps))
for (name, rate, inc) in (("-26.33 arcsec/yr, 1.5 deg", -26.33, 1.5), ("-18.85 arcsec/yr, 4 deg", -18.85, 4.0))
    line = QuasiperiodicOrbit(Float64; zeta = ([rate], [sind(inc / 2)], [0.0]), z = ([0.0], [0.0167], [0.0])); g = SpinPrecession(Float64, line; moon = true); nu = rate * AS
    n, e2 = orbit_normal(line, 0.0); zz = SVector(0.0, 0.0, 1.0); nx = normalize(SVector(n[1], n[2], 0.0)); axis(t) = sin(t) * nx + cos(t) * zz
    G(t) = (s = axis(t); dot(cross(s, precession_rate(g, dot(s, n), e2) * n + nu * zz), cross(zz, nx)))
    dT(X) = (precession_rate(g, X + 1e-4, e2) - precession_rate(g, X - 1e-4, e2)) / 2e-4
    found = Tuple{SVector{3, Float64}, Float64}[]; ts = range(-pi + 1e-3, pi - 1e-3, 4001)
    for i in 1:4000
        lo, hi = ts[i], ts[i + 1]; G(lo) * G(hi) < 0 || continue
        for _ in 1:80; c = (lo + hi) / 2; G(lo) * G(c) <= 0 ? (hi = c) : (lo = c); end
        s = axis(lo); X = dot(s, n); mu = precession_rate(g, X, e2) * X + nu * s[3]; r2 = mu * dT(X) * (1 - X^2) - mu^2
        r2 > 0 && push!(found, (s, sqrt(r2)))
    end
    s, r = only(found); F = spin_frame(g, SVector(s..., 0.0))[I3, :]
    y = map(steps) do h
        S, C = sincos(nu * h); R = SMatrix{3, 3}(C, S, 0, -S, C, 0, 0, 0, 1); J = tangent(IntegratorMap(m, g, h), SVector(s..., 0.0))[I3, I3]
        abs(acosh(tr(F' * R' * J * F) / 2) / (h * r) - 1)
    end
    println(rpad(name, 26), join((@sprintf("%.1e", v) for v in y), "  ")); scatterlines!(ax, steps, y; label = name)
end
lines!(ax, [500.0, 4000.0], 2e-9 .* [1.0, 8.0^4]; color = :gray, linestyle = :dash, label = "order 4")
axislegend(ax; position = :rb, framevisible = false, labelsize = 10)
save(joinpath(out, "spin-precession-tangent-order.png"), fig)
