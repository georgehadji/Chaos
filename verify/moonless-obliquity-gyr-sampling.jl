# Study moonless-obliquity-gyr, design check: do orbit samples every 10 000 years carry the obliquity? La2004 series (known at every t) against its own samples.
#   julia -t 4 --project verify/moonless-obliquity-gyr-sampling.jl
using Chaoslab, StaticArrays, Printf
const Sy = Chaoslab.Systems; el(o, t) = Sy.orbit_elements(o, t)
o = Sy.la2004_orbit(Float64); a, b = -14.0e6, 0.0
i0(x) = (s = 1.0; t = 1.0; for k in 1:60; t *= (x / 2k)^2; s += t; end; s)
kais(u, L, be) = abs(u) >= L ? 0.0 : i0(be * sqrt(1 - (u / L)^2)) / i0(be)
snc(u) = u == 0 ? 1.0 : sinpi(u) / (pi * u)
function up(dt, L, be)
    f(t) = (x = t / dt; c = round(Int, x); s = zero(SVector{4, Float64}); for j in (c - L):(c + L); s += el(o, j * dt) * snc(x - j) * kais(x - j, L + 0.5, be); end; s)
    return f
end
tab(f, dt) = Sy.TabulatedOrbit(a, dt, [f(t) for t in a:dt:b])
ref = tab(t -> el(o, t), 1000.0); spl = tab(t -> el(o, t), 10000.0); sn = tab(up(10000.0, 24, 9.0), 1000.0)
for (nm, q) in (("spline 10 kyr", spl), ("sinc 10 kyr", sn))
    e = maximum(maximum(abs, el(q, t) - el(o, t)) for t in (a + 3e5):3700.0:(b - 3e5)); @printf("%-14s largest error of k,h,q,p %.1e\n", nm, e)
end
for (cs, kw) in (("1.0", (moon = false,)), ("1.22", (moon = false, spin_ratio = 1.22)), ("1.6", (moon = false, spin_ratio = 1.6))), (nm, q) in (("spline", spl), ("sinc", sn))
    d = Float64[]; r = Float64[]
    for e0 in 1.0:2.0:169.0
        run(orb) = (f = Sy.SpinPrecession(Float64, orb; kw...); [rad2deg(Sy.obliquity(f, z)) for z in Chaoslab.advance_to(PEFRL(Float64), f, Sy.spin_start(f, deg2rad(e0), 0.0, -3e5), -1000.0, 0:10:13000)])
        x = run(ref); y = run(q); push!(d, maximum(abs, x - y)); push!(r, abs(maximum(x) - maximum(y)))
    end
    s = sort(d); m = sort(r); @printf("spin %-5s %-7s obliquity difference over 13 Myr: median %.4f, 90%% %.3f, max %.2f deg; of the largest obliquity: median %.4f, max %.2f\n", cs, nm, s[end ÷ 2], s[ceil(Int, 0.9end)], s[end], m[end ÷ 2], m[end])
end
