# Stage 04 of spin-precession, Amendment D178: criterion 30 on a published archive, and what the refinement does to the obliquity.
#   julia -t 4 --project=verify verify/spin-precession-states.jl archive.bin nbody.txt
# archive.bin: solarsystem_p50.bin of Zenodo record 4299102 or its first 8 MB (outside the panel of the study); nbody.txt: 20 Myr from its first state,
#   python verify/moonless-obliquity-gyr-nbody.py archive.bin 0 20 nbody.txt        (20 minutes)
include("moonless-obliquity-gyr-archive.jl"); using Printf, Statistics
say(c, ok, s) = println(ok ? "PASS " : "FAIL ", c, ": ", s)
a = read_archive(ARGS[1]); rows = [parse.(Float64, split(l)) for l in eachline(ARGS[2])]
own = [SVector{4}(r[2:5]) for r in rows]; dn = (rows[end][1] - rows[1][1]) / (length(rows) - 1) * AR_YEAR; t1 = rows[1][1] * AR_YEAR

near(i) = (abs(rows[10i][1] * AR_YEAR - i * a.dt) < 1e-3 || error("line $(10i) of the integration is not on a snapshot"); abs.(own[10i] - a.orbit[i]))
d = (near(1), near(2)); kh = maximum(max(x[1], x[2]) for x in d); qp = maximum(max(x[3], x[4]) for x in d)
say("AC30", kh < 1e-5 && qp < 2e-6, @sprintf("first two samples against an own integration: k, h %.1e (bound 1e-5), q, p %.1e (2e-6)", kh, qp))
long = near.(1:(length(rows) ÷ 10)); @printf("all %d samples: largest k %.1e h %.1e q %.1e p %.1e\n", length(long), (maximum(x[c] for x in long) for c in 1:4)...)

# passed band of the refinement: one line per frequency, unit amplitude
for c in (0.1, 0.2, 0.3, 0.4, 0.42, 0.45)
    y = [SVector(cospi(2c * j), sinpi(2c * j), 0.0, 0.0) for j in 0:200]; o = refined_orbit(0.0, 1.0, y, 10)
    @printf("line at %.2f cycles per sample (%4.1f arcsec/yr at 10 000 years): largest error %.1e\n", c, c * 129.6, maximum(norm(o.knots[j + 1] - SVector(cospi(2c * (24 + j / 10)), sinpi(2c * (24 + j / 10)), 0.0, 0.0)) for j in 0:(length(o.knots) - 1)))
end

fine = archive_orbit(a); direct = TabulatedOrbit(t1, dn, own); from = 0.3e6; n = floor(Int, (t1 + (length(own) - 1) * dn - 5e3 - from) / 1000)
e = [abs.(orbit_elements(fine, t) - orbit_elements(direct, t)) for t in from:3700.0:(from + 1000n)]
@printf("refined archive against the own integration every 1000 years, %.1f Myr: largest k %.1e h %.1e q %.1e p %.1e\n", n / 1000, (maximum(x[c] for x in e) for c in 1:4)...)
ks(x, y) = maximum(abs(count(<=(c), x) / length(x) - count(<=(c), y) / length(y)) for c in vcat(x, y))
starts = [(e0, p0) for e0 in 1.0:45.0 for p0 in 0.0:45.0:315.0]
for spin in (1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4)
    function runs(orbit, shift)
        f = SpinPrecession(Float64, orbit; moon = false, spin_ratio = spin); out = Vector{Vector{Float64}}(undef, length(starts))
        Threads.@threads for i in eachindex(starts)
            z = spin_start(f, deg2rad(starts[i][1] + shift), deg2rad(starts[i][2]), from)
            out[i] = [rad2deg(obliquity(f, s)) for s in advance_to(PEFRL(Float64), f, z, 1000.0, 0:10:n)]
        end
        return out
    end
    ref = runs(direct, 0.0); x = runs(fine, 0.0); y = runs(direct, 3e-4)
    med(u, m) = median(median(abs.(u[i][1:m] - ref[i][1:m])) for i in eachindex(ref)); all_ = length(ref[1]); m3 = min(300, all_)
    @printf("spin %.2f: median difference of the obliquity over 3 Myr %.4f deg (start moved by 3e-4 deg: %.4f), over the run %.4f (%.4f); distance of the distributions of the largest obliquity %.3f (%.3f)\n",
            spin, med(x, m3), med(y, m3), med(x, all_), med(y, all_), ks(maximum.(x), maximum.(ref)), ks(maximum.(y), maximum.(ref)))
end
