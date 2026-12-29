# Study moonless-obliquity-gyr: gates G1 to G4 of the preregistration, before any orbit of the panel.
#   julia -t 14 --project verify/moonless-obliquity-gyr-gates.jl <archive directory> <La2010a_alkhqp3L.dat> <work directory> <manifest directory> <python with REBOUND>
#   julia -t 14 --project verify/moonless-obliquity-gyr-gates.jl smoke <one archive> <La2010a_alkhqp3L.dat> <work directory> <python with REBOUND>        (one archive, segments of 3 Myr)
# Runs five integrations with REBOUND side by side (one of 1 Myr, four of 20 Myr, about 25 minutes) and writes <slug>-gates.json. A finished integration in the work directory is used again.
include("moonless-obliquity-gyr.jl")
using Statistics
const NBODY = joinpath(@__DIR__, "moonless-obliquity-gyr-nbody.py")
const SEGMENTS = PANEL[[1, 9, 17, 25]]            # one solution each at 1, 2, 3 and 4 Gyr
const G2_STARTS = [(Float64(e), p) for e in 1:45 for p in 0.0:45.0:315.0]

"Own integration of `myr` from a snapshot of an archive; the path of the table."
function nbody(python, archive, snapshot, myr, dir)
    file = joinpath(dir, "$(splitext(basename(archive))[1])-$snapshot-$myr.txt")
    isfile(file) || (run(`$python $NBODY $archive $snapshot $myr $file.part`); mv("$file.part", file))
    return file
end
"The table as an orbit; times of the archive in years, from the time `t0` of the state."
function nbody_orbit(file, t0)
    r = [parse.(Float64, split(l)) for l in eachline(file)]; r[1][1] < 0 && reverse!(r)
    return TabulatedOrbit(t0 + r[1][1] * AR_YEAR, (r[end][1] - r[1][1]) / (length(r) - 1) * AR_YEAR, [SVector{4}(x[2:5]) for x in r])
end
last_time(o) = o.t0 + (length(o.knots) - 1) * o.dt
ks(x, y) = maximum(abs(count(<=(c), x) / length(x) - count(<=(c), y) / length(y)) for c in vcat(x, y))

"G1: largest difference (deg) of the minimum and the maximum of the obliquity from La2010a over the past, four starts."
function g1(own, la)
    f = SpinPrecession(Float64, own; moon = false); g = SpinPrecession(Float64, la; moon = false); F = la2010_frame(Float64)
    n = floor(Int, -own.t0 / 1000) - 3; e(x, z) = extrema(rad2deg(obliquity(x, y)) for y in advance_to(PEFRL(Float64), x, z, -1000.0, 0:n))
    return maximum((10.0, 23.44, 30.0, 40.0)) do e0
        z = spin_start(f, deg2rad(e0), 0.0, -1500.0); s = F * SVector(z[1], z[2], z[3])          # the same axis in the frame of the file
        maximum(abs.(e(f, z) .- e(g, SVector(s[1], s[2], s[3], z[4]))))
    end
end

"G2, one segment: per spin rate the differences over the first 3 Myr (median of each start) and the two sets of largest obliquities."
function g2(own, fine)
    from = own.t0 + 3 * own.dt; n = floor(Int, (last_time(own) - from) / 1000) - 3; early = 1:min(3000, n)
    return map(SPINS) do s
        d = Vector{Float64}(undef, length(G2_STARTS)); a = similar(d); b = similar(d)
        Threads.@threads for i in eachindex(G2_STARTS)
            x, y = map((own, fine)) do o
                f = SpinPrecession(Float64, o; moon = false, spin_ratio = s)
                [rad2deg(obliquity(f, z)) for z in advance_to(PEFRL(Float64), f, spin_start(f, deg2rad.(G2_STARTS[i])..., from), 1000.0, 1:n)]
            end
            d[i] = median(abs.(x[early] .- y[early])); a[i] = maximum(x); b[i] = maximum(y)
        end
        (; spin = s, d, a, b)
    end
end

"G3: the line of q + i p with the largest amplitude between -26.6 and -26.1 arcsec/yr over the first 50 Myr."
function g3(a)
    n = min(length(a.orbit), round(Int, 50e6 / a.dt)); w = [1 - cospi(2 * (j - 0.5) / n) for j in 1:n]
    amp(v) = abs(sum(w[j] * complex(a.orbit[j][3], a.orbit[j][4]) * cis(-v * pi / 648000 * a.dt * j) for j in 1:n))
    lo, hi = -26.6, -26.1
    for _ in 1:7
        g = range(lo, hi, 21); c = g[argmax(amp.(g))]; lo, hi = c - step(g), c + step(g)
    end
    return (lo + hi) / 2
end

"G4: what is wrong with an archive (empty if nothing). `read_archive` checks the layout and the step counts itself."
function g4(a, mass, n)
    e = String[]
    length(a.orbit) == n || push!(e, "$(length(a.orbit)) snapshots")
    all(y -> all(isfinite, y), a.orbit) && all(isfinite, a.ecc) || push!(e, "a state that is not finite")
    a.mass == mass || push!(e, "other masses")
    return e
end
"Angle (rad) between the normal of the orbit in the initial state and the z axis."
function tilt(path)
    b = open(io -> read(io, 20_000), path); h, _ = ar_fields(b, 64); x(j) = SVector{6}(ar_get(Float64, b, h[AR_PARTICLES] + 128 * (j - 1) + 8 * (i - 1)) for i in 1:6)
    m = [ar_get(Float64, b, h[AR_PARTICLES] + 128 * (j - 1) + 72) for j in 1:3]; d = x(4) - sum(m[j] * x(j) for j in 1:3) / sum(m)
    n = normalize(cross(d[SVector(1, 2, 3)], d[SVector(4, 5, 6)])); return hypot(n[1], n[2])
end
# Masses of p50 (record 4299102), solar masses: the Sun and eight planets; read from the 8 MB seen before the freeze.
const MASS = SVector(1.0, 1.6601141530543488e-7, 2.4478382877847715e-6, 3.040432648022642e-6, 3.2271560375549977e-7, 0.0009547919152112404, 0.0002858856727222417, 4.36624373583127e-5, 5.151383772628674e-5)

function gates(paths, segments, la, work, out, python; myr = 20, count = 500_000, info = (;))
    mkpath(work); past = Threads.@spawn nbody(python, paths[1][2], 0, -1, work)
    runs = [Threads.@spawn nbody(python, p, k, myr, work) for (p, k) in segments]
    bad = String[]; s6 = Float64[]; shas = Dict{String, String}(); fine = Dict{Int, Any}()
    for (name, path) in paths
        a = read_archive(path); push!(s6, g3(a)); shas[name] = sha(path); t = tilt(path)
        append!(bad, name * ": " .* g4(a, MASS, count)); t < 1e-5 || push!(bad, "$name: normal at t = 0 off by $t rad")
        for (i, (p, k)) in enumerate(segments)
            p == path && (r = (k - 30):(k + 100myr + 30); fine[i] = refined_orbit(first(r) * a.dt, a.dt, a.orbit[r], 10))
        end
        println(name, ": s6 ", last(s6), ", normal ", t, " rad"); flush(stdout)
    end
    dt = AR_COUNT * sqrt(65) / 365.25 * AR_YEAR                 # years between two snapshots
    d1 = g1(nbody_orbit(fetch(past), 0.0), la2010_orbit(la)); parts = [g2(nbody_orbit(fetch(r), segments[i][2] * dt), fine[i]) for (i, r) in enumerate(runs)]
    rows = map(eachindex(SPINS)) do j
        x = [p[j] for p in parts]
        (; spin = SPINS[j], median_deg = median(reduce(vcat, getfield.(x, :d))), ks = ks(reduce(vcat, getfield.(x, :a)), reduce(vcat, getfield.(x, :b))),
           ks_segments = [ks(q.a, q.b) for q in x], median_segments = [median(q.d) for q in x])
    end
    result = [(; id = "G1", pass = d1 < 0.1, value = "largest difference $(round(d1; digits = 4)) deg"),
              (; id = "G2", pass = all(r -> r.median_deg < 0.01 && r.ks < 0.1, rows), value = "largest median $(round(maximum(r.median_deg for r in rows); sigdigits = 2)) deg, largest distance $(round(maximum(r.ks for r in rows); digits = 3))"),
              (; id = "G3", pass = all(v -> abs(v + 26.348) < 0.01, s6), value = "s6 from $(round(minimum(s6); digits = 4)) to $(round(maximum(s6); digits = 4)) arcsec/yr"),
              (; id = "G4", pass = isempty(bad), value = isempty(bad) ? "all $(length(paths)) files" : join(bad, "; "))]
    foreach(println, result); foreach(println, rows)
    open(io -> JSON.print(io, (; study = SLUG, ended = string(now()), info..., gates = result, g2 = rows, archives = shas), 1), joinpath(out, "$SLUG-gates.json"), "w")
    return result
end

function gates_main(archives, la, work, out, python)
    commit = git("rev-parse", "HEAD"); text = read(PREREG, String)
    isempty(git("status", "--porcelain", "--", "src", "verify", "Project.toml", "Manifest-v1.13.toml", PREREG)) || error("the source, the scripts or the preregistration have uncommitted changes")
    occursin("**DRAFT", text) && error("the preregistration is a draft")
    gates([(label(id), archive_path(archives, id)) for id in PANEL], [(archive_path(archives, SEGMENTS[g]), 100_000g) for g in 1:4], la, work, out, python;
          info = (; git_sha = commit, preregistration_sha256 = sha(PREREG)))
end
if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS[1] == "smoke"
        file, la, work, python = ARGS[2:end]
        gates([("p50", file)], [(file, k) for k in (500, 1000, 1500, 2000)], la, work, work, python; myr = 3, count = 3326)
    else
        gates_main(ARGS...)
    end
end
