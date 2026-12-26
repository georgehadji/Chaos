# Study moon-obliquity, stage 03: every run of the frozen preregistration.
#   julia -t 12 --project verify/moon-obliquity.jl <La2010a_alkhqp3L.dat> <output directory>
#   julia -t 12 --project verify/moon-obliquity.jl <La2010a_alkhqp3L.dat> <output directory> calibration
# Writes <slug>-grid.tsv, <slug>-long.tsv, <slug>-future.tsv and <slug>-manifest.json (or <slug>-calibration.tsv). Tables, not HDF5: the study is small (D149, D152).
include("moon-obliquity-core.jl")
using SHA, Dates
import JSON

const SLUG = "moon-obliquity"
const ROOT = normpath(joinpath(@__DIR__, ".."))
const PREREG = joinpath(ROOT, "workspaces/study/stages/01-design/output/$SLUG-preregistration.md")
const GRID = [j / 10 for j in 0:1700]
cell(x::Float64) = isnan(x) ? "NaN" : @sprintf("%.10g", x)
cell(x) = string(x)
sha(path) = bytes2hex(open(sha256, path))
git(args...) = readchomp(Cmd(`git $args`; dir = ROOT))

function table(path, header, rows)
    open(path, "w") do io
        println(io, join(header, '\t')); foreach(r -> println(io, join(cell.(r), '\t')), rows)
    end
    return path
end

function main(orbit_path, out, mode = "run")
    orb = la2010_orbit(orbit_path); flow(o, kw) = SpinPrecession(Float64, o; kw...)
    head = ("run", "case", "eps0", "psi0", "min", "mean", "max", "t50", "p1", "p2", "f1", "f2")
    if mode == "calibration"
        rows = [("calibration", name, s..., r...) for (name, kw) in CASES
                for (s, r) in (st = [(e + 0.05, 0.0) for e in GRID[1:1700]];
                               zip(st, scan(flow(orb, kw), st, 1000.0; start = (e, p) -> spin_start(flow(orb, kw), deg2rad(e), deg2rad(p), -36.0e6))))]
        return table(joinpath(out, "$SLUG-calibration.tsv"), head, rows)
    end
    mkpath(out); started = now(); commit = git("rev-parse", "HEAD"); clean = isempty(git("status", "--porcelain", "--", "src", "verify", "Project.toml", PREREG)); pre = sha(PREREG)
    clean || error("the source, the scripts or the preregistration have uncommitted changes")
    thin = la2010_orbit(orbit_path; every = 2); rows = Any[]; log = Any[]
    for (run, o, h, psi) in (("base", orb, 1000.0, 0.0), ("half-step", orb, 500.0, 0.0), ("psi90", orb, 1000.0, 90.0), ("psi180", orb, 1000.0, 180.0),
                             ("psi270", orb, 1000.0, 270.0), ("thin", thin, 1000.0, 0.0)), (name, kw) in CASES
        st = [(e, psi) for e in GRID]; sec = @elapsed r = scan(flow(o, kw), st, h)
        bad = count(x -> !isfinite(x.max + x.p1 + x.p2 + x.f1 + x.f2), r)
        append!(rows, [(run, name, s..., x...) for (s, x) in zip(st, r)]); push!(log, (; run, case = name, orbits = length(r), failed = bad, seconds = round(sec; digits = 1)))
    end
    long = Any[]
    for (name, kw) in CASES
        st = [(Float64(e), Float64(p)) for e in 1:45 for p in 0:45:315]; sec = @elapsed r = scan(flow(orb, kw), st, 1000.0; rec = long_record)
        append!(long, [(name, s..., x...) for (s, x) in zip(st, r)])
        push!(log, (; run = "long", case = name, orbits = length(r), failed = count(x -> !isfinite(x.max), r), seconds = round(sec; digits = 1)))
    end
    e0 = earth_obliquity(Float64); f = SpinPrecession(Float64, la2004_orbit(Float64); moon = false)
    fut = [(j / 1000, rad2deg(obliquity(f, z))) for (j, z) in zip(0:1000, advance_to(PEFRL(Float64), f, SVector(0.0, sin(e0), cos(e0), 0.0), 1000.0, 0:1000))]
    push!(log, (; run = "future", case = "1.0", orbits = 1, failed = count(x -> !isfinite(x[2]), fut), seconds = 0.0))
    files = [table(joinpath(out, "$SLUG-grid.tsv"), head, rows), table(joinpath(out, "$SLUG-long.tsv"), ("case", "eps0", "psi0", "max", "t60", "t85"), long),
             table(joinpath(out, "$SLUG-future.tsv"), ("t_Myr", "obliquity"), fut)]
    sha(PREREG) == pre || error("the preregistration changed during the run")
    open(joinpath(out, "$SLUG-manifest.json"), "w") do io
        JSON.print(io, (; study = SLUG, started = string(started), ended = string(now()), git_sha = commit, clean_tree = clean, preregistration_sha256 = pre,
                        orbit_file = basename(orbit_path), orbit_sha256 = Chaoslab.Systems.LA2010A_SHA256, julia = string(VERSION), chaoslab = string(pkgversion(Chaoslab)),
                        cpu = Sys.cpu_info()[1].model, threads = Threads.nthreads(), precision = "Float64", chunks = log,
                        files = Dict(basename(p) => sha(p) for p in files)), 1)
    end
    foreach(println, log)
end
main(ARGS...)
