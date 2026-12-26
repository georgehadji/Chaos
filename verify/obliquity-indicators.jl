# Study obliquity-indicators, stage 03: every run of the frozen preregistration.
#   julia -t 12 --project verify/obliquity-indicators.jl <La2010a_alkhqp3L.dat> <output directory>
#   julia -t 12 --project verify/obliquity-indicators.jl <La2010a_alkhqp3L.dat> <output directory> calibration          (or calibration-series, half-step-long, cost)
# Writes one table per run, <slug>-<run>.tsv, and <slug>-manifest.json (or <slug>-calibration.tsv). Tables, not HDF5: the study is small (D152).
include("obliquity-indicators-core.jl")
using SHA, Dates
import JSON

const SLUG = "obliquity-indicators"
const ROOT = normpath(joinpath(@__DIR__, ".."))
const PREREG = joinpath(ROOT, "workspaces/study/stages/01-design/output/$SLUG-preregistration.md")
const ALL = (TIMES..., LONG)
# run, step (years), epoch of the start (years), psi0 (deg), orbit, observation times
const RUNS = (("base", 1000.0, 0.0, 0.0, :table, ALL), ("psi90", 1000.0, 0.0, 90.0, :table, ALL), ("psi180", 1000.0, 0.0, 180.0, :table, ALL), ("psi270", 1000.0, 0.0, 270.0, :table, ALL),
              ("epoch43", 1000.0, -43.0e3, 0.0, :table, ALL), ("epoch87", 1000.0, -87.0e3, 0.0, :table, ALL), ("epoch130", 1000.0, -130.0e3, 0.0, :table, ALL),
              ("half-step", 500.0, 0.0, 0.0, :table, TIMES), ("thin", 1000.0, 0.0, 0.0, :thin, TIMES), ("series", 1000.0, 0.0, 0.0, :series, TIMES))
sha(path) = bytes2hex(open(sha256, path))
git(args...) = readchomp(Cmd(`git $args`; dir = ROOT))

"One run, all cases: the table and one log line per case."
function one_run(path, orbit_path, (run, h, t0, psi, kind, times), grid)
    orb, frame = forcing(kind, orbit_path, t0); st = [(e, psi) for e in grid]; log = Any[]
    open(path, "w") do io
        println(io, join(("case", "eps0", "psi0", columns(times)...), '\t'))
        for (name, kw) in CASES
            r, a, b = scan(SpinPrecession(Float64, orb; kw...), st, h, t0, times, frame)
            for (s, x) in zip(st, r)
                println(io, join((name, s..., (@sprintf("%.8g", v) for v in x)...), '\t'))
            end
            push!(log, (; run, case = name, orbits = length(r), failed = count(x -> !all(isfinite, x), r), fli_seconds = round(a; digits = 1), frequency_seconds = round(b; digits = 1)))
            println(last(log)); flush(stdout)
        end
    end
    return log
end

function main(orbit_path, out, mode = "run")
    mkpath(out)
    if mode == "half-step-long"      # after the run, exploratory: run base with half the step, up to 180 Myr
        return one_run(joinpath(out, "$SLUG-$mode.tsv"), orbit_path, (mode, 500.0, 0.0, 0.0, :table, ALL), [j / 10 for j in 0:1700])
    elseif mode == "cost"      # after the run, exploratory: seconds of each method for one observation time at a time, case moon, best of three
        orb, frame = forcing(:table, orbit_path, 0.0); f = SpinPrecession(Float64, orb; first(CASES)[2]...); st = [(j / 10, 0.0) for j in 0:1700]
        scan(f, st, 1000.0, 0.0, (first(TIMES),), frame)      # compile
        return open(joinpath(out, "$SLUG-cost.tsv"), "w") do io
            println(io, "myr\tfli_seconds\tfrequency_seconds")
            for T in TIMES
                r = [scan(f, st, 1000.0, 0.0, (T,), frame)[2:3] for _ in 1:3]
                println(io, join((T, (@sprintf("%.3f", minimum(x[i] for x in r)) for i in 1:2)...), '\t'))
            end
        end
    elseif mode != "run"      # stage 01: mode calibration or calibration-series, on starts 36 Myr before present
        series = mode == "calibration-series"
        return one_run(joinpath(out, "$SLUG-$mode.tsv"), orbit_path, (mode, 1000.0, -36.0e6, 0.0, series ? :series : :table, series ? TIMES : ALL), [j / 10 + 0.05 for j in 0:1699])
    end
    started = now(); commit = git("rev-parse", "HEAD"); pre = sha(PREREG)
    isempty(git("status", "--porcelain", "--", "src/Systems", "src/Integrators", "src/Tangent", "src/Indicators", "verify", "Project.toml", PREREG)) || error("the source, the scripts or the preregistration have uncommitted changes")
    paths = [joinpath(out, "$SLUG-$(r[1]).tsv") for r in RUNS]
    log = reduce(vcat, [one_run(p, orbit_path, r, [j / 10 for j in 0:1700]) for (p, r) in zip(paths, RUNS)])
    sha(PREREG) == pre || error("the preregistration changed during the run")
    open(joinpath(out, "$SLUG-manifest.json"), "w") do io
        JSON.print(io, (; study = SLUG, started = string(started), ended = string(now()), git_sha = commit, preregistration_sha256 = pre,
                        orbit_file = basename(orbit_path), orbit_sha256 = Chaoslab.Systems.LA2010A_SHA256, julia = string(VERSION), chaoslab = string(pkgversion(Chaoslab)),
                        cpu = Sys.cpu_info()[1].model, threads = Threads.nthreads(), precision = "Float64", chunks = log, files = Dict(basename(p) => sha(p) for p in paths)), 1)
    end
end
main(ARGS...)
