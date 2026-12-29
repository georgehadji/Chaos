# Study moon-obliquity-epochs, stage 03: every run of the frozen preregistration.
#   julia -t 14 --project verify/moon-obliquity-epochs.jl <La2010a_alkhqp3L.dat> <data directory> <manifest directory>
#   julia --project verify/moon-obliquity-epochs.jl epochs        (prints the list of epochs)
#   julia -t 14 --project verify/moon-obliquity-epochs.jl <La2010a_alkhqp3L.dat> <scratch directory> smoke        (format and speed only, starts 36 Myr before J2000)
# Writes <slug>-<run>.tsv to the data directory and <slug>-manifest.json to the manifest directory. Records and starts: moon-obliquity-core.jl, unchanged.
include("moon-obliquity-core.jl")
using SHA, Dates, StableRNGs
import JSON

const SLUG = "moon-obliquity-epochs"
const ROOT = normpath(joinpath(@__DIR__, ".."))
const PREREG = joinpath(ROOT, "workspaces/study/stages/01-design/output/$SLUG-preregistration.md")
const PARENT = joinpath(ROOT, "workspaces/study/stages/03-run/output/moon-obliquity-grid.tsv")
const GRID = [j / 10 for j in 0:1700]
const PSI = (0.0, 90.0, 180.0, 270.0)
const HEAD = ("epoch", "case", "eps0", "psi0", "min", "mean", "max", "t50", "p1", "p2", "f1", "f2")
"60 epochs in kyr from J2000, latest first: one uniform draw in each of 60 equal parts of 0.4 to 14 Myr before J2000."
const EPOCHS = (rng = StableRNG(174); w = (14000 - 400) / 60; [-round(Int, 400 + (k - 1 + rand(rng)) * w) for k in 1:60])
cell(x::Float64) = isnan(x) ? "NaN" : @sprintf("%.10g", x)
cell(x) = string(x)
sha(path) = bytes2hex(open(sha256, path))
git(args...) = readchomp(Cmd(`git $args`; dir = ROOT))
start_at(f, t) = (e, p) -> t == 0 ? j2000_start(e, p) : spin_start(f, deg2rad(e), deg2rad(p), 1000.0 * t)

"One chunk per epoch, case and psi0, written as it ends; returns the log."
function chunks(path, orb, epochs, psis, h; grid = GRID)
    log = Any[]
    open(path, "w") do io
        println(io, join(HEAD, '\t'))
        for t in epochs, (name, kw) in CASES, psi in psis
            f = SpinPrecession(Float64, orb; kw...); st = [(e, psi) for e in grid]
            sec = @elapsed r = scan(f, st, h; start = start_at(f, t))
            foreach(((s, x),) -> println(io, join(cell.((t, name, s..., x...)), '\t')), zip(st, r)); flush(io)
            push!(log, (; run = basename(path), epoch = t, case = name, psi0 = psi, orbits = length(r),
                        failed = count(x -> !isfinite(x.max + x.p1 + x.p2 + x.f1 + x.f2), r), seconds = round(sec; digits = 2)))
        end
    end
    return log
end

"The rows of run `base` of the parent study, without the name of the run."
parent_rows() = [split(l, '\t')[2:end] for l in eachline(PARENT) if startswith(l, "base\t")]

function main(orbit_path, data, out)
    orb = la2010_orbit(orbit_path); mkpath(data)
    out == "smoke" && return foreach(println, chunks(joinpath(data, "$SLUG-smoke.tsv"), orb, (-36000,), (0.0,), 1000.0; grid = 0.05:1.0:169.05))
    isdir(out) || error("no directory $out for the manifest")
    started = now(); commit = git("rev-parse", "HEAD"); pre = sha(PREREG)
    isempty(git("status", "--porcelain", "--", "src", "verify", "Project.toml", "Manifest-v1.13.toml", PREREG)) || error("the source, the scripts or the preregistration have uncommitted changes")
    occursin("**DRAFT", read(PREREG, String)) && error("the preregistration is a draft")
    occursin(join(EPOCHS, ", "), replace(read(PREREG, String), r"\s+" => " ")) || error("the epochs differ from the list of the preregistration")
    path(run) = joinpath(data, "$SLUG-$run.tsv")
    log = chunks(path("j2000"), orb, (0,), (0.0,), 1000.0)
    mine = [split(l, '\t')[2:end] for l in Iterators.drop(eachline(path("j2000")), 1)]
    mine == parent_rows() || error("run j2000 differs from run base of moon-obliquity: the study stops")
    append!(log, chunks(path("epochs"), orb, EPOCHS, PSI, 1000.0))
    append!(log, chunks(path("half-step"), orb, EPOCHS[10:10:60], (0.0,), 500.0))
    sha(PREREG) == pre || error("the preregistration changed during the run")
    open(joinpath(out, "$SLUG-manifest.json"), "w") do io
        JSON.print(io, (; study = SLUG, started = string(started), ended = string(now()), git_sha = commit, clean_tree = true, preregistration_sha256 = pre,
                        orbit_file = basename(orbit_path), orbit_sha256 = Chaoslab.Systems.LA2010A_SHA256, julia = string(VERSION), chaoslab = string(pkgversion(Chaoslab)),
                        cpu = Sys.cpu_info()[1].model, threads = Threads.nthreads(), precision = "Float64", data = "data/$SLUG/", epochs_kyr = EPOCHS,
                        files = Dict(basename(p) => sha(p) for p in path.(("j2000", "epochs", "half-step"))), chunks = log), 1)
    end
    println(length(log), " chunks, failed records ", sum(c.failed for c in log), ", ", now() - started)
end
ARGS == ["epochs"] ? println(join(EPOCHS, ", ")) : main(ARGS...)
