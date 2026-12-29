# Study moonless-obliquity-gyr, stage 03: every run of the frozen preregistration.
#   julia -t 14 --project verify/moonless-obliquity-gyr.jl <archive directory> <data directory> <manifest directory>
#   julia -t 14 --project verify/moonless-obliquity-gyr.jl smoke <one archive> <scratch directory>        (format and speed only, 15 Myr)
# Writes <slug>-<run>-<solution>.tsv (one row per start) and ...-density.tsv to the data directory and <slug>-manifest.json to the manifest directory.
# A solution whose files are complete is not computed again, so a stopped run continues with the same command.
include("moonless-obliquity-gyr-archive.jl")
using SHA, Dates, Printf
import JSON

const SLUG = "moonless-obliquity-gyr"
const ROOT = normpath(joinpath(@__DIR__, ".."))
const PREREG = joinpath(ROOT, "workspaces/study/stages/01-design/output/$SLUG-preregistration.md")
const LEVELS = (60, 65, 70, 80, 84, 85)           # deg
const MARKS = (0.25, 1.0, 2.0, 4.0, 4.5) ./ 4.5   # of the length of the run
const SAMPLE = 2000.0                             # years between samples
const LENGTH = 4.5e9                              # years from the start
const STARTS = [(Float64(e), p) for e in 1:45 for p in (0.0, 90.0, 180.0, 270.0)]
const RUNS = (("base", 0.0, 1000.0, PANEL), ("half-step", 0.0, 500.0, PANEL[[1, 17]]), ("epoch-5", 5.0e6, 1000.0, PANEL[1:4:32]),
              ("epoch-10", 1.0e7, 1000.0, PANEL[1:4:32]), ("epoch-15", 1.5e7, 1000.0, PANEL[1:4:32]))
const HEAD = ("solution", "spin", "eps0", "psi0", ("t$l" for l in LEVELS)..., ("min$j" for j in 1:5)..., ("max$j" for j in 1:5)...)

"""
One orbit of `n` samples from `z` with the step `h`, `per` steps per sample: `t`, the first samples above each level (NaN if none); `lo` and `hi`, the smallest and largest
obliquity (deg) up to the samples `marks` (NaN if not reached); `bins`, samples per degree. A state that is not finite ends the orbit with `ok = false`.
"""
function record(f, z, h, per, n, marks)
    t = fill(NaN, length(LEVELS)); lo = fill(NaN, 5); hi = fill(NaN, 5); bins = zeros(Int, 180); m = PEFRL(Float64)
    a = b = rad2deg(obliquity(f, z)); next = 1; k = 1
    for i in 1:n
        z = advance_n(m, f, z, h, per); e = rad2deg(obliquity(f, z))
        isfinite(e) || return (; t, lo, hi, bins, ok = false)
        a = min(a, e); b = max(b, e); bins[min(floor(Int, e), 179) + 1] += 1
        while next <= length(LEVELS) && e > LEVELS[next]
            t[next] = i; next += 1
        end
        while k <= 5 && i == marks[k]
            lo[k] = a; hi[k] = b; k += 1
        end
    end
    return (; t, lo, hi, bins, ok = true)
end
cell(x) = isnan(x) ? "NaN" : @sprintf("%.10g", x)

"All spin rates and starts of one solution; writes the two files, the table last. `years` is the length from `START + offset`."
function solution(path, id, orbit, cut, offset, h, info; years = LENGTH)
    from = START + offset; per = round(Int, SAMPLE / h); marks = round.(Int, MARKS .* (years / SAMPLE))
    n = floor(Int, clamp((cut - from) / SAMPLE, 0, marks[5]))
    jobs = [(s, st) for s in SPINS for st in STARTS]; out = Vector{Any}(undef, length(jobs))
    seconds = @elapsed Threads.@threads :dynamic for j in eachindex(jobs)
        (s, (e, p)) = jobs[j]; f = SpinPrecession(Float64, orbit; moon = false, spin_ratio = s)
        out[j] = record(f, spin_start(f, deg2rad(e), deg2rad(p), from), h, per, n, marks)
    end
    meta = (; info..., solution = label(id), start_years = from, step_years = h, length_myr = years / 1e6, seen_myr = n * SAMPLE / 1e6, cut = n < marks[5],
            orbits = length(out), failed = count(x -> !x.ok, out), seconds = round(seconds; digits = 1))
    open(path * "-density.tsv", "w") do io
        println(io, "spin\t", join(0:179, '\t'))
        foreach(s -> println(io, s, '\t', join(sum(out[j].bins for j in eachindex(jobs) if jobs[j][1] == s), '\t')), SPINS)
    end
    open(path * ".part", "w") do io
        println(io, "# ", JSON.json(meta)); println(io, join(HEAD, '\t'))
        for ((s, (e, p)), x) in zip(jobs, out)
            println(io, join((label(id), s, e, p, cell.(x.t .* (SAMPLE / 1e6))..., cell.(x.lo)..., cell.(x.hi)...), '\t'))
        end
    end
    mv(path * ".part", path * ".tsv"; force = true)
    return meta
end

meta_of(path) = JSON.parse(chop(readline(path); head = 2, tail = 0))
cut_time(a) = (i = findfirst(>(0.4), a.ecc); i === nothing ? Inf : i * a.dt)       # years; the limit stated by the authors of the archive
sha(path) = bytes2hex(open(sha256, path))
git(args...) = readchomp(Cmd(`git $args`; dir = ROOT))

function smoke(file, dir)
    mkpath(dir); a = read_archive(file); orb = archive_orbit(a)
    for (run, offset, h, _) in RUNS
        println(run, ": ", solution(joinpath(dir, "$SLUG-$run-p50"), 50, orb, cut_time(a), offset, h, (; run); years = 1.5e7))
    end
end

function main(archives, data, out)
    isdir(out) || error("no directory $out for the manifest")
    mkpath(data); started = now(); commit = git("rev-parse", "HEAD"); pre = sha(PREREG); text = replace(read(PREREG, String), r"\s+" => " ")
    isempty(git("status", "--porcelain", "--", "src", "verify", "Project.toml", "Manifest-v1.13.toml", PREREG)) || error("the source, the scripts or the preregistration have uncommitted changes")
    occursin("**DRAFT", text) && error("the preregistration is a draft")
    occursin(join(label.(PANEL), ", "), text) || error("the panel differs from the list of the preregistration")
    gates = JSON.parsefile(joinpath(out, "$SLUG-gates.json"))
    all(g -> g["pass"], gates["gates"]) && gates["preregistration_sha256"] == pre || error("a gate failed, or the gates ran under another preregistration")
    isempty(git("diff", "--name-only", gates["git_sha"], commit, "--", "src", "Project.toml", "Manifest-v1.13.toml", ("verify/$SLUG$x" for x in (".jl", "-gates.jl", "-archive.jl", "-nbody.py"))...)) ||
        error("the source or the scripts changed after the gates")
    chunks = Any[]
    for id in PANEL
        todo = [(run, offset, h) for (run, offset, h, set) in RUNS if id in set]; path(run) = joinpath(data, "$SLUG-$run-$(label(id))")
        if any(x -> !isfile(path(x[1]) * ".tsv"), todo)
            a = read_archive(archive_path(archives, id)); orb = archive_orbit(a); info = (; git_sha = commit, preregistration_sha256 = pre, archive_sha256 = sha(archive_path(archives, id)))
            info.archive_sha256 == gates["archives"][label(id)] || error("the archive of $(label(id)) changed after the gates")
            foreach(((run, offset, h),) -> isfile(path(run) * ".tsv") || solution(path(run), id, orb, cut_time(a), offset, h, (; run, info...)), todo)
        end
        for (run, _, _) in todo
            m = meta_of(path(run) * ".tsv")
            (m["git_sha"], m["preregistration_sha256"]) == (commit, pre) || error("$(path(run)).tsv comes from another version; the study stops")
            push!(chunks, merge(m, Dict("sha256" => sha(path(run) * ".tsv"), "density_sha256" => sha(path(run) * "-density.tsv"))))
        end
        println(now() - started, "  ", label(id), " done, failed orbits ", sum(c["failed"] for c in chunks)); flush(stdout)
    end
    open(joinpath(out, "$SLUG-manifest.json"), "w") do io
        JSON.print(io, (; study = SLUG, ended = string(now()), git_sha = commit, clean_tree = true, preregistration_sha256 = pre, julia = string(VERSION), chaoslab = string(pkgversion(Chaoslab)),
                        cpu = Sys.cpu_info()[1].model, threads = Threads.nthreads(), precision = "Float64", data = "data/$SLUG/", chunks), 1)
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && (ARGS[1] == "smoke" ? smoke(ARGS[2:end]...) : main(ARGS...))
