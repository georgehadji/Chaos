# D138e: the arm clv_d20 at study size with the threads of the study, on the preregistration and panel of the O34 dry run (analysis-d136-dryrun.jl).
# Free memory at the start against the peak memory of the process, the orbits in work at once, and the results against the dry run store (old code).
# Run: julia -t 23 --project=. verify/experiments-d138.jl <dry run dir> <new out dir outside data/> [arm]
using Chaoslab, HDF5
const EX = Chaoslab.Experiments
D, OUT = ARGS[1], ARGS[2]; ARM = get(ARGS, 3, "clv_d20")
occursin(r"[\\/]data([\\/]|$)", abspath(OUT)) && error("this check writes nothing under data/")
ispath(OUT) && error("$OUT exists")
gib(x) = round(x / 2^30; digits = 2)
# PROCESS_MEMORY_COUNTERS: peak working set (field 2) and peak committed bytes (last field).
function peaks()
    b = zeros(UInt64, 9); b[1] = 72
    ccall((:K32GetProcessMemoryInfo, "kernel32"), Cint, (Ptr{Cvoid}, Ptr{UInt64}, UInt32), ccall((:GetCurrentProcess, "kernel32"), Ptr{Cvoid}, ()), b, 72) == 0 && error("no memory counters")
    return (ws = b[2], commit = b[9])
end
# MEMORYSTATUSEX: the memory this process can still commit (RAM and page file); an allocation fails when it is used up.
function commit_left()
    b = zeros(UInt64, 8); b[1] = 64
    ccall((:GlobalMemoryStatusEx, "kernel32"), Cint, (Ptr{UInt64},), b) == 0 && error("no memory status")
    return Int(b[5])
end
nfail = Ref(0)
check(ok, text) = (ok || (nfail[] += 1); println(ok ? "PASS " : "FAIL ", text); flush(stdout))

free0 = Int(Sys.free_memory()); base = peaks(); left0 = commit_left()
lock_ = ReentrantLock(); now_ = Ref(0); top = Ref(0); done = Ref(0); low = Ref(free0); left = Ref(left0)
function item(event, it)
    lock(lock_) do
        now_[] += event === :start ? 1 : -1
        top[] = max(top[], now_[]); low[] = min(low[], Int(Sys.free_memory())); left[] = min(left[], commit_left())
        event === :end && (done[] += 1; done[] % 10 == 0 && (println("  orbits done ", done[], ", free GiB ", gib(Sys.free_memory())); flush(stdout)))
    end
end
pre, panel = joinpath(D, "preregistration.md"), joinpath(D, "panel.toml")
mkpath(OUT); man = joinpath(OUT, "manifest.json"); store = joinpath(OUT, "store")
t = @elapsed res = EX.run_campaign(pre, panel; store = store, manifest = man, arms = [ARM], allow_dirty = true, hooks = EX.RunHooks(item = item))
p = peaks(); m = EX.read_json(man); fr = m["launch"]["free_bytes"]
its = [res.plan.items[i] for o in res.ran for i in res.plan.chunks[o].items]
b = maximum(EX.orbit_bytes(res.plan, i).total for i in its)
want = clamp(fld(fr, 2b), 1, Threads.nthreads())
println("arm ", ARM, ": chunks ", length(res.ran), ", items ", length(its), ", threads ", Threads.nthreads(), ", wall s ", round(t; digits = 1), ", status ", res.status)
println("free GiB at process start ", gib(free0), ", at session start ", gib(fr), ", lowest seen ", gib(low[]), "; bytes(orbit) GiB ", gib(b))
println("peak working set GiB ", gib(p.ws), " (", gib(base.ws), " before the run); peak commit GiB ", gib(p.commit), " (", gib(base.commit), " before the run); commit left on the machine GiB ",
        gib(left0), " at the start, lowest ", gib(left[]))
check(sort(res.ran) == [c.ordinal for c in res.plan.chunks if ARM in c.arms], "every chunk of the arm ran")
check(top[] <= want, "orbits in work at once: $(top[]) of at most $want")
check(p.ws < free0, "peak working set below the free memory at the start")

# Results against the dry run store: every dataset and attribute but the volatile ones, the hashes that hold the code version and the cost rows.
const SKIP = ("created_utc", "git_sha", "code_version", "chunk_hash", "plan_sha256", "threads", "chunk_size", "launches_per_chunk", "dirty", "session", "packages")
function flat(g, pre = "", d = Dict{String, Any}())
    foreach(k -> d[pre * "@" * k] = read(attributes(g)[k]), keys(attributes(g)))
    for k in keys(g)
        g[k] isa HDF5.Dataset ? (d[pre * "/" * k] = read(g[k])) : flat(g[k], pre * "/" * k, d)
    end
    return d
end
for o in res.ran
    f = "chunk-" * lpad(o, 5, '0') * ".h5"
    a, c = h5open(flat, joinpath(D, "store", f)), h5open(flat, joinpath(store, f))
    ks = [k for k in union(keys(a), keys(c)) if !(startswith(k, "@") && k[2:end] in SKIP) && !occursin("/cost/", k) && !endswith(k, "@item_hash")]
    bad = [k for k in ks if !isequal(get(a, k, nothing), get(c, k, nothing))]
    check(isempty(bad), "$f: $(length(ks) - length(bad)) of $(length(ks)) entries equal to the dry run" * (isempty(bad) ? "" : "; differ: " * join(first(bad, 8), ", ")))
end
println("failures: ", nfail[]); exit(nfail[] == 0 ? 0 : 1)
