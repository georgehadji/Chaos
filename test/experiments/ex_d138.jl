# Amendment D138 (tasks bounded by memory): RED tests. Spec: `experiments-spec.md`, "Amendment D138". The reference bytes come from the arrays of a library run (`propagate_clv_orbit`), never from the
# runner. Criterion D138d is held by the golden records (ex_d125_a.jl, ex_d125_golden.jl), D138e is stage 04.
# Assumed interface: `RunHooks(item = f)`, `f(:start | :end, item)` called inside the task that runs the item; `run_pilot(...; free_bytes)`, as in `run_campaign`.

# Result arrays of one clv run at window ns, in bytes: the arrays with one entry per sample, the angle rows counted as k.
function d138_result_bytes(kind, param, d, ns, nb)
    sys = d125_system(kind, param, Float64; wrapped = false)
    clv = Chaoslab.ClvGinelli(sys; tau = 1, orthonormalizer = Chaoslab.HouseholderQR(), storage = :store, block = 0)
    r = Chaoslab.propagate_clv_orbit(clv, Chaoslab.SVector{d, Float64}(2pi .* rand(StableRNG(EX_SEED + 138), d)), nb, ns, nb; k = d, seed = 1, orbit = 1, outputs = (), angle_sets = ([1], [d]))
    @test size(r.angles) == (1, ns + 1) && r.V === r.G === r.R === nothing
    return sizeof(r.C) + sizeof(r.lambda) + sizeof(r.cosines) + d * sizeof(r.angles)
end

@testset "D138a the bytes of a clv item count its result arrays" begin
    for (cell, kind, param, d) in (("y3a", "froeschle", split(D125_PARAM["y3a"], ";"), 4), ("ch2", "chain", ["5", "3.0", "0.2", "open"], 10)), ns in (40, 200)
        spec = d125_clv(vectors = d, window = ns, gap_exclude = Int[])
        orbits = map(o -> merge(o, Dict{String, Any}("param" => join(param, ";"), "start" => ones(d), "start_dec" => fill("1.0", d))), d125_panel_orbits([(cell, "st", 3)]; controls = false))
        arm = Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = [cell], vectors = "d", frames = ["a"])]
        plan = d125_plan(d125_fix("d138a-$cell-$ns", d125_run(arm; estimators = Any[spec], integrators = Any[]); orbits = orbits))
        b = EX.orbit_bytes(plan, first(plan.items))
        @test b.R == d138_result_bytes(kind, String.(param), d, ns, 30)
        @test b.B == Chaoslab.clv_bytes(Val(d), Val(d), Float64; n_s = ns, n_b = 30, storage = :store, block = 0)      # guard
        @test b.total == b.M + b.R + b.S + b.B
    end
end

# ---------------------------------------------------------------- items at work at the same time, by phase
# The item hook sleeps, so tasks that may overlap do overlap, at any number of Julia threads. The clock events and the kill point give the phase.
mutable struct D138Watch
    lock::ReentrantLock
    phase::Symbol
    live::Int
    peak::Dict{Tuple{Symbol, String}, Int}
end
D138Watch() = D138Watch(ReentrantLock(), :warm, 0, Dict{Tuple{Symbol, String}, Int}())
function d138_hooks(w; mutate = nothing, after = :rerun)
    item(event, it) = begin
        lock(w.lock) do
            w.live += event === :start ? 1 : -1
            w.peak[(w.phase, it.method)] = max(get(w.peak, (w.phase, it.method), 0), w.live)
        end
        event === :start && sleep(0.05)
    end
    clock(event, info) = (event === :group_start && (w.phase = :run); event === :group_end && (w.phase = after); 0.0)
    return EX.RunHooks(clock = clock, kill = (point, info) -> point === :group_start && (w.phase = :warm), mutate = mutate, item = item)
end

const D138_THREADS = 8
d138_clv_run() = (r = d125_run(Any[d125_arm("clv", "P", nothing, [32000]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]; estimators = Any[d125_clv()]);
                  r["pilot"]["horizon"] = 32000; r)
d138_limit(free, b) = max(1, Int(fld(free, 2b)))

@testset "D138b, D138c a clv group runs as many orbits as fit: warm-up, run and rerun; the store does not change" begin
    fx = d125_fix("d138-clv", d138_clv_run(); orbits = d125_panel_orbits([("hh1", "st", 9)]; controls = false))
    plan = d125_plan(fx); b = EX.orbit_bytes(plan, first(plan.items)).total
    @test length(plan.items) == 9 && length(plan.chunks) == 1
    # the first attempt is damaged, so the chunk runs a second time
    damage(info, orbits) = info.attempt == 1 && fill!(first(orbits).state, NaN)
    sha = map((1, 2, 5, 1000)) do n
        w = D138Watch(); store = ex_store("d138-clv-$n")
        ex_campaign(fx; store = store, threads = D138_THREADS, free_bytes = 2 * n * b, hooks = d138_hooks(w; mutate = damage))
        want = min(n, D138_THREADS)
        @test w.peak == Dict((p, "cl") => want for p in (:warm, :run, :rerun))
        d86_store_sha(store)
    end
    @test allequal(sha)
end

@testset "D138b the limit holds for every item with a byte formula (P2)" begin
    spec = d86_spec("tangent"; id = "tg", members = ["FLI", "MEGNO", "SALI"])
    arms = Any[d125_arm("qr", "P", ["L5"], [4000]; cells = ["ch2"], vectors = "d", frames = ["a"]), d125_arm("ind", "P", nothing, [4000]; inds = ["tg"], cells = ["ch2"], frames = ["a"])]
    fx = d125_fix("d138-all", d125_run(arms; integrators = Any[], specs = Any[spec]); orbits = d125_panel_orbits([("ch2", "st", 9)]; controls = false))
    plan = d125_plan(fx); b = Dict(m => EX.orbit_bytes(plan, first(i for i in plan.items if i.method == m)).total for m in ("L5", "tg"))
    free = 6 * maximum(values(b)); w = D138Watch()
    res = ex_campaign(fx; store = ex_store("d138-all"), threads = D138_THREADS, free_bytes = free, hooks = d138_hooks(w))
    @test res.status == "complete"
    @test all(w.peak[(p, m)] == min(D138_THREADS, d138_limit(free, b[m])) for p in (:warm, :run), m in ("L5", "tg"))
    @test minimum(d138_limit(free, x) for x in values(b)) == 3
end

@testset "D138 item 3: the cost rows hold the tasks in force" begin
    fx = d125_fix("d138-clv", d138_clv_run(); orbits = d125_panel_orbits([("hh1", "st", 9)]; controls = false))
    plan = d125_plan(fx); b = EX.orbit_bytes(plan, first(plan.items)).total
    for n in (2, 1000)
        t = Ref(0.0); clock(event, info) = (event === :group_end && (t[] += 1.0); t[]); store = ex_store("d138-cost-$n")
        ex_campaign(fx; store = store, threads = D138_THREADS, free_bytes = 2 * n * b, cap_override = ["clv"], hooks = EX.RunHooks(clock = clock))
        raw = d86_raw(only(ex_chunk_files(store)))
        rows = [raw[k] for k in keys(raw) if occursin("/cost/", k) && raw[k] isa AbstractVector]
        @test length(rows) == 9 && all(c -> c[3] > 0 && c[4] / c[3] ≈ min(n, D138_THREADS), rows)
    end
end

@testset "D138b the pilot keeps the limit" begin
    fx = d125_fix("d138-clv", d138_clv_run(); orbits = d125_panel_orbits([("hh1", "st", 9)]; controls = false))
    run = deepcopy(fx.run); run["pilot"]["clv_window"] = 40                      # the window of the study item, so the bytes are the same
    pre = ex_write_prereg_run(ex_path("d125-d138-pilot-prereg.md"), run; panel = d125_block(D125_FA))
    plan = EX.plan_run(pre, fx.panel; code_version = EX_CODE); b = EX.orbit_bytes(plan, first(plan.items)).total
    for n in (1, 1000)
        w = D138Watch(); out = ex_path("d138-pilot-$n"); rm(out; recursive = true, force = true)
        rep = EX.run_pilot(pre, fx.panel; out = out, threads = D138_THREADS, thread_override = true, allow_dirty = true, code_version = EX_CODE, capacity = 64, free_bytes = 2 * n * b,
                           hooks = d138_hooks(w; after = :warm)).report
        starts = length(rep["starts"])                                            # the warm-up runs one copy per task, the measured run the starts
        @test starts >= 2 && w.peak == Dict((:warm, "cl") => min(n, D138_THREADS), (:run, "cl") => min(n, D138_THREADS, starts))
    end
end

@testset "D138b the count: the largest item of a mixed group, an indicator on the standard map (P2), Double64 bytes" begin
    count(plan, items, free) = EX.tasks_for(EX.make_ctx(plan), items, D138_THREADS, free)
    # one launch group may hold cells of different d; the first item is not the largest in one of the two orders
    spec = d86_spec("tangent"; id = "tg", members = ["FLI", "MEGNO", "SALI"])
    big(o) = o["cell"] == "ch2" ? merge(o, Dict{String, Any}("param" => "5;3.0;0.2;open", "start" => ones(10), "start_dec" => fill("1.0", 10))) : o     # d = 10 beside d = 4
    orbits = map(big, d125_panel_orbits([("y3a", "st", 9), ("ch2", "st", 9)]; controls = false))
    plan = d125_plan(d125_fix("d138-mix", d125_run(Any[d125_arm("ind", "P", nothing, [4000]; inds = ["tg"], cells = ["y3a", "ch2"], frames = ["a"])]; integrators = Any[], specs = Any[spec]); orbits = orbits))
    bs = [EX.orbit_bytes(plan, it).total for it in plan.items]
    @test length(unique(bs)) == 2 && length(EX.launch_groups(plan; capacity = 64)) == 1
    @test count(plan, plan.items, 6 * maximum(bs)) == count(plan, reverse(plan.items), 6 * maximum(bs)) == 3
    # an indicator item of a d = 2 study has a byte formula; an exponent method there has none
    p2 = d86_chain_run().plan
    it = first(i for i in p2.items if i.kind !== nothing); many = fill(it, cld(4000 * D138_THREADS, it.horizon))
    b = EX.orbit_bytes(p2, it).total
    @test (count(p2, many, 6b), count(p2, many, 0), count(p2, many, 1000b)) == (3, 1, D138_THREADS)
    # the element type of the result arrays
    R = map(("Float64", "Double64")) do T
        run = d125_run(Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = ["ch2"], vectors = "d", frames = ["a"], precisions = [T])]; estimators = Any[d125_clv(gap_exclude = Int[])], integrators = Any[])
        p = d125_plan(d125_fix("d138-$T", run; orbits = d125_panel_orbits([("ch2", "st", 3)]; controls = false)))
        EX.orbit_bytes(p, first(p.items)).R
    end
    @test R[2] == 2 * R[1] > 0
end
