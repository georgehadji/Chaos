# Pilot mode (R9) and the CPU reference rerun (O12). The pilot uses starts that are not panel orbits, writes outside the study store
# and reports costs and projections; its numbers are not study data.

const PILOT_NOTE = "pilot measurements: not study data (Amendment A4, item 2); no pilot start is a panel orbit and no file is in the study store"
const PILOT_MIN_DISTANCE = 1e-6      # torus distance below which a drawn start counts as a panel start (R9 item 2)
const PILOT_MAX_DRAWS = 1000

function _pilot_seed(label, k)
    h = sha256("chaoslab-pilot-1|$(label)|$(k)")
    return foldl((acc, b) -> (acc << 8) | UInt64(b), h[1:8]; init = UInt64(0))
end

# Panel starts as binary64 pairs, the extra starts included.
function _panel_points(plan::RunPlan)
    pts = [(Float64(o["x0"]), Float64(o["p0"])) for o in plan.panel.orbits]
    for h in plan.block.raw["h4"]
        push!(pts, setprecision(() -> (Float64(_eval_exact(h["x0"])), Float64(_eval_exact(h["p0"]))), BigFloat, 256))
    end
    return pts
end

_k_indices(plan::RunPlan) = sort!(unique(Int(o["k_index"]) for o in plan.panel.orbits if o["k_index"] > 0))
_k_texts(plan::RunPlan) = Dict(Int(o["k_index"]) => _decimal_text(String(o["K_text"])) for o in plan.panel.orbits if o["k_index"] > 0)

"Pilot starts: `orbits_per_k` per K index, drawn uniformly on the torus from a stream keyed by (seed_label, K index); none within 1e-6 of a panel start."
function pilot_starts(plan::RunPlan, prereg = nothing)
    any(is_md_item, plan.items) && return md_pilot_starts(plan, prereg)
    p = plan.block.raw["pilot"]
    pts = _panel_points(plan)
    out = Dict{String, Any}[]
    for k in _k_indices(plan)
        rng = StableRNG(_pilot_seed(p["seed_label"], k))
        got, draws = 0, 0
        while got < p["orbits_per_k"]
            (draws += 1) > PILOT_MAX_DRAWS * p["orbits_per_k"] &&
                throw(ArgumentError("pilot: no start away from the panel starts for K index $k after $PILOT_MAX_DRAWS draws"))
            x, y = 2pi * rand(rng), 2pi * rand(rng)
            minimum(torus_distance((x, y), q) for q in pts) > PILOT_MIN_DISTANCE || continue
            got += 1
            push!(out, Dict{String, Any}("k_index" => k, "x0" => x, "p0" => y))
        end
    end
    return out
end

# The pilot items: every run type of the plan (horizon replaced by the pilot horizon) on every start, in groups of one run type.
function pilot_items(plan::RunPlan, starts)
    any(is_md_item, plan.items) && return md_pilot_items(plan, starts)
    rb, df = plan.block, plan.defaults
    ctx = (specs = Dict{String, Any}(sp["id"] => sp for sp in get(rb.raw, "indicator", Dict{String, Any}[])),)
    ktext = _k_texts(plan)
    nid = maximum(it.orbit for it in plan.items)
    ctx0 = (grids = Dict{Tuple{Int, Int}, NamedTuple}(), grid = rb.raw["grid"], bits = df["bigfloat_bits"], cv = plan.code_version)
    types = unique((it.method, _label(it.precision), it.tau, it.eps, it.direction, it.coordinate_mode) for it in plan.items)
    items, groups = NamedTuple[], Vector{Int}[]
    for (m, prec, tau, eps, dir, mode) in types
        ids = Int[]
        for (j, st) in enumerate(starts)
            id = nid + j
            base = (id = id, system = "standard", param = ktext[st["k_index"]], x0 = string(st["x0"]), p0 = string(st["p0"]), run_seed = string(df["seed"]),
                    orbit_seed = string(orbit_seed(df["seed"], id)), design_class = "pilot", setup_class = "T", cell = "pilot:k$(st["k_index"])",
                    exponent = nothing, in_SD = false, in_SL = false, k_index = st["k_index"], control_exact = false)
            spec = get(ctx.specs, m, nothing)       # D86: a window kind runs at its own run length, the others at the pilot horizon (R20 item 1)
            N = spec !== nothing && ind_window_kind(spec["kind"]) ? tau * ind_run_length(spec) : rb.raw["pilot"]["horizon"]
            push!(items, _make_item(length(items) + 1, base, m, prec, N, tau, eps === nothing ? nothing : parse(Float64, eps), dir, mode, ctx0; spec = spec))
            push!(ids, length(items))
        end
        push!(groups, ids)
    end
    return items, groups
end

# First step at which an extended-precision orbit leaves the Float64 orbit by more than `tol`, up to `N` steps (nothing if never).
function _departure(::Type{T}, bits, Ktext, x0, y0, tol, N) where {T}
    sys64, a = StandardMap(exact(Float64, Ktext)), SVector(x0, y0)
    return setprecision(BigFloat, bits) do
        sysT, b = StandardMap(exact(T, Ktext)), SVector(T(x0), T(y0))
        for n in 1:N
            a, b = forward(sys64, a), forward(sysT, b)
            max(abs(a[1] - Float64(b[1])), abs(a[2] - Float64(b[2]))) > tol && return n
        end
        return nothing
    end
end

function _first_departure(plan::RunPlan, starts)
    any(is_md_item, plan.items) && return Dict{String, Any}()      # the departure check is the standard map's
    tol, N, bits = plan.block.raw["health"]["setup_check_tol"], plan.block.raw["pilot"]["horizon"], plan.defaults["bigfloat_bits"]
    ktext = _k_texts(plan)
    out = Dict{String, Any}()
    for k in _k_indices(plan)
        mine = [st for st in starts if st["k_index"] == k]
        first_of(T) = (v = [d for d in (_departure(T, bits, ktext[k], st["x0"], st["p0"], tol, N) for st in mine) if d !== nothing]; isempty(v) ? nothing : minimum(v))
        out[string(k)] = Dict{String, Any}("Double64" => first_of(Double64), "BigFloat" => first_of(BigFloat))
    end
    return out
end

# Key of a cost row: method, precision and, on the new system kinds, the kind of the cell (R43 item 2).
_gkey(it) = (it.method, _label(it.precision), is_md_item(it) ? it.system : "")

# Indices of a group by cell, in order of appearance.
function _cells(its)
    d = Dict{String, Vector{Int}}()
    for (i, it) in enumerate(its)
        push!(get!(d, it.cell, Int[]), i)
    end
    return sort!(collect(values(d)); by = first)
end

# One pilot group: compute, time by the clock hook, write one chunk file per K, return what the report needs.
function _pilot_group!(plan, ctx, hooks, store, its, gi, ordinal0, o)
    steps = sum(it.horizon for it in its)
    row = o.table[(_label(first(its).precision), first(its).method)]
    info = (group = gi, chunks = Int[], arms = String[], orbits = length(its), steps = steps,
            backend = row.backend === :gpu && !o.lost[] ? :gpu : :cpu)
    ntask = tasks_for(ctx, its, o.threads, o.free)
    prime_frames!(ctx, its)
    warm_up!(ctx, its, ntask; dev = info.backend === :gpu)
    times = zeros(length(its))
    t0 = _now(hooks, :group_start, info)
    r0 = time_ns()
    recs, prov = compute_group(ctx, its, ntask, row, o.lost; times = times)
    t1 = _now(hooks, :group_end, info)
    real_wall = (time_ns() - r0) / NS_PER_S
    workers = prov.backend === :gpu ? 1 : min(ntask, length(its))
    cells = _cells(its)
    for (n, idx) in enumerate(cells)
        it, key = its[first(idx)], _chunk_key(its[first(idx)])
        hash = bytes2hex(sha256(key * join(sort(String[its[i].hash for i in idx]), ",")))
        attrs = _attrs(plan, it, o.table[(_label(it.precision), it.method)], ordinal0 + n, key, hash, String[], length(idx); git = o.git.sha,
                       threads = o.threads, capacity = o.capacity, utc = _utc(t1), status = "ok", attempt = 1, first_reasons = String[],
                       failure_reasons = String[], setup = "not applicable", pilot = true, prov = prov, dirty = o.dirty)
        write_chunk(chunk_path(store, ordinal0 + n), attrs, recs[idx])
    end
    return (its = its, recs = recs, steps = steps, wall = t1 - t0, workers = workers, cells = length(cells), backend = prov.backend, times = times,
            eff = real_wall > 0 ? clamp(sum(times) / (real_wall * workers), 0.0, 1.0) : 1.0)
end

function _pilot_costs(groups)
    acc = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for g in groups
        it = first(g.its)
        c = get!(acc, _gkey(it), zeros(3))
        c .+= (g.steps, g.wall, g.wall * g.workers)
    end
    return acc
end

function _pilot_arms(plan::RunPlan, cost, eff, threads)
    rb = plan.block
    h = rb.raw["health"]
    out = Dict{String, Any}()
    for arm in rb.raw["arm"]
        steps = plan.steps.arms[arm["name"]].steps_after
        thr = sum(it.horizon * cost[_gkey(it)][3] / cost[_gkey(it)][1] for it in plan.items if first(it.arms) == arm["name"] && haskey(cost, _gkey(it)); init = 0.0)
        line = budget_line_ns(rb, arm)
        out[arm["name"]] = Dict{String, Any}("planned_unique_steps" => steps, "projected_thread_seconds" => thr,
            "projected_wall_seconds" => thr / (threads * max(eff, 0.001)), "budget_line_ns" => line,
            "first_chunk_cap_ns" => h["first_chunk_cost_factor"] * line, "wall_cap_hours" => h["wall_cap_hours"])
    end
    return out
end

# Per-spec fields of a cost row (R20 item 1): the horizon run, bytes(orbit), the capacity read, the flag shares, the orbit pass and the transform of a frequency spec.
function _pilot_spec_row(plan, g)
    it = first(g.its)
    id = it.method
    n = length(g.recs)
    shares = is_md_item(it) ? Dict{String, Any}() : Dict{String, Any}(nm => c / n for (nm, c) in ind_flag_counts(g.recs, id))
    row = Dict{String, Any}("horizon" => it.horizon, "bytes_per_orbit" => orbit_bytes(plan, it).total, "flag_shares" => shares,
                            "capacity" => group_capacity(plan, it; free_bytes = Int(Sys.free_memory()), f = Tangent.CHUNK_HEADROOM))
    if it.kind == "frequency"
        tr = sum((o.cost[id][6] for o in g.recs); init = 0.0)
        row["transform_seconds"], row["orbit_pass_seconds"] = tr, max(sum(g.times) - tr, 0.0)
    end
    return row
end

# D133 item 3: starts with an exceeded diagnostic or a health error, per method, precision and cell, and a text per row above `fail_fraction`.
function _pilot_cells(plan, groups)
    n = Dict{NTuple{3, String}, Dict{Int, Bool}}()     # a start counts once over the integrators, frames, modes and tau it ran with, exceeded if any run did
    for g in groups, (it, r) in zip(g.its, g.recs)
        d = get!(Dict{Int, Bool}, n, (it.method, _label(it.precision), String(chopprefix(it.cell, "pilot:"))))
        d[it.orbit] = get(d, it.orbit, false) || exceeded(r) || !isempty(r.failure)
    end
    rows = [Dict{String, Any}("method" => m, "precision" => p, "cell" => cell, "starts" => length(d), "exceeded" => count(values(d)), "share" => count(values(d)) / length(d))
            for ((m, p, cell), d) in sort!(collect(n); by = first)]
    f = plan.block.raw["health"]["fail_fraction"]
    warn = ["$(r["method"]) $(r["precision"]) $(r["cell"]): diagnostics exceeded or health error in $(r["exceeded"]) of $(r["starts"]) starts, above fail_fraction $f"
            for r in rows if r["share"] > f * (1 + STRICT_SLACK)]
    return rows, warn
end

function _pilot_report(plan, starts, groups, o, dirty)
    cells, warnings = _pilot_cells(plan, groups)
    cost = _pilot_costs(groups)
    extra = Dict(_gkey(first(g.its)) => _pilot_spec_row(plan, g) for g in groups if first(g.its).kind !== nothing)
    bk = Dict(_gkey(first(g.its)) => g.backend for g in groups)
    eff = isempty(groups) ? 1.0 : sum(g.eff for g in groups) / length(groups)
    share = Dict{String, Any}()
    for m in unique(it.method for it in plan.items)
        rs = [r for g in groups if first(g.its).method == m for r in g.recs]
        share[m] = isempty(rs) ? 0.0 : count(exceeded, rs) / length(rs)
    end
    return Dict{String, Any}("not_study_data" => PILOT_NOTE, "starts" => starts, "plan_sha256" => plan.hash,
        "cost" => [merge(Dict{String, Any}("method" => m, "precision" => p, "backend" => String(bk[(m, p, sk)]), "thread_seconds_per_orbit_step" => c[3] / c[1],
                                           "wall_seconds_per_orbit_step" => c[2] / c[1]), isempty(sk) ? Dict{String, Any}() : Dict{String, Any}("system_kind" => sk),
                          get(extra, (m, p, sk), Dict{String, Any}())) for ((m, p, sk), c) in sort!(collect(cost); by = first)],
        "arms" => _pilot_arms(plan, cost, eff, o.threads), "first_departure" => _first_departure(plan, starts),
        "k19" => Dict{String, Any}("threads" => plan.block.raw["k19"]["threads"], "device_record" => _record_dict(o.records[1]),
                                   "prior_record" => _record_dict(o.records[2])),
        "diagnostics_share" => share, "diagnostics_cells" => cells, "diagnostics_warnings" => warnings, "parallel_efficiency" => eff, "threads" => o.threads,
        "dirty_tree" => Dict{String, Any}("override" => dirty !== nothing, "paths" => dirty === nothing ? String[] : dirty.paths))
end

"""
    run_pilot(prereg, panel; out, threads, thread_override, allow_dirty, repo, code_version, capacity, free_bytes, device_record, prior_record, hooks, round_log)

Run the pilot: starts that are not panel orbits, every run type of the plan at `[run.pilot].horizon`. Writes `<out>/pilot-report.json`
and the pilot store `<out>/store`; returns `(report, path, starts)`. Nothing is written to the study store.
`free_bytes` (default: the free memory at the start) bounds the tasks of a group, as in `run_campaign` (D138).
"""
function run_pilot(prereg::AbstractString, panel::AbstractString; out::AbstractString, threads::Integer = Threads.nthreads(),
                   thread_override::Bool = false, allow_dirty::Bool = false, repo = nothing, code_version = nothing, defaults = nothing,
                   capacity = nothing, free_bytes = nothing, device_record = nothing, prior_record = nothing, hooks::RunHooks = RunHooks(),
                   round_log = nothing)
    plan = plan_run(prereg, panel; code_version = code_version, defaults = defaults, round_log = round_log)
    _check_threads(plan, threads, thread_override)
    git, dirty = _check_tree(repo === nothing ? _root() : repo, allow_dirty)
    rec = device_record === nothing ? gpu_record() : device_record
    starts = pilot_starts(plan, prereg)
    items, groups = pilot_items(plan, starts)
    ctx = make_ctx(plan, items; hooks = hooks)
    any(is_md_item, plan.items) && merge!(ctx.specs, pilot_estimators(plan))     # the pilot window of a clv estimator (R43 item 2)
    free = free_bytes === nothing ? Int(Sys.free_memory()) : Int(free_bytes)
    cap = capacity === nothing ? _launch_capacity(plan, free, 0.5) : max(1, Int(capacity))
    o = (threads = Int(threads), free = free, capacity = cap, git = git, dirty = dirty !== nothing, records = (rec, prior_record), lost = Ref(false), table = backend_table(plan; threads = threads, record = rec))
    store = joinpath(out, "store")
    mkpath(store)
    Threads.nthreads() > 1 && LinearAlgebra.BLAS.set_num_threads(1)
    done, ordinal = [], 0
    for (gi, ids) in enumerate(groups)
        g = _pilot_group!(plan, ctx, hooks, store, NamedTuple[items[i] for i in ids], gi, ordinal, o)
        ordinal += g.cells
        push!(done, g)
    end
    report = _pilot_report(plan, starts, done, o, dirty)
    path = _write_json(joinpath(out, "pilot-report.json"), report)
    return (report = report, path = path, starts = report["starts"])
end

# ---------------------------------------------------------------- CPU reference rerun (O12)
# Items of an arm in the order of a hash keyed by (arm, item hash): the sample depends on the plan only, never on threads.
function _sample_items(plan::RunPlan, arm, n)
    ids = [it.id for it in plan.items if arm in it.arms]
    keyed = sort!(ids; by = id -> bytes2hex(sha256(arm * "|" * plan.items[id].hash)))
    return first(keyed, min(n, length(keyed)))
end

function _same_bits(a::OrbitRecord, b::OrbitRecord)
    ok = _same(a.t, b.t) && _same(a.state, b.state) && keys(a.lyap) == keys(b.lyap) && keys(a.diagnostics) == keys(b.diagnostics) && _same_indicators(a.indicators, b.indicators) &&
         (a.winding === nothing ? b.winding === nothing : b.winding !== nothing && _same(a.winding, b.winding))
    return ok && all(m -> _same(a.lyap[m], b.lyap[m]), keys(a.lyap)) && all(m -> _same(a.diagnostics[m], b.diagnostics[m]), keys(a.diagnostics))
end

_max_diff(a::OrbitRecord, b::OrbitRecord) = max(maximum((maximum(abs.(a.lyap[m] .- b.lyap[m])) for m in keys(a.lyap)); init = 0.0), _ind_max_diff(a, b))

# Largest absolute difference of the stored tables of the indicator specs (NaN positions that agree count as 0).
function _ind_max_diff(a::OrbitRecord, b::OrbitRecord)
    d = 0.0
    for id in keys(a.indicators), f in (:series, :final, :scalars)
        x, y = getfield(a.indicators[id], f), getfield(get(b.indicators, id, a.indicators[id]), f)
        x === nothing && continue
        d = max(d, maximum((abs(u - v) for (u, v) in zip(x, y) if !(isnan(u) && isnan(v))); init = 0.0))
    end
    return d
end

"""
    rerun_check(prereg, panel, store; code_version, threads, thread_override, allow_dirty, sample, round_log) -> Vector

Rerun `[run.verify].rerun_sample` items per arm (or `sample`) on the CPU and compare them with the stored chunk files: one
`(item, arm, backend, bitwise, max_abs_diff, gated)` per item; items whose chunk file is missing are left out.
"""
function rerun_check(prereg::AbstractString, panel::AbstractString, store::AbstractString; code_version = nothing, defaults = nothing,
                     threads::Integer = Threads.nthreads(), thread_override::Bool = false, allow_dirty::Bool = false, repo = nothing, sample = nothing,
                     round_log = nothing)
    plan = plan_run(prereg, panel; code_version = code_version, defaults = defaults, round_log = round_log)
    _check_threads(plan, threads, thread_override)
    _check_tree(repo === nothing ? _root() : repo, allow_dirty)
    ctx = make_ctx(plan)
    n = sample === nothing ? plan.block.raw["verify"]["rerun_sample"] : sample
    chunk_of = Dict(i => c.ordinal for c in plan.chunks for i in c.items)
    files = Dict{Int, Any}()
    out = NamedTuple[]
    for arm in plan.block.raw["arm"], id in _sample_items(plan, arm["name"], n)
        ord = chunk_of[id]
        path = chunk_path(store, ord)
        isfile(path) || continue
        ch = get!(() -> read_chunk(path), files, ord)
        it = plan.items[id]
        stored = only(o for o in ch.orbits if o.id == it.orbit)
        again = run_item(it, ctx)
        push!(out, (item = id, arm = arm["name"], backend = ch.attrs["backend"], bitwise = _same_bits(stored, again), max_abs_diff = _max_diff(stored, again),
                    gated = ch.attrs["backend"] != "gpu"))      # no cross-backend tolerance on indicators (R20 item 2): a device item is reported, not gated
    end
    return out
end
