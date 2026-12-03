# Pilot on the new system kinds (Amendment D125, R43 item 2): starts from the sampler of each cell on the pilot stream `chaoslab-pilot-md-1|<label>|<cell id>`,
# none within 1e-6 (maximum norm, minimum image on maps) of a panel start; the items are the run types of the plan, per cell, at the pilot horizon.

const PILOT_MD_SEED = 0   # the stream text carries the seed label; the numeric seed is not read

"Cells of the scheme systems named by the plan items, in order of appearance, read from the preregistration (energy, window, parameter text)."
function _md_pilot_cells(plan::RunPlan, prereg)
    prereg === nothing && throw(ArgumentError("pilot: a systems plan reads its cells from the preregistration, pass the preregistration path"))
    used = Set(first(split(it.cell, ":")) for it in plan.items)
    return [c for c in read_prereg(prereg).inputs.cells if c.id in used]
end

_md_far(x, panel, wrapped) = all(s -> maximum(j -> wrapped ? torus_delta(x[j] - s[j]) : abs(x[j] - s[j]), eachindex(x)) > PILOT_MIN_DISTANCE, panel)

# The first `per` points of the pilot stream of a cell that are not panel starts, drawing more of the stream until there are enough.
function _md_pilot_cell_starts(c, stream, per, panel)
    flow = c.kind == "henon_heiles"
    m = per
    while true
        pts = flow ? systems_flow_starts(PILOT_MD_SEED, c.id, c.energy, c.window, m; stream = stream)[1] : systems_points(PILOT_MD_SEED, c.id, c.d, m; stream = stream)
        got = [x for x in pts if _md_far(x, panel, !flow)]
        length(got) >= per && return first(got, per)
        m > PILOT_MAX_DRAWS * per && throw(ArgumentError("pilot: no start away from the panel starts of cell `$(c.id)` after $m draws"))
        m *= 2
    end
end

"Pilot starts of the cells of a systems panel: `orbits_per_k` per cell (reading U11)."
function md_pilot_starts(plan::RunPlan, prereg)
    p = plan.block.raw["pilot"]
    out = Dict{String, Any}[]
    for c in _md_pilot_cells(plan, prereg)
        panel = [Float64.(o["start"]) for o in plan.panel.orbits if get(o, "cell", "") == c.id]
        for x in _md_pilot_cell_starts(c, "chaoslab-pilot-md-1|$(p["seed_label"])|$(c.id)", p["orbits_per_k"], panel)
            push!(out, Dict{String, Any}("cell" => c.id, "system" => c.kind, "param" => c.param_text, "start" => string.(x), "k_index" => 0))
        end
    end
    return out
end

# Item keys of one run type: cqr targets are multiples of `order / 2`, so the horizon is rounded up to one.
function _md_pilot_horizon(ests, rep, h)
    e = get(ests, rep.method, nothing)
    e !== nothing && e["kind"] == "cqr" || return h
    q = e["order"] ÷ 2
    return q * cld(h, q)
end

"The estimators of a systems plan as the pilot runs them: a clv estimator at the window `[run.pilot].clv_window` (R43 item 2, D125 F6), the others as planned."
function pilot_estimators(plan::RunPlan)
    p = plan.block.raw["pilot"]
    ests = Dict{String, Any}(e["id"] => e for e in get(plan.block.raw, "estimator", Dict{String, Any}[]))
    for (id, e) in ests
        e["kind"] == "clv" || continue
        haskey(p, "clv_window") || throw(ArgumentError("run block `pilot.clv_window`: missing key (the plan holds the clv estimator `$id`)"))
        ests[id] = merge(e, Dict{String, Any}("window" => p["clv_window"]))
    end
    return ests
end

"Pilot items of a systems plan: every run type of the plan on every start of its cell, at the pilot horizon (a clv estimator: the window `[run.pilot].clv_window`)."
function md_pilot_items(plan::RunPlan, starts)
    rb, df = plan.block, plan.defaults
    p = rb.raw["pilot"]
    specs = Dict{String, Any}(s["id"] => s for s in get(rb.raw, "indicator", Dict{String, Any}[]))
    ests = pilot_estimators(plan)
    ctx0 = (grids = Dict{Tuple{Int, Int}, NamedTuple}(), grid = rb.raw["grid"], bits = df["bigfloat_bits"], cv = plan.code_version)
    nid = maximum(it.orbit for it in plan.items)
    cell_of(it) = String(first(split(it.cell, ":")))
    reps = Dict{Tuple, NamedTuple}()
    for it in plan.items
        it.cell == "controls" || get!(reps, (cell_of(it), it.method, _label(it.precision), it.tau, it.coordinate_mode, it.frame, it.integrator), it)
    end
    items, groups = NamedTuple[], Vector{Int}[]
    for key in sort!(collect(keys(reps)); by = string)
        rep, ids = reps[key], Int[]
        N = _md_pilot_horizon(ests, rep, p["horizon"])
        for (j, st) in enumerate(starts)
            st["cell"] == key[1] || continue
            id = nid + j
            b = (id = id, system = st["system"], param = st["param"], start = join(st["start"], ","), run_seed = string(df["seed"]),
                 orbit_seed = string(orbit_seed(df["seed"], id)), design_class = "pilot", setup_class = "pilot", cell = "pilot:" * st["cell"],
                 exponent = nothing, control_exact = false)
            k = (id, rep.method, _label(rep.precision), N, rep.tau, rep.vectors, rep.frame, isempty(rep.integrator) ? nothing : rep.integrator, rep.coordinate_mode)
            push!(items, _make_md_item(length(items) + 1, b, k, ctx0, specs, ests))
            push!(ids, length(items))
        end
        isempty(ids) || push!(groups, ids)
    end
    return items, groups
end
