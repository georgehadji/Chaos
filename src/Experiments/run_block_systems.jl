# Run block grammar of the new system kinds (Amendment D125, R34, R35): the tables `[[run.integrator]]` and `[[run.estimator]]`, the arm keys `cells`, `vectors`,
# `frames`, `integrators`, `estimators`, the subset `controls`, the tangent members GALI and OFLI. Block-level validation here (no panel); the checks that need the
# cells of the panel are in `check_systems_plan`. Every key is required, none has a default (D86 rule).

const RB_ARM_NEW_KEYS = ("cells", "vectors", "frames", "integrators", "estimators")
const RB_SYS_METHODS = ("L1", "L3", "L4", "L4b", "L5", "L5b", "L6")
const RB_SYS_QR = ("L3", "L4", "L4b", "L5", "L5b", "L6")
const RB_EST_KINDS = ("cqr", "clv")
const _RB_ID = r"^[a-z][a-z0-9_]*$"
const _RB_CELL = r"^[a-z][a-z0-9_-]*$"   # a cell id of the panel (R29 item 1); frame labels keep _RB_ID
const _RB_CLASS = r"^[A-Za-z][A-Za-z0-9_]*$"   # a setup class id of the panel (R29 item 1)
const _EST_COMMON = ("id", "kind", "budget")
const _EST_KEYS = Dict("cqr" => ("order", "vectors", "form", "penalty_factor", "orthogonality_tol"),
    "clv" => ("vectors", "orthonormalizer", "storage", "block", "window", "pilot_handoffs", "transient_c", "transient_factor", "transient_cap", "gap_exclude",
              "unstable_fraction", "store_angles", "probabilities", "thresholds", "hist_lo", "hist_hi", "hist_bins"))

"True for an arm on the system kinds of Amendment D125: it carries one of the new arm keys or selects the controls."
newkind_arm(a) = a["orbits"] == "controls" || any(k -> haskey(a, k), RB_ARM_NEW_KEYS)

_rb_id(v, path) = (v isa AbstractString && occursin(_RB_ID, v)) ? String(v) :
    _rb_err(path, "must be lowercase letters, digits and underscore, starting with a letter, got $(repr(v))")

# ---------------------------------------------------------------- integrators
function _rb_integrators(v)
    v === nothing && return Dict{String, Any}[]
    (v isa AbstractVector && !isempty(v)) || _rb_err("integrator", "must be a non-empty list of tables")
    out = map(enumerate(v)) do (i, t)
        path = "integrator[$i]"
        t isa AbstractDict || _rb_err(path, "must be a table")
        haskey(t, "id") || _rb_err("$path.id", "missing key")
        id = _rb_id(t["id"], "$path.id")
        c = _check_integrator(t, _rb_err, path)
        return Dict{String, Any}("id" => id, "method" => c.method, "step" => c.step, (c.scheme === nothing ? () : ("scheme" => c.scheme,))...)
    end
    ids = [t["id"] for t in out]
    for (i, id) in enumerate(ids)
        id in ids[1:(i - 1)] && _rb_err("integrator[$i].id", "duplicate integrator id `$id`")
    end
    return out
end

# ---------------------------------------------------------------- estimators
_est_pos(v, path) = _rb_real(v, path; ok = >(0), what = "positive")
_est_exact01(v, path) = (exact_text_ok(v) && (x = exact_rational(v)) !== nothing && 0 < x < 1) ? String(strip(v)) :
    _rb_err(path, "must be an exact rational text inside (0, 1), got $(repr(v))")

function _est_cqr(e, path)
    form = _rb_str(e["form"], "$path.form", ("auto", "f84", "f92"))
    pf = e["penalty_factor"]
    pf == "auto" || (pf = _est_pos(pf, "$path.penalty_factor"))
    return Dict{String, Any}("order" => (e["order"] in (2, 4) && !(e["order"] isa Bool) ? Int(e["order"]) : _rb_err("$path.order", "must be 2 or 4, got $(repr(e["order"]))")),
        "vectors" => _rb_int(e["vectors"], "$path.vectors"), "form" => form, "penalty_factor" => pf, "orthogonality_tol" => _est_pos(e["orthogonality_tol"], "$path.orthogonality_tol"))
end

function _est_clv(e, path)
    st = _rb_str(e["storage"], "$path.storage", ("store", "checkpoint"))
    blk = _rb_int(e["block"], "$path.block"; min = 0)
    (st == "store") == (blk == 0) || _rb_err("$path.block", "must be 0 with storage store and at least 1 with storage checkpoint, got $blk with $st")
    sa = _rb_str(e["store_angles"], "$path.store_angles", ("summary", "series"))
    lo, hi = _rb_real(e["hist_lo"], "$path.hist_lo"), _rb_real(e["hist_hi"], "$path.hist_hi")
    lo < hi || _rb_err("$path.hist_lo", "needs hist_lo < hist_hi, got ($lo, $hi)")
    gx = e["gap_exclude"]
    (gx isa AbstractVector && all(x -> x isa Integer && !(x isa Bool) && x >= 1, gx)) || _rb_err("$path.gap_exclude", "must be a list of integers of at least 1, got $(repr(gx))")
    ps = e["probabilities"]
    (ps isa AbstractVector && !isempty(ps)) || _rb_err("$path.probabilities", "must be a non-empty list of exact rationals inside (0, 1)")
    th = e["thresholds"]
    th isa AbstractVector || _rb_err("$path.thresholds", "must be a list of positive reals")
    uf = _rb_real(e["unstable_fraction"], "$path.unstable_fraction"; ok = x -> 0 < x <= 1, what = "inside (0, 1]")
    return Dict{String, Any}("vectors" => _rb_int(e["vectors"], "$path.vectors"), "orthonormalizer" => _rb_str(e["orthonormalizer"], "$path.orthonormalizer", RB_SYS_QR),
        "storage" => st, "block" => blk, "window" => _rb_int(e["window"], "$path.window"), "pilot_handoffs" => _rb_int(e["pilot_handoffs"], "$path.pilot_handoffs"),
        "transient_c" => _est_pos(e["transient_c"], "$path.transient_c"), "transient_factor" => _rb_int(e["transient_factor"], "$path.transient_factor"),
        "transient_cap" => _rb_int(e["transient_cap"], "$path.transient_cap"), "gap_exclude" => Int[x for x in gx], "unstable_fraction" => uf,
        "store_angles" => sa, "probabilities" => [_est_exact01(p, "$path.probabilities[$i]") for (i, p) in enumerate(ps)],
        "thresholds" => Float64[_est_pos(x, "$path.thresholds[$i]") for (i, x) in enumerate(th)], "hist_lo" => lo, "hist_hi" => hi,
        "hist_bins" => _rb_int(e["hist_bins"], "$path.hist_bins"))
end

# One `[[run.estimator]]` table, the budget unchecked (second pass); `taken` are the ids of the methods, specs and integrators, lowercase.
function _rb_estimator(e, i, taken)
    path = "estimator[$i]"
    e isa AbstractDict || _rb_err(path, "must be a table")
    haskey(e, "id") || _rb_err("$path.id", "missing key")
    id = _rb_id(e["id"], "$path.id")
    lowercase(id) in taken && _rb_err("$path.id", "`$id` is the id of a method, an indicator spec or an integrator")
    haskey(e, "kind") || _rb_err("$path.kind", "missing key")
    kind = _rb_str(e["kind"], "$path.kind", RB_EST_KINDS)
    _rb_keys(e, path, (_EST_COMMON..., _EST_KEYS[kind]...))
    e["budget"] isa AbstractDict || _rb_err("$path.budget", "must be a table")
    return merge(Dict{String, Any}("id" => id, "kind" => kind), kind == "cqr" ? _est_cqr(e, path) : _est_clv(e, path))
end

function _rb_estimators(v, arms, specs, integrators)
    if v === nothing
        any(a -> haskey(a, "estimators"), arms) && _rb_err("estimator", "arms list estimator ids but the block has no [[run.estimator]] table")
        return Dict{String, Any}[]
    end
    (v isa AbstractVector && !isempty(v)) || _rb_err("estimator", "must be a non-empty list of tables")
    taken = Set(vcat(lowercase.(RB_METHODS), [lowercase(s["id"]) for s in specs], [lowercase(t["id"]) for t in integrators]))
    out = [_rb_estimator(e, i, taken) for (i, e) in enumerate(v)]
    ids = [e["id"] for e in out]
    for (i, id) in enumerate(ids)
        id in ids[1:(i - 1)] && _rb_err("estimator[$i].id", "duplicate estimator id `$id`")
    end
    users = Dict(id => Int[] for id in ids)
    for (ai, a) in enumerate(arms), id in get(a, "estimators", String[])
        haskey(users, id) || _rb_err("arm[$ai].estimators", "unknown estimator id `$id`")
        push!(users[id], ai)
    end
    return map(enumerate(out)) do (i, e)
        for ai in users[e["id"]]
            "BigFloat" in arms[ai]["precisions"] && _rb_err("arm[$ai].precisions", "BigFloat is not offered for the estimator `$(e["id"])` (Float64 and Double64 only)")
            e["kind"] == "cqr" && for N in arms[ai]["horizons"]
                N % (e["order"] ÷ 2) == 0 || _rb_err("arm[$ai].horizons", "horizon $N is not a multiple of m = $(e["order"] ÷ 2) of the estimator `$(e["id"])`")
            end
        end
        precs = [p for p in RB_PRECISIONS if any(ai -> p in arms[ai]["precisions"], users[e["id"]])]
        return merge(e, Dict{String, Any}("budget" => _ind_budget(v[i]["budget"], precs, "estimator[$i].budget")))
    end
end

# ---------------------------------------------------------------- arms
# An id listed by an arm is any non-empty text here; an id that no table defines is refused with its own message.
function _rb_ref(x, p)
    (x isa AbstractString && !isempty(x)) || _rb_err(p, "must be an id, got $(repr(x))")
    return String(x)
end

function _rb_arm_new!(out, a, path)
    list(k, f) = haskey(a, k) && (out[k] = _rb_list(a[k], "$path.$k", f))
    list("cells", (x, p) -> (x isa AbstractString && occursin(_RB_CELL, x)) ? String(x) :
        _rb_err(p, "must be a cell id: lowercase letters, digits, underscore and hyphen, starting with a letter, got $(repr(x))"))
    list("integrators", _rb_ref)
    list("estimators", _rb_ref)
    list("frames", (x, p) -> _rb_id(x, p))
    haskey(out, "frames") && !allunique(out["frames"]) && _rb_err("$path.frames", "a frame label may appear once")
    if haskey(a, "vectors")
        v = a["vectors"]
        out["vectors"] = v == "d" ? "d" : v isa AbstractString ? _rb_err("$path.vectors", "must be an integer of at least 2 or the text \"d\", got $(repr(v))") :
                         _rb_int(v, "$path.vectors"; min = 2)
    end
    newkind_arm(out) || return out
    haskey(out, "frames") || _rb_err("$path.frames", "missing key (an arm on the new system kinds lists its frame labels)")
    for m in get(out, "methods", String[])
        m in RB_SYS_METHODS || _rb_err("$path.methods", "method $m is not defined on a cell of the new system kinds (L1, L3, L4, L4b, L5, L5b, L6)")
    end
    any(m -> m in RB_SYS_QR, get(out, "methods", String[])) && !haskey(out, "vectors") && _rb_err("$path.vectors", "missing key (the arm lists a QR method)")
    for k in ("direction", "eps")
        haskey(a, k) && _rb_err("$path.$k", "does not apply to an arm on the new system kinds")
    end
    out["orbits"] == "controls" && haskey(out, "estimators") && _rb_err("$path.estimators", "an arm with orbits controls lists no estimator")
    out["orbits"] == "controls" && haskey(out, "cells") && _rb_err("$path.cells", "an arm with orbits controls lists no cells")
    out["orbits"] == "controls" && haskey(out, "integrators") && _rb_err("$path.integrators", "an arm with orbits controls lists no integrators")
    return out
end

# Integrator ids used by no arm are an error naming the id (R35 item 4).
function _rb_check_integrators(ints, arms)
    for a in arms, id in get(a, "integrators", String[])
        id in (t["id"] for t in ints) || _rb_err("arm[$(findfirst(==(a), arms))].integrators", "unknown integrator id `$id`")
    end
end

# An estimator used by no arm is an error naming it (R35 item 4); an integrator that no arm lists is allowed (the tests define one table for several blocks).
function _check_unused(raw)
    for (i, e) in enumerate(get(raw, "estimator", Dict{String, Any}[]))
        any(a -> e["id"] in get(a, "estimators", String[]), raw["arm"]) || _rb_err("estimator[$i]", "estimator `$(e["id"])` is unused (no arm lists it)")
    end
end

# ---------------------------------------------------------------- tangent members of the new kinds
function _tangent_members(s, path)
    m = _ind_members(s["members"], "$path.members", (IND_TANGENT_MEMBERS..., "OFLI", "GALI"))
    has_g = "GALI" in m
    has_g && length(m) > 1 && _rb_err("$path.members", "GALI is the only member of its spec (one K, one column set), got $(join(m, ", "))")
    haskey(s, "gali_k") && !has_g && _rb_err("$path.gali_k", "is given without the member GALI")
    has_g && !haskey(s, "gali_k") && _rb_err("$path.gali_k", "missing key (the member GALI needs K)")
    out = Dict{String, Any}("members" => m)
    has_g && (out["gali_k"] = _rb_int(s["gali_k"], "$path.gali_k"; min = 2))
    return out
end

# ---------------------------------------------------------------- checks against the cells of the panel
_arm_sel(a, cells) = a["orbits"] == "controls" ? String[] : get(a, "cells", sort!(collect(keys(cells))))

# The integrator and coordinate-mode checks of the arms (R35): an arm lists integrators exactly when it selects a flow cell, and never `wrapped` there, also inherited (F7).
function _check_arm_integrators(raw, cells)
    for (ai, a) in enumerate(raw["arm"])
        newkind_arm(a) || continue
        path = "arm[$ai]"
        flows = [c for c in _arm_sel(a, cells) if cells[c].system == "henon_heiles"]
        isempty(flows) && haskey(a, "integrators") && a["orbits"] != "controls" && _rb_err("$path.integrators", "arm `$(a["name"])` selects no flow cell")
        isempty(flows) || haskey(a, "integrators") || _rb_err("$path.integrators", "missing key: arm `$(a["name"])` selects the flow cell `$(first(flows))`")
        isempty(flows) || "wrapped" in get(a, "coordinate_mode", [raw["primary"]["coordinate_mode"]]) && _rb_err("$path.coordinate_mode", "wrapped (set or inherited from primary.coordinate_mode) is not defined for the flow cell `$(first(flows))` of kind henon_heiles")
    end
end

"An OFLI or GALI member of a tangent spec on an arm of the existing kinds is refused naming the member (D127 item 2); also run by `plan_run` for a block without a new-kind arm."
function check_old_arm_members(rb::RunBlock)
    specs = Dict(s["id"] => s for s in get(rb.raw, "indicator", Dict{String, Any}[]))
    for a in rb.raw["arm"], id in get(a, "indicators", String[])
        newkind_arm(a) && continue
        for m in ("OFLI", "GALI")
            m in get(specs[id], "members", String[]) && _rb_err("indicator `$id`.members", "$m is defined on the new system kinds only (arm `$(a["name"])` is of the existing kinds)")
        end
    end
    return nothing
end

"""
    check_systems_plan(rb, cells)

The checks of the grammar that need the cells of the panel (`cells`: cell id to `(system, d)`; `controls`: `(id, d)` of each control, D130 item 3). `ArgumentError` naming the key path.
"""
function check_systems_plan(rb::RunBlock, cells::AbstractDict, controls::AbstractVector = NamedTuple[])
    raw = rb.raw
    specs = Dict(s["id"] => s for s in get(raw, "indicator", Dict{String, Any}[]))
    ests = Dict(e["id"] => e for e in get(raw, "estimator", Dict{String, Any}[]))
    for (ai, a) in enumerate(raw["arm"])
        newkind_arm(a) || continue
        path = "arm[$ai]"
        sel = _arm_sel(a, cells)
        for c in sel
            haskey(cells, c) || _rb_err("$path.cells", "unknown cell `$c` (the panel has $(join(sort!(collect(keys(cells))), ", ")))")
        end
        sys = [cells[c] for c in sel]
        flows = [c for c in sel if cells[c].system == "henon_heiles"]
        dmin = isempty(sys) ? 4 : minimum(s.d for s in sys)
        v = get(a, "vectors", "d")
        if a["orbits"] == "controls"      # D130 item 3: controls are not cells, d is the dimension of each control
            for c in controls
                v == "d" || v <= c.d || _rb_err("$path.vectors", "$v exceeds d = $(c.d) of the control (orbit $(c.id))")
            end
        else
            v == "d" || v <= dmin || _rb_err("$path.vectors", "$v exceeds d = $dmin of a selected cell")
        end
        for id in get(a, "estimators", String[])
            e = ests[id]
            e["kind"] == "cqr" && any(!=(1), get(a, "tau", [raw["primary"]["tau"]])) && _rb_err("$path.tau", "estimator `$id` of kind cqr runs with tau = 1 only (E59)")
            for c in sel
                s = cells[c]
                e["kind"] == "cqr" && s.system != "henon_heiles" && _rb_err("$path.estimators", "estimator `$id` of kind cqr is defined on a flow cell only, not on `$c`")
                e["vectors"] <= s.d || _rb_err("estimator `$id`.vectors", "$(e["vectors"]) exceeds d = $(s.d) of the cell `$c`")
                (e["kind"] == "clv" && e["vectors"] != s.d) && _rb_err("estimator `$id`.vectors", "clv needs vectors = d = $(s.d) of the cell `$c`")
                (e["kind"] == "cqr" && e["form"] == "f84" && e["vectors"] != s.d) && _rb_err("estimator `$id`.form", "f84 needs vectors = d = $(s.d) of the cell `$c`")
                e["kind"] == "clv" && any(g -> g >= s.d, e["gap_exclude"]) && _rb_err("estimator `$id`.gap_exclude", "an entry is outside 1 to d - 1 = $(s.d - 1) of the cell `$c`")
            end
        end
        for id in get(a, "indicators", String[])
            s = specs[id]
            s["kind"] == "tangent" || _rb_err("$path.indicators", "the spec `$id` of kind $(s["kind"]) is not defined on a cell of the new system kinds")
            "OFLI" in get(s, "members", ()) && isempty(flows) && _rb_err("indicator `$id`.members", "OFLI is defined on a flow cell only (arm `$(a["name"])` selects no flow cell)")
            "OFLI" in get(s, "members", ()) && length(flows) != length(sel) && _rb_err("indicator `$id`.members", "OFLI is defined on a flow cell only, the arm selects a map cell")
            if haskey(s, "gali_k")
                if a["orbits"] == "controls"      # D131 item 3: d of each control, as `vectors`
                    for c in controls
                        s["gali_k"] > c.d && _rb_err("indicator `$id`.gali_k", "$(s["gali_k"]) exceeds d = $(c.d) of the control (orbit $(c.id))")
                    end
                else
                    s["gali_k"] > dmin && _rb_err("indicator `$id`.gali_k", "$(s["gali_k"]) exceeds d = $dmin of a selected cell")
                end
            end
        end
    end
    check_old_arm_members(rb)
    _check_unused(raw)       # after the indicator checks of the arms, before the integrator checks: a block with several defects names them in this order
    _check_arm_integrators(raw, cells)
    return nothing
end
