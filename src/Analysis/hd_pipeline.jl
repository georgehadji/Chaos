# Study p3-higher-dimensions-2 (Amendment D136): the Algorithm of the amendment in the order of its steps. Nothing is written before every check has passed.

const HD_THRESHOLDS = [0.01, 0.001]                  # E100: the shares of H4 come from these stored counts

_hd_sha(f) = bytes2hex(sha256(read(f)))

function _hd_input_files(prereg, manifest, panel, params, store)
    chunks = isdir(store) ? filter(f -> occursin(r"chunk-\d{5}\.h5$", f), readdir(store; join = true)) : String[]
    return Dict(f => _hd_sha(f) for f in vcat(filter(isfile, [prereg, manifest, panel, params]), chunks))
end

# E89: every input file as it was before the first read.
_hd_recheck(hashes) = foreach(((f, h),) -> (isfile(f) && _hd_sha(f) == h) || _fail("input file $f changed during the run"), hashes)

function _hd_clv_range(raw)
    es = [e for e in get(raw, "estimator", []) if e["kind"] == "clv"]
    all(e -> e["thresholds"] == HD_THRESHOLDS && e["hist_lo"] == es[1]["hist_lo"] && e["hist_hi"] == es[1]["hist_hi"], es) ||
        _fail("the clv estimators of the run block do not share the thresholds $HD_THRESHOLDS and one histogram range")
    return isempty(es) ? (0.0, 1.0) : (Float64(es[1]["hist_lo"]), Float64(es[1]["hist_hi"]))
end

# Gate (E100): the largest error of every control and method; `nothing` if the value is missing.
function _hd_controls(panel, data, raw)
    methods = unique(String(m) for a in raw["arm"] if a["orbits"] == "controls" for m in a["methods"])
    out = NamedTuple[]
    for id in panel.controls, m in methods
        o = panel.orbits[id]
        lam = get(get(data, id, Dict{Any, Any}()), (:ctrl, m), nothing)
        exact = [x isa AbstractString ? parse(Float64, x) : Float64(x) for x in o["exact_exponents"]]
        push!(out, (id = id, kind = String(o["control_kind"]), method = m, error = lam === nothing ? nothing : maximum(abs(lam[i] - exact[i]) for i in eachindex(lam))))
    end
    return out
end

# An output folder never holds the files of two outcomes (tables and results of one run, defect file of another).
function _hd_no_stale(out, names, what)
    old = [n for n in names if ispath(joinpath(out, "$HD_SLUG-$n"))]
    isempty(old) || _fail("$what, and $out holds $(join(old, ", ")) of an earlier analysis: give another output folder")
end

function _hd_defect(out, defects, bound)
    _hd_no_stale(out, ("tables.md", "results.json"), "a control is above the bound $bound")
    mkpath(out)
    path = joinpath(out, "$HD_SLUG-defect.md")
    lines = vcat(["# Control defect of study $HD_SLUG", "", "No table and no decision: a control is above the bound $bound (E100).", ""],
                 ["- orbit $(d.id) ($(d.kind)), method $(d.method): $(d.error === nothing ? "no value" : "error $(d.error)")" for d in defects])
    write(path, string(join(lines, "\n"), "\n"))
    return path
end

# Steps 1 and 2 of the Algorithm: parameters and every input check, then the reduced store.
function _hd_inputs(prereg, manifest, panel, params, store)
    hashes = _hd_input_files(prereg, manifest, panel, params, store)
    p = hd_read_params(params; prereg = prereg)
    isfile(manifest) || _fail("manifest $manifest does not exist")
    man = read_json(manifest)
    _check_study(manifest, HD_SLUG)
    _p3t_check_status(man)
    ph = try
        _check_prereg(prereg, man)
    catch e
        e isa ArgumentError ? _fail("header hash of the preregistration: " * e.msg) : rethrow()      # E89 names the cause
    end
    pnl = _check_panel(panel, man)
    raw = read_run_block(prereg).raw
    _hd_check_horizons(raw, p)
    _hd_check_store(man, store)
    pan = _hd_panel(panel, raw)
    specs = _hd_specs(raw)
    roles = Dict{Any, Set{Symbol}}()
    foreach(s -> push!(get!(Set{Symbol}, roles, (s.key.name, s.key.frame, s.key.integrator, s.key.horizon)), s.role), specs)
    acc = _hd_read_store(man, store, (p = p, panel = pan, roles = roles, prereg_hash = ph, panel_hash = pnl))
    _hd_check_missing(specs, acc.seen, acc.failed, pan)
    sha = git_state(pkgdir(parentmodule(@__MODULE__))::String).sha
    header = (prereg = ph, panel = pnl, manifest = hashes[manifest], params = hashes[params], plan = man["plan_sha256"], chunks = length(man["chunks"]),
              items = acc.n_items[], module_version = string(package_version()), git_sha = sha)
    est2 = Set((s.key.name, s.key.frame, s.key.integrator, s.key.horizon) for s in specs if s.role === :est2)
    return (p = p, man = man, raw = raw, panel = pan, acc = acc, hashes = hashes, header = header, est2_keys = est2, range = _hd_clv_range(raw))
end

# Steps 3 and 4: labels before any indicator value is used, then H1, H2, H3, H2c, RP4.
function _hd_compute(c, controls, store)
    p = c.p
    orbits = _hd_orbits(c.panel, c.acc.data, p)
    S = NamedTuple[]
    h1 = hd_h1!(S, orbits, p)
    h2 = _hd_verdict_of(vcat(hd_h2a!(S, orbits, p), [hd_h2b!(S, orbits, p)]))
    h3 = hd_h3!(S, orbits, p)
    h2c = hd_h2c!(S, orbits, p)
    return (p = p, man = c.man, orbits = orbits, S = S, h1 = h1, h2 = h2, h3 = h3, h2c = h2c, rp4 = hd_rp4(orbits, p), panel = c.panel, controls = controls,
            bound = c.raw["health"]["control_bound"], k19 = c.raw["k19"]["threads"], failed_chunks = c.acc.failed_chunks, header = c.header, store = store,
            est2_files = c.acc.est2_files, est2_keys = c.est2_keys, hist_range = c.range)
end

"""
    analyze_hd(; prereg, manifest, panel, params, store, out) -> (status, tables, results, labels)

Analysis of study `$HD_SLUG` (Amendment D136). `status` is `:ok`, or `:gate_failed` when a control is above the bound: then only a defect file is written.
"""
function analyze_hd(; prereg, manifest, panel, params, store, out)
    _check_out(out)
    c = _hd_inputs(prereg, manifest, panel, params, store)
    controls = _hd_controls(c.panel, c.acc.data, c.raw)
    bound = c.raw["health"]["control_bound"]
    defects = [d for d in controls if d.error === nothing || !(d.error <= bound)]
    if !isempty(defects)
        _hd_recheck(c.hashes)
        return (status = :gate_failed, tables = _hd_defect(out, defects, bound), results = nothing, labels = Dict{Int, Any}())
    end
    _hd_no_stale(out, ("defect.md",), "the control gate passed")
    R = _hd_compute(c, controls, store)
    text, json = hd_tables_text(R), hd_results_json(R)
    _hd_recheck(c.hashes)
    mkpath(out)
    tables, results = joinpath(out, "$HD_SLUG-tables.md"), joinpath(out, "$HD_SLUG-results.json")
    write(tables, text)
    write(results, json)
    return (status = :ok, tables = tables, results = results, labels = Dict(o.id => o.label for o in R.orbits if o.label !== nothing))
end
