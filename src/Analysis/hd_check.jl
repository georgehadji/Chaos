# Study p3-higher-dimensions-2 (Amendment D136): the run block as item specs and the input checks of E88 and E89. Every failure names its cause; nothing is written.

const HD_ROLES = ("est1", "est2", "ind2", "ind4", "cqr", "hint", "hcqr", "clv", "controls")

function _hd_role(arm)
    i = findfirst(r -> startswith(arm, r), HD_ROLES)
    i === nothing && _fail("arm $arm of the run block is not an arm of study $HD_SLUG")
    return Symbol(HD_ROLES[i])
end

_hd_step(integrator::AbstractString) = isempty(integrator) ? 1.0 : (s = split(last(split(integrator, ',')), '/'); parse(Int, s[1]) / parse(Int, s[2]))

# One spec per arm, name, frame, integrator and horizon: what the store must hold for each orbit of the arm (E89, E90).
function _hd_specs(raw)
    text = Dict(t["id"] => join((t["method"], get(t, "scheme", ""), t["step"]), ",") for t in get(raw, "integrator", []))
    out = NamedTuple[]
    for a in raw["arm"]
        names = vcat(get(a, "methods", String[]), get(a, "indicators", String[]), get(a, "estimators", String[]))
        integ = haskey(a, "integrators") ? [text[i] for i in a["integrators"]] : [""]
        cells = a["orbits"] == "controls" ? nothing : String.(a["cells"])
        for name in names, frame in a["frames"], g in integ, n in a["horizons"]
            push!(out, (arm = String(a["name"]), role = _hd_role(a["name"]), key = (name = String(name), frame = String(frame), integrator = g, horizon = Int(n)), cells = cells))
        end
    end
    return out
end

# E88: the horizons of the parameter table against the run block of the preregistration (its hash is the one recorded in the manifest).
function _hd_check_horizons(raw, p)
    for a in raw["arm"]
        role = _hd_role(a["name"])
        for (k, roles) in ((:N_1, (:est1, :est2, :controls)), (:N_c, (:ind2, :ind4)))
            role in roles && any(!=(getfield(p, k)), a["horizons"]) && _fail("parameter $k = $(getfield(p, k)) differs from the horizons $(a["horizons"]) of arm $(a["name"]) of the run block")
        end
    end
end

# The panel file: orbits by id, the cells that the run block runs, the exact exponents of the controls.
function _hd_panel(panel, raw)
    d = TOML.parsefile(panel)
    cells = String[]
    foreach(a -> a["orbits"] == "controls" || union!(cells, a["cells"]), raw["arm"])
    orbits = Dict(Int(o["id"]) => o for o in d["orbit"])
    ids = sort!([i for (i, o) in orbits if !o["control"] && o["cell"] in cells])
    controls = sort!([i for (i, o) in orbits if o["control"]])
    return (orbits = orbits, ids = ids, controls = controls, cells = sort!(cells), manifest = d["manifest"])
end

# The listed chunk files and the store agree (E89), before any item is read.
function _hd_check_store(man, store)
    isdir(store) || _fail("store $store does not exist")
    listed = Set(_chunk_name(e["ordinal"]) for e in man["chunks"])
    for f in readdir(store)
        occursin(r"^chunk-\d{5}\.h5$", f) && !(f in listed) && _fail("store file $f is not in the manifest")
    end
    for e in man["chunks"]
        path = chunk_path(store, e["ordinal"])
        f = basename(path)
        isfile(path) || _fail("chunk file $f of arm $(join(e["arms"], ", ")) is listed in the manifest but missing from the store")
        a = Experiments.read_chunk_attrs(path)
        get(a, "chunk_hash", nothing) == e["hash"] || _fail("chunk hash of $f differs from the hash in the manifest")
        get(a, "status", nothing) == e["status"] || _fail("chunk $f has status \"$(get(a, "status", "absent"))\" in the file and \"$(e["status"])\" in the manifest")
    end
end

# An orbit whose frame broke down in an exempt (`clv`) chunk: the runner flags it, keeps the chunk `ok` and stores no finite values.
_hd_broken(it) = "breakdown_tau" in get(it.attrs, "flags", String[])

# E89: the orbit of an item is the orbit of the panel (cell, system, start), and a chunk with status ok holds finite values outside the indicator columns, a flagged breakdown apart.
function _hd_check_item(it, panel, file)
    id = it.key.orbit
    o = get(panel.orbits, id, nothing)
    o === nothing && _fail("orbit $id of $file is not in the panel")
    it.key.cell == o["cell"] || _fail("orbit $id of $file: cell $(it.key.cell) differs from the panel cell $(o["cell"])")
    a = it.attrs
    (a["system"] == o["system"] && a["params"] == o["param"]) || _fail("orbit $id of $file: the system text differs from the panel")
    parse.(Float64, split(a["ic"], ',')) == Float64.(o["start"]) || _fail("orbit $id of $file: the start differs from the panel")
    (it.chunk["status"] == "ok" && !_hd_broken(it)) || return
    fin(x) = x === nothing || all(v -> !(v isa AbstractFloat) || isfinite(v), x)
    ok = fin(it.lyap) && fin(it.state) && all(fin, values(it.diagnostics)) && (get(it.chunk, "kind", "") == "tangent" || (fin(it.series) && all(fin, values(it.tables))))
    ok || _fail("orbit $id of $file ($(it.key.name)): a recorded value is not finite")
end

_hd_fkey(name, frame, integrator, horizon, cell) = (name, frame, integrator, Int(horizon), cell)

# E89: every item of every arm is present, or its chunk (cell and design class) failed twice.
function _hd_check_missing(specs, seen, failed, panel)
    for s in specs, id in (s.cells === nothing ? panel.controls : panel.ids)
        o = panel.orbits[id]
        s.cells === nothing || o["cell"] in s.cells || continue
        k = s.key
        (cell = o["cell"], orbit = id, name = k.name, frame = k.frame, integrator = k.integrator, precision = "Float64", horizon = k.horizon) in seen && continue
        cell = s.cells === nothing ? o["cell"] : string(o["cell"], ":", o["class"])
        _hd_fkey(k.name, k.frame, k.integrator, k.horizon, cell) in failed && continue
        _fail("item missing and not listed as failed: orbit $id, arm $(s.arm), $(k.name), integrator $(isempty(k.integrator) ? "-" : k.integrator), horizon $(k.horizon)")
    end
end
