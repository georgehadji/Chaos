# Plan items on the new system kinds (Amendment D125, R35, E55): panel bases with a start of d components, the products of an arm over frames and integrators,
# the item text of E55. Nothing here is reached by a plan without `start` in the panel (I40).

const _MD_FIELDS = (:orbit, :system, :param, :start, :run_seed, :orbit_seed, :method, :precision, :horizon, :tau, :direction, :frame, :integrator,
                    :coordinate_mode, :vectors, :grid_sha256, :code_version, :hash_version, :kind, :spec)

is_md_base(b) = hasproperty(b, :start)

"LF text of the hashed fields of an item on a new system kind (E55); the integrator line for a flow only, the kind and spec lines for a spec or estimator."
function md_item_text(it)
    io = IOBuffer()
    for f in _MD_FIELDS
        v = getproperty(it, f)
        (f in (:integrator, :kind, :spec) && (v === nothing || v == "")) && continue
        print(io, f, "=", v, "\n")
    end
    return String(take!(io))
end

"The panel base of an orbit of a systems panel (R32): the start as the d decimal texts, the cell as `<cell>:<class>` or `controls`."
function _md_base(o)
    ctrl = o["control"]
    cid = ctrl ? "control" : String(o["class"])
    ex = ctrl ? Float64.(o["exact_exponents"]) : nothing
    return (id = Int(o["id"]), system = String(o["system"]), param = String(o["param"]), start = join(String.(o["start_dec"]), ","), run_seed = String(o["run_seed"]),
            orbit_seed = String(o["orbit_seed"]), design_class = cid, setup_class = cid, cell = ctrl ? "controls" : "$(o["cell"]):$cid",
            cellid = ctrl ? "controls" : String(o["cell"]), exponent = ctrl ? maximum(ex) : nothing, exact_exponents = ex, in_SD = false, in_SL = false, k_index = 0,
            control_exact = ctrl, round = 0, in_D = Bool(get(o, "in_D", false)), d = length(o["start"]))
end

"Cell id to `(system, d)` of the cells of a systems panel (the controls are not cells)."
function systems_cells(bases)
    out = Dict{String, NamedTuple{(:system, :d), Tuple{String, Int}}}()
    for b in bases
        is_md_base(b) && b.cellid != "controls" && (out[b.cellid] = (system = b.system, d = b.d))
    end
    return out
end

_integ_row_text(r) = join((r["method"], get(r, "scheme", ""), r["step"]), ",")

# (orbit id, method or spec or estimator id, precision, N, tau, vectors, frame, integrator text, mode) of one arm and one precision, in the order of R35 item 1.
function _md_products(arm, prec, prim, subset, byid, specs, ests, rows)
    out = Tuple[]
    integs(b) = b.system == "henon_heiles" ? [_integ_row_text(rows[i]) for i in arm["integrators"]] : Union{Nothing, String}[nothing]
    vecs(id, b) = haskey(ests, id) ? ests[id]["vectors"] : haskey(specs, id) ? get(specs[id], "gali_k", 2) :
                  id == "L1" ? 1 : (arm["vectors"] == "d" ? b.d : arm["vectors"])
    for N in arm["horizons"], mode in _arm_dim(arm, "coordinate_mode", prim), tau in _arm_dim(arm, "tau", prim), fr in arm["frames"]
        for id in vcat(get(arm, "methods", String[]), get(arm, "indicators", String[]), get(arm, "estimators", String[])), o in subset, ig in integs(byid[o])
            push!(out, (o, id, prec, N, tau, vecs(id, byid[o]), fr, ig, mode))
        end
    end
    return out
end

function _make_md_item(id, b, key, ctx, specs, ests)
    o, m, prec, N, tau, vec, fr, ig, mode = key
    g = get!(ctx.grids, (N, tau)) do
        gr = record_grid(N, tau; points_per_decade = ctx.grid["points_per_decade"], first_steps = ctx.grid["first_steps"], extra_fractions = ctx.grid["extra_fractions"])
        (grid = gr, hash = grid_hash(gr))
    end
    sp = get(specs, m, get(ests, m, nothing))
    base = (orbit = b.id, system = b.system, param = b.param, start = b.start, run_seed = b.run_seed, orbit_seed = b.orbit_seed, method = m,
            precision = prec == "BigFloat" ? "BigFloat($(ctx.bits))" : prec, horizon = N, tau = tau, direction = "seeded", frame = fr, integrator = ig === nothing ? "" : ig,
            coordinate_mode = mode, vectors = vec, grid_sha256 = g.hash, code_version = ctx.cv, hash_version = HASH_VERSION,
            kind = sp === nothing ? nothing : sp["kind"], spec = sp === nothing ? nothing : spec_hash(sp), eps = nothing)
    return (; id = id, base..., hash = bytes2hex(sha256(md_item_text(base))), arms = String[], design_class = b.design_class, setup_class = b.setup_class,
            cell = b.cell, exponent = b.exponent, control_exact = b.control_exact, in_SD = false, in_SL = false)
end

"The checks of a systems panel against the block that need no cell: every arm is on the new kinds, every setup class has a step count (reading U2)."
function check_systems_panel(rb::RunBlock, bases)
    for (ai, a) in enumerate(rb.raw["arm"])
        newkind_arm(a) || throw(ArgumentError("run block `arm[$ai]`: arm `$(a["name"])` has no `frames`, `cells` or `orbits = \"controls\"`, which a panel of the scheme systems needs"))
    end
    steps = rb.raw["health"]["setup_check_steps"]
    for c in sort!(unique(b.setup_class for b in bases))
        haskey(steps, c) || throw(ArgumentError("run block `health.setup_check_steps.$c`: missing key for the class `$c` of the panel"))
    end
    return nothing
end

"The D126 constants, appended to the status text of a chunk on a new system kind."
_md_status(df) = "pairing_const=$(df["pairing_const"])\ncontrol_const=$(df["control_const"])\n"

# Key of the Float64 reference item of the setup check: the integrator is part of it for a flow (the states depend on it, not on the frame or the horizon).
_ref_key(it) = is_md_item(it) ? (it.orbit, it.method, it.tau, it.direction, it.coordinate_mode, it.integrator) : (it.orbit, it.method, it.tau, it.direction, it.coordinate_mode)

# Float64 states after the steps `ns` (sorted) by direct iteration of the map, for the setup check on d coordinates plus the windings.
function _md_f64_states(item, ns)
    sys, x, _, _, _ = _md_setup(Float64, item)
    out, n = Vector{Vector{Float64}}(), 0
    for target in ns
        while n < target
            x = forward(sys, x)
            n += 1
        end
        push!(out, Float64.(collect(x)))
    end
    return out
end

_md_coord_diff(wrapped, a, b) = maximum(j -> wrapped ? torus_delta(a[j] - b[j]) : abs(a[j] - b[j]), eachindex(a))
