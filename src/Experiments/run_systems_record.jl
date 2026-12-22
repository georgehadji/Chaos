# Recording of one work item on the new system kinds (Amendment D125, R36, E57, E58): the exponent methods on Y3, the chain and the Henon-Heiles one-step map,
# with the state of d coordinates, the exponents per unit of the item (step for maps, time for flows) and the diagnostics generalised to d. The d = 2 recording of
# run_record.jl is untouched (I40); the state dimension `d` and the number of columns `k` are type parameters chosen at one function barrier.

# eps_sum and eps_pair of a spectrum in a plain vector (E57); the static-vector methods of the Diagnostics layer are unchanged.
Diagnostics.eps_sum(lambda::AbstractVector) = abs(sum(lambda))
Diagnostics.eps_pair(lambda::AbstractVector) = maximum(i -> abs(lambda[i] + lambda[length(lambda) + 1 - i]), 1:(length(lambda) ÷ 2))

"""
    diagnostic_thresholds(d, T; G_max, tau, M_max, n, h, pair_const, df = nothing, k = d) -> NamedTuple

The thresholds in force of the diagnostics of an item with k = d on a system of state dimension `d` (E58, D126): `det`, `symp`, `orth`, `sum` (`d sum_threshold / h`, D127a; d = 2: the base rule)
(`orth` for the `k` columns of the frame, D133) and `pair` (`pair_const / (n tau h) + sum`, `n` the first recorded grid step in handoffs). The multipliers come from `df` (the defaults file when `nothing`).
"""
function diagnostic_thresholds(d::Integer, ::Type{T}; G_max, tau, M_max, n, h, pair_const, df = nothing, alg = HouseholderQR(), k::Integer = d) where {T}
    df === nothing && (df = _read_defaults(nothing))
    M = fill(T(M_max), d, d)
    base = sum_threshold(df["pairing_residual_tol"], T, G_max, tau, M_max)
    sum_thr = d == 2 ? base : d * base / h                      # D127a: the rounding term per unit time (h = 1 for a map); d = 2 keeps the base rule (D126c)
    return (det = Float64(det_threshold(df["det_residual_tol"], T, M)), symp = Float64(symp_threshold(df["det_residual_tol"], T, M)),
            orth = Float64(orthogonality_threshold(alg, df["orthogonality_tol"], T, k, G_max + 1 / G_max, _gw_power(alg, k))), sum = Float64(sum_thr),
            pair = Float64(d == 2 ? base : pair_const / (n * tau * h) + sum_thr))
end

"First step (1-based) at which a series is above its threshold or not finite, else 0 (the running maxima of D53 R2 flag at the first exceedance)."
function diagnostics_flag(name::Symbol, values::AbstractVector, threshold::Real)
    i = findfirst(v -> !(v <= threshold), values)
    return i === nothing ? 0 : i
end

# Momentum columns of the system kinds (E44): the second half of the state, none for a flow.
_momentum_columns(kind::AbstractString, d::Integer) = kind == "froeschle" ? (3:4) : kind in ("chain", "linear") ? ((d ÷ 2 + 1):d) : (1:0)

"Whether a momentum component of the lifted states (rows) is beyond the bound or not finite; a position never counts and a flow has no drift rule (R5 item 2, E58)."
function drift_flag(kind::AbstractString, states::AbstractMatrix, bound::Real)
    cols = _momentum_columns(kind, size(states, 2))
    return any(i -> any(j -> !(abs(states[i, j]) <= bound), cols), axes(states, 1))
end

"The OFLI frame check (D67): a column of the frame parallel to the vector field at the start is refused."
function check_ofli_frame(flow, start, frame)
    f = vector_field(flow, SVector{length(start), Float64}(start...))
    for j in axes(frame, 2)
        w = SVector{length(start), Float64}(frame[:, j])
        s = safe_norm(w - dot(f, w) / dot(f, f) * f) / safe_norm(w)   # the sine against the field, as the library's OFLI check_frame for k = 1
        s > 8 * effective_eps(Float64) ||
            throw(ArgumentError("OFLI: column $j of the frame is parallel to the vector field at the start (D67)"))
    end
    return nothing
end

# ---------------------------------------------------------------- buffers
mutable struct MdBuf
    grid::Vector{Int}
    t::Vector{Int64}
    state::Matrix{Float64}
    winding::Matrix{Int64}
    lyap::Matrix{Float64}
    det::Vector{Float64}
    symp::Vector{Float64}
    orth::Vector{Float64}
    sumd::Vector{Float64}
    pair::Vector{Float64}
    energy::Vector{Float64}
    gmax::Float64
    mmax::Float64
    e0::Float64
    failrow::Int
    msg::String
end

function _new_md_buf(grid, d, k, wrapped::Bool, flow::Bool)
    n = length(grid)
    return MdBuf(grid, zeros(Int64, n), zeros(n, d), zeros(Int64, wrapped ? n : 0, d), zeros(n, k), zeros(n), zeros(n), zeros(n), zeros(n), zeros(n),
                 zeros(flow ? n : 0), 1.0, 1.0, 0.0, 0, "")
end

_series(b::MdBuf, name) = name == "det" ? b.det : name == "symp" ? b.symp : name == "orth" ? b.orth : name == "sum" ? b.sumd : b.pair

md_diagnostic_names(method::AbstractString, d::Int, k::Int, flow::Bool) =
    vcat(method == "L1" ? ["det", "symp"] : k == d ? ["det", "symp", "orth", "sum", "pair"] : ["det", "symp", "orth"], flow ? ["energy"] : String[])

# The rows of the winding counts: the last d components of a wrapped state.
_md_wind!(b::MdBuf, i, x, ::Val{d}) where {d} = (b.winding[i, :] .= ntuple(j -> Int64(x[d + j]), Val(d)); nothing)

function _md_store!(b::MdBuf, i::Int, x, est, mon, scale, ::Val{d}, wrapped::Bool, flow::Bool) where {d}
    b.t[i] = b.grid[i]
    for j in 1:d
        b.state[i, j] = Float64(x[j])
    end
    wrapped && _md_wind!(b, i, x, Val(d))
    # E57 (D129 item 1): G(n) / (n h) in one division in the element type, the compensated total of the reducer, h = the exact step rounded once to T
    lam = (est.sum .+ est.comp) ./ (est.n * scale)
    k = size(b.lyap, 2)
    for j in 1:k
        b.lyap[i, j] = Float64(lam[j])
    end
    b.det[i], b.symp[i] = Float64(mon.det_max), Float64(mon.symp_max)
    b.orth[i] = _orth(est)
    if k == d
        s, p = _eps_pair_sum(lam)
        b.sumd[i] = i > 1 ? max(b.sumd[i - 1], s) : s
        b.pair[i] = i > 1 ? max(b.pair[i - 1], p) : p
    end
    if flow
        e = abs(Float64(hamiltonian(HenonHeilesFlow(), x)) - b.e0)
        b.energy[i] = i > 1 ? max(b.energy[i - 1], e) : e
    end
    b.gmax, b.mmax = _gmax(est), Float64(mon.M_max)
    return nothing
end

function _eps_pair_sum(lam::SVector)   # `lam` stays in the element type: the thresholds scale with eps(T), a Float64 rounding would exceed them
    return Float64(eps_sum(lam)), Float64(eps_pair(lam))
end

function _md_loop!(b::MdBuf, sys, x0, W0, reducers::Tuple, st0::Tuple, tau::Int, N::Int, orbit::Int, scale, vd::Val{d}, wrapped::Bool, flow::Bool) where {d}
    x, W, st = x0, W0, st0
    n = 0
    for (i, target) in enumerate(b.grid)
        x, W, st, code, step = Tangent._orbit_body(sys, x, W, st, n, target - n, N, tau, reducers)
        if code != Tangent.STATUS_OK
            err = code == Tangent.STATUS_REDUCER ? Tangent._reducer_error(reducers, st, orbit, :cpu) : Tangent._health_error(code, x, W, step, orbit, :cpu)
            b.failrow, b.msg = i, sprint(showerror, err)
            return nothing
        end
        n = target
        _md_store!(b, i, x, reducer_final(reducers[1], st[1]), reducer_final(reducers[2], st[2]), scale, vd, wrapped, flow)
    end
    return nothing
end

# ---------------------------------------------------------------- the item
# The torus state of a wrapped map; only the wrapped maps of E44 have one (a wrapped item never carries another system).
_torus_of(sys::Union{WrappedFroeschleMap, WrappedStandardMapChain}, x) = torus_state(sys, x)
_torus_of(sys, _) = throw(ArgumentError("coordinate_mode wrapped is not defined for the system $(typeof(sys))"))

function _md_setup(::Type{T}, item) where {T}
    flow = item.system == "henon_heiles"
    wrapped = item.coordinate_mode == "wrapped" && item.system != "linear"
    sys = systems_map(T, item.system, item.param, item.integrator; wrapped = wrapped)
    x = start_vector(T, item.start)
    h = flow ? Float64(integrator_step(T, item.integrator)) : 1.0
    return sys, (wrapped ? _torus_of(sys, x) : x), h, wrapped, flow
end

function _md_blank!(b::MdBuf)
    b.failrow == 0 && return
    for v in (b.state, b.lyap), i in b.failrow:size(v, 1), j in axes(v, 2)
        v[i, j] = NaN
    end
    for v in (b.det, b.symp, b.orth, b.sumd, b.pair, b.energy)
        isempty(v) || (v[b.failrow:end] .= NaN)
    end
    return
end

# Orbit attributes of an item on a new system kind (R40).
_md_attrs(item, n) = Dict{String, Any}("system" => item.system, "params" => item.param, "ic" => item.start, "class_label" => item.design_class, "seed" => item.orbit_seed,
                                       "item_hash" => item.hash, "design_class" => item.design_class, "flags" => String[], "steps_recorded" => n, "frame" => item.frame)

function _md_record(::Type{T}, item, b::MdBuf, st0, d::Int, h::Float64, wrapped::Bool, flow::Bool, df) where {T}
    n, k = length(b.grid), item.vectors
    names = md_diagnostic_names(item.method, d, k, flow)
    th = diagnostic_thresholds(d, T; G_max = b.gmax, tau = item.tau, M_max = b.mmax, n = b.grid[1] ÷ item.tau, h = h, pair_const = df["pairing_const"], df = df,
                               alg = item.method == "L1" ? HouseholderQR() : _alg(item.method), k = k)
    thr = Dict{String, Float64}(nm => nm == "energy" ? NaN : Float64(getproperty(th, Symbol(nm))) for nm in names)
    diag = Dict{String, Vector{Float64}}(nm => copy(nm == "energy" ? b.energy : _series(b, nm)) for nm in names)
    fe = Dict{String, Int}(nm => nm == "energy" ? 0 : _first_exceedance(diag[nm], thr[nm], b.t) for nm in names)
    resident = Tangent.bytes_per_orbit(Val(d), Val(k), T, wrapped ? 2d : d) + 8 * (1 + d + (wrapped ? d : 0) + k + length(names)) * n
    attrs = _md_attrs(item, n)
    return OrbitRecord(item.orbit, attrs, copy(b.t), copy(b.state), wrapped ? copy(b.winding) : nothing, Dict(item.method => copy(b.lyap)), diag, thr, fe,
                       Dict(item.method => Float64[item.horizon, k, 0.0, 0.0, resident]), b.msg)
end

# One function barrier: `d` and `k` become type parameters here.
function _md_run(::Type{T}, item, ctx, ::Val{d}, ::Val{k}) where {T, d, k}
    sys, x0, h, wrapped, flow = _md_setup(T, item)
    W0 = seeded_frame(T, parse(Int, item.run_seed), item.orbit, item.frame, Val(d), Val(k))
    b = _new_md_buf(ctx.grids[(item.horizon, item.tau)], d, k, wrapped, flow)
    flow && (b.e0 = Float64(hamiltonian(HenonHeilesFlow(), x0)))
    reducers = (_estimator(item.method, ctx.df["orthogonality_tol"], k), RunMonitor(sys))
    st0 = Tangent._init_states(reducers, T, Val(d), Val(k))
    _md_loop!(b, sys, x0, W0, reducers, st0, item.tau, item.horizon, item.orbit, flow ? integrator_step(T, item.integrator) : one(T), Val(d), wrapped, flow)
    _md_blank!(b)
    return _md_record(T, item, b, st0, d, h, wrapped, flow, ctx.df)
end

"Record one work item on a new system kind in the element type `T` (the exponent methods, and by dispatch the tangent specs and the estimators)."
function _run_md_item(::Type{T}, item, ctx) where {T}
    item.kind == "tangent" && return run_md_indicator_item(T, item, ctx)
    item.kind === nothing || return run_md_estimator_item(T, item, ctx)
    return _md_run(T, item, ctx, Val(start_dimension(item.start)), Val(item.vectors))
end

"""
    hot_loop_bytes(kind, d) -> Int

Bytes allocated by the recording loop of one orbit of the system kind `kind` with state dimension `d` after warm-up (D125k); zero when the loop is allocation free.
"""
function hot_loop_bytes(kind::AbstractString, d::Integer)
    T = Float64
    flow = kind == "henon_heiles"
    param = kind == "froeschle" ? "0.5;0.7;0.3" : kind == "chain" ? "$(d ÷ 2);1.1;0.2;open" : "1/12"
    integ = flow ? "Leapfrog,DKD,0.0625" : nothing
    sys = systems_map(T, kind, param, integ; wrapped = false)
    x0 = flow ? SVector{4, T}(0.0, 0.1, 0.2, 0.1) : SVector{Int(d), T}(ntuple(i -> 0.1 * i, Int(d)))
    W0 = seeded_frame(T, 1, 1, "a", Val(Int(d)), Val(Int(d)))
    grid = record_grid(64, 1; points_per_decade = 5, first_steps = 10, extra_fractions = [0.1, 0.5])
    return _hot_md(sys, x0, W0, grid, Val(Int(d)), flow)
end

function _hot_md(sys, x0, W0, grid, vd::Val{d}, flow) where {d}
    b = _new_md_buf(grid, d, d, false, flow)
    reducers = (_estimator("L5", 8.0), RunMonitor(sys))
    st0 = Tangent._init_states(reducers, Float64, vd, vd)
    _md_loop!(b, sys, x0, W0, reducers, st0, 1, 64, 1, 1.0, vd, false, flow)
    return @allocated _md_loop!(b, sys, x0, W0, reducers, st0, 1, 64, 1, 1.0, vd, false, flow)
end

# ---------------------------------------------------------------- memory, root attributes (R40, R42, E62)
"Root attributes of a chunk on a new system kind (R40): the frame, the integrator and its step time for a flow, the exponent unit, the cell."
function md_root_attrs(plan::RunPlan, it)
    a = Dict{String, Any}("frame" => it.frame, "cell" => it.cell, "exponent_unit" => it.system == "henon_heiles" ? "time" : "step")
    if !isempty(it.integrator)
        a["integrator"] = it.integrator
        a["step_time"] = String(parse_integrator_text(it.integrator).step)     # the exact text of h (E57, R40), not a Float64
    end
    return a
end

# The cell, frame and integrator of a chunk on a new system kind in its manifest entry (R43); an entry of another chunk is unchanged (I40).
# A `clv` chunk always holds the failure counts (D128c): from the stored failure texts of its file, all 0 while it is pending.
function md_entry!(e::Dict{String, Any}, chunk, attrs = nothing, recs = nothing)
    hasproperty(chunk, :frame) && merge!(e, Dict{String, Any}("cell" => chunk.cell, "frame" => chunk.frame, "integrator" => chunk.integrator))
    if occursin(" kind=clv ", chunk.key)
        e["clv"] = clv_failure_counts(attrs === nothing ? String[] : String.(get(attrs, "failure_reasons", String[])))
    end
    return e
end

"Counts of the failure kinds of the orbits of a `clv` chunk from the `failure_reasons` of its file (R43 item 1, D128 item 3): a failed pilot, an unstable set that is empty or too large, any other health failure of the run."
function clv_failure_counts(reasons)
    n = Dict{String, Any}("pilot" => 0, "unstable set" => 0, "run" => 0)
    for r in reasons
        startswith(r, "numerical health error: ") || continue      # the text `nonfinite_reasons` writes for an orbit with a failure
        k = occursin("NumericalHealthError: pilot", r) ? "pilot" : occursin("NumericalHealthError: unstable set", r) ? "unstable set" : "run"
        n[k] += 1
    end
    return n
end

# An estimator of the block with its canonical text and hash (E27), the bytes of one orbit (E62) and the fallback reason (R41 item 2: CPU only).
function md_estimator_entry(plan::RunPlan, e, its)
    k = findfirst(i -> i.method == e["id"], its)
    k === nothing && return e
    it = its[k]
    return merge(e, Dict{String, Any}("text" => spec_text(e), "sha256" => it.spec, "bytes_orbit" => orbit_bytes(plan, it).total, "fallback_reason" => FALLBACK_REASONS[6]))
end

"Manifest keys of a plan with items on a new system kind (R43): the systems by cell, the integrators, the frames and the exponent units."
function md_manifest(plan::RunPlan)
    its = [it for it in plan.items if is_md_item(it)]
    cells = Dict{String, Any}()
    for o in plan.panel.orbits
        haskey(o, "start") && o["cell"] != "controls" && !haskey(cells, o["cell"]) && (cells[o["cell"]] = Dict{String, Any}("kind" => o["system"], "param" => o["param"], "d" => length(o["start"])))
    end
    for c in keys(cells)
        modes = Dict{String, Any}()
        d, flow = cells[c]["d"], cells[c]["kind"] == "henon_heiles"
        own = [it for it in its if split(it.cell, ":")[1] == c]
        for it in (isempty(own) ? its : own)        # a cell no item runs on lists the modes of the plan (a flow: lifted only)
            flow && it.coordinate_mode == "wrapped" && continue
            modes[it.coordinate_mode] = it.coordinate_mode == "wrapped" && it.system != "linear" ? 2d : d     # E44: wrapped 2 d, lifted d
        end
        cells[c]["s"] = modes
        igs = sort!(unique(String[it.integrator for it in its if !isempty(it.integrator) && split(it.cell, ":")[1] == c]))
        isempty(igs) || (cells[c]["integrator"] = join(igs, " | "))
    end
    ints = [merge(i, Dict{String, Any}("text" => integrator_text((method = i["method"], scheme = get(i, "scheme", nothing), step = i["step"])),
                                       "order" => Int(nominal_order(integrator_method(Float64, i["method"], get(i, "scheme", nothing))))))
            for i in get(plan.block.raw, "integrator", Dict{String, Any}[])]
    out = Dict{String, Any}("systems" => cells, "integrators" => ints,
                            "frames" => sort!(unique(String[it.frame for it in its])), "exponent_unit" => Dict{String, Any}("map" => "step", "flow" => "time"))
    haskey(plan.block.raw, "estimator") && (out["estimators"] = [md_estimator_entry(plan, e, its) for e in plan.block.raw["estimator"]])
    return out
end
