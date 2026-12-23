# Own-loop estimators on the new system kinds (Amendment D125, R38, R39, E59 to E61): `cqr` (the continuous QR of the Lyapunov layer on the one-step map of a flow)
# and `clv` (the Ginelli covariant vectors with per-orbit transients from a pilot spectrum). Both run the library's own loops, never re-implemented; both are
# CPU only. Their tables are stored under `estimators/<id>/` (`_ind_nt` with `grp = "estimators"`).

# ---------------------------------------------------------------- continuous QR
cqr_object(sys, e::AbstractDict) = ContinuousQR(sys, HenonHeilesFlow(); order = e["order"], penalty_factor = e["penalty_factor"] == "auto" ? nothing : e["penalty_factor"],
                                                orthogonality_tol = e["orthogonality_tol"], form = Symbol(e["form"]))

"Targets of a `cqr` item (E59): each step of the grid of D53 mapped to the first multiple of `m` not before it."
cqr_targets(grid, m::Integer) = sort!(unique(m * cld(t, m) for t in grid))

"""
The series sink of a `cqr` item (R38 item 1, E59): the library calls it at every Q-step; it keeps the running maximum of the defect E and writes a row only at a target
(`lambda_j = l_j / (n h)`, the library's own division per unit time), so the memory does not grow with the horizon (E62).
"""
mutable struct CqrSink{T}
    targets::Vector{Int}
    next::Int
    h::T
    emax::Float64
    ser::Matrix{Float64}
end

function Lyapunov._record!(s::CqrSink, every, m, n, acc, E, Q)
    s.emax = max(s.emax, Float64(E))
    while s.next <= length(s.targets) && s.targets[s.next] == n
        lam = Lyapunov._totals(acc) / (n * s.h)
        k = size(s.ser, 2) - 1
        for j in 1:k
            s.ser[s.next, j] = Float64(lam[j])
        end
        s.ser[s.next, k + 1] = s.emax
        s.next += 1
    end
    return nothing
end

function _md_cqr_fill!(state, energy, sys, x0, targets, d, e0)
    z, n = x0, 0
    for (i, tg) in enumerate(targets)
        while n < tg
            z = forward(sys, z)
            n += 1
        end
        for j in 1:d
            state[i, j] = Float64(z[j])
        end
        e = abs(Float64(hamiltonian(HenonHeilesFlow(), z)) - e0)
        energy[i] = i > 1 ? max(energy[i - 1], e) : e
    end
    return nothing
end

function _md_cqr_run(::Type{T}, item, e, ctx, ::Val{d}, ::Val{k}) where {T, d, k}
    sys, x0, _, _, _ = _md_setup(T, item)
    cq = cqr_object(sys, e)
    targets = cqr_targets(ctx.grids[(item.horizon, item.tau)], e["order"] ÷ 2)
    W0 = seeded_frame(T, parse(Int, item.run_seed), item.orbit, item.frame, Val(d), Val(k))
    state, ser, energy, msg = zeros(length(targets), d), zeros(length(targets), k + 1), zeros(length(targets)), ""
    try
        Lyapunov._cqr_run(cq, x0, W0, item.horizon, item.orbit, :cpu, CqrSink{T}(targets, 1, T(cq.map.tau), 0.0, ser), 1)
        _md_cqr_fill!(state, energy, sys, x0, targets, d, Float64(hamiltonian(HenonHeilesFlow(), x0)))
    catch err
        err isa NumericalHealthError || rethrow()
        msg = sprint(showerror, err)
        state .= NaN; ser .= NaN; energy .= NaN
    end
    tab = _ind_nt(series = ser, columns = String[["lambda$j" for j in 1:k]..., "orth"], grp = "estimators")
    return _est_record(item, Int64.(targets), state, nothing, energy, tab, msg, ctx)
end

# ---------------------------------------------------------------- covariant vectors
"""
    clv_transients(lambda, spec, tau, h) -> NamedTuple

The transients of a `clv` item from the pilot exponents `lambda` (per unit time) by E60: `nstar`, `nf` = `nb` (handoffs), `U` (unstable indices), `gmin`. An
`ArgumentError` naming the kind `pilot` (a remaining gap that is not positive and finite) or `unstable set` (U empty or with more than d / 2 members).
"""
function clv_transients(lambda::AbstractVector, spec::AbstractDict, tau::Integer, h::Real)
    r = _clv_transients(lambda, spec, tau, h)
    r isa Symbol && throw(ArgumentError(r === :pilot ? "pilot spectrum: a gap that is not excluded is not positive and finite" :
                                         "unstable set: U is empty or has more than d / 2 members"))
    return r
end

function _clv_transients(lam, spec, tau, h)
    d = length(lam)
    gaps = [lam[i] - lam[i + 1] for i in 1:(d - 1) if !(i in spec["gap_exclude"])]
    (isempty(gaps) || any(g -> !isfinite(g) || g <= 0, gaps)) && return :pilot
    gmin = minimum(gaps)
    nstar = setprecision(() -> BigInt(ceil(BigFloat(spec["transient_c"]) / (BigFloat(gmin) * tau * BigFloat(h)))), BigFloat, 256)
    nf = Int(min(BigInt(spec["transient_cap"]), spec["transient_factor"] * nstar))
    U = [i for i in 1:d if lam[i] >= spec["unstable_fraction"] * lam[1]]
    (isempty(U) || length(U) > d ÷ 2) && return :unstable_set
    return (nstar = Int(min(nstar, typemax(Int))), nf = nf, nb = nf, U = U, gmin = gmin)
end

# The pilot spectrum of the item's own orbit and frame (E60), per unit time (D130 item 1): G(n_p) / ((n_p tau) h) in one division in T, `hT` the exact step rounded once to T.
function _clv_pilot(::Type{T}, item, e, ctx, sys, x0, W0, hT) where {T}
    red = (_estimator(e["orthonormalizer"], ctx.df["orthogonality_tol"], size(W0, 2)),)
    np = e["pilot_handoffs"]
    fin = Tangent.propagate_orbit(sys, x0, W0, np * item.tau, item.tau, red)[3]
    est = reducer_final(red[1], fin[1])
    return Float64.(collect((est.sum .+ est.comp) ./ ((np * item.tau) * hT)))
end

"The summary of the angle series (E61): count, min, max, nearest-rank quantiles, counts below the thresholds, and the histogram of log10 theta_min."
function clv_summary(theta::AbstractVector{Float64}, e::AbstractDict)
    th = sort(theta); n = length(th)
    vals = Float64[n, th[1], th[end]]
    for p in e["probabilities"]
        q = something(exact_rational(p))
        push!(vals, th[clamp(Int(cld(numerator(q) * n, denominator(q))), 1, n)])
    end
    foreach(b -> push!(vals, count(<(b), th)), e["thresholds"])
    nb, lo, hi = e["hist_bins"], e["hist_lo"], e["hist_hi"]
    hist = zeros(Int64, nb + 2)
    for v in log10.(th)
        hist[v < lo ? 1 : v >= hi ? nb + 2 : 2 + floor(Int, (v - lo) / (hi - lo) * nb)] += 1
    end
    return vals, hist
end

_clv_summary_columns(e) = String["count", "min", "max", ["q_$p" for p in e["probabilities"]]..., ["below_$b" for b in e["thresholds"]]...]

function _clv_table(e, lf, theta, d, w)
    vals, hist = isempty(theta) ? (fill(NaN, 3 + length(e["probabilities"]) + length(e["thresholds"])), zeros(Int64, e["hist_bins"] + 2)) : clv_summary(theta, e)
    ex = NamedTuple[(name = "lambda_fwd", data = lf, columns = nothing), (name = "theta_summary", data = vals, columns = _clv_summary_columns(e)),
                    (name = "theta_hist", data = hist, columns = nothing)]
    e["store_angles"] == "series" && push!(ex, (name = "theta_min", data = isempty(theta) ? fill(NaN, w + 1) : theta, columns = nothing))
    return _ind_nt(grp = "estimators", extra = sort!(ex; by = x -> x.name))
end

function _md_clv_orbit(::Type{T}, item, e, ctx, sys, x0, W0, h, ::Val{d}) where {T, d}
    hT = item.system == "henon_heiles" ? integrator_step(T, item.integrator) : one(T)      # D130 items 1 and 2: the exact step rounded once to T, never its binary64 value
    lam = _clv_pilot(T, item, e, ctx, sys, x0, W0, hT)
    tr = _clv_transients(lam, e, item.tau, h)
    tr isa Symbol && throw(NumericalHealthError(tr === :pilot ? "pilot" : "unstable set", NaN, 0.0, 0, item.orbit, :cpu))
    clv = ClvGinelli(sys; tau = item.tau, h = hT, orthonormalizer = _alg(e["orthonormalizer"]), storage = Symbol(e["storage"]), block = e["block"])
    U = collect(tr.U)      # D131 item 1: exactly U and its mirror, both ascending, prefix or not
    r = propagate_clv_orbit(clv, x0, tr.nf, e["window"], tr.nb; k = d, seed = parse(Int, item.run_seed), orbit = item.orbit, W0 = W0, outputs = (),
                            angle_sets = (U, sort!([d + 1 - i for i in U])))
    return lam, tr, r
end

function _md_clv_run(::Type{T}, item, e, ctx, vd::Val{d}) where {T, d}
    sys, x0, h, wrapped, _ = _md_setup(T, item)
    W0 = seeded_frame(T, parse(Int, item.run_seed), item.orbit, item.frame, vd, vd)
    w = e["window"]
    attrs = _md_attrs(item, 1)
    try
        lam, tr, r = _md_clv_orbit(T, item, e, ctx, sys, x0, W0, h, vd)
        row = Float64.(collect(r.x0))
        merge!(attrs, Dict{String, Any}("pilot_lambda" => lam, "g_min" => Float64(tr.gmin), "n_star" => tr.nstar, "n_f" => tr.nf, "n_b" => tr.nb, "unstable_count" => length(tr.U),
                                        "window_start_state" => row[1:d], "window_end_state" => Float64.(collect(r.x))[1:d]))
        return _est_record(item, Int64[0], reshape(row[1:d], 1, d), wrapped ? reshape(Int64.(row[(d + 1):end]), 1, d) : nothing, nothing,
                           _clv_table(e, Float64.(r.lambda_fwd), Float64.(r.angles[1, :]), d, w), "", ctx; attrs = attrs)
    catch err
        err isa NumericalHealthError || rethrow()
        return _est_record(item, Int64[0], fill(NaN, 1, d), wrapped ? zeros(Int64, 1, d) : nothing, nothing, _clv_table(e, fill(NaN, d), Float64[], d, w), sprint(showerror, err), ctx;
                           attrs = attrs)
    end
end

# ---------------------------------------------------------------- the record
function _est_record(item, t, state, winding, energy, tab, msg, ctx; attrs = _md_attrs(item, length(t)))
    diag, thr, fe = Dict{String, Vector{Float64}}(), Dict{String, Float64}(), Dict{String, Int}()
    if energy !== nothing
        diag["energy"], thr["energy"], fe["energy"] = copy(energy), NaN, 0
    end
    cost = Float64[item.horizon, item.vectors, 0.0, 0.0, ind_item_bytes(ctx, item)]
    return OrbitRecord(item.orbit, attrs, t, state, winding, Dict{String, Matrix{Float64}}(), diag, thr, fe, Dict(item.method => cost), msg, Dict{String, NamedTuple}(item.method => tab))
end

"Record one `cqr` or `clv` item on a new system kind in the element type `T`."
function run_md_estimator_item(::Type{T}, item, ctx) where {T}
    e, d = ctx.specs[item.method], start_dimension(item.start)
    return item.kind == "cqr" ? _md_cqr_run(T, item, e, ctx, Val(d), Val(item.vectors)) : _md_clv_run(T, item, e, ctx, Val(d))
end

# ---------------------------------------------------------------- memory (E62) and root attributes (R40)
_md_grid_steps(plan, it) = (gr = plan.block.raw["grid"]; length(record_grid(it.horizon, it.tau; points_per_decade = gr["points_per_decade"], first_steps = gr["first_steps"],
                                                                           extra_fractions = gr["extra_fractions"])))

function _md_kind_block(plan::RunPlan, it, T, d, k, wrapped, ng)
    flow = it.system == "henon_heiles"
    wc = wrapped ? d : 0
    if it.kind === nothing
        R = reducer_bytes(_estimator(it.method, plan.defaults["orthogonality_tol"]), T, Val(d), Val(k))
        return (R = R, B = 0, c = 1 + d + wc + k + length(md_diagnostic_names(it.method, d, k, flow)), ng = ng)
    elseif it.kind == "tangent"
        spec = block_spec(plan.block, it.method)
        R = sum(reducer_bytes(r, T, Val(d), Val(k)) for r in Base.front(md_chain(spec, nothing)))
        return (R = R, B = 0, c = 1 + d + wc + length(md_series_columns(spec, d)) + 2 + flow, ng = ng)
    end
    e = first(x for x in plan.block.raw["estimator"] if x["id"] == it.method)
    if it.kind == "cqr"
        cq = cqr_object(systems_map(T, it.system, it.param, it.integrator), e)
        n = length(cqr_targets(record_grid(it.horizon, it.tau; points_per_decade = plan.block.raw["grid"]["points_per_decade"], first_steps = plan.block.raw["grid"]["first_steps"],
                                           extra_fractions = plan.block.raw["grid"]["extra_fractions"]), e["order"] ÷ 2))
        return (R = cqr_bytes(cq, Val(d), Val(k), T), B = 0, c = 1 + d + k + 1 + 1, ng = n)
    end
    B = clv_bytes(Val(d), Val(k), T; n_s = e["window"], n_b = e["transient_cap"], storage = Symbol(e["storage"]), block = e["block"])
    R = sizeof(T) * (e["window"] + 1) * 2k * (k + 1)      # D138: per sample two k x k arrays, k exponents and at most k angles
    return (R = R, B = B, c = e["store_angles"] == "series" ? 1 : 0, ng = e["window"] + 1)
end

"""
    orbit_bytes(plan, item) -> (M, R, S, B, total, ng, c)  (items on a new system kind)

E62: the stream `M`, the reducers, the working bytes or the covariant-vector result arrays `R`, the series `S = 8 c ng` and the covariant-vector run `B` (`clv_bytes` at the window and the transient cap).
"""
function _md_orbit_bytes(plan::RunPlan, it)
    T = _ind_prec_type(it.precision)
    d, k = start_dimension(it.start), it.vectors
    wrapped = it.coordinate_mode == "wrapped" && it.system != "linear"
    M = Tangent.bytes_per_orbit(Val(d), Val(k), T, wrapped ? 2d : d)
    b = _md_kind_block(plan, it, T, d, k, wrapped, _md_grid_steps(plan, it))
    return (M = M, R = b.R, S = 8 * b.c * b.ng, B = b.B, total = M + b.R + 8 * b.c * b.ng + b.B, ng = b.ng, c = b.c)
end

_cl_attr(v::AbstractVector{<:AbstractString}) = String.(v)
_cl_attr(v::AbstractVector) = Float64.(v)
_cl_attr(v) = _h5val(v)

function _cqr_attrs(it, e)
    d, k = start_dimension(it.start), it.vectors
    cq = cqr_object(systems_map(Float64, it.system, it.param, it.integrator), e)
    p = Lyapunov._cqr_provenance(cq, Val(d), Val(k), Float64, (backend = :cpu, device = "", reason = ""), 0)
    return Dict{String, Any}("order" => e["order"], "form" => String(p.cqr_form), "penalty_factor" => Float64(p.cqr_penalty_factor), "orthogonality_tol" => e["orthogonality_tol"],
                             "integrator_name" => String(p.cqr_integrator), "integrator_order" => Int(p.cqr_integrator_order))
end

const _CLV_ATTR_KEYS = ("storage", "block", "orthonormalizer", "window", "pilot_handoffs", "transient_c", "transient_factor", "transient_cap", "unstable_fraction", "store_angles",
                        "probabilities", "thresholds", "hist_lo", "hist_hi", "hist_bins")
_clv_attrs(e) = Dict{String, Any}(k => _cl_attr(e[k]) for k in _CLV_ATTR_KEYS if haskey(e, k))

"Root attributes of a chunk of a `tangent` spec or an estimator on a new system kind (R40): the kind, the spec text and hash, the provenance of the library."
function md_kind_root_attrs(plan::RunPlan, it)
    it.kind == "tangent" || return merge!(Dict{String, Any}("kind" => it.kind, "spec" => spec_text(_est_of(plan, it)), "spec_sha256" => it.spec),
                                          it.kind == "cqr" ? _cqr_attrs(it, _est_of(plan, it)) : _clv_attrs(_est_of(plan, it)))
    spec = block_spec(plan.block, it.method)
    ms = String.(spec["members"])
    return Dict{String, Any}("kind" => "tangent", "spec" => spec_text(spec), "spec_sha256" => it.spec, "members" => ms,
                             "chain" => ["$m(replace=$(i == length(ms)))" for (i, m) in enumerate(ms)],
                             "provenance" => Dict{String, Any}(m => Dict{String, Any}(String(k) => _h5val(v) for (k, v) in pairs(reducer_provenance(r)))
                                                                for (m, r) in zip(ms, Base.front(md_chain(spec, nothing)))))
end

_est_of(plan::RunPlan, it) = first(x for x in plan.block.raw["estimator"] if x["id"] == it.method)
