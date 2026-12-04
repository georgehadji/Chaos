# Indicator items on the new system kinds (Amendment D125, R37): the tangent kind with the members SALI, FLI, MEGNO, OFLI (flows) and the single member GALI, on a
# state of d components. The verified reducers are called, never re-implemented (O16); the orbit, the frame and the monitor are those of the exponent items
# (run_systems_record.jl), the columns are those of E24 extended and are stored under `indicators/<spec id>/series`.

@inline function _put!(row, off, r::GALI, st)
    f = reducer_final(r, st)
    K = length(f.gali)
    for j in 1:K
        _set!(row, off + j, Float64(f.gali[j]))
    end
    f.L === nothing && return off + K
    _set!(row, off + K + 1, Float64(f.L))
    return off + K + 1
end
@inline function _put!(row, off, r::OFLI, st)
    f = reducer_final(r, st)
    _set!(row, off + 1, Float64(f.ofli)); _set!(row, off + 2, Float64(f.ofli1))
    return off + 2
end

_md_member(name, replace::Bool) = name == "GALI" ? GALI() : name == "OFLI" ? OFLI(HenonHeilesFlow(); replace = replace) : _ind_member(name, replace)

"Members of a tangent spec on a new system kind in order, forms as in E23; the monitor of the orbit is appended."
function md_chain(spec::AbstractDict, sys)
    ms = spec["members"]
    return (Tuple(_md_member(m, i == length(ms)) for (i, m) in enumerate(ms))..., RunMonitor(sys))
end

"Columns of the series of a tangent spec on a state of `d` components (E24 extended, R37 item 2): `GALI.gali2` .. `GALI.gali<K>`, `GALI.L` only when K = d."
function md_series_columns(spec::AbstractDict, d::Integer)
    cols = String[]
    for m in spec["members"]
        if m == "GALI"
            append!(cols, ["GALI.gali$j" for j in 2:spec["gali_k"]])
            spec["gali_k"] == d && push!(cols, "GALI.L")
        else
            append!(cols, IND_MEMBER_COLUMNS[m])
        end
    end
    return cols
end

# The point of the orbit at a grid step: coordinates, windings.
function _md_point!(b::MdBuf, i::Int, x, vd::Val{d}, wrapped::Bool) where {d}
    b.t[i] = b.grid[i]
    for j in 1:d
        b.state[i, j] = Float64(x[j])
    end
    wrapped && _md_wind!(b, i, x, vd)
    return nothing
end

# The running maximum of the energy defect of a flow (the diagnostic `energy`, E58).
function _md_energy!(b::MdBuf, i::Int, x)
    e = abs(Float64(hamiltonian(HenonHeilesFlow(), x)) - b.e0)
    b.energy[i] = i > 1 ? max(b.energy[i - 1], e) : e
    return nothing
end

function _md_fail!(b::MdBuf, i, code, red, st, x, W, step, orbit)
    err = code == Tangent.STATUS_REDUCER ? Tangent._reducer_error(red, st, orbit, :cpu) : Tangent._health_error(code, x, W, step, orbit, :cpu)
    b.failrow, b.msg = i, sprint(showerror, err)
    return nothing
end

function _md_ind_loop!(b::MdBuf, S::Matrix{Float64}, sys, x0, W0, red::Tuple, st0::Tuple, ws, tau::Int, N::Int, orbit::Int, vd::Val{d}, wrapped::Bool, flow::Bool) where {d}
    x, W, st = x0, W0, st0
    n = 0
    for (i, target) in enumerate(b.grid)
        x, W, st, code, step = Tangent._orbit_body(sys, x, W, st, n, target - n, N, tau, red, ws)
        code == Tangent.STATUS_OK || return _md_fail!(b, i, code, red, st, x, W, step, orbit)
        n = target
        _md_point!(b, i, x, vd, wrapped)
        _put_members!(HostRow(S, i), 0, Base.front(red), Base.front(st), ws)
        mon = reducer_final(last(red), last(st))
        b.det[i], b.symp[i], b.mmax = Float64(mon.det_max), Float64(mon.symp_max), Float64(mon.M_max)
        flow && _md_energy!(b, i, x)
    end
    return nothing
end

function _md_ind_record(::Type{T}, item, b::MdBuf, S, cols, d::Int, ctx, wrapped::Bool, flow::Bool) where {T}
    df = ctx.df
    M = fill(T(b.mmax), d, d)
    thr = Dict{String, Float64}("det" => Float64(det_threshold(df["det_residual_tol"], T, M)), "symp" => Float64(symp_threshold(df["det_residual_tol"], T, M)))
    diag = Dict{String, Vector{Float64}}("det" => copy(b.det), "symp" => copy(b.symp))
    if flow
        diag["energy"] = copy(b.energy); thr["energy"] = NaN
    end
    fe = Dict{String, Int}(nm => nm == "energy" ? 0 : _first_exceedance(diag[nm], thr[nm], b.t) for nm in keys(diag))
    cost = Float64[item.horizon, item.vectors, 0.0, 0.0, ind_item_bytes(ctx, item)]
    return OrbitRecord(item.orbit, _md_attrs(item, length(b.grid)), copy(b.t), copy(b.state), wrapped ? copy(b.winding) : nothing, Dict{String, Matrix{Float64}}(), diag, thr, fe,
                       Dict(item.method => cost), b.msg, Dict{String, NamedTuple}(item.method => _ind_nt(series = S, columns = cols,
                       extra = NamedTuple[(name = c, data = S[:, j], columns = nothing) for (j, c) in sort!(collect(enumerate(cols)); by = x -> x[2])])))
end

# The s = 0 term of the OFLI columns (spec O2, Algorithm 1, D125 F2): the library's `ofli_total` of the stored running value and `ofli_initial` of the start.
function _md_ofli_initial!(S::Matrix{Float64}, cols, x0, W0, orbit::Integer)
    ic = findfirst(==("OFLI.ofli"), cols)
    ic === nothing && return nothing
    g0 = ofli_initial(HenonHeilesFlow(), x0, W0; orbit = orbit)
    for i in axes(S, 1)
        tot = ofli_total((ofli = S[i, ic], ofli1 = S[i, ic + 1]), g0)
        S[i, ic], S[i, ic + 1] = Float64(tot.ofli), Float64(tot.ofli1)
    end
    return nothing
end

# The OFLI frame check of an md item at the campaign start (D130 item 4, R37 item 1): once per (precision, frame, k, orbit), naming the spec, the member and the orbit.
function check_md_ofli_frame!(ctx, it)
    it.kind == "tangent" || return nothing
    spec = ctx.specs[it.method]
    "OFLI" in spec["members"] || return nothing
    tag = (:mdofli, it.precision, it.frame, it.vectors, it.orbit)
    tag in ctx.warmed && return nothing
    push!(ctx.warmed, tag)
    T, bits = parse_precision(it.precision)
    mk() = seeded_frame(T, parse(Int, it.run_seed), it.orbit, it.frame, Val(start_dimension(it.start)), Val(it.vectors))
    W0 = bits === nothing ? mk() : setprecision(mk, BigFloat, bits)
    try
        check_ofli_frame(HenonHeilesFlow(), collect(start_vector(Float64, it.start)), W0)
    catch e
        e isa ArgumentError || rethrow()
        throw(ArgumentError("indicator spec `$(spec["id"])`, member OFLI, orbit $(it.orbit): " * e.msg))
    end
    return nothing
end

# One function barrier: `d` and `k` become type parameters here.
function _md_ind_run(::Type{T}, item, spec, ctx, vd::Val{d}, ::Val{k}) where {T, d, k}
    sys, x0, _, wrapped, flow = _md_setup(T, item)
    W0 = seeded_frame(T, parse(Int, item.run_seed), item.orbit, item.frame, vd, Val(k))
    cols = md_series_columns(spec, d)
    b = _new_md_buf(ctx.grids[(item.horizon, item.tau)], d, 0, wrapped, flow)
    S = zeros(length(b.grid), length(cols))
    flow && (b.e0 = Float64(hamiltonian(HenonHeilesFlow(), x0)))
    red = md_chain(spec, sys)
    st0 = Tangent._init_states(red, T, vd, Val(k))
    nws = Tangent._chain_workspace(red, T, vd, Val(k))
    ws = nws == 0 ? Tangent._NO_WS : zeros(UInt32, nws)
    _md_ind_loop!(b, S, sys, x0, W0, red, st0, ws, item.tau, item.horizon, item.orbit, vd, wrapped, flow)
    _md_blank!(b)
    _md_ofli_initial!(S, cols, x0, W0, item.orbit)
    b.failrow == 0 || (S[b.failrow:end, :] .= NaN)
    return _md_ind_record(T, item, b, S, cols, d, ctx, wrapped, flow)
end

"Record one tangent item on a new system kind in the element type `T`."
run_md_indicator_item(::Type{T}, item, ctx) where {T} = _md_ind_run(T, item, ctx.specs[item.method], ctx, Val(start_dimension(item.start)), Val(item.vectors))
