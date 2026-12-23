# Study p3-higher-dimensions-2 (Amendment D136): each item is reduced to the numbers the rules read, one chunk at a time; full series are not kept.

const HD_STATUS_OK = "ok"

# Index of the recorded step `n` of an item; the parameter that names the time is in the refusal (E88).
function _hd_at_step(it, n, what)
    i = findfirst(==(n), it.t)
    i === nothing && _fail("$what: step $n is not a recorded step of $(_hd_key_text(it.key))")
    return i
end
_hd_time(it, T, what) = _hd_at_step(it, round(Int, T / _hd_step(it.key.integrator)), what)

_hd_eps_pair(l) = maximum(i -> abs(l[i] + l[length(l) + 1 - i]), 1:(length(l) ÷ 2))
_hd_col(it, c) = (j = findfirst(==(c), it.columns); j === nothing ? _fail("column $c is absent in $(_hd_key_text(it.key))") : it.series[:, j])
_hd_order(name) = startswith(name, "cqr2") ? 2 : 4

function _hd_reduce_est1!(D, it, p)
    m, i = it.key.name, _hd_at_step(it, p.N_1, "N_1")
    D[(:end, m)] = it.lyap[i, :]
    if m == "L1" || m == "L5"
        _hd_at_step(it, p.t_scr, "t_scr")
        D[(:l1, m)] = (t = it.t, v = it.lyap[:, 1], h = _hd_step(it.key.integrator))
    end
    if m != "L1"
        d = get(it.diagnostics, "pair", nothing)
        D[(:pair, m)] = (eps = _hd_eps_pair(it.lyap[i, :]), max = d === nothing ? nothing : maximum(d), threshold = get(it.thresholds, "pair", nothing))
    end
    isempty(it.key.integrator) || (D[(:tf, m)] = it.lyap[_hd_time(it, p.T_f_integrator, "T_f_integrator"), 1])
end

function _hd_reduce_est2!(D, it, p, d)
    _hd_at_step(it, p.n_h2, "n_h2")
    t = get!(D, :t2, it.t)
    t == it.t || _fail("the est2 members of orbit $(it.key.orbit) have different recorded steps")
    hd_member!(get!(() -> hd_members(length(it.t), d), D, :est2), it.lyap)
    push!(get!(Set{String}, D, :members), it.key.name)
end

function _hd_reduce_ind2!(D, it, p)
    for (X, c) in ((:FLI, "FLI.fli"), (:MEGNO, "MEGNO.Ybar20_1"), (:GALI_2, "SALI.sali"), (:OFLI, "OFLI.ofli"))
        X === :OFLI && !(c in it.columns) && continue
        D[(:verd, X)] = (t = it.t, v = hd_verdicts(X, it.t, _hd_col(it, c), p))
    end
end

function _hd_reduce_ind4!(D, it, p)
    G = hcat((_hd_col(it, "GALI.gali$k") for k in p.gali_orders)...)
    D[(:verd, :GALI_3)] = (t = it.t, v = hd_verdicts(:GALI_3, it.t, G[:, 2], p))
    D[(:verd, :GALI_4)] = (t = it.t, v = hd_verdicts(:GALI_4, it.t, G[:, 3], p))
    D[(:verd, :G2)] = (t = it.t, v = hd_verdicts(:GALI_2, it.t, G[:, 1], p))
    D[:slopes] = hd_gali_slopes(it.t, G, p)
    D[:rates] = [hd_rate(it.t, view(G, :, k)) for k in 1:3]
    D[:gali] = (t = it.t, G = G)
end

function _hd_reduce_hcqr!(D, it, p)
    name, g = it.key.name, it.key.integrator
    who = name == "L5" ? :L5 : _hd_order(name)
    tab = name == "L5" ? it.lyap : it.series[:, 1:(end - 1)]
    for (tag, T, what) in ((:Tc, p.T_c, "T_c"), (:Tr, p.T_c_reported, "T_c_reported"))
        D[(:hc, who, g, tag)] = tab[_hd_time(it, T, what), :]
    end
    who === :L5 || (D[(:orth, who, g)] = maximum(it.series[:, end]))
end

# One `clv` item (E91, E100). The last two columns of theta_summary are the counts below the two stored thresholds.
function _hd_reduce_clv!(D, it, kept)
    id = it.key.orbit
    _hd_broken(it) && (D[:clvlost] = :other; return)
    if it.chunk["status"] != HD_STATUS_OK && !(id in kept)
        pilot = any(r -> occursin("NumericalHealthError: pilot", r) && occursin(Regex("orbit $id\\b"), r), it.chunk["failure_reasons"])
        D[:clvlost] = pilot ? :pilot : :other
        return
    end
    a, s = it.attrs, it.tables["theta_summary"]
    factor = get(it.chunk, "transient_factor", 2)
    D[:clv] = (hist = it.tables["theta_hist"], count = s[1], below = (s[end - 1], s[end]), unstable = get(a, "unstable_count", nothing),
               capped = haskey(a, "n_f") && haskey(a, "n_star") ? a["n_f"] < factor * a["n_star"] : false, kept = it.chunk["status"] != HD_STATUS_OK)
end

function _hd_reduce_role!(D, it, role, p, d, kept)
    if role === :est1
        _hd_reduce_est1!(D, it, p)
    elseif role === :est2
        _hd_reduce_est2!(D, it, p, d)
    elseif role === :ind2
        _hd_reduce_ind2!(D, it, p)
    elseif role === :ind4
        _hd_reduce_ind4!(D, it, p)
    elseif role === :cqr
        D[(:cqrtf, _hd_order(it.key.name))] = it.series[_hd_time(it, p.T_f_integrator, "T_f_integrator"), 1]
    elseif role === :hint
        D[(:int, it.key.integrator)] = it.lyap[_hd_time(it, p.T_f_integrator, "T_f_integrator"), 1]
    elseif role === :hcqr
        _hd_reduce_hcqr!(D, it, p)
    elseif role === :clv
        _hd_reduce_clv!(D, it, kept)
    else
        D[(:ctrl, it.key.name)] = it.lyap[_hd_at_step(it, p.N_1, "N_1"), :]
    end
end

# The items of one chunk: checked, then reduced. A failed chunk gives no value, except to H4 (E91).
function _hd_chunk!(acc, entry, path, ctx)
    file = basename(path)
    items = hd_chunk_items(path)
    for it in items
        _hd_check_item(it, ctx.panel, file)
        it.key in acc.seen && _fail("item stored twice: $(_hd_key_text(it.key))")
        push!(acc.seen, it.key)
    end
    isempty(items) && return
    k, ch = items[1].key, items[1].chunk
    ch["prereg_sha256"] == ctx.prereg_hash || push!(acc.attr_errors, "prereg_sha256 of $file differs from the preregistration hash")
    ch["panel_sha256"] == ctx.panel_hash || push!(acc.attr_errors, "panel_sha256 of $file differs from the panel file hash")
    ok = entry["status"] == HD_STATUS_OK
    roles = get(ctx.roles, (k.name, k.frame, k.integrator, Int(k.horizon)), Set{Symbol}())
    ok || push!(acc.failed, _hd_fkey(k.name, k.frame, k.integrator, k.horizon, String(entry["cell"])))
    kept = ok ? Int[] : hd_clv_kept(String.(ch["failure_reasons"]), [it.key.orbit for it in items])
    ok || push!(acc.failed_chunks, (ordinal = Int(entry["ordinal"]), arms = String.(entry["arms"]), cell = String(entry["cell"]), kept = :clv in roles ? kept : Int[]))
    acc.n_items[] += length(items)
    for it in items, role in sort!(collect(roles))
        (ok || role === :clv) && (role === :controls) == ctx.panel.orbits[it.key.orbit]["control"] || continue      # controls share the specs of est1
        _hd_reduce_role!(get!(() -> Dict{Any, Any}(), acc.data, it.key.orbit), it, role, ctx.p, _hd_dim(ctx.panel, it.key.orbit), kept)
        role === :est2 && push!(get!(Set{Int}, acc.est2_files, it.key.orbit), Int(entry["ordinal"]))
    end
end

_hd_dim(panel, id) = (o = panel.orbits[id]; Int(o["control"] ? o["dimension"] : panel.manifest["cell"][o["cell"]]["d"]))

function _hd_read_store(man, store, ctx)
    acc = (data = Dict{Int, Dict{Any, Any}}(), seen = Set{Any}(), failed = Set{Any}(), failed_chunks = NamedTuple[], attr_errors = String[],
           est2_files = Dict{Int, Set{Int}}(), n_items = Ref(0))
    for e in sort(man["chunks"]; by = e -> e["ordinal"])
        _hd_chunk!(acc, e, chunk_path(store, e["ordinal"]), ctx)
    end
    isempty(acc.attr_errors) || _fail(first(acc.attr_errors))
    return acc
end
