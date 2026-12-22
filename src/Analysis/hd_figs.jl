# Study p3-higher-dimensions-2 (Amendment D136): the data of F1 to F4 with a digest line each (E101; no plot is drawn, P150).

const HD_F3_Q = (0.05, 0.5, 0.95)                     # E101: percentiles of F3

# The orbit of smallest id per cell and set.
function _hd_f1_orbits(orbits)
    pick = Dict{Tuple{String, Symbol}, Any}()
    for o in orbits
        o.label === nothing || o.label.set === :U || get!(pick, (o.cell, o.label.set), o)
    end
    return [(k..., pick[k].id) for k in sort!(collect(keys(pick)))]
end

# lambda_i(n) of every est2 member of the chosen orbits, read again from their chunks (full series are not kept).
function _hd_f1(R)
    rows = Vector{Any}[]
    for (cell, set, id) in _hd_f1_orbits(R.orbits)
        items = Any[]
        for n in sort!(collect(get(R.est2_files, id, Set{Int}())))
            append!(items, [it for it in hd_chunk_items(chunk_path(R.store, n)) if it.key.orbit == id && (it.key.name, it.key.frame, it.key.integrator, Int(it.key.horizon)) in R.est2_keys &&
                            it.chunk["status"] == HD_STATUS_OK])
        end
        for it in sort!(items; by = it -> it.key.name), i in eachindex(it.t)
            push!(rows, [cell, set, id, it.key.name, it.t[i], it.lyap[i, :]])
        end
    end
    return _hd_table(["cell", "set", "orbit", "member", "n", "lambda_i(n)"], rows, "no orbit with an est2 item")
end

function _hd_f2(R)
    lines = _hd_table(["set", "statistic", "arm or step", "value", "lo", "hi", "n"],
                      [[s.set, s.item, s.variant, s.value, s.lo, s.hi, s.n] for s in R.S if s.item in ("d", "d0", "b_2", "b_4")], "no F3 orbit")
    return lines
end

function _hd_f3(R)
    rows = Vector{Any}[]
    for fam in HD_FAMILIES, set in (:R, :W, :S)
        have = _hd_pick(_hd_fam(R.orbits, fam), (set,), (:gali,))
        isempty(have) && continue
        t = have[1].d[:gali].t
        for (j, k) in enumerate(R.p.gali_orders), i in eachindex(t)
            v = sort!([o.d[:gali].G[i, j] for o in have if isfinite(o.d[:gali].G[i, j])])
            push!(rows, [fam, set, k, t[i], length(v), (isempty(v) ? nothing : _p2_percentile(v, q) for q in HD_F3_Q)...])
        end
    end
    lines = ["Predicted slopes of ln GALI_k on ln n for a regular orbit on a 2-torus: 0 (k = 2), -2 (k = 3), -4 (k = 4). A chaotic orbit decays exponentially with the rates of RP4b.", ""]
    append!(lines, _hd_table(["family", "set", "k", "n", "orbits", "p5", "p50", "p95"], rows, "no orbit with an ind4 item"))
    return lines
end

function _hd_f4(R)
    rows = Vector{Any}[]
    lo, hi = R.hist_range
    for c in sort!(unique(o.cell for o in R.orbits)), set in (:R, :W, :S)
        cs = _hd_usable(_hd_pick([o for o in R.orbits if o.cell == c], (set,)))
        isempty(cs) && continue
        x, F = hd_cdf_edges(_hd_hist(cs), lo, hi)
        append!(rows, [[c, set, x[i], F[i]] for i in eachindex(x)])
    end
    return _hd_table(["cell", "set", "log10 theta", "share below"], rows, "no orbit with CLV angles")
end
