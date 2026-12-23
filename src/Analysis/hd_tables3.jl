# Study p3-higher-dimensions-2 (Amendment D136): T13 to T15 (H4, cost, flags) and the figure data F1 to F4.

const HD_H4_Q = (0.01, 0.1, 0.5, 0.9)                 # E100: quantiles of the pooled histogram

# Counts "value:orbits" of an integer per orbit.
_hd_tally(v) = isempty(v) ? nothing : join(["$k:$(count(==(k), v))" for k in sort!(unique(v))], ", ")

_hd_hist(cs) = reduce(+, (c.hist for c in cs))
_hd_usable(os) = [o.d[:clv] for o in os if haskey(o.d, :clv) && o.d[:clv].count > 0]

function _hd_h4_row(g, set, os, R)
    cs = _hd_usable(os)
    lost(k) = count(o -> get(o.d, :clvlost, nothing) === k, os)
    head = Any[g, set, length(os), count(o -> haskey(o.d, :clv), os), count(o -> haskey(o.d, :clv) && o.d[:clv].kept, os), lost(:pilot), lost(:other)]
    isempty(cs) && return vcat(head, fill(nothing, 10))
    lo, hi = R.hist_range
    h = _hd_hist(cs)
    total = sum(c.count for c in cs)
    est1 = [count(>=(R.p.unstable_fraction * o.d[(:end, "L5")][1]), o.d[(:end, "L5")]) for o in os if haskey(o.d, :clv) && haskey(o.d, (:end, "L5"))]
    return vcat(head, Any[hd_hist_quantile(h, lo, hi, q) for q in HD_H4_Q],
                Any[hd_cdf_slope(h, lo, hi), sum(c.below[1] for c in cs) / total, sum(c.below[2] for c in cs) / total,
                    _hd_tally([c.unstable for c in cs if c.unstable !== nothing]), _hd_tally(est1), count(c -> c.capped, cs)])
end

function _hd_t13(R)
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), set in (:W, :S, :R)
        mine = _hd_pick(os, (set,))
        isempty(mine) || push!(rows, _hd_h4_row(g, set, mine, R))
    end
    lines = ["Angle theta_min between the unstable and the stable CLV spans (H4, descriptive; no rule). Quantiles from the pooled histogram, shares below 1e-2 and 1e-3 from the stored counts.",
             "`kept` counts orbits kept from a failed clv chunk (E91).", ""]
    append!(lines, _hd_table(["group", "set", "orbits", "with angles", "kept", "lost: pilot", "lost: other", "q1", "q10", "q50", "q90", "slope", "below 1e-2", "below 1e-3",
                              "unstable set (pilot)", "unstable set (est1)", "cap bound"], rows, "no labelled orbit"))
    return lines
end

function _hd_t14(R)
    acc = Dict{Tuple{String, String}, Tuple{Float64, Float64}}()
    for e in R.man["chunks"], a in e["arms"]
        s, n = get(acc, (String(a), String(first(split(e["cell"], ':')))), (0.0, 0.0))
        acc[(String(a), String(first(split(e["cell"], ':'))))] = (s + e["thread_seconds"], n + e["steps"])
    end
    ns(k) = acc[k][2] > 0 ? 1e9 * acc[k][1] / acc[k][2] : nothing
    Ns = Dict(o.cell => o.N for o in R.orbits)
    rows = [[a, c, get(Ns, c, nothing), acc[(a, c)][1], acc[(a, c)][2], ns((a, c))] for (a, c) in sort!(collect(keys(acc)))]
    lines = ["Cost from the manifest: thread nanoseconds per orbit-step by arm and cell.", ""]
    append!(lines, _hd_table(["arm", "cell", "N", "thread seconds", "orbit-steps", "thread ns per orbit-step"], rows, "the manifest has no chunk"))
    ratios = Vector{Any}[]
    for (a, c) in sort!(collect(keys(acc)))
        startswith(a, "cqr") || continue
        base = ("est2_l4b_f", c)
        x, y = ns((a, c)), haskey(acc, base) ? ns(base) : nothing
        push!(ratios, [c, "$a / $(base[1])", x !== nothing && y !== nothing && y > 0 ? x / y : "undefined (thread seconds are zero or the arm is absent)"])
    end
    append!(lines, ["", "Cost ratio of the continuous QR arm (both orders) over discrete RGS:", ""])
    append!(lines, _hd_table(["cell", "ratio", "value"], ratios, "no continuous QR arm"))
    append!(lines, ["", "K19 record: threads of the manifest $(join(["$k = $v" for (k, v) in sort!(collect(R.man["threads"]))], ", ")); run block k19 = $(R.k19)."])
    return lines
end

function _hd_t15(R)
    flags = Dict{Tuple{String, String}, Int}()
    for e in R.man["chunks"], (f, ids) in e["flags"], a in e["arms"]
        isempty(ids) || (flags[(String(a), String(f))] = get(flags, (String(a), String(f)), 0) + length(ids))
    end
    lines = ["Flag counts of the chunk entries (orbit items):", ""]
    append!(lines, _hd_table(["arm", "flag", "count"], [[a, f, flags[(a, f)]] for (a, f) in sort!(collect(keys(flags)))], "no orbit is flagged"))
    append!(lines, ["", "Failed chunks (an orbit of one has no value for its item; `kept` for H4):", ""])
    append!(lines, _hd_table(["arm", "cell", "kept orbits"], [[join(c.arms, " "), c.cell, isempty(c.kept) ? nothing : c.kept] for c in R.failed_chunks], "no chunk failed"))
    out = [o.id for o in R.orbits if o.label === nothing]
    append!(lines, ["", "Excluded orbits (no est1 L5 item, no label): " * (isempty(out) ? "none" : join(out, ", ")), "", "Orbits without the values of a statistic:", ""])
    keys_ = (("Delta_QR", :dqr), ("L1-L5", :db), ("est2 (all members)", :nagr), ("ind4 slopes", :slopes), ("SALI verdicts", (:verd, :GALI_2)), ("GALI verdicts", (:verd, :GALI_3)),
             ("LE verdicts", (:verd, :LE)), ("clv angles", :clv))
    rows = [vcat(Any[name], Any[count(o -> o.label !== nothing && !haskey(o.d, k), _hd_fam(R.orbits, f)) for f in HD_FAMILIES]) for (name, k) in keys_]
    f3 = (("hint, reference arm", (:int, HD_REF_ARM)), ("hint, effect arm", (:int, R.p.effect_arm)), ("hint, null arm", (:int, R.p.null_arm)), ("cqr4 at T_f", (:cqrtf, 4)), ("cqr2 at T_f", (:cqrtf, 2)),
          [("hcqr order $q, $g", (:hc, q, g, :Tc)) for q in HD_QS for g in HD_KL]..., ("hcqr order 4, $HD_PEFRL", (:hc, 4, HD_PEFRL, :Tc)))
    append!(rows, [Any[name, nothing, nothing, count(o -> o.label !== nothing && !haskey(o.d, k), _hd_fam(R.orbits, "F3"))] for (name, k) in f3])
    clv(name, f) = push!(rows, vcat(Any[name], Any[count(o -> o.label !== nothing && f(o.d), _hd_fam(R.orbits, x)) for x in HD_FAMILIES]))
    clv("clv kept from a failed chunk", d -> haskey(d, :clv) && d[:clv].kept)
    clv("clv lost: pilot", d -> get(d, :clvlost, nothing) === :pilot)
    clv("clv lost: other", d -> get(d, :clvlost, nothing) === :other)
    append!(lines, _hd_table(["quantity", HD_FAMILIES...], rows))
    return lines
end
