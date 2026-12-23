# Study p3-higher-dimensions-2 (Amendment D136): helpers of the tables and T1 to T5 (E101, "Analysis plan"). Intervals and verdicts are at family level; the rows by
# cell and by N hold point values.

_hd_cell_text(x) = x === nothing ? "-" : x isa AbstractVector ? join(_hd_cell_text.(x), " ") : _fmt(x)

# A table, or one line with the reason why it is empty.
_hd_table(cols, rows, reason = "no orbit with the needed values") =
    isempty(rows) ? ["Not filled: $reason."] : md_table(cols, [_hd_cell_text.(r) for r in rows])

# Families, cells and N of the run, as (label, orbits).
function _hd_groups(os)
    g = [(f, _hd_fam(os, f)) for f in HD_FAMILIES]
    append!(g, [(c, [o for o in os if o.cell == c]) for c in sort!(unique(o.cell for o in os))])
    append!(g, [("N=$n", [o for o in os if o.N == n]) for n in sort!(unique(o.N for o in os))])
    return g
end

_hd_median(v) = isempty(v) ? nothing : median_of(Float64.(v))
_hd_share(x, n) = n == 0 ? nothing : x / n

# The statistics of the given items, with their intervals.
function _hd_stat_table(S, items)
    rows = [[s.item, s.family, s.set, s.variant, s.value, s.lo, s.hi, s.n] for s in S if s.item in items]
    return _hd_table(["statistic", "family", "set", "variant", "value", "lo", "hi", "n"], rows)
end

_hd_rho(o) = o.label === nothing ? :excluded : o.label.rho

function _hd_counts(os)
    n(s) = count(o -> o.label !== nothing && o.label.set === s, os)
    return (R = n(:R), W = n(:W), S = n(:S), U = n(:U), W1 = count(o -> o.label !== nothing && o.label.W1, os), W2 = count(o -> o.label !== nothing && o.label.W2, os),
            excluded = count(o -> o.label === nothing, os))
end

function _hd_t1(R)
    cells = sort!(unique(o.cell for o in R.orbits))
    man = R.panel.manifest["cell"]
    rows = Vector{Any}[]
    for c in cells, class in sort!(unique(o.class for o in R.orbits if o.cell == c))
        os = [o for o in R.orbits if o.cell == c && o.class == class]
        info = get(get(man[c], "class", Dict()), class, Dict())
        push!(rows, [c, class, length(os), get(info, "status", nothing), count(o -> _hd_rho(o) === :R, os), count(o -> _hd_rho(o) === :C, os), count(o -> _hd_rho(o) === :U, os),
                     count(o -> _hd_rho(o) === :excluded, os)])
    end
    lines = ["Counts per cell and design class (status of the panel draw where the panel records it) against rho (confusion table).", ""]
    append!(lines, _hd_table(["cell", "design class", "orbits", "draw", "rho R", "rho C", "rho U", "excluded"], rows))
    append!(lines, ["", "Cell quantile Lambda and screening count of ambiguous starts:", ""])
    append!(lines, _hd_table(["cell", "Lambda", "ambiguous"], [[c, man[c]["Lambda_q"], get(man[c], "ambiguous", nothing)] for c in cells]))
    append!(lines, ["", "Set sizes:", ""])
    append!(lines, _hd_table(["group", "R", "W", "S", "U", "W1", "W2", "excluded"], [vcat(g, collect(values(_hd_counts(os)))) for (g, os) in _hd_groups(R.orbits)]))
    return lines
end

function _hd_t2(R)
    lines = ["Gate: largest |lambda_i(N_1) - exact_i| per control and method; bound $(R.bound).", ""]
    append!(lines, _hd_table(["control", "kind", "method", "largest error"], [[c.id, c.kind, c.method, c.error] for c in R.controls], "the panel holds no control"))
    a, b = R.rp4.a, R.rp4.b
    append!(lines, ["", "RP4: $(R.rp4.verdict). RP1 to RP3 are removed by study Amendment A1.", ""])
    append!(lines, _hd_table(["part", "passing", "orbits", "share", "verdict"],
                             [["RP4a regular slopes in the bands", a.passed, a.n, a.share, a.verdict], ["RP4b decay rates", b.passed, b.n, b.share, b.verdict]]))
    l = R.rp4.lambda
    append!(lines, ["", "Chaotic orbits of Y3 and y4-n2-w without a fit: $(R.rp4.no_fit).", "",
                    "Measured lambda_1 and lambda_2 of y4-n2-w (medians over its $(l.n) chaotic orbits, est1 L5 at N_1) beside 0.07 and 0.008 of the source:", ""])
    append!(lines, _hd_table(["exponent", "median", "source"], [["lambda_1", l.median_1, 0.07], ["lambda_2", l.median_2, 0.008]]))
    return lines
end

function _hd_t3(R)
    lines = ["Delta_QR (H1a) and the L1 against L5 difference of lambda_1 (H1b) on rho R and C.", ""]
    append!(lines, _hd_stat_table(R.S, ("f_a", "f_b")))
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), (name, key) in (("Delta_QR", :dqr), ("L1-L5", :db))
        have = _hd_chaotic_or_regular(os, (key,))
        isempty(have) && continue
        worst = have[argmax([o.d[key] for o in have])]
        push!(rows, [g, name, length(have), length(_hd_chaotic_or_regular(os, ())), _hd_share(count(o -> o.d[key] <= R.p.delta_qr_max, have), length(have)), worst.d[key], worst.id])
    end
    append!(lines, ["", "By group (orbits with values, of the orbits of rho R or C):", ""])
    append!(lines, _hd_table(["group", "metric", "with values", "of", "pass share", "worst", "worst orbit"], rows))
    return lines
end

function _hd_t4(R)
    lines = ["Agreement time n_agr and its ratio Q_agr (H1c); n_conv and Q_conv of the old text are reported.", ""]
    append!(lines, _hd_stat_table(R.S, ("Q_agr", "Q_conv")))
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), (name, keep) in (("W", o -> o.label.set === :W), ("S", o -> o.label.set === :S), ("W1", o -> o.label.W1), ("W2", o -> o.label.W2))
        have = [o for o in os if o.label !== nothing && keep(o) && haskey(o.d, :nagr)]
        isempty(have) && continue
        push!(rows, [g, name, length(have), _hd_median([o.d[:nagr].n for o in have]), _hd_share(count(o -> !o.d[:nagr].reached, have), length(have)),
                     _hd_median([o.d[:nconv] for o in have])])
    end
    append!(lines, ["", "By group:", ""])
    append!(lines, _hd_table(["group", "set", "orbits", "median n_agr", "share never agreeing", "median n_conv"], rows))
    return lines
end

function _hd_t5(R)
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), m in HD_DISCRETE, set in (:R, :W, :S, :U)
        have = [o.d[(:pair, m)] for o in _hd_pick(os, (set,), ((:pair, m),))]
        isempty(have) && continue
        with = [x for x in have if x.max !== nothing && x.threshold !== nothing]
        push!(rows, [g, m, set, length(have), _hd_median([x.eps for x in have]), isempty(with) ? nothing : maximum(x.max for x in with),
                     _hd_share(count(x -> x.max > x.threshold, with), length(with))])
    end
    lines = ["Pairing residual eps_pair at N_1 (from the stored spectrum), its running maximum and the share above the threshold of the diagnostics.", ""]
    append!(lines, _hd_table(["group", "method", "set", "orbits", "median eps_pair(N_1)", "largest running maximum", "share above threshold"], rows))
    return lines
end
