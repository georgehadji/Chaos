# Study p3-higher-dimensions-2 (Amendment D136): the collection of statistics and verdicts, and the two shapes every rule takes (fraction with its exact interval,
# statistic with its bootstrap interval).

_hd_mean(v) = sum(v) / length(v)

function _hd_stat!(S, item, family, set, variant, value, iv, n)
    push!(S, (item = item, family = family, set = set, variant = variant, value = value, lo = iv === nothing ? nothing : iv[1], hi = iv === nothing ? nothing : iv[2], n = n))
    return nothing
end

# A fraction of orbits (E94): exact interval at level 1 - 0.05 / m_H; `rule(value, lo, hi)`; decidable with min_set orbits.
function _hd_frac!(S, item, family, set, flags, m, rule, p; variant = "all")
    n = length(flags)
    x = count(flags)
    n == 0 && (_hd_stat!(S, item, family, set, variant, nothing, nothing, 0); return :not_decidable)
    iv = hd_exact_interval(x, n, 0.05 / m)
    _hd_stat!(S, item, family, set, variant, x / n, iv, n)
    return hd_decidable([n], p) ? rule(x / n, iv[1], iv[2]) : :not_decidable
end

# Any other statistic: percentile bootstrap. `sets` are the orbit rows, `names` their set names in the stream labels.
function _hd_boot!(S, item, family, set, stat, sets, names, m, p; variant = "all")
    n = any(isempty, sets) ? 0 : sum(length, sets)
    value = n == 0 ? nothing : stat(sets)
    b = hd_bootstrap(stat, sets, map(s -> hd_stream_label(item, family, s, variant), names), p; m = m)
    iv = value === nothing || b.lo === nothing ? nothing : (b.lo, b.hi)
    _hd_stat!(S, item, family, set, variant, value, iv, n)
    return (value = value, iv = iv, n = n)
end

# A rule on a bootstrap result: not decidable without min_set orbits in every set or without an interval.
_hd_apply(rule, r, counts, p) = hd_decidable(counts, p) && r.iv !== nothing ? rule(r.value, r.iv[1], r.iv[2]) : :not_decidable

# A sub-rule over its families (or sets), with the combined verdict (E93).
function _hd_rule(name, fams, p; min_families = p.min_families)
    return (name = name, verdict = hd_combine(collect(values(fams)), p; min_families = min_families), families = fams)
end
_hd_verdict_of(rules) = (verdict = hd_hypothesis([r.verdict for r in rules]), rules = rules)
