# Study p3-higher-dimensions-2 (Amendment D136): H3 (E98, E99) and the reproduction check RP4 (E100).

# The smallest pairwise agreement of the verdict rows.
_hd_amin(s) = minimum(count(r -> r[i] === r[j], s[1]) / length(s[1]) for i in eachindex(s[1][1]) for j in (i + 1):length(s[1][1]))

function _hd_h3a!(S, fam, os, p)
    I = _hd_indicators(fam)
    decided(set, keep = o -> true) = [r for r in (_hd_row(o, I, p.b_primary) for o in filter(keep, _hd_pick(os, (set,), _hd_vkeys(I)))) if all(_decided, r)]
    D = decided(:W)
    split_(rows) = Bool[!all(==(r[1]), r) for r in rows]
    u = _hd_frac!(S, "U", fam, "W", split_(D), p.m_h[3], (s, lo, hi) -> hd_two(s, lo, hi, p.u), p)
    _hd_frac!(S, "U", fam, "S", split_(decided(:S)), p.m_h[3], (s, lo, hi) -> :reported, p)            # negative control
    r = _hd_boot!(S, "A_min", fam, "W", _hd_amin, (D,), ("W",), p.m_h[3], p)
    for (part, flag) in HD_W_PARTS
        rows = decided(:W, flag)
        _hd_frac!(S, "U", fam, "W", split_(rows), p.m_h[3], (s, lo, hi) -> :reported, p; variant = part)
        _hd_boot!(S, "A_min", fam, "W", _hd_amin, (rows,), (part,), p.m_h[3], p; variant = part)
    end
    return (u, _hd_apply((s, lo, hi) -> hd_upper(lo, hi, p.a_min_max), r, [length(D)], p))
end

# t_det of every indicator of one orbit, censored values included (E99).
_hd_times(o, I, p) = Float64[hd_t_det(o.d[(:verd, X)].t, o.d[(:verd, X)].v, o.label.rho, hd_n_c(X, p), p).n for X in I]
_hd_cens(I, p) = Dict(X => Float64(floor(Int, hd_n_c(X, p) * p.detect_fraction)) for X in I)
_hd_medians(rows, I) = Dict(X => median_of([r[j] for r in rows]) for (j, X) in enumerate(I))

function _hd_h3b!(S, fam, os, p)
    I = _hd_indicators(fam)
    cens = _hd_cens(I, p)
    rows = [_hd_times(o, I, p) for o in _hd_pick(os, (:S,), _hd_vkeys(I))]
    q(s; replicate = true) = hd_q_det(_hd_medians(s[1], I), cens; replicate = replicate)
    point = isempty(rows) ? nothing : q((rows,); replicate = false)
    b = hd_bootstrap(q, (rows,), (hd_stream_label("Q_det", fam, "S", "all"),), p; m = p.m_h[3])
    iv = point === nothing || b.lo === nothing ? nothing : (b.lo, b.hi)
    _hd_stat!(S, "Q_det", fam, "S", "all", point, iv, length(rows))
    return _hd_apply((s, lo, hi) -> hd_two(s, lo, hi, p.q_det), (value = point, iv = iv), [length(rows)], p)
end

_hd_passes(o, p) = o.d[:slopes] !== nothing && hd_pattern(o.d[:slopes], p)

function hd_h3!(S, orbits, p)
    u, amin, q, pat = (Dict{String, Symbol}() for _ in 1:4)
    for fam in HD_FAMILIES
        os = _hd_fam(orbits, fam)
        u[fam], amin[fam] = _hd_h3a!(S, fam, os, p)
        q[fam] = _hd_h3b!(S, fam, os, p)
        flags = Bool[_hd_passes(o, p) for o in _hd_pick(os, (:R,), (:slopes,)) if o.N in p.h3c_n]
        pat[fam] = _hd_frac!(S, "pattern", fam, "R", flags, p.m_h[3], (s, lo, hi) -> hd_single(lo, hi, p.pattern_min), p)
    end
    return _hd_verdict_of([_hd_rule("H3a U", u, p), _hd_rule("H3a A_min", amin, p), _hd_rule("H3b", q, p), _hd_rule("H3c", pat, p)])
end

_hd_in_bands(sl, p) = sl !== nothing && all(k -> p.rp4_bands[k][1] <= sl[k] <= p.rp4_bands[k][2], 1:3)

# RP4b: the predicted decay rate of GALI_k from the est1 L5 spectrum, and whether every fitted rate is within the tolerance.
function _hd_rate_pass(o, p)
    lam = o.d[(:end, "L5")]
    fitted = [(k + 1, r) for (k, r) in enumerate(o.d[:rates]) if r !== nothing]
    isempty(fitted) && return nothing
    return all(((k, r),) -> (pred = sum(lam[1] - lam[j] for j in 2:k); pred > 0 && abs(r / pred - 1) <= p.rp4_rate_tol), fitted)
end

function hd_rp4(orbits, p)
    os = [o for o in orbits if (o.fam == "Y3" || o.cell == "y4-n2-w") && o.label !== nothing]
    reg = _hd_pick(os, (:R,), (:slopes,))
    cha = _hd_pick(os, (:W, :S), (:rates,))
    a = count(o -> _hd_in_bands(o.d[:slopes], p), reg)
    fits = [x for x in (_hd_rate_pass(o, p) for o in cha) if x !== nothing]
    part(x, n) = (passed = x, n = n, share = n == 0 ? nothing : x / n, verdict = n == 0 ? "NOT_DECIDABLE" : x / n >= p.rp4_share ? "PASS" : "FAIL")
    A, B = part(a, length(reg)), part(count(fits), length(fits))
    verdict = "FAIL" in (A.verdict, B.verdict) ? "FAIL" : "NOT_DECIDABLE" in (A.verdict, B.verdict) ? "NOT_DECIDABLE" : "PASS"
    ref = [o.d[(:end, "L5")] for o in cha if o.cell == "y4-n2-w"]          # reported beside the values of the source (RP4)
    med(i) = isempty(ref) ? nothing : median_of(Float64[l[i] for l in ref])
    return (verdict = verdict, a = A, b = B, no_fit = length(cha) - length(fits), lambda = (n = length(ref), median_1 = med(1), median_2 = med(2)))
end
