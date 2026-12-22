# Study p3-higher-dimensions-2 (Amendment D136): H1 (E95).

_hd_qratio(key) = s -> median_of(Float64[key(o) for o in s[1]]) / median_of(Float64[key(o) for o in s[2]])

function _hd_h1c!(S, fam, os, p)
    W, Sx = _hd_pick(os, (:W,), (:nagr,)), _hd_pick(os, (:S,), (:nagr,))
    m = p.m_h[1]
    r = _hd_boot!(S, "Q_agr", fam, "W/S", _hd_qratio(o -> o.d[:nagr].n), (W, Sx), ("W", "S"), m, p)
    v = _hd_apply((s, lo, hi) -> hd_two(s, lo, hi, p.q_agr), r, [length(W), length(Sx)], p)
    for (part, flag) in HD_W_PARTS
        _hd_boot!(S, "Q_agr", fam, "W/S", _hd_qratio(o -> o.d[:nagr].n), (filter(flag, W), Sx), (part, "S"), m, p; variant = part)
    end
    _hd_boot!(S, "Q_conv", fam, "W/S", _hd_qratio(o -> o.d[:nconv]), (W, Sx), ("W", "S"), m, p)
    return v
end

function hd_h1!(S, orbits, p)
    a, b, c = Dict{String, Symbol}(), Dict{String, Symbol}(), Dict{String, Symbol}()
    for fam in HD_FAMILIES
        os = _hd_fam(orbits, fam)
        for (dict, item, key) in ((a, "f_a", :dqr), (b, "f_b", :db))
            flags = Bool[o.d[key] <= p.delta_qr_max for o in _hd_chaotic_or_regular(os, (key,))]
            dict[fam] = _hd_frac!(S, item, fam, "RC", flags, p.m_h[1], (s, lo, hi) -> hd_single(lo, hi, p.f_min), p)
        end
        c[fam] = _hd_h1c!(S, fam, os, p)
    end
    return _hd_verdict_of([_hd_rule("H1a", a, p), _hd_rule("H1b", b, p), _hd_rule("H1c", c, p)])
end
