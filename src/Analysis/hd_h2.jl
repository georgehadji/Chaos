# Study p3-higher-dimensions-2 (Amendment D136): H2a, H2b (E96) and H2c (E97).

const HD_REF_ARM = "KahanLi,8,1/40"                                       # E96: reference integrator
const HD_EST = ("L1", "L3", "L4", "L4b")                                  # E96: estimators of E_eff, with the order 4 continuous QR
const HD_KL = ("KahanLi,8,1/10", "KahanLi,8,1/20", "KahanLi,8,1/40")      # E97: the three steps
const HD_PEFRL = "PEFRL,,1/20"                                            # E97: rho_int
const HD_QS = (2, 4)

_hd_R(o) = o.d[:sigma_h2] / o.d[(:end, "L5")][1]
_hd_medR(s) = median_of(Float64[_hd_R(o) for o in s[1]])

function hd_h2a!(S, orbits, p)
    mw, ratio = Dict{String, Symbol}(), Dict{String, Symbol}()
    for fam in HD_FAMILIES
        os = _hd_fam(orbits, fam)
        W, Sx, R = (_hd_pick(os, (x,), (:sigma_h2,)) for x in (:W, :S, :R))
        r = _hd_boot!(S, "M_W", fam, "W", _hd_medR, (W,), ("W",), p.m_h[2], p)
        mw[fam] = _hd_apply((s, lo, hi) -> hd_two(s, lo, hi, p.m_w), r, [length(W)], p)
        q = _hd_boot!(S, "M_ratio", fam, "W/S", _hd_qratio(_hd_R), (W, Sx), ("W", "S"), p.m_h[2], p)
        ratio[fam] = _hd_apply((s, lo, hi) -> hd_two(s, lo, hi, p.m_ratio), q, [length(W), length(Sx)], p)
        for (part, flag) in HD_W_PARTS
            _hd_boot!(S, "M_W", fam, "W", _hd_medR, (filter(flag, W),), (part,), p.m_h[2], p; variant = part)
            _hd_boot!(S, "M_ratio", fam, "W/S", _hd_qratio(_hd_R), (filter(flag, W), Sx), (part, "S"), p.m_h[2], p; variant = part)
        end
        _hd_stat!(S, "sigma_median", fam, "R", "all", isempty(R) ? nothing : median_of(Float64[o.d[:sigma_h2] for o in R]), nothing, length(R))
    end
    return [_hd_rule("H2a M_W", mw, p), _hd_rule("H2a M_W/M_S", ratio, p)]
end

# The integrator arms present in the data other than the reference.
_hd_arms(os) = sort!(unique(k[2] for o in os for k in keys(o.d) if k isa Tuple && k[1] === :int && k[2] != HD_REF_ARM))

# One row per orbit: the arm, the null arm and the reference, then the estimator differences (paired).
function _hd_h2b_rows(os, p)
    keys_ = vcat([(:int, p.effect_arm), (:int, p.null_arm), (:int, HD_REF_ARM), (:cqrtf, 4), (:tf, "L5")], [(:tf, m) for m in HD_EST])
    return [vcat(o.d[(:int, p.effect_arm)], o.d[(:int, p.null_arm)], o.d[(:int, HD_REF_ARM)], [o.d[(:tf, m)] - o.d[(:tf, "L5")] for m in HD_EST], o.d[(:cqrtf, 4)] - o.d[(:tf, "L5")])
            for o in os if _hd_has(o, keys_)]
end

function _hd_h2b_set!(S, set, os, p)
    rows = _hd_h2b_rows(os, p)
    m, name = p.m_h[2], string(set)
    stats = (d = s -> _hd_mean([r[1] - r[3] for r in s[1]]), d0 = s -> _hd_mean([r[2] - r[3] for r in s[1]]),
             E = s -> maximum(abs(_hd_mean([r[j] for r in s[1]])) for j in 4:8))
    # one resample serves d, d_0 and E_eff: the three share the stream label of d (E96)
    boot(item, f) = begin
        b = hd_bootstrap(f, (rows,), (hd_stream_label("d", "F3", name, "all"),), p; m = m)
        value = isempty(rows) ? nothing : f((rows,))
        iv = b.lo === nothing ? nothing : (b.lo, b.hi)
        _hd_stat!(S, item, "F3", name, "all", value, iv, length(rows))
        iv
    end
    d, d0, e = boot("d", stats.d), boot("d0", stats.d0), boot("E_eff", stats.E)
    (hd_decidable([length(rows)], p) && d !== nothing && d0 !== nothing && e !== nothing) || return :not_decidable
    return hd_h2b(d, d0, e[2], _hd_mean([r[3] for r in rows]), p)
end

# Reported: m_a of every arm, d of the other arms, E_eff of order 2 and the slope of ln |d| against ln h per method.
function _hd_h2b_reported!(S, set, os, p)
    name, m = string(set), p.m_h[2]
    arms = _hd_arms(os)
    for a in vcat(arms, HD_REF_ARM)
        have = [o for o in os if haskey(o.d, (:int, a))]
        _hd_stat!(S, "m_a", "F3", name, a, isempty(have) ? nothing : _hd_mean([o.d[(:int, a)] for o in have]), nothing, length(have))
    end
    pairs_(a) = [o.d[(:int, a)] - o.d[(:int, HD_REF_ARM)] for o in os if _hd_has(o, ((:int, a), (:int, HD_REF_ARM)))]
    for a in arms
        a == p.effect_arm || _hd_boot!(S, "d", "F3", name, s -> _hd_mean(s[1]), (pairs_(a),), (name,), m, p; variant = a)
    end
    two = [o.d[(:cqrtf, 2)] - o.d[(:tf, "L5")] for o in os if _hd_has(o, ((:cqrtf, 2), (:tf, "L5")))]
    _hd_boot!(S, "E_eff_order2", "F3", name, s -> abs(_hd_mean(s[1])), (two,), (name,), m, p)
    for method in unique(first(split(a, ',')) for a in arms)
        mine = [a for a in arms if first(split(a, ',')) == method]
        keys_ = vcat([(:int, a) for a in mine], (:int, HD_REF_ARM))
        rows = [Float64[o.d[k] for k in keys_] for o in os if _hd_has(o, keys_)]
        slope(s) = begin
            d = [abs(_hd_mean([r[j] - r[end] for r in s[1]])) for j in eachindex(mine)]
            length(d) >= 2 && all(>(0), d) ? hd_slope(log.(_hd_step.(mine)), log.(d)) : nothing
        end
        _hd_boot!(S, "slope_dev", "F3", name, slope, (rows,), (name,), m, p; variant = String(method))
    end
end

function hd_h2b!(S, orbits, p)
    sets = Dict{String, Symbol}()
    for set in (:W, :S)
        os = _hd_pick(_hd_fam(orbits, "F3"), (set,))
        sets[string(set)] = _hd_h2b_set!(S, set, os, p)
        _hd_h2b_reported!(S, set, os, p)
    end
    return _hd_rule("H2b", sets, p; min_families = 1)
end

# b_q(h) of E97 for one orbit on the orbit of integrator g at time tag.
_hd_b(o, q, g, tag) = maximum(abs.(o.d[(:hc, q, g, tag)] .- o.d[(:hc, :L5, g, tag)]))
_hd_bkeys(q, gs, tag) = vcat([(:hc, q, g, tag) for g in gs], [(:hc, :L5, g, tag) for g in gs])

# Slope of ln median b_q on ln h over the three steps; rows hold b_q at the three steps.
function _hd_bslope(s)
    med = [median_of(Float64[r[j] for r in s[1]]) for j in 1:3]
    return all(>(0), med) ? hd_slope([log(_hd_step(g)) for g in HD_KL], log.(med)) : nothing
end

# The statistics of one set of F3 at time tag; the verdicts (slope q = 2, slope q = 4, rho_int) are those of the pooled set.
function _hd_h2c_set!(S, set, os, tag, p)
    m, variant = p.m_h[2], tag === :Tc ? "all" : "reported_time"
    out = Symbol[]
    for q in HD_QS
        rows = [[_hd_b(o, q, g, tag) for g in HD_KL] for o in os if _hd_has(o, _hd_bkeys(q, HD_KL, tag))]
        r = _hd_boot!(S, "slope_$q", "F3", set, _hd_bslope, (rows,), (set,), m, p; variant = variant)
        push!(out, _hd_apply((s, lo, hi) -> hd_single(lo, hi, q - p.slope_margin), r, [length(rows)], p))
        for (j, g) in enumerate(HD_KL)
            _hd_stat!(S, "b_$q", "F3", set, string(g, variant == "all" ? "" : " reported_time"), isempty(rows) ? nothing : median_of([x[j] for x in rows]), nothing, length(rows))
        end
    end
    gs = (HD_PEFRL, HD_KL[2])
    rows = [[_hd_b(o, 4, g, tag) for g in gs] for o in os if _hd_has(o, _hd_bkeys(4, gs, tag))]
    ratio(s) = (den = median_of([r[2] for r in s[1]]); den > 0 ? median_of([r[1] for r in s[1]]) / den : nothing)
    r = _hd_boot!(S, "rho_int", "F3", set, ratio, (rows,), (set,), m, p; variant = variant)
    push!(out, _hd_apply((s, lo, hi) -> hd_band(lo, hi, p.rho_int_band), r, [length(rows)], p))
    return out
end

function hd_h2c!(S, orbits, p)
    f3 = [o for o in _hd_fam(orbits, "F3") if o.label !== nothing]          # every labelled start, U included (P145)
    pooled = _hd_h2c_set!(S, "all", f3, :Tc, p)
    _hd_h2c_set!(S, "all", f3, :Tr, p)
    for set in (:R, :W, :S, :U), tag in (:Tc, :Tr)
        _hd_h2c_set!(S, string(set), _hd_pick(f3, (set,)), tag, p)
    end
    rules = [_hd_rule(name, Dict("all" => v), p; min_families = 1) for (name, v) in zip(("H2c slope 2", "H2c slope 4", "H2c rho_int"), pooled)]
    return _hd_verdict_of(rules)
end
