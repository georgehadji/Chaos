# Study p3-higher-dimensions-2 (Amendment D136): the parameter table of E88. The module owns no scientific threshold: every number comes from this table, which
# transcribes the preregistration. The quote checks are those of D89 E22.

const HD_SLUG = "p3-higher-dimensions-2"

const HD_PARAM_KEYS = (:N_1, :t_scr, :n_h2, :N_c, :b_primary, :budgets, :T_f_integrator, :T_c, :T_c_reported, :slope_window, :detect_from, :detect_fraction,
    :regular_ratio, :chaotic_ratio, :phi_min, :phi_factor, :weak_growth, :weak_quantile_fraction, :min_set, :min_families, :unstable_fraction,
    :zeta, :ratio_chaotic, :floor_factor, :gali_orders,
    :delta_qr_max, :f_min, :agree_tol, :conv_tol, :conv_floor, :q_agr,
    :m_w, :m_ratio, :effect_factor, :null_band, :slope_margin, :rho_int_band, :effect_arm, :null_arm,
    :u, :a_min_max, :q_det, :slope_tol, :pattern_min, :h3c_n,
    :rp4_bands, :rp4_rate_tol, :rp4_share,
    :bootstrap_resamples, :bootstrap_seed, :m_h, :undefined_max)

const HD_INT_KEYS = (:N_1, :t_scr, :n_h2, :N_c, :b_primary, :detect_from, :min_set, :min_families, :bootstrap_resamples, :bootstrap_seed)
const HD_INTVEC_KEYS = (:budgets, :slope_window, :gali_orders, :h3c_n, :m_h)
const HD_STR_KEYS = (:effect_arm, :null_arm)
const HD_PAIR_KEYS = (:q_agr, :m_w, :m_ratio, :rho_int_band, :u, :q_det)          # two reals
const HD_UNIT_KEYS = (:detect_fraction, :weak_growth, :weak_quantile_fraction, :unstable_fraction, :f_min, :agree_tol, :conv_tol, :conv_floor, :null_band, :a_min_max,
                      :pattern_min, :rp4_share, :undefined_max)                    # inside (0, 1]

_hd_real(x) = x isa Real && !(x isa Bool) && isfinite(x)

function _hd_value(path, k::Symbol, v)
    bad(what) = _p2err(path, k, "needs $what, got $(repr(v))")
    if k in HD_INT_KEYS
        _isint(v) && v >= (k === :bootstrap_seed ? 0 : 1) || bad("a positive integer")
        return Int(v)
    elseif k in HD_INTVEC_KEYS
        v isa AbstractVector && !isempty(v) && all(x -> _isint(x) && x >= 1, v) || bad("a non-empty list of positive integers")
        k === :slope_window && !(length(v) == 2 && v[1] < v[2]) && bad("two increasing integers")
        k === :m_h && length(v) != 3 && bad("three integers")
        k === :budgets && !(issorted(v) && allunique(v)) && bad("increasing integers")
        k === :gali_orders && v != [2, 3, 4] && bad("the orders 2, 3, 4")          # the stored series hold GALI_2 to GALI_4
        return Int[x for x in v]
    elseif k in HD_STR_KEYS
        v isa AbstractString && !isempty(v) || bad("a text")
        return String(v)
    elseif k in HD_PAIR_KEYS
        v isa AbstractVector && length(v) == 2 && all(x -> _hd_real(x) && x > 0, v) || bad("two positive numbers")
        return Float64[x for x in v]
    elseif k === :rp4_bands
        v isa AbstractVector && length(v) == 3 && all(b -> b isa AbstractVector && length(b) == 2 && all(_hd_real, b) && b[1] < b[2], v) || bad("three pairs (lower, upper)")
        return [Float64[b...] for b in v]
    end
    _hd_real(v) && v > 0 && (!(k in HD_UNIT_KEYS) || v <= 1) || bad(k in HD_UNIT_KEYS ? "a number inside (0, 1]" : "a positive number")
    return Float64(v)
end

function _hd_entry(path, k::Symbol, e)
    e isa AbstractDict && haskey(e, "value") || _p2err(path, k, "must be a table with value, section and quote or machine")
    text(f) = get(e, f, nothing) isa AbstractString && !isempty(e[f])
    text("section") || _p2err(path, k, "has no section text")
    machine = get(e, "machine", false)
    machine isa Bool || _p2err(path, k, "has a machine field that is not true or false")
    machine || (text("quote") && text("text")) || _p2err(path, k, "has neither machine = true nor a quote with its text")
    return (value = _hd_value(path, k, e["value"]), section = String(e["section"]), machine = machine,
            qtext = machine ? "" : String(e["quote"]), text = machine ? "" : String(e["text"]))
end

function _hd_quotes(path, entries, prereg)
    secs = _p2_sections(read(prereg, String))
    for k in HD_PARAM_KEYS
        e = entries[k]
        e.machine && continue
        haskey(secs, e.section) || _p2err(path, k, "names the section \"$(e.section)\", which the preregistration does not have")
        occursin(replace(e.qtext, "\r\n" => "\n"), secs[e.section]) || _p2err(path, k, "has a quote that does not occur in the section \"$(e.section)\"")
        occursin(e.text, e.qtext) || _p2err(path, k, "has the text \"$(e.text)\", which does not occur in its quote")
        e.value isa AbstractVector{<:AbstractVector} || _p2_same_number(path, k, e.text, e.value)
    end
end

"""
    hd_read_params(path; prereg) -> NamedTuple

The 52 keys of study `$HD_SLUG` (E88), typed and range checked, each quote checked against its section of `prereg`. An `ArgumentError` names the key.
"""
function hd_read_params(path::AbstractString; prereg::AbstractString)
    isfile(path) || _fail("parameter file $path does not exist")
    isfile(prereg) || _fail("preregistration $prereg does not exist")
    d = _p2_parse(path)
    unknown = sort!([k for k in keys(d) if !(Symbol(k) in HD_PARAM_KEYS)])
    missing_ = [string(k) for k in HD_PARAM_KEYS if !haskey(d, string(k))]
    isempty(unknown) && isempty(missing_) || _fail("parameter file $path: unknown key $(join(unknown, ", ")); missing key $(join(missing_, ", "))")
    entries = Dict(k => _hd_entry(path, k, d[string(k)]) for k in HD_PARAM_KEYS)
    _hd_quotes(path, entries, prereg)
    return NamedTuple{HD_PARAM_KEYS}(Tuple(entries[k].value for k in HD_PARAM_KEYS))
end
