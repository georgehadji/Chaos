# Panel input of the scheme `systems` (Amendment D125, R29): validation before any computation, every key required, none defaulted except the
# three of E0 (`seed`, `bigfloat_bits`, `tau`). The integrator tables of the cells and of the run block share `integrator_method` (E45).

const SYS_KINDS = ("froeschle", "chain", "henon_heiles")
const SYS_N_MAX = 25                       # largest chain of E44 (proposal P137)
const SYS_ESCAPE_ENERGY = 1 // 6           # the escape energy of the henon-heiles spec
const _SYS_TOP = ("scheme", "classes", "rules", "cell")
const _SYS_TOP_OPT = ("control", "seed", "bigfloat_bits", "tau")
const _SYS_RULES = ("ratio_regular_max", "ratio_chaotic_min", "ratio_weak_min", "floor_abs", "floor_log", "weak_fraction", "weak_quantile")
const _SYS_CELL_COMMON = ("id", "kind", "n_start", "scr_steps", "scr_tau", "scr_back", "quota", "d_fraction", "d_min")
const _SYS_CELL_KIND = Dict("froeschle" => ("nu", "kappa", "mu"), "chain" => ("N", "K", "eps", "boundary"),
                            "henon_heiles" => ("energy", "q2_lo", "q2_hi", "p2_lo", "p2_hi", "integrator"))
const _BASE_KEYS = Tuple(setdiff(union(_REQUIRED, _OPTIONAL), ("seed", "bigfloat_bits", "tau")))
const INTEGRATOR_METHODS = ("SymplecticEuler", "Leapfrog", "McLachlan2", "Ruth3", "ForestRuth", "PEFRL", "CalvoSanzSerna4", "Yoshida", "KahanLi", "SofroniouSpaletta10")
const _INTEGRATOR_SCHEMED = ("SymplecticEuler", "Leapfrog", "Yoshida", "KahanLi")

"""
    integrator_method(T, method, scheme) -> AbstractIntegrator

The catalog method `method` of the Integrators layer in the element type `T` (E45). `scheme` is the table choice: the ordering of the symplectic Euler (`DK`, `KD`) and of
the leapfrog (`DKD`, `KDK`), the Yoshida order and solution (`6A`: order 6, solution A), the Kahan-Li scheme (`6`, `8` or a name); `nothing` for the other methods.
"""
function integrator_method(::Type{T}, method::AbstractString, scheme) where {T}
    sch = scheme === nothing ? "" : String(scheme)
    method == "SymplecticEuler" && return SymplecticEuler(T, Symbol(sch))
    method == "Leapfrog" && return Leapfrog(T, Symbol(sch))
    method == "McLachlan2" && return McLachlan2(T)
    method == "Ruth3" && return Ruth3(T)
    method == "ForestRuth" && return ForestRuth(T)
    method == "PEFRL" && return PEFRL(T)
    method == "CalvoSanzSerna4" && return CalvoSanzSerna4(T)
    method == "SofroniouSpaletta10" && return SofroniouSpaletta10(T)
    if method == "Yoshida"
        m = match(r"^(\d+)([A-Z])$", sch)
        m === nothing && throw(ArgumentError("Yoshida scheme must be `<order><solution>`, such as 6A, got $(repr(sch))"))
        return Yoshida(T, parse(Int, something(m.captures[1])), Symbol(m.captures[2]))
    end
    method == "KahanLi" && return KahanLi(T, occursin(r"^\d+$", sch) ? parse(Int, sch) : Symbol(sch))
    throw(ArgumentError("unknown integrator method $(repr(method))"))
end

# One integrator table (a cell's `integrator`, or a row of `[[run.integrator]]` with `id` handled by the caller): checked by building the method.
function _check_integrator(t, fail, path)
    t isa AbstractDict || fail(path, "must be a table")
    ks = ["method", "step"]
    get(t, "method", nothing) in _INTEGRATOR_SCHEMED && push!(ks, "scheme")
    for k in keys(t)
        (k in ks || k in ("scheme", "id")) || fail("$path.$k", "unknown key")
    end
    for k in ks
        haskey(t, k) || fail("$path.$k", "missing key")
    end
    m = t["method"]
    (m isa AbstractString && m in INTEGRATOR_METHODS) || fail("$path.method", "must be one of $(join(INTEGRATOR_METHODS, ", ")), got $(repr(m))")
    if m in _INTEGRATOR_SCHEMED
        sch = t["scheme"]
        ok = sch isa AbstractString && try
            integrator_method(Float64, m, sch)
            true
        catch e
            e isa ArgumentError || rethrow()
            false
        end
        ok || fail("$path.scheme", "is not a table choice of $m, got $(repr(sch))")
    elseif haskey(t, "scheme")
        fail("$path.scheme", "is refused for the method $m (it has no table choice)")
    end
    s = t["step"]
    (exact_text_ok(s) && (x = setprecision(() -> exact_big(s), BigFloat, 256); isfinite(x) && x > 0)) || fail("$path.step", "must be an exact positive text, got $(repr(s))")
    return (method = String(m), scheme = haskey(t, "scheme") ? String(t["scheme"]) : nothing, step = String(strip(s)))
end

# ---------------------------------------------------------------- panel input
_sys_keys(d, path, required, optional = ()) = begin
    d isa AbstractDict || _bad(path, "must be a table")
    for k in keys(d)
        (k in required || k in optional) || _bad((path..., k), "unknown key")
    end
    for k in required
        haskey(d, k) || _bad((path..., k), "missing key")
    end
end

function _sys_classes(c)
    _sys_keys(c, ("classes",), ("regular", "weak", "strong"))
    ids = [c["regular"], c["weak"], c["strong"]]
    for (k, v) in zip(("regular", "weak", "strong"), ids)
        (v isa AbstractString && occursin(r"^[A-Za-z][A-Za-z0-9_]*$", v)) || _bad(("classes", k), "must be letters, digits and underscore, starting with a letter, got $(repr(v))")
    end
    allunique(ids) || _bad(("classes",), "the class ids must be pairwise different, got $(join(ids, ", "))")
    return (regular = String(ids[1]), weak = String(ids[2]), strong = String(ids[3]))
end

function _sys_rules(r, bits)
    _sys_keys(r, ("rules",), _SYS_RULES)
    f(k) = _finite(k, r[k], bits)
    rm, cm, wm = f("ratio_regular_max"), f("ratio_chaotic_min"), f("ratio_weak_min")
    rm < cm || _bad(("ratio_regular_max", "ratio_chaotic_min"), "ratio_regular_max = $rm must be below ratio_chaotic_min = $cm")
    cm <= wm || _bad(("ratio_chaotic_min", "ratio_weak_min"), "ratio_chaotic_min = $cm must not exceed ratio_weak_min = $wm")
    wf = f("weak_fraction")
    (0 < wf <= 1) || _bad(("weak_fraction",), "must lie in (0, 1], got $wf")
    wq = r["weak_quantile"]
    q = wq isa AbstractString ? exact_rational(wq) : nothing
    (q !== nothing && 0 < q < 1) || _bad(("weak_quantile",), "must be an exact rational text in (0, 1), got $(repr(wq))")
    fa, fl = f("floor_abs"), f("floor_log")
    fa > 0 || _bad(("floor_abs",), "must be positive, got $fa")
    fl >= 0 || _bad(("floor_log",), "must not be negative, got $fl")
    return (ratio_regular_max = rm, ratio_chaotic_min = cm, ratio_weak_min = wm, floor_abs = fa, floor_log = fl, weak_fraction = wf, weak_quantile = String(wq))
end

function _sys_table(t, cls, key, cid, check)
    path = ("cell", cid, key)
    t isa AbstractDict || _bad(path, "must be a table of the class ids")
    for k in keys(t)
        k in cls || _bad(path, "names the unknown class `$k`")
    end
    for k in cls
        haskey(t, k) || _bad(path, "misses the class `$k`")
    end
    return Dict{String, Any}(k => check(t[k], path) for k in cls)
end

function _sys_param(c, k)
    v = c[k]
    (exact_text_ok(v) && isfinite(setprecision(() -> exact_big(v), BigFloat, 256))) || _bad((c["id"], k), "must be an exact finite text, got $(repr(v))")
    return String(strip(v))
end

function _sys_kind_keys(c, kind)
    id = c["id"]
    if kind == "froeschle"
        ps = [_sys_param(c, k) for k in ("nu", "kappa", "mu")]
        return (params = ps, d = 4, energy = "", window = ("", "", "", ""), integrator = nothing, N = 0, boundary = "")
    elseif kind == "chain"
        N = c["N"]
        (N isa Integer && !(N isa Bool) && 2 <= N <= SYS_N_MAX) || _bad((id, "N"), "must be an integer from 2 to $SYS_N_MAX, got $(repr(N))")
        bd = c["boundary"]
        (bd isa AbstractString && bd in ("open", "ring")) || _bad((id, "boundary"), "must be open or ring, got $(repr(bd))")
        (bd == "ring" && N < 3) && _bad((id, "boundary", "N"), "boundary ring needs N >= 3, got N = $N")
        ps = [string(N), _sys_param(c, "K"), _sys_param(c, "eps"), String(bd)]
        return (params = ps, d = 2 * N, energy = "", window = ("", "", "", ""), integrator = nothing, N = Int(N), boundary = String(bd))
    end
    E = _sys_param(c, "energy")
    ev = setprecision(() -> exact_big(E), BigFloat, 256)
    (0 < ev < SYS_ESCAPE_ENERGY) || _bad((id, "energy"), "must lie in (0, 1/6), got $E")
    w = ntuple(i -> _sys_param(c, ("q2_lo", "q2_hi", "p2_lo", "p2_hi")[i]), 4)
    big(x) = setprecision(() -> exact_big(x), BigFloat, 256)
    big(w[1]) < big(w[2]) || _bad((id, "q2_lo", "q2_hi"), "q2_lo = $(w[1]) must be below q2_hi = $(w[2])")
    big(w[3]) < big(w[4]) || _bad((id, "p2_lo", "p2_hi"), "p2_lo = $(w[3]) must be below p2_hi = $(w[4])")
    integ = _check_integrator(c["integrator"], (p, m) -> _bad((id, p), m), "integrator")
    return (params = [E], d = 4, energy = E, window = w, integrator = integ, N = 0, boundary = "")
end

function _sys_cell(c, cls, ids)
    c isa AbstractDict || _bad(("cell",), "every entry must be a table")
    haskey(c, "kind") || _bad(("cell", "kind"), "missing key")
    kind = c["kind"]
    (kind isa AbstractString && haskey(_SYS_CELL_KIND, kind)) || _bad(("cell", "kind"), "must be one of $(join(SYS_KINDS, ", ")), got $(repr(kind))")
    haskey(c, "id") || _bad(("cell", "id"), "missing key")
    id = c["id"]
    (id isa AbstractString && occursin(r"^[a-z][a-z0-9_-]*$", id)) || _bad(("cell", "id"), "must be lowercase letters, digits, hyphen and underscore, starting with a letter, got $(repr(id))")
    id in ids && _bad(("cell", "id"), "duplicate cell id `$id`")
    push!(ids, id)
    _sys_keys(c, ("cell", id), (_SYS_CELL_COMMON..., _SYS_CELL_KIND[kind]...))
    n(k; min = 1) = (v = c[k]; (v isa Integer && !(v isa Bool) && v >= min) || _bad((id, k), "must be an integer of at least $min, got $(repr(v))"); Int(v))
    nstart, back, tau, dmin = n("n_start"), n("scr_back"; min = 2), n("scr_tau"), n("d_min"; min = 0)
    steps = n("scr_steps")
    steps % (back * tau) == 0 || _bad((id, "scr_steps"), "$steps is not a positive multiple of scr_back x scr_tau = $(back * tau)")
    quota = _sys_table(c["quota"], cls, "quota", id, (v, p) -> ((v isa Integer && !(v isa Bool) && v >= 0) || _bad(p, "sizes must be integers of at least 0, got $(repr(v))"); Int(v)))
    frac = _sys_table(c["d_fraction"], cls, "d_fraction", id, function (v, p)
        q = v isa AbstractString ? exact_rational(v) : nothing
        (q !== nothing && 0 <= q <= 1) || _bad(p, "fractions must be exact rational texts in [0, 1], got $(repr(v))")
        return String(strip(v))
    end)
    kk = _sys_kind_keys(c, kind)
    return (; id = String(id), kind = String(kind), n_start = nstart, scr_steps = steps, scr_tau = tau, scr_back = back, quota, d_fraction = frac, d_min = dmin,
            kk.params, kk.d, kk.energy, kk.window, kk.integrator, kk.N, kk.boundary, param_text = join(kk.params, ";"))
end

function _sys_control(c, i)
    c isa AbstractDict || _bad(("control",), "every entry must be a table")
    id = get(c, "id", nothing)
    (id isa AbstractString && occursin(r"^[a-z][a-z0-9_-]*$", id)) || _bad(("control", "id"), "must be lowercase letters, digits, hyphen and underscore, got $(repr(id))")
    kind = get(c, "kind", nothing)
    kind in ("y5", "chain_origin") || _bad(("control", id, "kind"), "must be y5 or chain_origin, got $(repr(kind))")
    if kind == "y5"
        _sys_keys(c, ("control", id), ("id", "kind", "dimension", "mu"))
        ex = control_exponents(c)
        return (id = String(id), kind = "y5", dimension = Int(c["dimension"]), param_text = join(String.(strip.(c["mu"])), ";"), system = "linear", exact = ex)
    end
    _sys_keys(c, ("control", id), ("id", "kind", "N", "K", "boundary", "eps"))
    (exact_text_ok(c["eps"]) && setprecision(() -> exact_big(c["eps"]), BigFloat, 256) == 0) || _bad(("control", id, "eps"), "must be 0 for a chain_origin control, got $(repr(c["eps"]))")
    N = c["N"]
    (N isa Integer && 2 <= N <= SYS_N_MAX) || _bad(("control", id, "N"), "must be an integer from 2 to $SYS_N_MAX")
    c["boundary"] in ("open", "ring") && !(c["boundary"] == "ring" && N < 3) || _bad(("control", id, "boundary"), "must be open, or ring with N >= 3")
    (exact_text_ok(c["K"]) && isfinite(setprecision(() -> exact_big(c["K"]), BigFloat, 256))) || _bad(("control", id, "K"), "must be an exact finite text")
    return (id = String(id), kind = "chain_origin", dimension = 2 * Int(N), param_text = join([string(N), String(strip(c["K"])), "0", String(c["boundary"])], ";"), system = "chain",
            exact = control_exponents(c))
end

"Validated panel input of the scheme `systems` (R29), the value of [`panel_inputs`](@ref) when the block has `scheme`."
function _systems_inputs(d::AbstractDict)
    d["scheme"] == "systems" || _bad(("scheme",), "must be the text \"systems\", got $(repr(d["scheme"]))")
    for k in keys(d)
        k in _BASE_KEYS && _bad((k,), "is a key of the base or D94 panel input and is not allowed with the scheme systems")
        (k in _SYS_TOP || k in _SYS_TOP_OPT) || _bad((k,), "unknown key")
    end
    for k in _SYS_TOP
        haskey(d, k) || _bad((k,), "missing key")
    end
    df = _defaults()
    pick(k, dk) = haskey(d, k) ? d[k] : df[dk]
    bits = _int("bigfloat_bits", pick("bigfloat_bits", "bigfloat_bits"); min = 64)
    tau = _int("tau", pick("tau", "renorm_interval_tau"))
    seed = _int("seed", pick("seed", "seed"); min = 0)
    classes = _sys_classes(d["classes"])
    rules = _sys_rules(d["rules"], bits)
    cl = d["cell"]
    (cl isa AbstractVector && !isempty(cl)) || _bad(("cell",), "must be a non-empty list of tables")
    cls = [classes.regular, classes.weak, classes.strong]
    ids = String[]
    cells = [_sys_cell(c, cls, ids) for c in cl]
    ctl = get(d, "control", Any[])
    ctl isa AbstractVector || _bad(("control",), "must be a list of tables")
    controls = [_sys_control(c, i) for (i, c) in enumerate(ctl)]
    allunique(vcat(ids, [c.id for c in controls])) || _bad(("control", "id"), "a control id repeats a cell id or another control id")
    src(k) = haskey(d, k) ? "preregistration" : "default"
    return (; scheme = "systems", classes, rules, cells, controls, tau, seed, bigfloat_bits = bits, raw = Dict{String, Any}(d),
            sources = Dict("tau" => src("tau"), "seed" => src("seed"), "bigfloat_bits" => src("bigfloat_bits")))
end
