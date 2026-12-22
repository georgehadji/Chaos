# Study p3-higher-dimensions-2 (Amendment D136): the two output files (E101). No clock and no absolute path.

const HD_READINGS = [
    "P143: the dry run is a test campaign of the runner (study Amendment A2, item 1)",
    "P144: lambda_1(t_scr) of the first criterion of W is read from the est1 L5 series",
    "P145: H2c uses every labelled F3 start, the orbits with label U included",
    "P146: U and A_min are taken on the same orbits, those of W decided for all of I_X at b_P",
    "P147: a replicate of H3b in which every median is censored has Q = 1",
    "P148: RP4b passes if at least rp4_share of the chaotic orbits with a fit pass",
    "P149: GALI_2 of I_X is the SALI column of the ind2 item; the ind4 verdicts are counted beside it in T9",
    "P150: the figure data are written with digests; no figure is drawn",
    "I_X is the set of the preregistration (GALI_2, GALI_3, GALI_4, MEGNO, FLI; OFLI on F3 only), without LE",
    "The LE indicator, reported in T9 only, is the finite-time exponent of the est1 L1 (Benettin) item; rho reads est1 L5",
    "Every statistic is taken on the orbits that hold all the values it reads; the two parts of W have their own stream labels",
    "The reference integrator KahanLi,8,1/40, the estimators of E_eff and the steps of E97 are those of the text of E96 and E97",
    "The families of RP4 are the cells of Y3 and y4-n2-w; an orbit with slopes but outside the bands, or without slopes, does not pass part a",
    "A control without a value for a method of the controls arm counts as a gate defect",
    "The H4 slope is the least-squares slope of log10 F on log10 theta over the histogram bin edges from 1e-4 to 1e-1; the transient cap bound if n_f < transient_factor n_star"]

const HD_DEVIATIONS = [
    "The horizons of the parameter table are checked against the run block of the preregistration, whose hash is the one in the manifest (the manifest holds no run block)",
    "A chunk hash is the plan hash of the manifest entry and the root attribute chunk_hash; the bytes of a chunk are not hashed against the manifest"]

_hd_up(v) = uppercase(replace(string(v), "_" => " "))

# JSON with the field order of the NamedTuples, sorted dictionary keys and the shortest text of every real.
function _hd_json(x)
    obj(ps) = "{" * join([Experiments.JSON.json(string(k)) * ": " * _hd_json(v) for (k, v) in ps], ",\n") * "}"
    x isa NamedTuple && return obj(pairs(x))
    x isa AbstractDict && return obj(sort!(collect(x); by = kv -> string(kv[1])))
    x isa AbstractVector && return "[" * join(_hd_json.(x), ",\n") * "]"
    x isa Symbol && return Experiments.JSON.json(_hd_up(x))
    x isa AbstractFloat && !isfinite(x) && return "null"
    return Experiments.JSON.json(x)
end

_hd_decision_json(d) = (verdict = d.verdict, rules = [(name = r.name, verdict = r.verdict, families = r.families) for r in d.rules])

function hd_results_json(R)
    counts = Dict(f => _hd_counts(_hd_fam(R.orbits, f)) for f in HD_FAMILIES)
    dec = (H1 = _hd_decision_json(R.h1), H2 = _hd_decision_json(R.h2), H3 = _hd_decision_json(R.h3), H2c = _hd_decision_json(R.h2c), RP4 = R.rp4)
    failed = [(arms = c.arms, cell = c.cell, kept = c.kept) for c in R.failed_chunks]
    return _hd_json((study = HD_SLUG, decisions = dec, counts = counts, statistics = R.S, failed_chunks = failed)) * "\n"
end

function _hd_decision_lines(R)
    lines = ["## Decisions", ""]
    for (name, d) in (("H1", R.h1), ("H2", R.h2), ("H3", R.h3), ("H2c", R.h2c))
        push!(lines, "$name: $(_hd_up(d.verdict))", "")
        for r in d.rules
            push!(lines, "- $(r.name) = $(_hd_up(r.verdict)) (" * join(["$f $(_hd_up(r.families[f]))" for f in sort!(collect(keys(r.families)))], ", ") * ")")
        end
        push!(lines, "")
    end
    push!(lines, "RP4: $(R.rp4.verdict) (a $(R.rp4.a.verdict), b $(R.rp4.b.verdict))", "")
    return lines
end

function _hd_header(R)
    h = R.header
    return ["# Tables of study $HD_SLUG", "",
            "- preregistration header SHA-256: $(h.prereg)", "- panel SHA-256: $(h.panel)", "- manifest SHA-256: $(h.manifest)", "- parameter file SHA-256: $(h.params)",
            "- plan hash: $(h.plan)", "- chunks: $(h.chunks) ($(length(R.failed_chunks)) failed); items: $(h.items)", "- bootstrap seed: $(R.p.bootstrap_seed)",
            "- module version: $(h.module_version)", "- git commit: $(h.git_sha)",
            "- parameters ($(length(HD_PARAM_KEYS)) keys): " * join(["$k = $(getfield(R.p, k))" for k in HD_PARAM_KEYS], "; "), ""]
end

function hd_tables_text(R)
    lines = vcat(_hd_header(R), _hd_decision_lines(R))
    tables = (("Panel", _hd_t1), ("Controls, gate and RP4", _hd_t2), ("H1a and H1b", _hd_t3), ("H1c", _hd_t4), ("Pairing", _hd_t5), ("H2a", _hd_t6), ("H2b", _hd_t7),
              ("H2c", _hd_t8), ("Verdict tables", _hd_t9), ("H3a and H3b", _hd_t10), ("Detection times", _hd_t11), ("H3c", _hd_t12), ("H4", _hd_t13), ("Cost", _hd_t14),
              ("Flags and health", _hd_t15))
    for (i, (title, f)) in enumerate(tables)
        append!(lines, ["## T$i $title", ""], f(R), [""])
    end
    figs = (("Finite-time spectra", _hd_f1), ("Integrator and estimator effects", _hd_f2), ("GALI laws", _hd_f3), ("CLV angles", _hd_f4))
    for (i, (title, f)) in enumerate(figs)
        data = f(R)
        append!(lines, ["## F$i $title", "", "digest (SHA-256 of the data lines below): $(bytes2hex(sha256(string(join(data, "\n")))))", ""], data, [""])
    end
    append!(lines, ["## Readings", ""], ["- " * r for r in HD_READINGS], ["", "## Deviations", ""], ["- " * r for r in HD_DEVIATIONS])
    ov = get(R.man, "overrides", Dict())
    append!(lines, ["- Overrides recorded in the manifest: $(isempty(ov) ? "none" : join(sort!(collect(keys(ov))), ", "))", "", "## Exploratory items", "", "none"])
    return join(lines, "\n") * "\n"
end
