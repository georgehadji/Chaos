# Section FIX5 of experiments-d125.jl (fourth pass, code a8c726b): Amendment D128 (a, b, c) and the review-3 findings R3-F1, R3-F2, R3-F3, R3-F4.
# Expected values come from the spec (R30 item 3 and D128 item 1; R41 item 1; E44; R43 item 1, E27, E45, E62, D128 items 2 and 3), the library (the Benettin run, `nominal_order`,
# `cqr_bytes`, `clv_bytes`, `FALLBACK_REASONS`, SHA-256) and the stored files (chunk attributes, `failure_reasons`, datasets), never from the runner's manifest or screening code.
# Reading of E62 used here (the spec does not fix it to the digit): cqr c = the numeric columns stored per row (t included) of an orbit, n_g = its rows; clv n_b = `transient_cap`, c = 1 for series angles.
function sec_fix5()
    f1_panel(); f1_unit(); campaigns_ab(); campaigns_clv(); oldkind_rows()
end

const F5_NOTE = "no device recorder path for the system kind"            # R41 item 1, verbatim
f5_leaves(x) = x isa AbstractDict ? reduce(vcat, (f5_leaves(v) for v in values(x)); init = Any[]) : x isa AbstractVector ? reduce(vcat, (f5_leaves(v) for v in x); init = Any[]) : Any[x]
f5_root(e) = e isa CompositeException ? f5_root(first(e.exceptions)) : e isa TaskFailedException ? f5_root(e.task.result) : e
f5_entry(sec, id) = (i = findfirst(e -> get(e, "id", nothing) == id, sec); i === nothing ? nothing : sec[i])
f5_attr(file, k) = XP.read_chunk(file).attrs[k]

# ---------------------------------------------------------------- D128a, R3-F1: failed screening points do not depend on the number of tasks
const F5_W = ("-0.3", "0.4", "-0.25", "0.25")
function f5_failed(nt, M, tag)
    c = d125_edit(D125_FA.cells[3], ("integrator", "step") => "2", "n_start" => M, "scr_steps" => 40, "scr_tau" => 1, "scr_back" => 4, "quota" => Dict("reg" => 1, "wk" => 1, "st" => 1))
    blk = d125_edit(d125_block(D125_FA), "cell" => Any[c], "control" => Any[])
    out = joinpath(V, "fix5-$tag-nt$nt-panel.toml")
    XP.build_panel(d125_prereg(blk, "v-f5-" * tag); out = out, ntasks = nt)
    return TOML.parsefile(out)["manifest"]["cell"]["hh1"]
end

# the failed count by a serial screening with the library (Benettin, 40 and 10 map steps): a non-finite value or a health error is a failed point (R30 item 3); the deviation seed is
# the oracle's own (any unit deviation fails the same way at a Leapfrog step of 2), so this is checked as an agreement, not as the definition
function f5_serial(M)
    pts, _ = d125_flow_starts(EX_SEED, "hh1", "1/12", F5_W, M)
    sys = d125_flow_map(Dict{String, Any}("method" => "Leapfrog", "scheme" => "DKD", "step" => "2"), Float64); bad = 0
    G(x, W, n) = (r = Chaoslab.Benettin(); st = Chaoslab.Tangent.propagate_orbit(sys, x, W, n, 1, (r,))[3]; Float64(only(Chaoslab.Tangent.reducer_final(r, st[1]).lambda)) * n)
    for (j, z) in enumerate(pts)
        x = Chaoslab.SVector{4, Float64}(z...); W = Chaoslab.initial_deviations(7, j, Val(4), Val(1), Float64)
        ok = try; isfinite(G(x, W, 40)) && isfinite(G(x, W, 10)); catch e; e isa Chaoslab.NumericalHealthError ? false : rethrow(); end
        bad += !ok
    end
    return bad
end

function f1_panel()
    M = parse(Int, get(ENV, "EXV_F5M", "40000")); t0 = time()
    ref = f5_failed(1, M, "ref")
    emit("D128a", "hh1 cell, Leapfrog step 2, n_start = $M: failed screening points at 1 task (most points must fail, so the test is not vacuous)", "$(ref["failed"]) of $M", "> M / 2", pf(ref["failed"] > M ÷ 2))
    runs = [(nt, rep) for (nt, reps) in ((4, 3), (8, 4), (12, 3)) for rep in 1:reps]
    got = [(nt, rep, f5_failed(nt, M, "r$rep")) for (nt, rep) in runs]
    keys5 = ("failed", "no_ratio", "regular", "chaotic", "weak", "strong", "ambiguous")
    for nt in (4, 8, 12)
        gs = [g for (n, _, g) in got if n == nt]
        emit("D128a", "failed count at $nt tasks, $(length(gs)) repeated builds, equal to the count at 1 task", join((g["failed"] for g in gs), ", "), "all $(ref["failed"])", pf(all(g -> g["failed"] == ref["failed"], gs)))
        emit("D128a", "all class counts (failed, no_ratio, regular, chaotic, weak, strong, ambiguous) at $nt tasks equal those at 1 task", "$(count(g -> all(k -> g[k] == ref[k], keys5), gs)) of $(length(gs))", "all", pf(all(g -> all(k -> g[k] == ref[k], keys5), gs)))
    end
    ser = f5_serial(M)
    emit("D128a", "independent serial screening with the library (Benettin G(40), G(10), non-finite or health error = failed), failed points", ser, "= $(ref["failed"]) of the builder", pf(ser == ref["failed"]))
    info("D128a", "panel builds and serial screening took $(round(time() - t0; digits = 1)) s")
end

# the screening of points directly: a non-finite start is a failed point, other exceptions propagate (R30 item 3, D128 item 1)
function f1_unit()
    c = (id = "y3a", scr_steps = 40, scr_tau = 1, scr_back = 4)
    sys = XP.systems_map(Float64, "froeschle", "0.5;0.7;0.3", nothing; wrapped = true)
    good = [collect(Float64, p) for p in XP.systems_points(1, "y3a", 4, 6)]
    nonfinite = deepcopy(good); nonfinite[2] = [NaN, 0.1, 0.2, 0.3]; nonfinite[4] = [Inf, 0.1, 0.2, 0.3]
    wrong = deepcopy(good); wrong[3] = [0.1, 0.2, 0.3]                       # 3 coordinates for d = 4
    badtype = Any[good...]; badtype[5] = Any[0.1, 0.2, "x", 0.4]            # a string coordinate
    ref = nothing
    for nt in (1, 4, 8)
        G, Gb, failed = zeros(6), zeros(6), zeros(Bool, 6)
        XP._screen_points!(G, Gb, failed, c, sys, nonfinite, 1, Val(4), true, nt)
        emit("D128a", "non-finite starts at points 2 and 4 of 6 ($nt tasks): failed points", findall(failed), "[2, 4]", pf(findall(failed) == [2, 4]))
        emit("D128a", "the other four points keep finite G and G_back; values equal those at 1 task bitwise", all(isfinite, G[[1, 3, 5, 6]]) && all(isfinite, Gb[[1, 3, 5, 6]]),
             "true", pf(all(isfinite, G[[1, 3, 5, 6]]) && all(isfinite, Gb[[1, 3, 5, 6]]) && (ref === nothing || (G[[1, 3, 5, 6]] == ref[1] && Gb[[1, 3, 5, 6]] == ref[2]))))
        ref === nothing && (ref = (G[[1, 3, 5, 6]], Gb[[1, 3, 5, 6]]))
        for (nm, pts) in (("a point of the wrong length", wrong), ("a point with a string coordinate", badtype))
            f2 = zeros(Bool, 6)
            err = try; XP._screen_points!(zeros(6), zeros(6), f2, c, sys, pts, 1, Val(4), true, nt); nothing; catch e; e; end
            r = err === nothing ? nothing : f5_root(err)
            emit("D128a", "$nt tasks, $nm: propagates out of `_screen_points!` (not a failed point, not a health error)", r === nothing ? "no exception, failed = $(findall(f2))" : string(typeof(r)), "an exception other than NumericalHealthError",
                 pf(r !== nothing && !(r isa Chaoslab.NumericalHealthError)))
        end
    end
end

# ---------------------------------------------------------------- R3-F3, D128b, R3-F4 (integrators, estimators): the campaigns with every new item kind and both modes on a map cell
function f5_run(backend; full = true)
    cq2, cq4 = d125_cqr(id = "cq2", order = 2, vectors = 4), d125_cqr(id = "cq4", order = 4, vectors = 2)
    tg = d86_spec("tangent"; id = "tg", members = ["FLI", "SALI"])
    arms = Any[d125_arm("fl", "P", ["L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"], coordinate_mode = ["lifted"]),
               d125_arm("ind", "P", nothing, [160]; inds = ["tg"], cells = ["hh1"], frames = ["a"], integrators = ["lf"]),
               d125_arm("cqr", "P", ["L5"], [2000]; ests = ["cq2", "cq4"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"], coordinate_mode = ["lifted"])]
    full && append!(arms, Any[d125_arm("m2", "P", ["L5"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"], coordinate_mode = ["wrapped", "lifted"]),
                              d125_arm("m1", "P", ["L5"], [100]; cells = ["ch2"], vectors = "d", frames = ["a"], coordinate_mode = ["lifted"])])
    r = d125_run(arms; estimators = Any[cq2, cq4], specs = Any[tg]); r["backend"]["Float64"] = backend
    return r
end

function chunk_files_of(run, pred)
    return [f for f in ex_chunk_files(run.store) if pred(XP.read_chunk(f).attrs)]
end

function campaigns_ab()
    R6 = Chaoslab.FALLBACK_REASONS[6]
    ra = d125_campaign("v-f5-auto", f5_run("auto"); threads = 8)
    emit("R3-F3", "campaign with backend auto on new kinds (spectra, tangent spec, cqr, wrapped and lifted maps): status", ra.res.status, "complete", pf(ra.res.status == "complete"))
    ma = XP.read_json(ra.res.manifest)
    backend_rows(ra, ma, "auto", R6)
    rg = try
        d125_campaign("v-f5-gpu", f5_run("gpu"; full = false); threads = 8)
    catch e
        emit("R3-F3", "campaign with backend gpu on new kinds (no device on this machine)", first(sprint(showerror, e), 200), "plans and runs", "INFO"); nothing
    end
    if rg !== nothing
        emit("R3-F3", "campaign with backend gpu on new kinds: status", rg.res.status, "complete", pf(rg.res.status == "complete"))
        backend_rows(rg, XP.read_json(rg.res.manifest), "gpu", R6)
    end
    modes_s(ra, ma)
    integrators(ra, ma)
    estimators(ra, ma, ["cq2", "cq4"], "cqr")
end

# R3-F3: every row of the manifest backend_table carries the sixth reason and the note of R41 item 1 (every id of the plan runs on new kinds only here)
function backend_rows(run, man, req, R6)
    ids = sort!(unique(String[it.method for it in run.plan.items])); rows = man["backend_table"]
    for id in ids
        rs = [r for r in rows if r["method"] == id]
        emit("R3-F3", "request $req: backend_table row of `$id`: backend cpu, request $req, reason = sixth fallback reason, note = the R41 text", isempty(rs) ? "no row" : "$(rs[1]["backend"]), $(rs[1]["request"]), \"$(get(rs[1], "reason", ""))\", \"$(get(rs[1], "note", ""))\"",
             "cpu, $req, \"$R6\", \"$F5_NOTE\"", pf(length(rs) == 1 && rs[1]["backend"] == "cpu" && rs[1]["request"] == req && rs[1]["reason"] == R6 && get(rs[1], "note", "") == F5_NOTE))
    end
    emit("R3-F3", "request $req: rows of the table = ids of the plan ($(join(ids, ", ")))", length(rows), "$(length(ids))", pf(length(rows) == length(ids)))
    # chunk attribute: the reason is also in every chunk file
    bad = count(f -> f5_attr(f, "backend_fallback_reason") != R6, ex_chunk_files(run.store))
    emit("R3-F3", "request $req: chunk attribute `backend_fallback_reason` equals the sixth reason in every chunk", "$bad of $(length(ex_chunk_files(run.store))) differ", "0", pf(bad == 0))
end

# an old-kind plan (standard map) keeps its backend_table rows without the note (I40)
function oldkind_rows()
    fx = ex_fix(:small); res = ex_campaign(fx; store = ex_store("v-f5-old"), threads = 4); rows = XP.read_json(res.manifest)["backend_table"]
    withnote = count(r -> occursin(F5_NOTE, string(get(r, "note", ""))), rows)
    emit("R3-F3", "standard-map plan (old kind only): backend_table rows carrying the new-kind note", "$withnote of $(length(rows)) rows; keys $(join(sort!(unique(vcat((collect(keys(r)) for r in rows)...))), ","))", "0", pf(withnote == 0 && !isempty(rows)))
end

# D128b: systems[cell]["s"] has one entry per mode run on the cell with the state length of E44 (wrapped 2 d, lifted d); the modes and d are read from the chunk files
function modes_s(run, man)
    cellmodes = Dict{String, Set{String}}(); dim = Dict{String, Int}()
    for f in ex_chunk_files(run.store)
        a = XP.read_chunk(f).attrs; c = String(split(a["cell"], ":")[1]); push!(get!(cellmodes, c, Set{String}()), a["coordinate_mode"])
    end
    for it in run.plan.items; dim[String(split(it.cell, ":")[1])] = length(d125_start(it)); end
    for (c, ms) in sort!(collect(cellmodes); by = first)
        want = Dict{String, Any}(m => (m == "wrapped" ? 2 * dim[c] : dim[c]) for m in ms)
        s = get(man["systems"][c], "s", nothing)
        emit("D128b", "cell $c (d = $(dim[c]); modes in its chunk files: $(join(sort!(collect(ms)), ", "))): systems[$c][\"s\"] = one entry per mode, E44 length (wrapped 2 d, lifted d)", s, string(want),
             pf(s isa AbstractDict && Dict{String, Any}(s) == want))
    end
    emit("D128b", "a map cell run in both modes exists in this plan (wrapped and lifted entries together)", join(sort!(collect(keys(cellmodes))), ", "), "y3a with both modes", pf(cellmodes["y3a"] == Set(["wrapped", "lifted"]) && cellmodes["hh1"] == Set(["lifted"]) && cellmodes["ch2"] == Set(["lifted"])))
end

# R3-F4: the canonical integrator text equals the chunk attribute `integrator`, the order is the library's nominal order (and the cqr chunk attribute `integrator_order`)
function integrators(run, man)
    for row in man["integrators"]
        id = row["id"]; src = f5_entry(d125_integrators(), id)
        users = chunk_files_of(run, a -> get(a, "integrator", "") == row["text"])
        want_order = Int(Chaoslab.nominal_order(d125_method(row["method"], row["scheme"], Float64)))
        emit("R3-F4", "integrator `$id`: manifest text = the chunk attribute `integrator` of the chunks that use it (found: $(length(users))); order = library nominal_order", "\"$(row["text"])\", order $(row["order"])", "\"$(d125_integ_text(src))\", order $want_order",
             pf(row["text"] == d125_integ_text(src) && row["order"] == want_order && (!any(it -> it.integrator == row["text"], run.plan.items) || !isempty(users))))
    end
    lf = f5_entry(man["integrators"], "lf")
    cq = chunk_files_of(run, a -> get(a, "method", "") == "cq2")
    emit("R3-F4", "cqr chunk attributes `integrator` and `integrator_order` equal the manifest text and order of `lf`", "$(f5_attr(cq[1], "integrator")), $(f5_attr(cq[1], "integrator_order"))", "$(lf["text"]), $(lf["order"])",
         pf(f5_attr(cq[1], "integrator") == lf["text"] && f5_attr(cq[1], "integrator_order") == lf["order"]))
end

# E62 of one estimator item, pieced together from the spec formulas and the library byte counts
function f5_bytes(kind, text, d, k, s, raw, o)
    M = 8 * (s + d * k + 2k) + 16
    kv = Dict(m.captures[1] => strip(m.captures[2], '"') for m in eachmatch(r"(?m)^indicator\.(\w+) = (.*)$", text))
    if kind == "cqr"
        R = 8 * (d + 4d * k + 2k + 3 * (d ÷ 2)^2) + 16                    # the worked example (b) of Compute: 8 (4 + 64 + 8 + 12) + 16 = 720 at d = k = 4
        pre = "orbits/$o/"; ng = length(raw[pre * "t"])
        info("R3-F4", "stored numeric datasets of a cqr orbit (t is stored too: c = 1 + d + k + 1 + 1) with n_g = $ng rows: " * join(["$(replace(kk, pre => ""))$(size(v))" for (kk, v) in sort!(collect(raw); by = first) if startswith(kk, pre) && !occursin("@", kk) && !occursin("/cost/", kk) && v isa AbstractArray{<:Real}], "; "))
        cols = sum(v isa AbstractMatrix ? size(v, 2) : 1 for (kk, v) in raw if startswith(kk, pre) && !occursin("@", kk) && !occursin("/cost/", kk) && v isa AbstractArray{<:Real} && size(v, 1) == ng; init = 0)
        return (total = M + R + 8 * cols * ng, M = M, R = R, c = cols, ng = ng)
    end
    B = Chaoslab.clv_bytes(Val(d), Val(k), Float64; n_s = parse(Int, kv["window"]), n_b = parse(Int, kv["transient_cap"]), storage = Symbol(kv["storage"]), block = parse(Int, kv["block"]))
    c = kv["store_angles"] == "series" ? 1 : 0; ng = parse(Int, kv["window"]) + 1
    return (total = M + B + 8 * c * ng, M = M, R = B, c = c, ng = ng)
end

# R3-F4: estimators: kind, canonical text = chunk attribute `spec`, hash recomputed with SHA-256, bytes(orbit) of E62, the sixth reason
function estimators(run, man, ids, kind)
    R6 = Chaoslab.FALLBACK_REASONS[6]
    for id in ids
        e = f5_entry(man["estimators"], id); e === nothing && (emit("R3-F4", "estimator `$id` in the manifest", "missing", "present", "FAIL"); continue)
        files = chunk_files_of(run, a -> get(a, "method", "") == id); a = XP.read_chunk(files[1]).attrs
        h = bytes2hex(SHA.sha256(codeunits(String(e["text"]))))
        emit("R3-F4", "estimator `$id` ($kind): kind, manifest text = chunk attribute `spec`; sha256 recomputed from the text = manifest hash = chunk `spec_sha256`", "kind $(e["kind"]), text equal $(e["text"] == a["spec"]), hash $(first(e["sha256"], 12)) vs $(first(h, 12))",
             "equal", pf(e["kind"] == kind && e["text"] == a["spec"] && e["sha256"] == h && a["spec_sha256"] == h))
        emit("R3-F4", "estimator `$id`: fallback reason = the sixth reason", get(e, "fallback_reason", "missing"), R6, pf(get(e, "fallback_reason", nothing) == R6))
        it = first(i for i in run.plan.items if i.method == id); d = length(d125_start(it)); raw = d86_raw(files[1])
        want = f5_bytes(kind, e["text"], d, it.vectors, d, raw, it.orbit)
        emit("R3-F4", "estimator `$id`: bytes(orbit) (E62: M $(want.M), working or run bytes $(want.R), series c = $(want.c), n_g = $(want.ng))", get(e, "bytes_orbit", "missing"), "$(want.total)", pf(get(e, "bytes_orbit", nothing) == want.total))
    end
end

# ---------------------------------------------------------------- D128c: clv chunk entries of the manifest hold pilot, unstable set, run; counts derived from the failure reasons stored in the chunk files
function clv_expected(file)
    rs = String.(XP.read_chunk(file).attrs["failure_reasons"])
    p = count(r -> occursin("pilot", r), rs); u = count(r -> occursin("unstable set", r) && !occursin("pilot", r), rs)
    return Dict("pilot" => p, "unstable set" => u, "run" => length(rs) - p - u), rs
end

function check_clv_counts(run, man, label, expect)
    clvids = Set(String[e["id"] for e in man["estimators"] if e["kind"] == "clv"]); nchunks = 0; nbad = 0; shown = ""; tot = Dict("pilot" => 0, "unstable set" => 0, "run" => 0)
    for f in ex_chunk_files(run.store)
        a = XP.read_chunk(f).attrs; get(a, "method", "") in clvids || continue
        nchunks += 1; want, rs = clv_expected(f)
        entry = first(c for c in man["chunks"] if c["ordinal"] == ex_ordinal(f)); got = get(entry, "clv", nothing)
        ok = got isa AbstractDict && all(k -> haskey(got, k) && got[k] == want[k], ("pilot", "unstable set", "run")) && length(got) == 3
        nbad += !ok; shown = "got $(got), from files $(want), $(length(rs)) failure reasons, status $(a["status"])"
        foreach(k -> tot[k] += want[k], keys(tot))
    end
    emit("D128c", "$label: every clv chunk entry ($nchunks chunks) holds exactly pilot, unstable set, run equal to the counts derived from the chunk file's failure reasons", "$nbad of $nchunks differ; last $shown", "0 differ", pf(nchunks > 0 && nbad == 0))
    emit("D128c", "$label: derived counts over the chunks (pilot, unstable set, run)", "$(tot["pilot"]), $(tot["unstable set"]), $(tot["run"])", expect[1], pf(expect[2](tot)))
    others = count(c -> haskey(c, "clv") && !(c["ordinal"] in [ex_ordinal(f) for f in ex_chunk_files(run.store) if get(XP.read_chunk(f).attrs, "method", "") in clvids]), man["chunks"])
    emit("D128c", "$label: chunk entries of non-clv chunks carrying a `clv` key", others, "0", pf(others == 0))
end

function campaigns_clv()
    arm = Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    rb = d125_campaign("v-f5-clvbad", d125_run(arm; estimators = Any[d125_clv(id = "cl", gap_exclude = Int[], pilot_handoffs = 60)]))
    emit("D128c", "failing campaign (zero pilot gap, gap_exclude empty): status", rb.res.status, "complete with failed chunks or stopped", pf(rb.res.status in ("complete with failed chunks", "stopped: failed chunks")))
    mb = XP.read_json(rb.res.manifest)
    check_clv_counts(rb, mb, "failing chunk (zero gap)", ("pilot >= 1, unstable set 0, run 0", t -> t["pilot"] >= 1 && t["unstable set"] == 0 && t["run"] == 0))
    chaotic = chaos_orbits()
    cls = d125_clv(id = "cls", storage = "store", store_angles = "summary", pilot_handoffs = 1000); clr = d125_clv(id = "clr", storage = "store", store_angles = "series", pilot_handoffs = 1000)
    arm2 = Any[d125_arm("c1", "P", nothing, [100]; ests = ["cls"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"]), d125_arm("c2", "P", nothing, [100]; ests = ["clr"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    ro = d125_campaign("v-f5-clvok", d125_run(arm2; estimators = Any[cls, clr]); orbits = chaotic)
    emit("D128c", "ok campaign (the chaotic hh1 starts of D125o, summary and series angles): status", ro.res.status, "complete", pf(ro.res.status == "complete"))
    mo = XP.read_json(ro.res.manifest)
    check_clv_counts(ro, mo, "chunks without failure", ("0, 0, 0", t -> all(==(0), values(t))))
    estimators(ro, mo, ["cls", "clr"], "clv")
end
