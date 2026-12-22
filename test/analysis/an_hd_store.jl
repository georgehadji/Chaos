# Amendment D136 (study p3-higher-dimensions-2): parameters, dispatch, input checks, reading, failed chunks and outputs on a store written by the runner (an_hd_helpers.jl). Criteria D136a, D136b,
# D136c, D136d (I57, I58), D136k, D136l. The fixture campaign is cached by tag; a test that damages an input works on a copy.

const HD_VERDICTS = ("SUPPORTED", "FALSIFIED", "INCONCLUSIVE")
hd_edit(f, path) = AX.HDF5.h5open(f, path, "r+")
hd_file(c, arm, cell, frag) = only(joinpath(c.store, "chunk-$(lpad(e["ordinal"], 5, '0')).h5") for e in AX.read_json(c.manifest)["chunks"]
                                   if arm in e["arms"] && e["cell"] == cell && occursin(frag, e["key"]))
hd_stat(res, item, fam, set) = only(s for s in AX.read_json(res.results)["statistics"] if (s["item"], s["family"], s["set"], s["variant"]) == (item, fam, set, "all"))

@testset "D136 fixture: the runner wrote every arm, and the store has the times the rules read (no call of Analysis)" begin
    c = HDFix.campaign()
    @test c.status == "complete with failed chunks"                  # only clv chunks: a pilot without a gap on regular orbits
    m = AX.read_json(c.manifest)
    @test all(startswith(only(e["arms"]), "clv") for e in m["chunks"] if e["status"] == "failed")
    @test Set(a for e in m["chunks"] for a in e["arms"]) == Set(a["name"] for a in HDFix.small_block()["arm"])
    raw = hd_raw(c); KL = "KahanLi,8,1/20"
    @test all(in(raw[("L5", "a", "", 32768, 1)].t), (10000, 1000, 32768)) && 31250 in raw[("L5", "a", KL, 32768, 25)].t
    @test 15625 in raw[("L5", "a", "Leapfrog,DKD,1/10", 15625, 25)].t && 62500 in raw[("L5", "a", "KahanLi,8,1/40", 62500, 25)].t
    @test 1250 in raw[("cqr4", "a", "KahanLi,8,1/10", 10000, 25)].t && 2500 in raw[("cqr2", "a", KL, 20000, 25)].t && 5000 in raw[("cqr2", "a", "KahanLi,8,1/40", 40000, 25)].t
end

@testset "D136a parameters: 52 keys, each checked by name" begin
    keys_ = sort(Symbol.(collect(keys(TOML.parsefile(HDFix.TABLE)))))
    @test length(keys_) == 52 && sort(collect(AN.HD_PARAM_KEYS)) == keys_
    @test [k for (k, v) in TOML.parsefile(HDFix.TABLE) if get(v, "machine", false)] == ["undefined_max"]      # every other value of the study's table is quoted from the preregistration
    p = AN.hd_read_params(HDFix.TABLE; prereg = HDFix.PREREG)
    @test p.N_1 == 2^20 && p.budgets == [200 * 2^k for k in 0:10] && p.q_agr == [10.0, 3.0] && p.m_h == [9, 11, 12] && p.effect_arm == "Leapfrog,DKD,1/10"
    d0 = TOML.parsefile(HDFix.TABLE); path = an_path("hd-table.toml")
    refused(d, words) = (open(io -> TOML.print(io, d), path, "w"); an_rejects(() -> AN.hd_read_params(path; prereg = HDFix.PREREG), words))
    for k in keys_
        s = string(k)
        @test refused(delete!(deepcopy(d0), s), [s])
        d = deepcopy(d0); d[s]["value"] = Dict("a" => 1); @test refused(d, [s])                              # mistyped
        v = d0[s]["value"]
        d = deepcopy(d0); d[s]["value"] = v isa AbstractString ? "" : v isa AbstractVector ? empty(v) : -1.0; @test refused(d, [s])      # out of range
    end
    d = deepcopy(d0); d["zeta_2"] = d["zeta"]; @test refused(d, ["zeta_2"])
    d = deepcopy(d0); d["zeta"]["quote"] = "zeta = 2e-3 (pilot"; d["zeta"]["text"] = "2e-3"; @test refused(d, ["zeta", "quote"])
end

@testset "D136a dispatch: the new slug runs, the stopped slug and foreign options are refused" begin
    c = HDFix.campaign()
    @test AN.HD_SLUG == "p3-higher-dimensions-2"
    out = an_path("hd-disp"); other = HDFix.copy_of(c, "slug")
    write(other.prereg, replace(read(c.prereg, String), "p3-higher-dimensions-2 |" => "p3-higher-dimensions |"))
    @test AN.study_slug(other.prereg) == "p3-higher-dimensions"
    @test an_rejects(() -> hd_run(other, out), ["unknown study slug", "p3-higher-dimensions", AN.HD_SLUG]) && !ispath(out)
    for kw in ((; figures = true), (; seed = 1), (; p1_store = c.store), (; round_log = "x"))
        @test an_rejects(() -> hd_run(c, out; kw...), [string(only(keys(kw)))]) && !ispath(out)
    end
end

@testset "D136a, D136b refusals: each cause is named, no output, inputs unchanged (I55)" begin
    c = HDFix.campaign()
    man(f) = q -> HDFix.edit_json(f, q.manifest)
    entry(m, file) = only(e for e in m["chunks"] if endswith(file, "chunk-$(lpad(e["ordinal"], 5, '0')).h5"))
    repanel(q, f) = (d = TOML.parsefile(q.panel); f(d["orbit"]); open(io -> TOML.print(io, d), q.panel, "w");
                     HDFix.edit_json(m -> (h = an_sha256(read(q.panel)); m["panel"]["sha256_start"] = m["panel"]["sha256_end"] = h), q.manifest))
    param(k, v) = q -> HDFix.write_table(q.params, merge(HDFix.SCALED, Dict{String, Any}(k => v)))
    L5(q) = hd_file(q, "est1_m", "y3-b:C", "method=L5 ")
    cases = [
        "prereg-bytes" => (q -> write(q.prereg, read(q.prereg, String) * "\nx\n"), ["hash"]),
        "study" => (man(m -> m["study"] = "p2-indicators"), ["manifest study", "p2-indicators"]),
        "prereg-hash" => (man(m -> m["prereg"]["header"] = "0"^64), ["prereg", "hash"]),
        "panel-hash" => (q -> open(io -> println(io, "# x"), q.panel, "a"), ["panel"]),
        "running" => (man(m -> m["status"] = "running"), ["status", "running"]),
        "stopped" => (man(m -> m["status"] = "stopped: control bound"), ["stopped: control bound"]),
        "arm-absent" => (q -> begin
             gone = [e["ordinal"] for e in AX.read_json(q.manifest)["chunks"] if e["arms"] == ["hcqr_40"]]
             foreach(o -> rm(joinpath(q.store, "chunk-$(lpad(o, 5, '0')).h5")), gone); HDFix.edit_json(m -> filter!(e -> !(e["ordinal"] in gone), m["chunks"]), q.manifest)
         end, ["hcqr_40"]),
        "extra-chunk" => (q -> cp(L5(q), joinpath(q.store, "chunk-99999.h5")), ["chunk-99999"]),
        "chunk-hash" => (q -> HDFix.edit_json(m -> entry(m, L5(q))["hash"] = "0"^64, q.manifest), ["hash", "chunk-"]),
        "item-missing" => (q -> hd_edit(h -> AX.HDF5.delete_object(h, "orbits/5"), L5(q)), ["orbit 5"]),
        "orbit-not-in-panel" => (q -> repanel(q, o -> filter!(x -> x["id"] != 5, o)), ["orbit 5", "panel"]),
        "cell-differs" => (q -> repanel(q, o -> o[5]["cell"] = "y4-n2-w"), ["orbit 5", "cell"]),
        "param-differs" => (q -> repanel(q, o -> o[5]["param"] = "2.0;0.5;0.2"), ["orbit 5"]),
        "start-differs" => (q -> repanel(q, o -> (o[5]["start"][1] += 1e-9; o[5]["start_dec"][1] = string(BigFloat(o[5]["start"][1])))), ["orbit 5", "start"]),
        "non-finite" => (q -> hd_edit(h -> (h["orbits/5/lyap/L5"][3, 2] = NaN), L5(q)), ["orbit 5", "finite"]),
        "horizon-N_1" => (param("N_1", 16384), ["N_1"]),
        "horizon-N_c" => (param("N_c", 12800), ["N_c"]),
        "time-T_f" => (param("T_f_integrator", 1500.0), ["T_f_integrator"]),
        "time-T_c" => (param("T_c", 126.0), ["T_c"])]
    for (name, (damage, words)) in cases
        q = HDFix.copy_of(c, name); damage(q); out = joinpath(q.dir, "out"); before = hd_tree(q)
        @testset "$name" begin
            @test an_rejects(() -> hd_run(q, out), words)
            @test !ispath(out) && hd_tree(q) == before
        end
    end
    bad = joinpath(@__DIR__, "..", "..", "data", "an-hd-refused")
    try
        @test an_rejects(() -> hd_run(c, bad), ["data"]) && !ispath(bad)
    finally
        ispath(bad) && rm(bad; recursive = true)                     # only this path, and only if a defective module created it
    end
end

@testset "D136c reading: every stored value bit for bit, one identity per item (E90)" begin
    c = HDFix.campaign(); all_ = []
    for f in readdir(c.store; join = true)
        endswith(f, ".h5") || continue
        items = AN.hd_chunk_items(f); append!(all_, items)
        AX.HDF5.h5open(f, "r") do h
            a = AX.HDF5.attributes(h); g(k) = haskey(a, k) ? read(a[k]) : ""; me = g("method"); ok = true
            ids = sort(parse.(Int, keys(h["orbits"])))
            @test [i.key.orbit for i in items] == ids
            for i in items
                o = h["orbits"][string(i.key.orbit)]
                ok &= i.key == (cell = String(first(split(g("cell"), ':'))), orbit = i.key.orbit, name = me, frame = g("frame"), integrator = g("integrator"), precision = "Float64", horizon = g("horizon"))
                ok &= isequal(i.t, read(o["t"]))
                haskey(o, "lyap") && (ok &= isequal(i.lyap, read(o["lyap"][me])))
                for d in (haskey(o, "diagnostics") ? keys(o["diagnostics"]) : String[])
                    x = o["diagnostics"][d]
                    ok &= isequal(i.diagnostics[d], read(x)) && isequal(i.thresholds[d], read(AX.HDF5.attributes(x)["threshold"]))
                end
                for grp in ("indicators", "estimators")
                    haskey(o, grp) || continue
                    t = o[grp][me]
                    haskey(t, "series") && (ok &= isequal(i.series, read(t["series"])) && i.columns == read(AX.HDF5.attributes(t["series"])["columns"]))
                    for k in ("lambda_fwd", "theta_hist", "theta_summary")
                        haskey(t, k) && (ok &= isequal(i.tables[k], read(t[k])))
                    end
                end
            end
            @test ok
        end
    end
    @test length(AN.hd_index(all_)) == length(all_)
    # items that differ in one part of the identity only are told apart; the same identity twice is refused
    one = first(i for i in all_ if i.key.name == "L5" && i.key.integrator == "Leapfrog,DKD,1/10")
    two(k) = merge(one, (key = merge(one.key, k),))
    @test length(AN.hd_index([one, two((frame = "e",)), two((integrator = "PEFRL,,1/10",)), two((cell = "f3-e12",))])) == 4
    @test an_rejects(() -> AN.hd_index([one, one]), ["orbit $(one.key.orbit)", "L5"])
end

@testset "D136d, D136g, D136h, D136l the study end to end on the runner's store" begin
    # the reference values, computed from the raw store before the module is called
    c = HDFix.campaign(); before = hd_tree(c)
    raw = hd_raw(c); KL = "KahanLi,8,1/20"; fl(o) = o["cell"] == "f3-e8"
    study = [o for o in c.orbits if !o["control"]]
    l5(o; fr = "a", int = fl(o) ? KL : "", N = 32768) = raw[("L5", fr, int, N, o["id"])]
    at(x, n) = x.lam[only(findall(==(n), x.t)), :]
    # labels written a second time from E92
    want = Dict(map(study) do o
        x, h = l5(o), fl(o) ? 0.05 : 1.0; N = 32768
        k = x.t[findmin(t -> (abs(t - N / 10), -t), x.t)[2]]
        l, r, ph = at(x, N)[1], N * at(x, N)[1] / (k * at(x, k)[1]), max(1e-4, 3log(N * h) / (N * h))
        rho = k * at(x, k)[1] <= 0 ? :U : r <= 3 && l < ph ? :R : r >= 5 && l >= ph ? :C : :U
        weak = at(x, 10000)[1] / l <= 0.2 || l <= 0.25 * parse(Float64, HDFix.LAMBDA[o["cell"]])
        o["id"] => (rho, rho === :C ? (weak ? :W : :S) : rho)
    end)
    fam(o) = startswith(o["cell"], "y3") ? "Y3" : startswith(o["cell"], "y4") ? "Y4" : "F3"
    ids(f, s) = [o for o in study if fam(o) == f && want[o["id"]][2] in s]
    @test all(length(ids(f, (s,))) >= 2 for f in ("Y3", "Y4", "F3"), s in (:R, :W, :S))      # the fixture decides every family rule
    # H1a, H1b and Q_agr on Y3, H2b on W of F3, the slope of the order 2 continuous QR on F3
    dqr(o) = (v = [at(raw[(m, "a", fl(o) ? KL : "", 32768, o["id"])], 32768) for m in ("L3", "L4", "L4b", "L5")]; maximum(maximum(x[i] for x in v) - minimum(x[i] for x in v) for i in eachindex(v[1])))
    fa = Dict(f => (count(o -> dqr(o) <= 1e-8, ids(f, (:R, :W, :S))), length(ids(f, (:R, :W, :S)))) for f in ("Y3", "Y4", "F3"))
    function nagr(o)
        ms = [raw[(m, fr, "", 32768, o["id"])] for (m, fr) in (("L1", "a"), ("L3", "b"), ("L4", "c"), ("L4b", "d"), ("L5", "e"))]
        sp = [maximum(maximum(x.lam[k, i] for x in ms if i <= size(x.lam, 2)) - minimum(x.lam[k, i] for x in ms if i <= size(x.lam, 2)) for i in 1:4) for k in eachindex(ms[1].t)]
        k = findlast(>(0.05 * at(l5(o), 32768)[1]), sp)
        return k === nothing ? ms[1].t[1] : k == length(sp) ? 32768 : ms[1].t[k + 1]
    end
    qagr = an_median(nagr.(ids("Y3", (:W,)))) / an_median(nagr.(ids("Y3", (:S,))))
    w = ids("F3", (:W,)); mean_(v) = sum(v) / length(v)
    d = mean_([at(l5(o; int = "Leapfrog,DKD,1/10", N = 15625), 15625)[1] - at(l5(o; int = "KahanLi,8,1/40", N = 62500), 62500)[1] for o in w])
    b(q, h, n, N) = an_median([maximum(abs.(at(raw[(q, "a", "KahanLi,8,1/$h", N, o["id"])], n) .- at(l5(o; int = "KahanLi,8,1/$h", N = N), n))) for o in study if fl(o)])
    y = log.([b("cqr2_h10", 10, 1250, 10000), b("cqr2", 20, 2500, 20000), b("cqr2", 40, 5000, 40000)]); x = log.([1 / 10, 1 / 20, 1 / 40])
    slope = (y[1] - y[3]) / (x[1] - x[3])                            # equally spaced ln h: the middle point has no weight
    @test isfinite(qagr) && isfinite(d) && 1 < slope < 4             # the reference itself
    perm = HDFix.copy_of(c, "permuted"); HDFix.edit_json(m -> reverse!(m["chunks"]), perm.manifest)
    alt = HDFix.copy_of(c, "i57")
    hd_edit(h -> (z = h["orbits/5/indicators/tg_m/series"]; z[:, 1] = fill(1.0, size(z, 1))), hd_file(alt, "ind2_m", "y3-b:C", ""))
    hd_edit(h -> (z = h["orbits/5/lyap/L5"]; z[:, 1] = fill(9.0, size(z, 1))), hd_file(alt, "est2_l5_m", "y3-b:C", ""))

    res = hd_run(c, an_path("hd-out-1"); threads = 1)
    @test res.status === :ok && hd_tree(c) == before
    @test sort(readdir(an_path("hd-out-1"))) == ["p3-higher-dimensions-2-results.json", "p3-higher-dimensions-2-tables.md"]
    @test Dict(k => (v.rho, v.set) for (k, v) in res.labels) == want
    for (f, (x_, m_)) in fa
        s = hd_stat(res, "f_a", f, "RC")
        @test s["n"] == m_ && s["value"] == x_ / m_
        @test all(isapprox.((s["lo"], s["hi"]), AN.hd_exact_interval(x_, m_, 0.05 / 9); atol = 1e-12))
    end
    @test hd_stat(res, "Q_agr", "Y3", "W/S")["value"] ≈ qagr rtol = 1e-12
    @test hd_stat(res, "d", "F3", "W")["value"] ≈ d rtol = 1e-10
    @test hd_stat(res, "slope_2", "F3", "all")["value"] ≈ slope rtol = 1e-8
    # I58 on the counts of the results file
    R = AX.read_json(res.results)
    for f in ("Y3", "Y4", "F3")
        k = R["counts"][f]
        @test k["R"] + k["W"] + k["S"] + k["U"] + k["excluded"] == count(o -> fam(o) == f, study) && k["W1"] + k["W2"] == k["W"]
    end
    @test all(h -> R["decisions"][h]["verdict"] in HD_VERDICTS, ("H1", "H2", "H3", "H2c")) && haskey(R["decisions"], "RP4")
    # the tables file: order of the decision lines, all tables and figure data, readings, no clock and no path
    T = read(res.tables, String)
    pos = [findfirst("$h:", T) for h in ("H1", "H2", "H3", "H2c", "RP4")]
    @test all(!isnothing, pos) && issorted(first.(pos))
    @test all(k -> occursin(Regex("(?m)^#+ T$k\\b"), T), 1:15) && all(k -> occursin(Regex("(?m)^#+ F$k\\b"), T), 1:4)
    @test count(r"(?m)digest.*[0-9a-f]{64}", T) >= 4 && all(k -> occursin("P$k", T), 143:150)
    @test all(k -> occursin(string(k), T), AN.HD_PARAM_KEYS)
    dirs = [f(d) for d in (AN_DIR, HDFix.EX_DIR) for f in (identity, d -> replace(d, '\\' => '/'), d -> replace(d, '\\' => "\\\\"))]
    @test !any(s -> any(d -> occursin(d, s), dirs) || occursin(r"\d\d:\d\d:\d\d", s), (T, read(res.results, String)))
    # I56: threads and folder; I59: the order of the manifest entries
    r4 = hd_run(c, an_path("hd-out-4"); threads = 4)
    @test read(r4.tables) == read(res.tables) && read(r4.results) == read(res.results)
    rq = hd_run(perm, joinpath(perm.dir, "out")); Q = AX.read_json(rq.results)
    @test Q["statistics"] == R["statistics"] && Q["decisions"] == R["decisions"] && Q["counts"] == R["counts"]
    # I57: another indicator value and another est2 value change no label
    @test hd_run(alt, joinpath(alt.dir, "out")).labels == res.labels
end

@testset "D136l gate (E100): a control above the bound writes a defect file only" begin
    q = HDFix.copy_of(HDFix.campaign(), "gate"); id = first(o["id"] for o in q.orbits if o["control"])
    f = only(x for x in readdir(q.store; join = true) if endswith(x, ".h5") && (a = AX.read_chunk_attrs(x); a["cell"] == "controls" && a["method"] == "L5") && any(r -> r.id == id, AX.read_chunk(x).orbits))
    hd_edit(h -> (d = h["orbits/$id/lyap/L5"]; d[size(d, 1), 2] = d[size(d, 1), 2] + 1.0), f)
    res = hd_run(q, joinpath(q.dir, "out"))
    @test res.status === :gate_failed && length(readdir(joinpath(q.dir, "out"))) == 1 && occursin("defect", only(readdir(joinpath(q.dir, "out"))))
    @test occursin("orbit $id", read(joinpath(q.dir, "out", only(readdir(joinpath(q.dir, "out")))), String))
end

@testset "D136k failed chunks (E91): one in each kind of arm" begin
    c = HDFix.campaign()
    which = [("est1_m", "y3-b:R", "method=L5 "), ("est1_m", "y4-n2-w:R", "method=L3 "), ("est2_l5_m", "y3-b:C", ""), ("ind2_m", "y4-n3-w:C", ""), ("ind4_m", "y4-n2-w:R", ""),
             ("hint_10", "f3-e8:C", "integrator=Leapfrog"), ("hcqr_20", "f3-e8:R", "method=cqr2 ")]
    q = HDFix.campaign("failed"; hooks = HDFix.failing(c, which))
    @test q.status == "complete with failed chunks"
    a, b = hd_run(c, an_path("hd-k-a")), hd_run(q, an_path("hd-k-b"))
    A, B = AX.read_json(a.results), AX.read_json(b.results)
    n(R, item, fam, set) = (s = [x for x in R["statistics"] if (x["item"], x["family"], x["set"], x["variant"]) == (item, fam, set, "all")]; isempty(s) ? 0 : only(s)["n"])
    # no est1 L5 item: no label, excluded, in no statistic
    @test all(i -> haskey(a.labels, i) && !haskey(b.labels, i), 1:3) && B["counts"]["Y3"]["excluded"] == A["counts"]["Y3"]["excluded"] + 3
    @test all(b.labels[i] == a.labels[i] for i in keys(b.labels))
    y4r = [o["id"] for o in c.orbits if o["cell"] == "y4-n2-w" && o["class"] == "R" && a.labels[o["id"]].rho in (:R, :C)]
    @test n(B, "f_a", "Y4", "RC") == n(A, "f_a", "Y4", "RC") - length(y4r) && n(B, "f_b", "Y4", "RC") == n(A, "f_b", "Y4", "RC")
    @test n(B, "Q_agr", "Y3", "W/S") == 0 && n(B, "Q_agr", "Y4", "W/S") == n(A, "Q_agr", "Y4", "W/S")
    @test n(B, "pattern", "Y4", "R") == n(A, "pattern", "Y4", "R") - count(i -> a.labels[i].rho === :R, y4r)
    @test n(B, "d", "F3", "W") == 0 && n(B, "slope_4", "F3", "all") == n(A, "slope_4", "F3", "all") && n(B, "slope_2", "F3", "all") == n(A, "slope_2", "F3", "all") - 3
    # every failed chunk is listed with its arm, cell and orbits; the clv chunks keep the orbits without a pilot error
    L = B["failed_chunks"]
    @test all(((arm, cell, _),) -> any(x -> arm in x["arms"] && x["cell"] == cell, L), which)
    @test length(L) == count(e -> e["status"] == "failed", AX.read_json(q.manifest)["chunks"])
    k = only(x for x in A["failed_chunks"] if x["arms"] == ["clv_d4"] && x["cell"] == "y3-b:R")
    reasons = AX.read_chunk_attrs(hd_file(c, "clv_d4", "y3-b:R", ""))["failure_reasons"]
    @test k["kept"] == [i for i in 1:3 if !any(r -> occursin("orbit $i,", r), reasons)]
    @test occursin(r"(?m)^#+ T15\b", read(b.tables, String))
end
