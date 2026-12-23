# Amendment D136, added at stage 04. Each testset closes one defect of the failure injection (D136o) that no earlier test saw: the defect left every value of the small fixture unchanged.
# Orbits built by hand carry the reduced quantities; the expected numbers follow from the text of E92 to E100.
wire_orbit(id, fam, cell, rho, set, d; N = 2) =
    (id = id, cell = cell, class = "C", fam = fam, N = N, label = (rho = rho, set = set, W1 = set === :W, W2 = false, r = 1.0, phi = 1.0), d = Dict{Any, Any}(d))
wire_params() = AN.hd_read_params(HDFix.TABLE; prereg = HDFix.PREREG)
wire_stat(S, item, fam, set, v = "all") = only(s for s in S if (s.item, s.family, s.set, s.variant) == (item, fam, set, v))
wire_rows(text, sec) = [strip.(split(l, '|')[2:(end - 1)]) for l in split(match(Regex("(?ms)^## $sec .*?(?=^## )"), text).match, '\n') if startswith(l, "| ")]

@testset "D136o Delta_QR takes every exponent and the four QR estimators (T3 against the store)" begin
    c = HDFix.campaign(); res = hd_run(c, an_path("hd-out-wire")); raw = hd_raw(c)
    rows = wire_rows(read(res.tables, String), "T3")
    for cell in HDFix.CELLS
        o = [x["id"] for x in c.orbits if x["cell"] == cell && !x["control"] && res.labels[x["id"]].rho in (:R, :C)]
        at(m, i) = (x = raw[(m, "a", cell == "f3-e8" ? "KahanLi,8,1/20" : "", 32768, i)]; x.lam[findfirst(==(32768), x.t), :])
        spread(i) = (v = reduce(hcat, at(m, i) for m in ("L3", "L4", "L4b", "L5")); maximum(maximum(v; dims = 2) - minimum(v; dims = 2)))
        row = only(r for r in rows if r[1] == cell && r[2] == "Delta_QR")
        @test parse(Float64, row[6]) ≈ maximum(spread, o) rtol = 1e-10
    end
end

@testset "D136o H2c counts the starts with label U (P145)" begin
    p = wire_params(); S = NamedTuple[]
    b(g, q) = (h = AN._hd_step(g); q == 2 ? h^2 : g == "PEFRL,,1/20" ? 2 * h^4 : h^4)
    d = Dict{Any, Any}((:hc, q, g, tag) => [1.0 + b(g, q), -1.0] for q in (2, 4), g in ("KahanLi,8,1/10", "KahanLi,8,1/20", "KahanLi,8,1/40", "PEFRL,,1/20"), tag in (:Tc, :Tr))
    foreach(g -> foreach(t -> d[(:hc, :L5, g, t)] = [1.0, -1.0], (:Tc, :Tr)), ("KahanLi,8,1/10", "KahanLi,8,1/20", "KahanLi,8,1/40", "PEFRL,,1/20"))
    os = [wire_orbit(i, "F3", "f3-e8", i <= 15 ? :C : :U, i <= 15 ? :S : :U, d) for i in 1:25]
    v = AN.hd_h2c!(S, os, p)
    @test v.verdict === :supported                                    # 25 starts; without the 10 of label U the set is below min_set
    @test wire_stat(S, "slope_2", "F3", "all").n == 25 && wire_stat(S, "slope_2", "F3", "all").value ≈ 2 && wire_stat(S, "slope_4", "F3", "all").value ≈ 4
    @test wire_stat(S, "rho_int", "F3", "all").value ≈ 2 && wire_stat(S, "slope_2", "F3", "U").n == 10
end

@testset "D136o H3a drops an orbit with an undecided verdict, and H3 has its own level (m_H = 12)" begin
    p = wire_params(); S = NamedTuple[]; I = (:FLI, :MEGNO, :GALI_2, :GALI_3, :GALI_4)
    verd(vs) = Dict{Any, Any}((:verd, X) => (t = [100, p.b_primary, p.N_c], v = fill(x, 3)) for (X, x) in zip(I, vs))
    agree, undecided = (:chaotic, :chaotic, :chaotic, :chaotic, :chaotic), (:chaotic, :chaotic, :chaotic, :chaotic, :undecided)
    os = [wire_orbit(i, "Y3", "y3-b", :C, :W, verd(i <= 24 ? agree : undecided)) for i in 1:30]
    AN._hd_h3a!(S, "Y3", os, p)
    u, a = wire_stat(S, "U", "Y3", "W"), wire_stat(S, "A_min", "Y3", "W")
    @test u.n == 24 && u.value == 0 && a.n == 24 && a.value == 1
    @test u.lo == 0 && isapprox(u.hi, 1 - (0.05 / 12 / 2)^(1 / 24); rtol = 1e-9)       # exact interval of 0 of 24 at the level of H3
end

@testset "D136o RP4b: the predicted rate is the sum of lambda_1 - lambda_j, and the share follows" begin
    p = wire_params(); lam = [0.10, 0.02, -0.02, -0.10]
    rates(f) = Any[f * 0.08, f * 0.20, f * 0.40]                                         # k = 2, 3, 4
    orbit(i, f) = wire_orbit(i, "Y3", "y3-b", :C, :S, Dict{Any, Any}((:end, "L5") => lam, :rates => rates(f)))
    r = AN.hd_rp4([orbit(i, i <= 9 ? 1.0 : 2.0) for i in 1:10], p)
    @test r.b.n == 10 && r.b.passed == 9 && r.no_fit == 0
    @test AN.hd_rp4([orbit(1, 1 + 0.9 * p.rp4_rate_tol)], p).b.passed == 1 && AN.hd_rp4([orbit(1, 1 + 1.1 * p.rp4_rate_tol)], p).b.passed == 0
end

@testset "D136o T13: an orbit named by a pilot error is lost, the others of its chunk are kept (E91)" begin
    c = HDFix.campaign(); res = hd_run(c, an_path("hd-out-wire")); m = AX.read_json(c.manifest)
    named, kept = Set{Int}(), Set{Int}()
    for e in m["chunks"]
        (e["status"] == "failed" && startswith(only(e["arms"]), "clv")) || continue
        AX.HDF5.h5open(joinpath(c.store, "chunk-$(lpad(e["ordinal"], 5, '0')).h5"), "r") do h
            ids = parse.(Int, keys(h["orbits"])); text = join(AX.HDF5.read_attribute(h, "failure_reasons"), "\n")
            bad = Set(parse(Int, x.captures[1]) for x in eachmatch(r"orbit (\d+)", text)); union!(named, bad); union!(kept, setdiff(ids, bad))
        end
    end
    rows = wire_rows(read(res.tables, String), "T13"); cells = [r for r in rows if r[1] in HDFix.CELLS]
    total(j) = sum(parse(Int, r[j]) for r in cells); lab(s) = count(i -> haskey(res.labels, i) && res.labels[i].set in (:R, :W, :S), s)
    @test !isempty(named) && total(6) == lab(named) && total(5) == lab(kept) && total(7) == 0
    @test all(r -> parse(Int, r[4]) + parse(Int, r[6]) == parse(Int, r[3]), cells)
end

@testset "D136k a CLV orbit whose frame broke down is lost for H4 alone (E89, E91)" begin
    q = HDFix.copy_of(HDFix.campaign(), "breakdown")
    f = only(x for x in readdir(q.store; join = true) if endswith(x, ".h5") && (a = AX.read_chunk_attrs(x); a["status"] == "ok" && a["arms"] == ["clv_f3"]))
    hd_edit(f) do h                                                  # what the runner writes for it: the flag, a chunk with status ok, no finite state
        o = h["orbits"][first(sort(keys(h["orbits"])))]; s = read(o["state"])
        AX.HDF5.delete_attribute(o, "flags"); AX.HDF5.write_attribute(o, "flags", ["breakdown_tau"])
        AX.HDF5.delete_object(o, "state"); o["state"] = fill(NaN, size(s))
    end
    a, b = hd_run(HDFix.campaign(), an_path("hd-out-wire")), hd_run(q, joinpath(q.dir, "out"))
    @test AX.read_json(a.results)["statistics"] == AX.read_json(b.results)["statistics"]
    t(r) = (x = wire_rows(read(r.tables, String), "T15"); [parse(Int, only(l for l in x if l[1] == n)[4]) for n in ("clv kept from a failed chunk", "clv lost: pilot", "clv lost: other")])
    @test t(b) == t(a) .+ [0, 0, 1]
end

@testset "RP4 reports the measured exponents of y4-n2-w beside those of the source" begin
    c = HDFix.campaign(); res = hd_run(c, an_path("hd-out-wire")); raw = hd_raw(c); T = wire_rows(read(res.tables, String), "T2")
    ids = [o["id"] for o in c.orbits if o["cell"] == "y4-n2-w" && !o["control"] && res.labels[o["id"]].rho === :C]
    for i in 1:2
        v = an_median([(x = raw[("L5", "a", "", 32768, id)]; x.lam[findfirst(==(32768), x.t), i]) for id in ids])
        row = only(r for r in T if r[1] == "lambda_$i"); @test parse(Float64, row[2]) ≈ v rtol = 1e-10
        @test parse(Float64, row[3]) == (0.07, 0.008)[i]
    end
end

@testset "D136l an output folder never holds two outcomes" begin
    c = HDFix.campaign(); out = an_path("hd-out-stale"); mkpath(out)
    write(joinpath(out, "$(AN.HD_SLUG)-defect.md"), "earlier")
    @test an_rejects(() -> hd_run(c, out), ["defect.md", "another output folder"]) && readdir(out) == ["$(AN.HD_SLUG)-defect.md"]
end
