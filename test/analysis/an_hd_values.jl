# Amendment D136, added at stage 03 (owner, 2026-12-22). Uses the helpers of an_hd_store.jl.
# Every statistic of the decisions, computed a second time from the store with HDF5 alone and the text of E92 to E100.
@testset "D136g to D136j the point value of every decision statistic on the runner's store" begin
    c = HDFix.campaign(); res = hd_run(c, an_path("hd-out-values")); R = AX.read_json(res.results)
    KL(h) = "KahanLi,8,1/$h"; med = an_median; mean_(v) = sum(v) / length(v)
    raw = hd_raw(c); ind = Dict{Any, Any}()
    for f in readdir(c.store; join = true)
        AX.HDF5.h5open(f, "r") do h
            rd(x, k) = AX.HDF5.read_attribute(x, k)
            rd(h, "status") == "ok" || return
            for id in keys(h["orbits"])
                o = h["orbits"][id]; haskey(o, "indicators") || continue
                z = o["indicators"][rd(h, "method")]; haskey(z, "series") || continue
                for (j, col) in enumerate(rd(z["series"], "columns"))
                    ind[(col, parse(Int, id))] = (t = read(o["t"]), v = read(z["series"])[:, j])
                end
            end
        end
    end
    f3(o) = o["cell"] == "f3-e8"; fam(o) = f3(o) ? "F3" : startswith(o["cell"], "y3") ? "Y3" : "Y4"
    at(x, n) = x.lam[only(findall(==(n), x.t)), :]
    est(m, fr, o) = raw[(m, fr, f3(o) ? KL(20) : "", 32768, o["id"])]
    est1(m, o) = raw[(m, "a", f3(o) ? KL(20) : "", 32768, o["id"])]
    set(f, s...) = [o for o in c.orbits if !o["control"] && fam(o) == f && res.labels[o["id"]].set in s]
    val(item, f, s, v = "all") = only(x for x in R["statistics"] if (x["item"], x["family"], x["set"], x["variant"]) == (item, f, s, v))["value"]
    same(a, b) = a === nothing ? b === nothing : b !== nothing && isapprox(a, b; rtol = 1e-10)
    lref(o) = at(est1("L5", o), 32768)[1]

    function sigma(o)
        ms = [est(m, fr, o) for (m, fr) in (("L1", "a"), ("L3", "b"), ("L4", "c"), ("L4b", "d"), ("L5", "e"))]
        d = maximum(size(x.lam, 2) for x in ms)
        return maximum(begin v = [at(x, 1000)[i] for x in ms if size(x.lam, 2) >= i]; maximum(v) - minimum(v) end for i in 1:d)
    end
    MW(f, s) = med([sigma(o) / lref(o) for o in set(f, s)])
    for f in ("Y3", "Y4", "F3")
        @test same(val("M_W", f, "W"), MW(f, :W))
        @test same(val("M_ratio", f, "W/S"), MW(f, :W) / MW(f, :S))
        @test same(val("sigma_median", f, "R"), med(sigma.(set(f, :R))))
        @test same(val("f_b", f, "RC"), mean_([abs(at(est1("L1", o), 32768)[1] - lref(o)) <= 1e-8 for o in set(f, :R, :W, :S)]))
    end

    # H2b on W and S of F3
    int(o, a, N) = at(raw[("L5", "a", a, N, o["id"])], N)[1]
    for s in (:W, :S)
        A = set("F3", s); ref(o) = int(o, KL(40), 62500)
        @test same(val("d0", "F3", string(s)), mean_([int(o, KL(10), 15625) - ref(o) for o in A]))
        cq(o) = only(x for (k, x) in raw if k[1] == "cqr4" && k[2] == "f" && k[3] == KL(20) && k[5] == o["id"])
        E = maximum(abs(mean_([at(x(o), 31250)[1] - at(est1("L5", o), 31250)[1] for o in A])) for x in ((o -> est1(m, o) for m in ("L1", "L3", "L4", "L4b"))..., cq))
        @test same(val("E_eff", "F3", string(s)), E)
    end
    # H2c on every F3 start
    F = [o for o in c.orbits if !o["control"] && f3(o)]
    b(q, a, n, N) = med([maximum(abs.(at(raw[(q, "a", a, N, o["id"])], n) .- at(raw[("L5", "a", a, N, o["id"])], n))) for o in F])
    y = log.([b("cqr4", KL(10), 1250, 10000), b("cqr4", KL(20), 2500, 20000), b("cqr4", KL(40), 5000, 40000)])
    @test same(val("slope_4", "F3", "all"), (y[1] - y[3]) / log(4))
    @test same(val("rho_int", "F3", "all"), b("cqr4", "PEFRL,,1/20", 2500, 20000) / b("cqr4", KL(20), 2500, 20000))

    # H3: table V1, I_X of the preregistration
    X(f) = f == "F3" ? ("SALI.sali", "GALI.gali3", "GALI.gali4", "MEGNO.Ybar20_1", "FLI.fli", "OFLI.ofli") : ("SALI.sali", "GALI.gali3", "GALI.gali4", "MEGNO.Ybar20_1", "FLI.fli")
    k_(x) = x == "SALI.sali" ? 2 : x == "GALI.gali3" ? 3 : x == "GALI.gali4" ? 4 : 0
    Nc(x) = x == "GALI.gali4" ? 1600 : 25600
    function verdict(x, o, i)
        s = ind[(x, o["id"])]; n, v, k = s.t[i], s.v[i], k_(x)
        isfinite(v) || return "u"
        if k > 0
            k > 2 && v < 2k * eps() && n > (20k * eps())^(-1 / (2 * (k - 2))) && return "u"
            return v <= 1e-3 * float(n)^(-2 * (k - 2)) ? "c" : "r"
        end
        w = s.v[findmin(t -> (abs(t - n / 10), -t), s.t)[2]]
        return !isfinite(w) || w <= 0 ? "u" : v / w >= 5 ? "c" : "r"
    end
    function tdet(x, o)
        s = ind[(x, o["id"])]; want = res.labels[o["id"]].rho === :R ? "r" : "c"; t = nothing
        for i in reverse(eachindex(s.t))
            s.t[i] > Nc(x) && continue
            (s.t[i] < 50 || verdict(x, o, i) != want) && break
            t = s.t[i]
        end
        return t === nothing || t > Nc(x) / 4 ? Nc(x) / 4 : float(t)
    end
    for f in ("Y3", "Y4", "F3")
        V = [[verdict(x, o, findfirst(>=(1600), ind[(x, o["id"])].t)) for x in X(f)] for o in set(f, :W)]
        V = [v for v in V if !("u" in v)]
        @test same(val("U", f, "W"), isempty(V) ? nothing : mean_([length(unique(v)) > 1 for v in V]))
        @test same(val("A_min", f, "W"), isempty(V) ? nothing : minimum(mean_([v[i] == v[j] for v in V]) for i in eachindex(X(f)) for j in 1:(i - 1)))
        M = [(med([tdet(x, o) for o in set(f, :S)]), Nc(x) / 4) for x in X(f)]; low = [m for (m, z) in M if m < z]
        @test same(val("Q_det", f, "S"), isempty(low) ? nothing : maximum(first.(M)) / minimum(low))
    end
    ls(x, y) = ([ones(length(x)) x] \ y)[2]
    slope(k, o) = (s = ind[(k == 2 ? "GALI.gali2" : "GALI.gali$k", o["id"])]; w = 100 .<= s.t .<= 1000; ls(log.(s.t[w]), log.(s.v[w])))
    N2(o) = o["cell"] != "y4-n3-w"
    for f in ("Y3", "Y4", "F3")
        P = [all(k -> abs(slope(k, o) + 2 * (k - 2)) <= 0.5, 2:4) for o in set(f, :R) if N2(o)]
        @test same(val("pattern", f, "R"), isempty(P) ? nothing : mean_(P))
    end
    # RP4
    cells = [o for o in c.orbits if !o["control"] && o["cell"] in ("y3-b", "y4-n2-w")]; band = ((-0.1, 0.1), (-2.3, -1.7), (-4.3, -3.7))
    reg = [o for o in cells if res.labels[o["id"]].rho === :R]; cha = [o for o in cells if res.labels[o["id"]].rho === :C]
    a = R["decisions"]["RP4"]["a"]; q = R["decisions"]["RP4"]["b"]
    @test (a["passed"], a["n"]) == (count(o -> all(k -> band[k - 1][1] <= slope(k, o) <= band[k - 1][2], 2:4), reg), length(reg))
    fits = map(cha) do o
        l = at(est1("L5", o), 32768)
        [begin s = ind[("GALI.gali$k", o["id"])]; w = 1e-12 .<= s.v .<= 1e-3
             count(w) < 3 ? nothing : abs(-ls(Float64.(s.t[w]), log.(s.v[w])) / sum(l[1] - l[j] for j in 2:k) - 1) <= 0.3 end for k in 2:4]
    end
    fits = [[x for x in v if x !== nothing] for v in fits]; fits = [v for v in fits if !isempty(v)]
    @test (q["passed"], q["n"]) == (count(all, fits), length(fits))
end
