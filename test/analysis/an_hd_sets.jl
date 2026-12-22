# Amendment D136, added at stage 03 (owner, 2026-12-22): the indicator set of the preregistration, the parts of W, the sizes of the sets, the slope errors. Uses the helpers of an_hd_store.jl.

@testset "D136i indicator set of the preregistration (H3, M5), parts of W (A1 item 2), slope errors (M7)" begin
    ix = Set([:GALI_2, :GALI_3, :GALI_4, :MEGNO, :FLI])
    @test Set(AN._hd_indicators("Y3")) == ix && Set(AN._hd_indicators("Y4")) == ix && Set(AN._hd_indicators("F3")) == union(ix, [:OFLI])

    p = hd_p()
    m = [100, 200, 400, 800, 1000]; e = [0.1, -0.2, 0.05, 0.15, -0.1]
    G = hcat(exp.(e), m .^ -2.0 .* exp.(e), m .^ -4.0)
    X = [ones(5) log.(m)]; b = X \ e; se = sqrt(sum(abs2, e - X * b) / 3 * inv(X' * X)[2, 2])
    s = AN.hd_gali_slope_errors(m, G, p)
    @test s[1] ≈ se rtol = 1e-10
    @test s[2] ≈ se rtol = 1e-10
    @test s[3] < 1e-10

    c = HDFix.campaign(); res = hd_run(c, an_path("hd-out-ix")); R = AX.read_json(res.results)
    st(R, item, f, v) = only(s for s in R["statistics"] if s["item"] == item && s["family"] == f && s["variant"] == v)
    for item in ("M_W", "U", "A_min"), f in ("Y3", "Y4", "F3")
        @test st(R, item, f, "W1")["n"] + st(R, item, f, "W2")["n"] == only(s for s in R["statistics"] if s["item"] == item && s["family"] == f && s["set"] == "W" && s["variant"] == "all")["n"]
    end
    # every statistic of a set has the orbits of that set (all est2 items of the fixture are present)
    for f in ("Y3", "Y4", "F3")
        k = R["counts"][f]
        @test hd_stat(res, "M_W", f, "W")["n"] == k["W"] && hd_stat(res, "sigma_median", f, "R")["n"] == k["R"]
        @test hd_stat(res, "M_ratio", f, "W/S")["n"] == k["W"] + k["S"] == hd_stat(res, "Q_agr", f, "W/S")["n"]
        @test hd_stat(res, "Q_det", f, "S")["n"] == k["S"] && hd_stat(res, "pattern", f, "R")["n"] <= k["R"]
    end
    # the LE values away from N_1 enter no rule of H3
    alt = HDFix.copy_of(c, "ix-le")
    for cell in ("y3-b", "y4-n2-w", "y4-n3-w", "f3-e8"), f in readdir(alt.store; join = true)
        AX.HDF5.h5open(f, "r+") do h
            AX.HDF5.read_attribute(h, "method") == "L1" && startswith(AX.HDF5.read_attribute(h, "cell"), cell) || return
            for o in keys(h["orbits"])
                t = read(h["orbits/$o/t"]); z = h["orbits/$o/lyap/L1"]; v = read(z)
                v[t .!= 32768, 1] .= 0.0; z[:, :] = v
            end
        end
    end
    Q = AX.read_json(hd_run(alt, an_path("hd-out-ix-le")).results)
    h3(R) = [s for s in R["statistics"] if s["item"] in ("U", "A_min", "Q_det")]
    @test h3(Q) == h3(R) && Q["decisions"]["H3"] == R["decisions"]["H3"]
    @test [s for s in Q["statistics"] if s["item"] == "Q_agr"] != [s for s in R["statistics"] if s["item"] == "Q_agr"]     # the change was read
end
