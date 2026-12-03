# Sections IND of experiments-d125.jl: D125m at full size (50 orbits per kind), G_2 against SALI, O33 (GALI laws through the runner's store).
function sec_ind()
    # ---- D125m [full]: 50 orbits per kind; SALI, FLI, MEGNO, OFLI, GALI columns equal the library reducers' finals bitwise
    orbs = v_orbits([("y3a", "reg", 50), ("ch2", "reg", 50), ("hh1", "st", 50)])
    tg = d86_spec("tangent"; id = "tg", members = ["FLI", "MEGNO", "SALI"]); g4 = d86_spec("tangent"; id = "g4", members = ["GALI"], gali_k = 4)
    g2 = d86_spec("tangent"; id = "g2", members = ["GALI"], gali_k = 2); of = d86_spec("tangent"; id = "of", members = ["FLI", "OFLI", "SALI"])
    arms = Any[d125_arm("ind-maps", "P", nothing, [100]; inds = ["tg", "g4", "g2"], cells = ["y3a", "ch2"], frames = ["a"]),
               d125_arm("ind-flow", "P", nothing, [160]; inds = ["tg", "g4", "g2", "of"], cells = ["hh1"], frames = ["a"], integrators = ["lf"])]
    t0 = time(); run = d125_campaign("v-ind50", d125_run(arms; specs = Any[tg, g4, g2, of]); orbits = orbs, threads = 8)
    info("D125m", "campaign of 150 orbits (50 per kind: froeschle, chain N = 2 open, henon_heiles), 3 indicator specs on maps and 4 on the flow, status $(run.res.status), wall $(round(time() - t0; digits = 1)) s; starts from the verify-only stream EX_SEED + 68000")
    ncol = Dict("froeschle" => 0, "chain" => 0, "henon_heiles" => 0); nbad = copy(ncol); norb = copy(ncol); ser = Dict{Tuple{Int, String}, Any}()
    d125_each(run) do it, raw, c, file
        k = it.system; o = it.orbit; sys = d125_item_system(it); x = Chaoslab.SVector{4, Float64}(d125_start(it)...); N = it.horizon
        col(name) = raw["orbits/$o/indicators/$(it.method)/$name"]
        same(a, b) = (ncol[k] += 1; a == b || (nbad[k] += 1))
        frame(kk) = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(kk), Float64)
        if it.method == "g4"
            fin = Chaoslab.Tangent.reducer_final(Chaoslab.GALI(), Chaoslab.Tangent.propagate_orbit(sys, x, frame(4), N, it.tau, (Chaoslab.GALI(),))[3][1])
            for j in 2:4
                same(col("GALI.gali$j")[end], Float64(fin.gali[j - 1]))
            end
            same(col("GALI.L")[end], Float64(fin.L))
        elseif it.method == "g2"
            ser[(o, "g2")] = col("GALI.gali2"); haskey(raw, "orbits/$o/indicators/g2/GALI.L") && info("D125m", "orbit $o: column L present for K = 2 < d = 4 (R37 item 2 says L only when K = d)")
        elseif it.method == "of"
            reds = (Chaoslab.FLI(; replace = false), Chaoslab.OFLI(Chaoslab.HenonHeilesFlow(); replace = false), Chaoslab.SALI())
            fins = Chaoslab.Tangent.propagate_orbit(sys, x, frame(2), N, it.tau, reds)[3]
            fo = Chaoslab.Tangent.reducer_final(reds[2], fins[2])
            tot = Chaoslab.ofli_total(fo, Chaoslab.ofli_initial(Chaoslab.HenonHeilesFlow(), x, frame(2)))   # with the s = 0 term (R37 item 2, third pass; the reducer final alone is the pre-5e7144f rule)
            same(col("OFLI.ofli")[end], Float64(tot.ofli)); same(col("OFLI.ofli1")[end], Float64(tot.ofli1))
            same(col("SALI.L")[end], Float64(Chaoslab.Tangent.reducer_final(reds[3], fins[3]).L)); same(col("FLI.fli1")[end], Float64(Chaoslab.Tangent.reducer_final(reds[1], fins[1]).fli1))
            same(col("SALI.sali")[end], Float64(Chaoslab.Tangent.reducer_final(reds[3], fins[3]).sali)); same(col("FLI.fli")[end], Float64(Chaoslab.Tangent.reducer_final(reds[1], fins[1]).fli)); norb[k] += 1
        else
            reds = (Chaoslab.FLI(; replace = false), Chaoslab.MEGNO(; replace = false), Chaoslab.SALI())
            fins = Chaoslab.Tangent.propagate_orbit(sys, x, frame(2), N, it.tau, reds)[3]
            fs, fm, ff = (Chaoslab.Tangent.reducer_final(reds[3], fins[3]), Chaoslab.Tangent.reducer_final(reds[2], fins[2]), Chaoslab.Tangent.reducer_final(reds[1], fins[1]))
            same(col("SALI.sali")[end], Float64(fs.sali)); same(col("SALI.L")[end], Float64(fs.L)); same(col("FLI.fli")[end], Float64(ff.fli)); same(col("FLI.fli1")[end], Float64(ff.fli1))
            for c in 1:2
                same(col("MEGNO.Y$c")[end], Float64(fm.Y[c])); same(col("MEGNO.Ybar$c")[end], Float64(fm.Ybar[c])); same(col("MEGNO.Ybar20_$c")[end], Float64(fm.Ybar20[c]))
            end
            ser[(o, "sali")] = col("SALI.sali"); norb[k] += 1
        end
    end
    for k in ("froeschle", "chain", "henon_heiles")
        emit("D125m", "$k: columns compared (the final of GALI K = 4, SALI, FLI, MEGNO and, on the flow, OFLI columns of $(norb[k]) orbits) against the library reducers", ncol[k], "0 differences", pf(nbad[k] == 0 && norb[k] == (k == "henon_heiles" ? 100 : 50)))
        emit("D125m", "$k: bitwise differences", nbad[k], "0", pf(nbad[k] == 0))
    end
    # G_2 of GALI (K = 2) equals the SALI-derived value: for unit vectors with angle theta, SALI = sqrt(2 - 2|cos theta|) and G_2 = sin theta = SALI sqrt(1 - SALI^2 / 4)
    wabs = 0.0; wrel = 0.0; nrow = 0; nor = 0
    for ((o, m), sr) in ser
        m == "g2" || continue
        haskey(ser, (o, "sali")) || continue
        sa = ser[(o, "sali")]; derived = sa .* sqrt.(1 .- sa .^ 2 ./ 4); nor += 1; nrow += length(sr)
        wabs = max(wabs, maximum(abs.(sr .- derived)))
        good = sa .>= 1e-3; any(good) && (wrel = max(wrel, maximum((abs.(sr .- derived)./derived)[good])))
    end
    emit("D125m", "G_2 (K = 2) against SALI sqrt(1 - SALI^2 / 4) on every grid row of $nor orbits (50 per kind) ($nrow rows), maximum absolute difference (SALI itself loses digits by cancellation below 1e-3)", wabs, "<= 64 eps_53 = $(fmt(64 * 2.0^-52)) (reading: 'SALI-derived L' is not defined for K = 2 < d)", pf(nor == 150 && wabs <= 64 * 2.0^-52))
    info("D125m", "relative difference on rows with SALI >= 1e-3: $(fmt(wrel))")
    # ---- O33: GALI laws on regular orbits of Y4, N = 2, through the runner's store (gali spec, criterion 14: K = -1, eps = 0.3, amplitude at most 0.3)
    o33 = d125_panel_orbits([("ch2", "reg", 20)]; controls = false); rng = StableRNG(EX_SEED + 68500)
    for o in o33
        st = [mod(0.3 * (2rand(rng) - 1), 2pi) for _ in 1:4]; o["start"] = st; o["start_dec"] = string.(st); o["param"] = "2;-1;0.3;open"
    end
    gg = d86_spec("tangent"; id = "g4", members = ["GALI"], gali_k = 4)
    r33 = d125_campaign("v-o33", d125_run(Any[d125_arm("o33", "P", nothing, [20000]; inds = ["g4"], cells = ["ch2"], frames = ["a"])]; specs = Any[gg]); orbits = o33, threads = 8)
    inband = 0; n33 = 0; minG2 = Inf; slopes = Vector{Float64}[]
    d125_each(r33) do it, raw, c, file
        o = it.orbit; t = Float64.(raw["orbits/$o/t"]); w = (t .>= 1000) .& (t .<= 20000)
        sl = map(2:4) do j
            g = raw["orbits/$o/indicators/g4/GALI.gali$j"]; x = log.(t[w]); y = log.(g[w]); xm, ym = mean(x), mean(y)
            sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
        end
        g2min = minimum(raw["orbits/$o/indicators/g4/GALI.gali2"][w]); minG2 = min(minG2, g2min); n33 += 1
        push!(slopes, sl); inband += all(abs.(sl .- (0.0, -2.0, -4.0)) .<= 0.4) && g2min >= 0.05
    end
    S = reduce(hcat, slopes)
    info("O33", "20 regular-start orbits of Y4 N = 2 (K = -1, eps = 0.3, start amplitude 0.3), N = 20000 handoffs, slope of ln G_k on ln n over [1e3, 2e4] on the stored grid: median (G_2, G_3, G_4) = $(round.(median(S; dims = 2)[:]; digits = 3)), min G_2 over the window $(fmt(minG2))")
    emit("O33", "orbits within 0.4 of (0, -2, -4) with min G_2 >= 0.05 (gali spec criterion 14; D108g pass rate 50 percent, spec text 70 percent)", "$inband of $n33", ">= 10 of 20", pf(n33 == 20 && inband >= 10))
    info("O33", "pass rate $(round(100 * inband / max(n33, 1); digits = 1)) percent against the spec text's 70 percent: $(inband >= 14 ? "met" : "below the 70 percent of the criterion text, above or below the 50 percent of D108g as printed on the previous line")")
end
