# Section EST of experiments-d125.jl: O34 (independent angle summary, cqr against the library loop, cqr bias), and the reading of the cqr series columns against R38.
function sec_est()
    run = get_all(); plan = run.plan
    info("EST", "campaign v-all status $(run.res.status), $(length(plan.items)) items, $(length(plan.chunks)) chunks")
    # ---- cqr: the stored values against the library's loop on the same orbit (O34), then against the wording of R38
    sp = Dict("cq2" => (2, 4), "cq4" => (4, 2)); l5 = Dict{Int, Any}(); rows = Any[]
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" || return
        it.method == "L5" && it.horizon == 2000 && (l5[it.orbit] = raw["orbits/$(it.orbit)/lyap/L5"]; return)
        haskey(sp, it.method) || return
        order, k = sp[it.method]; o = it.orbit; pre = "orbits/$o/"
        ser = raw[pre * "estimators/$(it.method)/series"]; t = raw[pre * "t"]
        cq = Chaoslab.ContinuousQR(d125_item_system(it), Chaoslab.HenonHeilesFlow(); order = order, orthogonality_tol = 1e-2)
        Q0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(k), Float64)
        _, _, fin, lib = Chaoslab.propagate_cqr_series(cq, Chaoslab.SVector{4, Float64}(d125_start(it)...), Q0, it.horizon; every = 1, orbit = o)
        byn = Dict(r.n => r for r in lib); h = d125_item_h(it); T = fin.t
        push!(rows, (it = it, k = k, ser = ser, t = Int.(t), byn = byn, fin = fin, h = h, T = T, l5 = get(l5, o, nothing), raw = raw))
    end
    # Expected values from the spec (R38 item 1, E59) and the library series (every Q-step: l, E): lambda_j(n) = l_j(n) / (n h) per unit time; orth(n) = running maximum of E over the Q-steps up to n.
    lam_ok = 0; lam_rel = 0.0; lam_bit = 0; mx_ok = 0; mono = 0; lastl = 0; lastm = 0; ns = [(r, sort!(collect(keys(r.byn)))) for r in rows]
    for (r, allns) in ns
        cm = Dict{Int, Float64}(); m = 0.0
        for n in allns
            m = max(m, Float64(r.byn[n].E)); cm[n] = m
        end
        want = [collect(Float64, r.byn[n].l) ./ (n * r.h) for n in r.t]
        got = [r.ser[i, 1:r.k] for i in eachindex(r.t)]
        lam_rel = max(lam_rel, maximum(maximum(abs.(g .- w) ./ abs.(w)) for (g, w) in zip(got, want)))
        lam_ok += all(i -> isapprox(got[i], want[i]; rtol = 1e-13), eachindex(got)); lam_bit += got == want
        mx_ok += all(i -> r.ser[i, r.k + 1] == cm[r.t[i]], eachindex(r.t)); mono += issorted(r.ser[:, r.k + 1])
        lastl += r.ser[end, 1:r.k] == collect(r.fin.lambda); lastm += r.ser[end, r.k + 1] == r.fin.Emax
    end
    N = length(rows)
    emit("CQR-R38", "lambda<j> at every target equals l_j / (n h) from the library's per-Q-step series: items within 1e-13 relative (bitwise items; largest relative difference)", "$lam_ok of $N ($lam_bit bitwise; $(fmt(lam_rel)))", "all (R38 item 1)", pf(lam_ok == N && N > 0))
    emit("CQR-R38", "last stored lambda<j> row equals the library's final lambda = l / t (bitwise)", "$lastl of $N", "all", pf(lastl == N))
    emit("CQR-R38", "orth at every target equals the running maximum of the library's per-Q-step defect E (bitwise)", "$mx_ok of $N", "all (R38 item 1)", pf(mx_ok == N))
    emit("CQR-R38", "orth is non-decreasing along the targets; last row equals the library's Emax (bitwise)", "$mono and $lastm of $N", "all", pf(mono == N && lastm == N))
    info("CQR-R38", "items: " * join(["$(r.it.method) orbit $(r.it.orbit): lambda_1 stored $(fmt(r.ser[end, 1])), library lambda_1 $(fmt(r.fin.lambda[1])), t = $(fmt(r.T)), orth stored $(fmt(r.ser[end, r.k + 1])), final current E $(fmt(r.fin.E))" for r in rows[1:min(end, 6)]], "; "))
    bias = [(r.it.method, r.it.orbit, r.ser[end, 1] - r.l5[end, 1]) for r in rows if r.l5 !== nothing]
    emit("O34", "stored cqr lambda_1 against the stored discrete L5 lambda_1 of the same orbit at 2000 steps (per unit time; a wrong unit would be off by t = 125): largest |difference|", join(["$m o$o $(fmt(b))" for (m, o, b) in bias], "; ") * " (max $(fmt(maximum(abs, last.(bias); init = 0.0))))", "<= 0.1 sanity (H2c measurand, not a tolerance)", pf(!isempty(bias) && all(b -> abs(b[3]) <= 0.1, bias)))
    # ---- clv: the summary recomputed independently from the series (exact nearest ranks, counts, histogram), 0 differences
    ser = Dict{Int, Any}(); sm = Dict{Int, Any}()
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" && (it.method in ("cls", "clr")) || return
        o = it.orbit; pre = "orbits/$o/estimators/$(it.method)/"
        it.method == "clr" ? (ser[o] = (raw[pre * "theta_min"], raw)) : (sm[o] = (raw[pre * "theta_summary"], raw[pre * "theta_hist"], raw[pre * "theta_summary@columns"], raw))
    end
    spc = d125_clv(id = "cls", store_angles = "summary", pilot_handoffs = 1000); nd = 0; ntot = 0
    for o in sort(collect(keys(sm)))
        haskey(ser, o) || continue
        th = sort(Float64.(vec(ser[o][1]))); n = length(th); got, hist, cols = sm[o][1], sm[o][2], sm[o][3]
        want = Float64[n, th[1], th[end]]
        for p in spc["probabilities"]
            q = d125_rat(p); push!(want, th[Int(cld(numerator(q) * n, denominator(q)))])
        end
        append!(want, [count(<(b), th) for b in spc["thresholds"]])
        lo, hi, nbin = spc["hist_lo"], spc["hist_hi"], spc["hist_bins"]; h = zeros(Int, nbin + 2)
        for v in log10.(th)
            h[v < lo ? 1 : v >= hi ? nbin + 2 : 2 + floor(Int, (v - lo) / (hi - lo) * nbin)] += 1
        end
        d = count(vec(got) .!= want) + count(vec(hist) .!= h); nd += d; ntot += length(want) + length(h)
        info("O34", "orbit $o: window + 1 = $n samples, columns $(cols), min $(fmt(th[1])), median $(fmt(th[cld(n, 2)])), hist $(vec(hist)), differences $d")
    end
    emit("O34", "angle summary and histogram recomputed from the stored theta_min series (exact nearest ranks, below counts, histogram, window + 1)", nd, "0 differences of $ntot values", pf(nd == 0 && ntot > 0))
    emit("O34", "summary item and series item of the same orbit agree on lambda_fwd (bitwise)", count(o -> haskey(ser, o) && sm[o][4]["orbits/$o/estimators/cls/lambda_fwd"] == ser[o][2]["orbits/$o/estimators/clr/lambda_fwd"], keys(sm)), "all $(length(sm))", pf(all(o -> sm[o][4]["orbits/$o/estimators/cls/lambda_fwd"] == ser[o][2]["orbits/$o/estimators/clr/lambda_fwd"], keys(sm))))
end
