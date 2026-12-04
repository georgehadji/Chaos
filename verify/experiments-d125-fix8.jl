# Section FIX8 of experiments-d125.jl (seventh pass, code ead6ec1): Amendment D131 (a, b, c, d) and the review-6 findings R6-F1 (HIGH), R6-F2, R6-F3, R6-F4.
# Expected values come from the spec (E48, E60, E61, R34 item 4, D131 items 1 to 4) and from the library run directly on the item's system, start and frame (`propagate_clv_orbit` with `outputs = (:V,)`
# and an angle computed here by QR + SVD from the CLVs; the library Benettin run for the screening, with a 256-bit evaluation of the compensated total and of the divisions), never from the runner's
# record or code. The stored files are read with the helpers of the package suite. Reused from FIX5 (same file set): `f5_root`.
function sec_fix8()
    f8_clv(); f8_screen(); f8_gali(); f8_l6()
end

f8_hh_integ() = Any[Dict{String, Any}("id" => "lf5", "method" => "Leapfrog", "scheme" => "DKD", "step" => "0.05")]
const F8_QP = ((0.10859304666594954, 0.04982462541440069), (-0.28666578684736294, 0.16996262433524945), (0.20859375252331053, 0.00566635167837104))   # hh1 orbits 7, 8, 9 (U = {1,3}, {1,3}, {1}), found offline by the stage 02 scan
const F8_TAU, F8_PILOT, F8_FRAC = 3, 400, 0.1
function f8_orbits()
    nh = 0
    return map(d125_panel_orbits()) do o
        o["cell"] == "hh1" || return o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, F8_QP[nh += 1]...)
        st === :ok || error("hh1 start not on the energy shell")
        return merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
end

# ---------------------------------------------------------------- R6-F1 (HIGH), D131a: the angle sets of a clv item are the CLVs of exactly U and of its mirror {d + 1 - i : i in U}, ascending
function f8_pilot_U(it)                                                 # E60: U = {i : lambda_i^p >= unstable_fraction lambda_1^p}, the pilot spectrum of the library L5 run, one division by (n_p tau) h
    sys = d125_flow_map(f8_hh_integ()[1], Float64); x = Chaoslab.SVector{4, Float64}(d125_start(it)...)
    W = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(4), Float64)
    f = Chaoslab.propagate(sys, [x], F8_PILOT * it.tau; k = 4, tau = it.tau, seed = parse(Int, it.run_seed), reducers = (EX_RED["L5"](),), W0 = [W]).finals[1][1]
    lam = Float64.((f.sum .+ f.comp) ./ ((F8_PILOT * it.tau) * Chaoslab.exact(Float64, "0.05")))
    return [i for i in 1:4 if lam[i] >= F8_FRAC * lam[1]]
end
# minimum principal angle between the spans of the columns A and B of the CLV matrix V (d x k), by QR then SVD: the independent computation (no library angle code)
function f8_minangle(V, A, B)
    Q1 = Matrix(qr(V[:, A]).Q); Q2 = Matrix(qr(V[:, B]).Q)
    return acos(clamp(maximum(svdvals(Q1' * Q2)), -1.0, 1.0))
end
function f8_run_clv(it, raw)                                            # library covariant-vector run with the stored transients; returns the CLVs of every sample
    o = it.orbit; pre = "orbits/$o"; nf = Int(raw[pre * "@n_f"]); nb = Int(raw[pre * "@n_b"])
    clv = Chaoslab.ClvGinelli(d125_flow_map(f8_hh_integ()[1], Float64); tau = it.tau, h = Chaoslab.exact(Float64, "0.05"), orthonormalizer = Chaoslab.HouseholderQR(), storage = :store, block = 0)
    return Chaoslab.propagate_clv_orbit(clv, Chaoslab.SVector{4, Float64}(d125_start(it)...), nf, 40, nb; k = 4, seed = parse(Int, it.run_seed), orbit = o,
                                        W0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(4), Float64), outputs = (:V,))
end
function f8_clv()
    spec = d125_clv(id = "cl", storage = "store", store_angles = "series", pilot_handoffs = F8_PILOT, window = 40, unstable_fraction = F8_FRAC)
    arms = Any[d125_arm("clv", "P", nothing, [99]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], tau = [F8_TAU])]
    run = d125_campaign("v-f8-clv", d125_run(arms; integrators = f8_hh_integ(), estimators = Any[spec]); orbits = f8_orbits(), threads = 4)
    emit("D131a", "clv campaign (hh1 Leapfrog DKD 0.05, tau 3, pilot 400, window 40, unstable_fraction 0.1, Float64; orbits 7, 8, 9): status", run.res.status, "complete", pf(run.res.status == "complete"))
    seen = Int[]; nonprefix = Int[]
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" || return
        o = it.orbit; pre = "orbits/$o"; k = o - 6
        U = f8_pilot_U(it); M = sort!([5 - i for i in U]); prefix = U == collect(1:length(U))
        emit("D131a", "orbit $o: U from the library pilot (E60), recorded unstable_count", "U = $U, count $(raw[pre * "@unstable_count"])", "U = $([[1, 3], [1, 3], [1]][k]), count = |U|",
             pf(U == [[1, 3], [1, 3], [1]][k] && raw[pre * "@unstable_count"] == length(U)))
        r = f8_run_clv(it, raw); V = r.V
        got = vec(Float64.(raw[pre * "/estimators/cl/theta_min"]))
        right = [f8_minangle(@view(V[:, :, n]), U, M) for n in 1:41]                                           # CLVs of exactly U and of the mirror, ascending
        old = [f8_minangle(@view(V[:, :, n]), collect(1:length(U)), collect((5 - length(U)):4)) for n in 1:41] # the sets of the review-6 defect: the prefix 1:|U| and the suffix
        dmax = maximum(abs.(got .- right)); dold = maximum(abs.(got .- old))
        emit("D131a", "orbit $o: stored theta_min series (41 values) against the independent principal angle (QR + SVD of the library CLVs of U = $U and $M): max abs difference", dmax, "< 1e-9", pf(length(got) == 41 && dmax < 1e-9))
        # library bitwise: the first row of the angles of ClvGinelli with angle_sets = (U, mirror)
        clv = Chaoslab.ClvGinelli(d125_flow_map(f8_hh_integ()[1], Float64); tau = it.tau, h = Chaoslab.exact(Float64, "0.05"), orthonormalizer = Chaoslab.HouseholderQR(), storage = :store, block = 0)
        lib = Chaoslab.propagate_clv_orbit(clv, Chaoslab.SVector{4, Float64}(d125_start(it)...), Int(raw[pre * "@n_f"]), 40, Int(raw[pre * "@n_b"]); k = 4, seed = parse(Int, it.run_seed), orbit = o,
                                           W0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(4), Float64), outputs = (), angle_sets = (U, M))
        nb = count(vec(Float64.(lib.angles[1, :])) .!= got)
        emit("D131a", "orbit $o: stored theta_min against the library angles of angle_sets = (U, mirror), values differing (bitwise)", "$nb of 41", "0", pf(nb == 0))
        push!(seen, o)
        if prefix
            emit("D131a", "orbit $o (U = {1}, a prefix): the old prefix and suffix sets give the same angles (unchanged)", dold, "same as the exact sets (max |old - right| < 1e-9)", pf(maximum(abs.(old .- right)) < 1e-9))
        else
            push!(nonprefix, o)
            emit("D131a", "orbit $o (U = $U not a prefix): minimum over the series, exact sets U / mirror against the old sets 1:2 / 3:4 (spec: exact 0.6131 and 0.0934, old 0.5895 and 0.0903)",
                 "$(fmt(minimum(right))) against $(fmt(minimum(old))), max |stored - old| $(fmt(dold))", "old sets differ from the stored angles", pf(dold > 1e-6 && minimum(right) != minimum(old)))
        end
    end
    emit("D131a", "orbits checked", sort(seen), "[7, 8, 9]", pf(sort(seen) == [7, 8, 9]))
    emit("D131a", "non-vacuous: orbits whose U is not a prefix", sort(nonprefix), "[7, 8]", pf(sort(nonprefix) == [7, 8]))
end

# ---------------------------------------------------------------- R6-F2, D131b: the screening total G is the compensated total, lambda = G / (N h), r = G(N) / G(N_b)
function f8_ref_G(sys, x, W, n, tau)                                    # library Benettin run: total = sum + comp rounded once; defect form = Float64(per-step lambda) * n
    r = Chaoslab.Benettin(); f = ex_Tg.reducer_final(r, ex_Tg.propagate_orbit(sys, x, W, n, tau, (r,))[3][1])
    s, cp = only(f.sum), only(f.comp)
    total = Float64(setprecision(() -> BigFloat(s) + BigFloat(cp), BigFloat, 256))                              # 256-bit sum of the compensated pair, rounded once
    return total, Float64(only(f.lambda)) * n
end
ulps(a, b) = a == b ? 0.0 : abs(a - b) / (nextfloat(abs(b)) - abs(b))
function f8_screen_one(label, flow::Bool)
    seed = 7; M = 120; N, tau, back = flow ? (3000, 3, 10) : (3000, 1, 10); Nb = N ÷ back
    itext = "Leapfrog,DKD,0.05"
    sys = flow ? XP.systems_map(Float64, "henon_heiles", "1/12", itext; wrapped = false) : XP.systems_map(Float64, "froeschle", "0.5;0.7;0.3", nothing; wrapped = true)
    id = flow ? "hh1" : "y3a"
    pts = flow ? XP.systems_flow_starts(seed, id, "1/12", ("-0.3", "0.4", "-0.25", "0.25"), M)[1] : XP.systems_points(seed, id, 4, M)
    h = flow ? Chaoslab.exact(Float64, "0.05") : 1.0
    hbig = flow ? setprecision(() -> Chaoslab.exact(BigFloat, "0.05"), BigFloat, 256) : BigFloat(1)
    c = (id = id, scr_steps = N, scr_tau = tau, scr_back = back)
    for nt in (1, 4)
        G, Gb, failed = zeros(M), zeros(M), zeros(Bool, M)
        XP._screen_points!(G, Gb, failed, c, sys, pts, seed, Val(4), !flow, nt)
        sc = d94_sseed(d125_dev_text(seed, id))
        nG = nGb = nlam = nr = nlam_old = nG_old = nr_old = 0; maxG = maxlam = maxr = 0.0; maxold = 0.0
        for j in 1:M
            x0 = Chaoslab.SVector{4, Float64}(pts[j]...); x = flow ? x0 : Chaoslab.torus_state(sys, x0)
            W = Chaoslab.initial_deviations(sc, j, Val(4), Val(1), Float64)
            tot, old = f8_ref_G(sys, x, W, N, tau); totb, oldb = f8_ref_G(sys, x, W, Nb, tau)
            nG += G[j] != tot; nGb += Gb[j] != totb; maxG = max(maxG, ulps(G[j], tot))
            # the stored-side quantities the builder forms from G: lambda = G / (N h) in one division, r = G / Gb; 256-bit division of the totals as the reference
            lam_ref = Float64(setprecision(() -> BigFloat(tot) / (N * hbig), BigFloat, 256)); r_ref = totb > 0 ? Float64(setprecision(() -> BigFloat(tot) / BigFloat(totb), BigFloat, 256)) : nothing
            lam = G[j] / (N * h); r = XP.screen_ratio(G[j], Gb[j])
            nlam += lam != lam_ref; nr += r != r_ref; maxlam = max(maxlam, ulps(lam, lam_ref)); r === nothing || r_ref === nothing || (maxr = max(maxr, ulps(r, r_ref)))
            nG_old += old != tot; nlam_old += (old / (N * h)) != lam_ref; nr_old += (oldb > 0 ? old / oldb : nothing) != r_ref; maxold = max(maxold, ulps(old, tot))
        end
        tag = "$label, $nt task(s)"
        emit("D131b", "$tag ($M seeded starts, N_scr $N, tau $tau, scr_back $back): G(N_scr) and G(N_scr / scr_back) differing from the library compensated total rounded once (256-bit sum)", "$nG and $nGb of $M", "0 of 120", pf(nG == 0 && nGb == 0 && !any(failed)))
        emit("D131b", "$tag: lambda = G / (N h) and r = G / Gb differing from the 256-bit division of the reference totals (max ulp of lambda, r)", "$nlam and $nr of $M (max $(fmt(maxlam)), $(fmt(maxr)) ulp)", "0 of 120, 0 of 120", pf(nlam == 0 && nr == 0))
        info("D131b", "$tag: the per-step form Float64(lambda_step) * n differs from the total in $nG_old of $M points (max $(fmt(maxold)) ulp), its lambda in $nlam_old, its r in $nr_old" * (flow ? "" : " (spec: a map is not affected in the review sample)"))
        flow && emit("D131b", "$tag: non-vacuous, the defect form differs from the one-rounding value on this data (G points)", nG_old, ">= 1", pf(nG_old >= 1 && nlam_old >= 1))
    end
end
f8_screen() = (f8_screen_one("flow cell hh1 (Leapfrog DKD 0.05)", true); f8_screen_one("map cell y3a (Froeschle, wrapped)", false))

# ---------------------------------------------------------------- R6-F3, D131c: gali_k of an arm with orbits = "controls" against the d of each control
function f8_control(system, param, d, ex; id)
    return Dict{String, Any}("id" => id, "cell" => "controls", "class" => "control", "system" => system, "param" => param, "start" => zeros(d), "start_dec" => fill("0", d),
                             "control" => true, "control_kind" => system == "linear" ? "y5" : "chain_origin", "dimension" => d, "exact_exponents" => ex, "in_D" => false,
                             "run_seed" => string(EX_RUN_SEED), "orbit_seed" => string(EX.orbit_seed(EX_RUN_SEED, id)))
end
const F8_CTL = Dict(:d4 => [("linear", "3;5/2", 4)], :d6 => [("linear", "3;5/2;4", 6), ("linear", "2;3/2;4", 6)], :d4d6 => [("linear", "3;5/2", 4), ("linear", "3;5/2;4", 6)], :d2d4 => [("chain", "1;1.5;0;open", 2), ("linear", "3;5/2", 4)])
function f8_panel(c::Symbol)
    orbs = d125_panel_orbits(; controls = false); n = length(orbs)
    for (i, (sy, pa, d)) in enumerate(F8_CTL[c])
        ex = sy == "linear" ? d125_exact_y5(String.(split(pa, ";"))) : d125_exact_chain_origin(1, "1.5")
        push!(orbs, f8_control(sy, pa, d, ex; id = n + i))
    end
    return orbs
end
f8_gali_ctl(k) = d125_run(Any[d125_arm("maps", "P", ["L1", "L3", "L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"]),
                              d125_arm("ctl", "controls", nothing, [100]; inds = ["ga"], vectors = "d", frames = ["a"])]; specs = Any[d86_spec("tangent"; id = "ga", members = ["GALI"], gali_k = k)])
f8_gali_cell(k) = d125_run(Any[d125_arm("cells", "P", nothing, [100]; inds = ["ga"], cells = ["y3a"], frames = ["a"])]; specs = Any[d86_spec("tangent"; id = "ga", members = ["GALI"], gali_k = k)])
function f8_plan(tag, block, orbits)
    err = try; d125_plan(d125_fix(tag, block; orbits = orbits)); nothing; catch e; e; end
    return err, !isdir(ex_path("d125-$tag-store"))
end
function f8_gali()
    msg(e) = e isa ArgumentError ? e.msg : e === nothing ? "accepted" : first(sprint(showerror, e), 160)
    for k in (5, 6)
        e, clean = f8_plan("v-f8-gali-d6-$k", f8_gali_ctl(k), f8_panel(:d6))
        emit("D131c", "controls all d = 6, gali_k = $k: accepted", msg(e), "accepted", pf(e === nothing && clean))
    end
    e, clean = f8_plan("v-f8-gali-d4-4", f8_gali_ctl(4), f8_panel(:d4)); emit("D131c", "controls d = 4, gali_k = 4: accepted", msg(e), "accepted", pf(e === nothing && clean))
    e, clean = f8_plan("v-f8-gali-d2d4-2", f8_gali_ctl(2), f8_panel(:d2d4)); emit("D131c", "controls d = 2 and 4, gali_k = 2: accepted", msg(e), "accepted", pf(e === nothing && clean))
    n0 = length(d125_panel_orbits(; controls = false))
    for (c, k, dd, oid) in ((:d4d6, 5, 4, n0 + 1), (:d2d4, 3, 2, n0 + 1))
        e, clean = f8_plan("v-f8-gali-$c-$k", f8_gali_ctl(k), f8_panel(c)); m = msg(e)
        ok = e isa ArgumentError && occursin("gali_k", m) && occursin("$k", m) && occursin("d = $dd", m) && occursin("control", m) && occursin(Regex("orbit $oid(?![0-9])"), m) && !occursin("selected cell", m)
        emit("D131c", "controls $c, gali_k = $k: refused naming `gali_k`, $k, the control (orbit $oid) and d = $dd, no \"selected cell\"; nothing written", first(m, 200), "all named", pf(ok && clean))
    end
    e, clean = f8_plan("v-f8-gali-cell-5", f8_gali_cell(5), f8_panel(:d6)); m = msg(e)
    emit("D131c", "cell arm (cells = y3a, d = 4) on a panel whose controls have d = 6, gali_k = 5: still refused by the old dmin check (d = 4, selected cell)", first(m, 200), "ArgumentError naming gali_k, 5, d = 4, selected cell",
         pf(e isa ArgumentError && occursin("gali_k", m) && occursin("d = 4", m) && occursin("selected cell", m) && clean))
    e, clean = f8_plan("v-f8-gali-cell-4", f8_gali_cell(4), f8_panel(:d2d4)); emit("D131c", "cell arm (y3a, d = 4) on a panel with a d = 2 control, gali_k = 4: accepted", msg(e), "accepted", pf(e === nothing && clean))
end

# ---------------------------------------------------------------- R6-F4, D131d: a clv estimator with orthonormalizer L6 at a precision other than Float64 is refused at plan time
function f8_l6_block(orth, precisions)
    spec = d125_clv(id = "cl", orthonormalizer = orth, pilot_handoffs = F8_PILOT, window = 40, unstable_fraction = F8_FRAC)
    return d125_run(Any[d125_arm("clv", "P", nothing, [99]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], tau = [F8_TAU], precisions = precisions)]; integrators = f8_hh_integ(), estimators = Any[spec])
end
function f8_l6()
    msg(e) = e isa ArgumentError ? e.msg : e === nothing ? "accepted" : first(sprint(showerror, e), 160)
    for prec in ("Double64",)                                              # the only non-Float64 precision a clv estimator is offered at (BigFloat is refused by the block grammar, see the INFO below)
        fx = d125_fix("v-f8-l6-$(prec)", f8_l6_block("L6", ["Float64", prec]); orbits = f8_orbits())
        e = try; d125_plan(fx); nothing; catch e; e; end; m = msg(e)
        emit("D131d", "plan_run, clv estimator `cl` with L6 on precisions Float64 and $prec: ArgumentError naming `cl`, L6 and $prec", first(m, 200), "all named", pf(e isa ArgumentError && occursin("`cl`", m) && occursin("L6", m) && occursin(prec, m)))
        store = ex_store("v-f8-l6-$(prec)")
        err = try; ex_campaign(fx; store = store, threads = 1); nothing; catch e; e; end
        root = err === nothing ? nothing : f5_root(err); m2 = msg(root); nfiles = isdir(store) ? length(ex_chunk_files(store)) : 0
        emit("D131d", "run_campaign ($prec): the same ArgumentError (not from inside a task), chunk files in the store", "$(root === nothing ? "no error" : string(typeof(root))): $(first(m2, 120)); $nfiles files", "ArgumentError naming `cl`, L6, $prec; 0 files",
             pf(root isa ArgumentError && occursin("`cl`", m2) && occursin("L6", m2) && occursin(prec, m2) && nfiles == 0))
    end
    e = try; d125_plan(d125_fix("v-f8-l6-bf", f8_l6_block("L6", ["Float64", "BigFloat"]); orbits = f8_orbits())); nothing; catch e; e; end
    info("D131d", "BigFloat on a clv estimator arm is refused by the block grammar before the L6 rule is reached: " * first(msg(e), 160))
    e = try; d125_plan(d125_fix("v-f8-l6-f64", f8_l6_block("L6", ["Float64"]); orbits = f8_orbits())); nothing; catch e; e; end
    emit("D131d", "clv estimator with L6 on Float64 only: plans", msg(e), "accepted", pf(e === nothing))
    e = try; d125_plan(d125_fix("v-f8-l5-dd", f8_l6_block("L5", ["Float64", "Double64"]); orbits = f8_orbits())); nothing; catch e; e; end
    emit("D131d", "clv estimator with L5 on Float64 and Double64: plans as before", msg(e), "accepted", pf(e === nothing))
    ml6 = d125_run(Any[d125_arm("m", "P", ["L6"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"], precisions = ["Float64", "Double64"])])
    e = try; d125_plan(d125_fix("v-f8-l6-method", ml6)); nothing; catch e; e; end; m = msg(e)
    emit("D131d", "guard: the method L6 on a QR item at Double64 is still refused", first(m, 160), "ArgumentError naming L6, Double64", pf(e isa ArgumentError && occursin("L6", m) && occursin("Double64", m)))
end
