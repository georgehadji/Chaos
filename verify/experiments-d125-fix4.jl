# Section FIX4 of experiments-d125.jl (third pass, code 5e7144f): Amendment D127 (a, b) and the review-2 findings R2-F1, R2-F2, R2-F4, R2-F8.
# Expected values come from the spec (E58 and D127 item 1: R_sum = d sum_threshold / h, pair = C / (n_1 tau h) + R_sum; D127 item 2; R37 item 2; E57 step text), the library
# (`sum_threshold`, `effective_eps`, `ofli_total`, `ofli_initial`, the reducers) and the stored files, never from the runner's threshold or OFLI code. R2-F5 to R2-F7 stay covered by the (S) tests (ex_d125_fix4.jl).
# The runner's G_max and M_max are run quantities: they are recovered from the stored `sum` threshold by the spec formula and only bounded (Q = G_max / tau + M_max >= 1, since M_max >= 1 for a det = 1 map).
function sec_fix4()
    d127b(); thresholds(); ofli_f2()
end

const F4_INTEG = Any[Dict{String, Any}("id" => "lf20", "method" => "Leapfrog", "scheme" => "DKD", "step" => "1/20"),
                     Dict{String, Any}("id" => "lf40", "method" => "Leapfrog", "scheme" => "DKD", "step" => "1/40")]
f4_row(it) = first(r for r in F4_INTEG if d125_integ_text(r) == it.integrator)
f4_h(it) = it.system == "henon_heiles" ? d125_f64(f4_row(it)["step"]) : 1.0
f4_sys(it) = it.system == "henon_heiles" ? Chaoslab.IntegratorMap(d125_method(f4_row(it)["method"], f4_row(it)["scheme"], Float64), Chaoslab.HenonHeilesFlow(), f4_h(it)) : d125_system(it.system, String.(split(it.param, ";")), Float64)
f4_control(id, kind, dim, param, exact) = Dict{String, Any}("id" => id, "cell" => "controls", "class" => "control", "system" => kind == "y5" ? "linear" : "chain", "param" => param, "start" => zeros(dim),
    "start_dec" => fill("0", dim), "control" => true, "control_kind" => kind == "y5" ? "y5" : "chain_origin", "dimension" => dim, "exact_exponents" => exact, "in_D" => false,
    "run_seed" => string(EX_RUN_SEED), "orbit_seed" => string(XP.orbit_seed(EX_RUN_SEED, id)))

# ---- D127b and R2-F1: OFLI or GALI in a tangent spec on a standard-map arm is refused at plan time naming the member (0 files); the same specs on a new-kind arm plan
function d127b()
    for (nm, mem, sp) in (("OFLI alone", "OFLI", d86_spec("tangent"; id = "tg", members = ["OFLI"])), ("OFLI in a chain", "OFLI", d86_spec("tangent"; id = "tg", members = ["FLI", "OFLI", "SALI"])),
                          ("GALI alone", "GALI", d86_spec("tangent"; id = "tg", members = ["GALI"], gali_k = 2)))
        fx = ex_fix_with(d86_one(sp), "v-d127b-" * replace(nm, " " => "-"))
        msg = try; ex_plan(fx); "planned"; catch e; e isa ArgumentError ? e.msg : sprint(showerror, e); end
        emit("D127b", "$nm on a standard-map arm: plan_run refusal names member $mem and spec tg", first(msg, 110), "ArgumentError with $mem and tg", pf(occursin(mem, msg) && occursin("tg", msg) && msg != "planned"))
        store = ex_store("v-d127b-" * replace(nm, " " => "-")); manifest = store * "-manifest.json"
        thrown = try; ex_campaign(fx; store = store); false; catch e; e isa ArgumentError; end
        nfiles = (isdir(store) ? sum(length(fs) for (_, _, fs) in walkdir(store)) : 0) + isfile(manifest)
        emit("D127b", "$nm: run_campaign refuses before any computation; files written (store and manifest)", nfiles, "refused, 0 files", pf(thrown && nfiles == 0))
    end
    flowarm = d125_arm("f", "P", nothing, [160]; inds = ["tg"], cells = ["hh1"], frames = ["a"], integrators = ["lf"])
    mapsarm = d125_arm("a", "P", nothing, [100]; inds = ["tg"], cells = ["y3a"], frames = ["a"])
    for (nm, sp, arms) in (("OFLI (flow cell only, R34 item 3)", d86_spec("tangent"; id = "tg", members = ["FLI", "OFLI", "SALI"]), Any[flowarm]), ("GALI", d86_spec("tangent"; id = "tg", members = ["GALI"], gali_k = 2), Any[mapsarm, flowarm]))
        plan = try; d125_plan(d125_fix("v-d127b-new-$(nm[1:4])", d125_run(arms; specs = Any[sp]); orbits = chaos_orbits())); catch e; sprint(showerror, e); end
        emit("D127b", "$nm spec on a new-kind arm (" * (length(arms) == 1 ? "hh1" : "y3a and hh1") * "): plans as before", plan isa XP.RunPlan ? "plans, $(length(plan.items)) items" : first(plan, 140), "plans", pf(plan isa XP.RunPlan))
    end
end

# ---- D127a, R2-F4, R2-F8: stored thresholds of sum and pair, the realized finals over them (K24 ratio table), step_time text
function thresholds()
    df = TOML.parsefile(joinpath(ROOT, "_config", "numerics-defaults.toml")); tol = Float64(df["pairing_residual_tol"]); C = Float64(df["pairing_const"]); eps = Chaoslab.effective_eps(Float64)
    N = parse(Int, get(ENV, "EXV_FLOWN", "1048570")); NH = parse(Int, get(ENV, "EXV_FLOWNORB", "48"))
    Nm = N ÷ 60 * 10                                           # N / 10 and Nm / 10 must be multiples of tau (run block grid rule)
    orbs = v_orbits([("hh1", "st", NH), ("y3a", "st", 6), ("ch2", "st", 6)]; off = 31)
    n0 = length(orbs); c4 = f4_control(n0 + 1, "y5", 4, "3;5/2", d125_exact_y5(["3", "5/2"])); c2 = f4_control(n0 + 2, "y5", 2, "3", d125_exact_y5(["3"]))
    arms = Any[d125_arm("f20", "P", ["L5"], [N]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf20"]), d125_arm("f40", "P", ["L5"], [N]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf40"]),
               d125_arm("maps", "P", ["L5"], [Nm]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"]), d125_arm("c4", "controls", ["L1", "L5"], [Nm]; vectors = "d", frames = ["a"], h1_check = true)]
    run = d125_campaign("v-fix4-thr", d125_run(arms; integrators = F4_INTEG); orbits = vcat(orbs, [c4]), threads = 8)
    emit("D127a", "campaign (flows at h = 1/20 and 1/40, N = $N, $NH hh1 starts each; maps, d = 4 control)", run.res.status, "complete", pf(run.res.status == "complete"))
    rows = Dict{String, Vector{NamedTuple}}()
    d125_each(run) do it, raw, c, file
        it.method == "L5" || return
        o = it.orbit; pre = "orbits/$o/diagnostics/"; haskey(raw, pre * "sum@threshold") || return
        d = length(d125_start(it)); h = f4_h(it); t1 = Float64(raw["orbits/$o/t"][1]); S = raw[pre * "sum@threshold"]; P = raw[pre * "pair@threshold"]
        kind = it.system == "henon_heiles" ? "flow h=$(it.integrator[end-3:end])" : it.cell == "controls" ? "control d=$d" : "map $(it.cell)"
        push!(get!(rows, kind, NamedTuple[]), (; d, h, t1, S, P, tau = it.tau, fs = maximum(raw[pre * "sum"][end]), fp = raw[pre * "pair"][end], Q = d == 2 ? S / (tol * eps) : S * h / (d * tol * eps), o))
        if it.system == "henon_heiles"
            emit("R2-F8", "orbit $o step_time (root attribute) is a string equal to the integrator's step text", "$(repr(raw["@step_time"]))", "\"" * f4_row(it)["step"] * "\"", pf(raw["@step_time"] isa AbstractString && raw["@step_time"] == f4_row(it)["step"]))
        end
    end
    # the formula of E58 and D127 item 1 on every stored threshold
    for (kind, rs) in sort!(collect(rows); by = first)
        d = rs[1].d
        pairbad = count(r -> !isapprox(r.P, d == 2 ? r.S : C / (r.t1 * r.h) + r.S; rtol = 1e-12), rs)
        emit("D127a", "$kind ($(length(rs)) items): stored pair threshold = " * (d == 2 ? "sum threshold (d = 2 base rule)" : "C / (n_1 tau h) + R_sum, from the stored sum threshold"), "$pairbad off", "0", pf(pairbad == 0))
        qlo, qhi = extrema(r.Q for r in rs)
        emit("D127a", "$kind: Q = G_max / tau + M_max recovered from the stored sum threshold by the spec formula " * (d == 2 ? "S / (16 eps)" : "S h / (d 16 eps)") * "; M_max >= 1 so Q >= 1", "[$(fmt(qlo)), $(fmt(qhi))]", "Q >= 1 (a missing 1/h gives Q h = Q / 20 or Q / 40 < 1)", pf(qlo >= 1 && qhi < 1e4))
    end
    # the one-step maps at h = 1/20 and 1/40 differ little, so Q (not R_sum) is comparable between the two arms of the same starts
    qa = [r.Q for r in rows["flow h=1/20"]]; qb = [r.Q for r in rows["flow h=1/40"]]
    emit("D127a", "median Q at h = 1/20 and 1/40 (the two arms use the same $NH starts)", "$(fmt(median(qa))) and $(fmt(median(qb)))", "ratio in [0.5, 2]", pf(0.5 <= median(qb) / median(qa) <= 2))
    # d = 4 control and map items: h = 1, S = d 16 eps Q (unchanged); recorded as INFO of the stored values
    for kind in sort!(collect(keys(rows))); startswith(kind, "flow") && continue
        info("D127a", "$kind: stored sum threshold min $(fmt(minimum(r.S for r in rows[kind]))), pair threshold min $(fmt(minimum(r.P for r in rows[kind]))) (h = 1: unchanged by D127)")
    end
    # K24 ratio table (D127a): realized final running maxima of sum and pair over the stored thresholds; the "per step" columns are the pre-D127 thresholds (R_sum without 1 / h)
    say("# K24 ratio table (D127a): final running max of the diagnostic / stored threshold; old = threshold without the factor 1 / h in the rounding term (the code before 5e7144f)")
    say("# group | orbits | N | max sum / new thr | max sum / old thr | max pair / new thr | max pair / old thr | verdict")
    for kind in sort!(collect(keys(rows)))
        rs = rows[kind]; h = rs[1].h; d = rs[1].d; n = startswith(kind, "flow") ? N : Nm
        rn = maximum(r.fs / r.S for r in rs); ro = d == 2 ? rn : maximum(r.fs / (r.S * h) for r in rs)
        pn = maximum(r.fp / r.P for r in rs); po = d == 2 ? pn : maximum(r.fp / (C / (r.t1 * r.h) + r.S * h) for r in rs)
        say(@sprintf("K24 | %s | %d | %d | %.4g | %.4g | %.4g | %.4g | %s", kind, length(rs), n, rn, ro, pn, po, rn <= 1 && pn <= 1 ? "PASS" : "FAIL"))
        COUNTS[rn <= 1 && pn <= 1 ? "PASS" : "FAIL"] += 1
        startswith(kind, "flow") && emit("D127a", "$kind: worst sum / new threshold and worst pair / new threshold over $(length(rs)) orbits", "sum $(fmt(rn)) (old rule $(fmt(ro))), pair $(fmt(pn)) (old rule $(fmt(po)))", "<= 1 each", pf(rn <= 1 && pn <= 1))
    end
    # R2-F4 (d = 2 base rule): a y5 control with d = 2; run in its own campaign so a refusal of a d = 2 control does not hide the other items
    ctl2 = Any[d125_arm("c2", "controls", ["L1", "L5"], [2000]; vectors = "d", frames = ["a"], h1_check = true)]
    r2 = try
        d125_campaign("v-fix4-d2", d125_run(ctl2; integrators = F4_INTEG); orbits = [c2], threads = 2)
    catch e
        emit("R2-F4", "campaign with a d = 2 y5 control", first(sprint(showerror, e), 200), "complete", "FAIL"); return
    end
    d125_each(r2) do it, raw, c, file
        it.method == "L5" || return
        pre = "orbits/$(it.orbit)/diagnostics/"; S, P = raw[pre * "sum@threshold"], raw[pre * "pair@threshold"]
        emit("R2-F4", "d = 2 y5 control: sum threshold, pair threshold (D126c: about 16 eps (G_max + M_max) = 1e-14, the base rule)", "$(fmt(S)) and $(fmt(P))", "S = P, S / (16 eps) in [1, 100] (old value 0.185)", pf(S == P && 1 <= S / (tol * eps) <= 100))
    end
end

# ---- R2-F2: the stored ofli and ofli1 columns equal the library's ofli_total with the s = 0 term (R37 item 2) on at least 20 Henon-Heiles starts, at two horizons
function ofli_f2()
    NO = 100; Hs = [160, 400]
    orbs = v_orbits([("hh1", "st", NO)]; off = 47)
    spec = d86_spec("tangent"; id = "of", members = ["FLI", "OFLI", "SALI"])
    arm = d125_arm("ofl", "P", nothing, Hs; inds = ["of"], cells = ["hh1"], frames = ["a"], integrators = ["lf20"])
    run = d125_campaign("v-fix4-ofli", d125_run(Any[arm]; specs = Any[spec], integrators = F4_INTEG); orbits = orbs, threads = 8)
    emit("R2-F2", "campaign status", run.res.status, "complete", pf(run.res.status == "complete"))
    flow = Chaoslab.HenonHeilesFlow(); st = Dict(N => zeros(Int, 4) for N in Hs); dmax = 0.0   # per horizon: n, bitwise equal, s = 0 term wins for ofli, for ofli1
    d125_each(run) do it, raw, c, file
        o = it.orbit; sys = f4_sys(it); x = Chaoslab.SVector{4, Float64}(d125_start(it)...)
        W = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(2), Float64)
        reds = (Chaoslab.FLI(; replace = false), Chaoslab.OFLI(flow; replace = false), Chaoslab.SALI())
        fo = Chaoslab.Tangent.reducer_final(reds[2], Chaoslab.Tangent.propagate_orbit(sys, x, W, it.horizon, it.tau, reds)[3][2])
        tot = Chaoslab.ofli_total(fo, Chaoslab.ofli_initial(flow, x, W))
        g(nm) = raw["orbits/$o/indicators/of/$nm"][end]
        a, b = g("OFLI.ofli"), g("OFLI.ofli1"); v = st[it.horizon]
        v[1] += 1; v[2] += (a == Float64(tot.ofli) && b == Float64(tot.ofli1)); v[3] += tot.ofli != fo.ofli; v[4] += tot.ofli1 != fo.ofli1
        dmax = max(dmax, abs(a - Float64(tot.ofli)), abs(b - Float64(tot.ofli1)))
    end
    for N in Hs
        n, bit, w, w1 = st[N]
        emit("R2-F2", "Henon-Heiles starts (h = 1/20, N = $N) whose stored final ofli and ofli1 equal ofli_total(final, ofli_initial) of the library bitwise", "$bit of $n (largest abs difference over both horizons $(fmt(dmax)))", "all, n >= 20", pf(n >= 20 && bit == n))
        emit("R2-F2", "share of starts at N = $N where the s = 0 term changes the value (ofli, ofli1; the handoff-only reducer value would differ there)", "$w of $n and $w1 of $n", "INFO (review: 543 of 1000 cases)", "INFO")
    end
end
