# Amendment D125, stage 02, eighth correction round (owner at the sixth stage 04 checkpoint: "Στο 02: F1 και MEDIUM"; stage 04 review 6, findings F1 to F4): RED tests for the code defects.
# The testsets are named "D125F8R6 F<n> ..." (R6 = review 6). No random draws (the starts of F1 were found offline by a seeded scan, see there). Expected values come from the library
# (`propagate`, `ClvGinelli` with `propagate_clv_orbit` run directly on the item's system, start and frame; the Benettin run of the screening) and from the spec, never from the runner.
# F1 depends on the proposed Amendment D131 item 1 (index sets of the angles), F2 on item 2 (screening exponent), F3 on item 3 (`gali_k` of a controls arm), F4 on item 4 (L6 of a clv
# estimator at a precision other than Float64); see `experiments-spec.md`, section "Amendment D131".
# Campaign fixtures are cached by tag (D125_RUNS, D125_FIXES, D125_BUILDS), tags "f8-...".

d125f8_root(e) = e isa CompositeException ? d125f8_root(first(e.exceptions)) : e isa TaskFailedException ? d125f8_root(e.task.result) : e
d125f8_has(msg, keys) = all(k -> occursin(k, msg), keys)

# ---------------------------------------------------------------- F1: the angle sets of a clv item are the CLVs of U and of its mirror {d + 1 - i}, whether or not U is a prefix (E60, E61, D131 item 1)
# the pilot exponents at finite time need not be sorted: at unstable_fraction 0.1, U = {1, 3} (not 1:2) is common among the chaotic starts of the fixture energy shell.
# The starts (q2, p2) of the three hh1 orbits (ids 7, 8, 9) were found offline: a seeded scan (StableRNG(20250101), 1500 draws of the helper's ranges q2 in [-0.3, 0.4], p2 in [-0.25, 0.25],
# energy 1/12) with the 400-handoff pilot of the item (Leapfrog DKD 0.05, tau = 3, Float64, L5) for each id, kept when the remaining gaps (the gap 2 excluded) are positive and
# U is the wanted set: id 7 draw 117 (U = {1, 3}), id 8 draw 13 (U = {1, 3}), id 9 draw 47 (U = {1}, a prefix: the guard).
const D125F8_STEP = "0.05"
const D125F8_TAU = 3
const D125F8_PILOT = 400
const D125F8_FRAC = 0.1
const D125F8_QP = ((0.10859304666594954, 0.04982462541440069), (-0.28666578684736294, 0.16996262433524945), (0.20859375252331053, 0.00566635167837104))
const D125F8_U = ([1, 3], [1, 3], [1])                                       # per hh1 orbit, in the order of ids 7, 8, 9
d125f8_integ() = Any[Dict{String, Any}("id" => "lf5", "method" => "Leapfrog", "scheme" => "DKD", "step" => D125F8_STEP)]
function d125f8_orbits()
    nh = 0
    return map(d125_panel_orbits()) do o
        o["cell"] == "hh1" || return o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, D125F8_QP[nh += 1]...)
        st === :ok || error("hh1 start not on the energy shell")
        return merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
end
function d125f8_clv_campaign()
    spec = d125_clv(id = "cl", storage = "store", store_angles = "series", pilot_handoffs = D125F8_PILOT, window = 40, unstable_fraction = D125F8_FRAC)
    arms = Any[d125_arm("clv", "P", nothing, [99]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], tau = [D125F8_TAU])]
    return d125_campaign("f8-clv", d125_run(arms; integrators = d125f8_integ(), estimators = Any[spec]); orbits = d125f8_orbits(), threads = 4)
end
# the pilot spectrum of the item by the library: G = sum + comp of the full-spectrum L5 run, one division by (n_p tau) h with h the exact step (D130 item 1)
function d125f8_pilot(it)
    sys = d125_flow_map(d125f8_integ()[1], Float64)
    x = Chaoslab.SVector{4, Float64}(d125_start(it)...)
    W = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(4), Float64)
    res = Chaoslab.propagate(sys, [x], D125F8_PILOT * it.tau; k = 4, tau = it.tau, seed = parse(Int, it.run_seed), reducers = (EX_RED["L5"](),), W0 = [W])
    f = res.finals[1][1]
    return Float64.((f.sum .+ f.comp) ./ ((D125F8_PILOT * it.tau) * Chaoslab.exact(Float64, D125F8_STEP)))
end
d125f8_U(lam) = [i for i in 1:4 if lam[i] >= D125F8_FRAC * lam[1]]                              # E60: U = {i : lambda_i^p >= unstable_fraction lambda_1^p}, ascending
d125f8_mirror(U) = sort!([5 - i for i in U])                                                     # E60: the stable set {d + 1 - i : i in U}, ascending
# theta_min(n) of the library covariant-vector run with the stored transients and the given angle sets
function d125f8_theta(it, raw, sets)
    o = it.orbit; pre = "orbits/$o"
    nf = Int(raw[pre * "@n_f"]); nb = Int(raw[pre * "@n_b"])
    h = Chaoslab.exact(Float64, D125F8_STEP)
    clv = Chaoslab.ClvGinelli(d125_flow_map(d125f8_integ()[1], Float64); tau = it.tau, h = h, orthonormalizer = Chaoslab.HouseholderQR(), storage = :store, block = 0)
    r = Chaoslab.propagate_clv_orbit(clv, Chaoslab.SVector{4, Float64}(d125_start(it)...), nf, 40, nb; k = 4, seed = parse(Int, it.run_seed), orbit = o,
                                     W0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(4), Float64), outputs = (), angle_sets = sets)
    return Float64.(r.angles[1, :])
end

@testset "D125F8R6 F1 the angles of a clv item are taken between the CLVs of U and of the mirror set {d + 1 - i : i in U}, in ascending order, also when U is not 1:|U| (E60, E61, D131 item 1)" begin
    run = d125f8_clv_campaign()
    seen = Int[]; nonprefix_differs = 0; nbad = Int[]
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" || return
        o = it.orbit; pre = "orbits/$o"
        k = o - 6                                                                              # hh1 orbits have the ids 7, 8, 9
        @test haskey(raw, pre * "@pilot_lambda") && it.tau == D125F8_TAU                      # fixture check: the item ran to the end
        lam = d125f8_pilot(it)
        got_lam = Float64.(raw[pre * "@pilot_lambda"])
        @test got_lam == lam                                                                   # fixture check: the pilot of the item is the library pilot (the D130 form)
        U = d125f8_U(lam)
        @test U == D125F8_U[k]                                                                 # fixture check: the recorded starts give the recorded sets
        @test raw[pre * "@unstable_count"] == length(U)                                        # guard: the count is |U| (it hides the defect)
        want = d125f8_theta(it, raw, (U, d125f8_mirror(U)))
        got = vec(Float64.(raw[pre * "/estimators/cl/theta_min"]))
        @test length(got) == 41 && length(want) == 41
        push!(seen, o)
        got == want || push!(nbad, o)
        if U != collect(1:length(U))                                                           # not a prefix: the wrong sets (the prefix and the suffix) give other angles
            wrong = d125f8_theta(it, raw, (collect(1:length(U)), collect((5 - length(U)):4)))
            wrong != want && (nonprefix_differs += 1)
        end
    end
    @test sort(seen) == [7, 8, 9]
    @test nonprefix_differs == 2                                                               # non-vacuous: on both orbits with U = {1, 3} the sets 1:2 and 3:4 give other angles
    @test 9 in seen && !(9 in nbad)                                                            # guard: the prefix orbit (U = {1}) already agrees
    @test isempty(nbad)                                                                        # RED: orbits 7 and 8 are measured between CLVs 1, 2 and 3, 4 instead of 1, 3 and 2, 4
end

# ---------------------------------------------------------------- F2: the screening total G(n) is the compensated total, lambda = G / (N h), r = G(N) / G(N / scr_back) (E48, D131 item 2)
# `_screen_points!` returns, per point, G(N_scr) and G(N_scr / scr_back); the builder divides by N_scr h. The reference is the library Benettin run (k = 1, seeded deviation of E48) on the
# identical orbit: the compensated total sum + comp, rounded once to binary64 (the element type of the screening). The defect forms Float64(total / n) * n, a second rounding.
const D125F8_HH_WINDOW = ("-0.3", "0.4", "-0.25", "0.25")                       # the q2, p2 window of the fixture cell hh1 (as D125_HH_RUN of ex_d125_est.jl)
const D125F8_SCR_STEPS = 3000
const D125F8_SCR_TAU = 3
const D125F8_SCR_BACK = 10
function d125f8_screen_ref(sys, x, W, n, tau)
    r = Chaoslab.Benettin()
    f = ex_Tg.reducer_final(r, ex_Tg.propagate_orbit(sys, x, W, n, tau, (r,))[3][1])
    total = only(f.sum) + only(f.comp)                                                           # the compensated total, rounded once to binary64
    return total, Float64(only(f.lambda)) * n                                                    # (the total, the defect form)
end
@testset "D125F8R6 F2 the screening growth of a flow point is the compensated total, so lambda = G / (N_scr h) and r = G(N_scr) / G(N_scr / scr_back) carry one rounding (E48, D129 item 1, D131 item 2)" begin
    seed = 7; M = 120
    itext = d125_integ_text(d125f8_integ()[1])
    sys = EX.systems_map(Float64, "henon_heiles", "1/12", itext; wrapped = false)
    h = Chaoslab.exact(Float64, D125F8_STEP)
    c = (id = "hh1", scr_steps = D125F8_SCR_STEPS, scr_tau = D125F8_SCR_TAU, scr_back = D125F8_SCR_BACK)
    pts, _ = EX.systems_flow_starts(seed, "hh1", "1/12", D125F8_HH_WINDOW, M)
    for nt in (1, 4)
        G, Gb, failed = zeros(M), zeros(M), zeros(Bool, M)
        EX._screen_points!(G, Gb, failed, c, sys, pts, seed, Val(4), false, nt)
        @test !any(failed)
        sc = d94_sseed(d125_dev_text(seed, "hh1"))
        nG = nGb = nlam = nr = ndiffG = nlam_defect = 0
        for j in 1:M
            x = Chaoslab.SVector{4, Float64}(pts[j]...)
            W = Chaoslab.initial_deviations(sc, j, Val(4), Val(1), Float64)
            tot, old = d125f8_screen_ref(sys, x, W, D125F8_SCR_STEPS, D125F8_SCR_TAU)
            totb, oldb = d125f8_screen_ref(sys, x, W, D125F8_SCR_STEPS ÷ D125F8_SCR_BACK, D125F8_SCR_TAU)
            nG += G[j] != tot
            nGb += Gb[j] != totb
            nlam += (G[j] / (D125F8_SCR_STEPS * h)) != (tot / (D125F8_SCR_STEPS * h))           # the exponent the builder forms from G
            nr += (G[j] / Gb[j]) != (tot / totb)                                                 # the ratio the builder forms from G and Gb
            ndiffG += old != tot
            nlam_defect += (old / (D125F8_SCR_STEPS * h)) != (tot / (D125F8_SCR_STEPS * h))
        end
        @test ndiffG >= 1 && nlam_defect >= 1                                                    # non-vacuous: the defect form differs from the one-rounding value on this data
        @test nG == 0                                                                            # RED: G is Float64(total / n) * n
        @test nGb == 0                                                                           # RED: likewise at N_scr / scr_back
        @test nlam == 0                                                                          # RED
        @test nr == 0                                                                            # RED (at most; the ratio may agree by chance in some points)
    end
end

# ---------------------------------------------------------------- F3: gali_k of a spec on an arm with orbits = "controls" against the d of each control (R34 item 4, D130 item 3, D131 item 3)
# controls are not cells: the panel of `controls` (:d4, :d6, :d4d6, :d2d4) adds control orbits of the given d after the cell orbits (ids 10, 11, ...; as d125f7_panel of fix7, made self-contained)
function d125f8_control(system, param, d, ex; id)
    return Dict{String, Any}("id" => id, "cell" => "controls", "class" => "control", "system" => system, "param" => param, "start" => zeros(d), "start_dec" => fill("0", d),
                             "control" => true, "control_kind" => system == "linear" ? "y5" : "chain_origin", "dimension" => d, "exact_exponents" => ex, "in_D" => false,
                             "run_seed" => string(EX_RUN_SEED), "orbit_seed" => string(EX.orbit_seed(EX_RUN_SEED, id)))
end
function d125f8_panel(controls::Symbol)
    orbs = d125_panel_orbits(; controls = false)
    n = length(orbs)
    mk = Dict(:d4 => [("linear", "3;5/2", 4, d125_exact_y5(["3", "5/2"]))],
              :d6 => [("linear", "3;5/2;4", 6, d125_exact_y5(["3", "5/2", "4"])), ("linear", "2;3/2;4", 6, d125_exact_y5(["2", "3/2", "4"]))],
              :d4d6 => [("linear", "3;5/2", 4, d125_exact_y5(["3", "5/2"])), ("linear", "3;5/2;4", 6, d125_exact_y5(["3", "5/2", "4"]))],
              :d2d4 => [("chain", "1;1.5;0;open", 2, d125_exact_chain_origin(1, "1.5")), ("linear", "3;5/2", 4, d125_exact_y5(["3", "5/2"]))])
    for (i, (sy, pa, d, ex)) in enumerate(mk[controls])
        push!(orbs, d125f8_control(sy, pa, d, ex; id = n + i))
    end
    return orbs
end
d125f8_gali_block(k) = d125_run(Any[d125_arm("maps", "P", ["L1", "L3", "L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"]),
                                    d125_arm("ctl", "controls", nothing, [100]; inds = ["ga"], vectors = "d", frames = ["a"])];
                                specs = Any[d86_spec("tangent"; id = "ga", members = ["GALI"], gali_k = k)])
function d125f8_plan_err(tag, controls::Symbol, k)
    try
        d125_plan(d125_fix(tag, d125f8_gali_block(k); orbits = d125f8_panel(controls)))
        return nothing
    catch e
        return e
    end
end
@testset "D125F8R6 F3 gali_k of a spec on an arm with orbits = controls is compared with the d of each control, naming the key path, the value, the control and its d (D131 item 3)" begin
    # within: every control has d = 6, so gali_k = 5 and 6 are valid whatever the d of the cells of the panel (the maps have d = 4)
    for k in (5, 6)
        @test d125f8_plan_err("f8-gali-d6-$k", :d6, k) === nothing                               # RED: ArgumentError "6 exceeds d = 4 of a selected cell"
    end
    # guard: gali_k = 4 on the d = 4 control, and 2 anywhere
    @test d125f8_plan_err("f8-gali-d4-4", :d4, 4) === nothing
    @test d125f8_plan_err("f8-gali-d2d4-2", :d2d4, 2) === nothing
    # above: a control with d = 4 (orbit 10) and one with d = 6 (orbit 11), gali_k = 5: refused naming the key path, the value, the control with the smaller d and that d
    e = d125f8_plan_err("f8-gali-d4d6-5", :d4d6, 5)
    @test e isa ArgumentError && d125f8_has(e.msg, ["gali_k", "5", "d = 4"])                       # guard: refused already (the wrong d, 4 by default, coincides here)
    @test e isa ArgumentError && occursin("control", e.msg) && !occursin("selected cell", e.msg)  # RED: the message says "of a selected cell"
    @test e isa ArgumentError && occursin(r"(?<![0-9])10(?![0-9])", e.msg)                         # RED: no control orbit id (the control with d = 4 has the id 10)
    # above and below 4: the smallest control has d = 2 (orbit 11), gali_k = 3 exceeds it
    e = d125f8_plan_err("f8-gali-d2d4-3", :d2d4, 3)
    @test e isa ArgumentError && d125f8_has(e.msg, ["gali_k", "3", "d = 2"]) && occursin("control", e.msg)   # RED: accepted at plan time (dmin = 4)
    @test e isa ArgumentError && occursin(r"(?<![0-9])10(?![0-9])", e.msg)                         # RED (the d = 2 control is the first added, id 10)
end

# ---------------------------------------------------------------- F4: a clv estimator with orthonormalizer L6 (library QR, Float64 only) at another precision is refused at plan time (R34 item 4, D131 item 4)
function d125f8_l6_block(precisions)
    spec = d125_clv(id = "cl", orthonormalizer = "L6", pilot_handoffs = D125F8_PILOT, window = 40, unstable_fraction = D125F8_FRAC)
    arms = Any[d125_arm("clv", "P", nothing, [99]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], tau = [D125F8_TAU], precisions = precisions)]
    return d125_run(arms; integrators = d125f8_integ(), estimators = Any[spec])
end
@testset "D125F8R6 F4 a clv estimator whose orthonormalizer is L6 is refused at plan time at Double64, naming the estimator, the orthonormalizer and the precision, with nothing written (D131 item 4)" begin
    # guard: Float64 only is accepted; an L5 clv estimator at Double64 is accepted
    @test (d125_plan(d125_fix("f8-l6-f64", d125f8_l6_block(["Float64"]); orbits = d125f8_orbits())); true)
    l5 = d125_run(Any[d125_arm("clv", "P", nothing, [99]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], tau = [D125F8_TAU],
                               precisions = ["Float64", "Double64"])]; integrators = d125f8_integ(), estimators = Any[d125_clv(id = "cl", orthonormalizer = "L5", pilot_handoffs = D125F8_PILOT, window = 40, unstable_fraction = D125F8_FRAC)])
    @test (d125_plan(d125_fix("f8-l5-dd", l5; orbits = d125f8_orbits())); true)
    # guard: the method L6 on a QR item at Double64 is refused already (the rule of run_plan, which sees methods only)
    ml6 = d125_run(Any[d125_arm("m", "P", ["L6"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"], precisions = ["Float64", "Double64"])])
    em = try d125_plan(d125_fix("f8-l6-method", ml6)); nothing catch e e end
    @test em isa ArgumentError && d125f8_has(em.msg, ["L6", "Double64"])
    # the clv estimator with L6 on an arm of Float64 and Double64
    fx = d125_fix("f8-l6-dd", d125f8_l6_block(["Float64", "Double64"]); orbits = d125f8_orbits())
    e = try d125_plan(fx); nothing catch e e end
    @test e isa ArgumentError                                                                    # RED: the plan is accepted
    @test e isa ArgumentError && d125f8_has(e.msg, ["`cl`", "L6", "Double64"])                    # RED: the estimator id, the orthonormalizer and the precision are named
    # nothing is written: a campaign over the same fixture stops before the first chunk (the Float64 chunk would run first today and be written)
    store = ex_store("d125-f8-l6")
    err = try ex_campaign(fx; store = store, threads = 1); nothing catch e e end
    @test err !== nothing
    root = err === nothing ? nothing : d125f8_root(err)
    @test root isa ArgumentError && d125f8_has(root.msg, ["`cl`", "L6", "Double64"])               # RED today: "LapackQR is the Float64 library path, got element type Double64" from inside a task
    @test !isdir(store) || isempty(ex_chunk_files(store))                                         # RED: the Float64 chunk was written before the failure
end
