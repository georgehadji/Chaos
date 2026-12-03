# Amendment D125, stage 02, fourth correction round (owner: "Στο 02: F1 και MEDIUM"; stage 04 review 2, findings F1, F2, F4 to F8): RED tests for the code defects.
# F3 and the GALI half of F1 were owner decisions, resolved by Amendment D127 (tests D127a, D127b below and in ex_d125_items.jl: D125l, D125k 140, D125m 234).
# No random draws; the starts of F2 were found offline by a seeded scan (see there). Campaigns are cached by tag like the other D125 fixtures.

# ---------------------------------------------------------------- F1: OFLI in a tangent spec on an arm of the existing kinds (R34 item 3, R37 item 1)
@testset "D125F1 and D127b a tangent spec with the member OFLI or GALI on an arm of the standard map is refused naming the member at plan time (0 files: the plan writes none)" begin
    for (nm, sp) in (("alone", d86_spec("tangent"; id = "tg", members = ["OFLI"])), ("chain", d86_spec("tangent"; id = "tg", members = ["FLI", "OFLI", "SALI"])),
                     ("gali", d86_spec("tangent"; id = "tg", members = ["GALI"], gali_k = 2)))
        fx = ex_fix_with(d86_one(sp), "d125-fix4-f1-" * nm)                                           # orbits S_D of the standard map: no new-kind key anywhere
        mem = nm == "gali" ? "GALI" : "OFLI"
        @test ex_rejects(() -> ex_plan(fx), [mem])                                                    # at plan time (D127 item 2): the later start refusal of the OFLI frame check (D67) is not the contract
    end
end

# ---------------------------------------------------------------- D127a: the rounding term per unit time (E58, D126 item 1 restated)
@testset "D127a diagnostic_thresholds: a flow item has sum = d sum_threshold / h and pair = C / (n tau h) + d sum_threshold / h; maps and d = 2 unchanged" begin
    T = Float64
    for d in (4, 6), h in (1 / 20, 1 / 40)
        th = EX.diagnostic_thresholds(d, T; G_max = 10.0, tau = 1, M_max = d, n = 200, h = h, pair_const = D126_PAIR_CONST)
        R = d * Chaoslab.sum_threshold(16.0, T, 10.0, 1, d) / h
        @test th.sum == R
        @test th.pair == D126_PAIR_CONST / (200 * h) + R
    end
    th = EX.diagnostic_thresholds(4, T; G_max = 10.0, tau = 1, M_max = 4, n = 200, h = 1.0, pair_const = D126_PAIR_CONST)             # a map item (h = 1)
    @test th.sum == 4 * Chaoslab.sum_threshold(16.0, T, 10.0, 1, 4) && th.pair == D126_PAIR_CONST / 200 + th.sum
    th2 = EX.diagnostic_thresholds(2, T; G_max = 10.0, tau = 1, M_max = 2.0, n = 200, h = 1.0, pair_const = D126_PAIR_CONST)             # d = 2: the base rule
    @test th2.sum == Chaoslab.sum_threshold(16.0, T, 10.0, 1, 2.0) && th2.pair == th2.sum
end

# ---------------------------------------------------------------- F2: the stored OFLI includes the s = 0 term (R37 item 2, ofli spec O2 and Algorithm 1)
@testset "D125F2 the stored ofli and ofli1 equal ofli_total of the library (the running supremum with the s = 0 term)" begin
    # three starts of the cell hh1 (energy 1/12) for the panel ids 1 to 3 on which ofli_total differs from the handoff-only reducer value at N = 160
    # (seeded scan offline: StableRNG(20261203), q2 in [-0.3, 0.4], p2 in [-0.25, 0.25], first draw per id with a difference; ofli differs for id 2, ofli1 for ids 1 and 3)
    qp = ((0.3900945309124903, 0.08532817042850238), (0.2341034167775013, -0.028811001429491778), (-0.18641558226972949, -0.04107953225561112))
    nh = 0
    orbs = map(d125_panel_orbits([("hh1", "st", 3)]; controls = false)) do o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, qp[nh += 1]...)
        st === :ok || error("hh1 start not on the energy shell")
        merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
    spec = d86_spec("tangent"; id = "of", members = ["FLI", "OFLI", "SALI"])
    arm = d125_arm("ofl", "P", nothing, [160]; inds = ["of"], cells = ["hh1"], frames = ["a"], integrators = ["lf"])
    run = d125_campaign("fix4-ofli", d125_run(Any[arm]; specs = Any[spec]); orbits = orbs)
    flow = Chaoslab.HenonHeilesFlow()
    n = ndiff = 0
    d125_each(run) do it, raw, c, file
        o = it.orbit; sys = d125_item_system(it); x = Chaoslab.SVector{4, Float64}(d125_start(it)...)
        W = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(2), Float64)
        reds = (Chaoslab.FLI(; replace = false), Chaoslab.OFLI(flow; replace = false), Chaoslab.SALI())
        fo = Chaoslab.Tangent.reducer_final(reds[2], Chaoslab.Tangent.propagate_orbit(sys, x, W, it.horizon, it.tau, reds)[3][2])
        tot = Chaoslab.ofli_total(fo, Chaoslab.ofli_initial(flow, x, W))
        ndiff += (tot.ofli != fo.ofli || tot.ofli1 != fo.ofli1)
        col(name) = raw["orbits/$o/indicators/of/$name"]
        @test col("OFLI.ofli")[end] == Float64(tot.ofli)
        @test col("OFLI.ofli1")[end] == Float64(tot.ofli1)
        n += 1
    end
    @test n == 3
    @test ndiff == 3                                                                            # the fixture separates the two rules (library values only): without it the test would be vacuous
end

# ---------------------------------------------------------------- F4: d = 2 keeps the base thresholds (D126 item 1, D126c, E58)
@testset "D125F4 diagnostic_thresholds for d = 2 is the base rule: sum = pair = sum_threshold (D126c)" begin
    T = Float64
    for G in (1.3, 10.0)
        th = EX.diagnostic_thresholds(2, T; G_max = G, tau = 1, M_max = 2.0, n = 200, h = 1.0, pair_const = D126_PAIR_CONST)
        base = Chaoslab.sum_threshold(16.0, T, G, 1, 2.0)                                       # numerics-defaults pairing_residual_tol = 16, the rule of D53 R5 (run_record.jl: sum = pair = s)
        @test th.sum == base
        @test th.pair == base
    end
end

# ---------------------------------------------------------------- F5: class ids with any uppercase letter are keys of the setup check (R29 item 1, reading U2)
@testset "D125F5 a panel with the class ids W and P plans with health.setup_check_steps.W and .P" begin
    orbs = d125_panel_orbits([("y3a", "W", 2), ("y3a", "P", 1), ("hh1", "W", 1)])                  # valid class ids of R29 item 1: letters, digits, underscore, starting with a letter
    arms = Any[d125_arm("maps", "P", ["L5"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"]),
               d125_arm("flow", "P", ["L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    run = d125_run(arms)
    s = run["health"]["setup_check_steps"]
    foreach(k -> delete!(s, k), ("reg", "wk", "st"))
    s["W"] = 3; s["P"] = 3
    plan = try
        d125_plan(d125_fix("fix4-class", run; orbits = orbs))
    catch err
        sprint(showerror, err)
    end
    @test !(plan isa AbstractString)
    plan isa AbstractString || @test Set(it.setup_class for it in plan.items if it.cell != "controls") == Set(["W", "P"])
end

# ---------------------------------------------------------------- F6: the pilot of a clv item runs the window [run.pilot].clv_window (R43 item 2)
@testset "D125F6 the pilot runs a clv item at pilot.clv_window, not at the study window" begin
    spec = d125_clv(id = "cl", store_angles = "series", window = 40)
    arm = Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    fx = d125_fix("fix4-pilot", d125_run(arm; estimators = Any[spec], pilot_clv = 12))
    pre = ex_write_prereg_run(ex_path("d125-fix4-pilot-prereg.md"), fx.run; panel = d125_block(D125_FA))       # the pilot reads the cells from the systems panel block
    out = ex_path("d125-fix4-pilot"); rm(out; recursive = true, force = true)
    EX.run_pilot(pre, fx.panel; out = out, threads = 1, thread_override = true, allow_dirty = true, code_version = EX_CODE, capacity = 64)
    # the series `theta_min` has window + 1 entries, also on a failed orbit (NaN row): one per pilot orbit of the clv item
    lens = Int[]
    for file in ex_chunk_files(joinpath(out, "store"))
        raw = d86_raw(file)
        append!(lens, [length(v) for (k, v) in raw if k isa AbstractString && occursin(r"estimators/cl/theta_min$", k)])
    end
    @test !isempty(lens)
    @test all(==(13), lens)                                                                      # clv_window + 1, the study window is 40 (41 entries)
end

# ---------------------------------------------------------------- F7: a flow arm that inherits coordinate_mode wrapped is refused at plan time (R34 items 2 and 4)
@testset "D125F7 primary.coordinate_mode wrapped with a flow arm that has no coordinate_mode key is refused naming coordinate_mode" begin
    arms(flowmode) = Any[d125_arm("maps", "P", ["L5"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"]),
                         d125_arm("flow", "P", ["L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"], flowmode...)]
    run = d125_run(arms(()))
    run["primary"]["coordinate_mode"] = "wrapped"                                                 # the map arm inherits wrapped (valid), the flow arm inherits it too
    @test d125_block_refused(run, ["coordinate_mode"]; tag = "fix4-f7")
    ok = d125_run(arms((:coordinate_mode => ["lifted"],)))                                         # an explicit lifted flow arm under a wrapped primary plans
    ok["primary"]["coordinate_mode"] = "wrapped"
    @test d125_plan(d125_fix("fix4-f7ok", ok)) isa EX.RunPlan
end

# ---------------------------------------------------------------- F8: step_time is the exact text of h (E57, R40, schema "Added by Amendment D125")
@testset "D125F8 the root attribute step_time of a flow chunk is a string equal to the text of the step" begin
    integ = Any[Dict{String, Any}("id" => "lf20", "method" => "Leapfrog", "scheme" => "DKD", "step" => "1/20")]
    arm = Any[d125_arm("flow", "P", ["L1"], [100]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf20"])]
    run = d125_campaign("fix4-steptime", d125_run(arm; integrators = integ))
    n = 0
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" || return
        @test raw["@step_time"] isa AbstractString
        @test raw["@step_time"] == "1/20"
        n += 1
    end
    @test n >= 1
end
