# Amendment D125, stage 02, third correction round (owner: "Αλλάζει ο κώδικας"; stage 04 findings C1 (in ex_d125_est.jl), H1 to H5): RED tests for the code defects.
# No random draws (no d125_seed letter used); every fixture is deterministic. Campaigns are cached by tag like the other D125 fixtures.

# ---------------------------------------------------------------- H1: tau > 1 (E57, D126 item 2, R42 item 4)
@testset "D125H1 exponents of the new kinds are divided by h once, never by tau (E57): tau = 2 and 4 equal tau = 1 and the exact control exponents" begin
    maps = d125_arm("maps", "P", ["L5"], [160]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"], tau = [1, 2, 4])
    flow = d125_arm("flow", "P", ["L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"], tau = [1, 2, 4])
    ctl = d125_arm("ctl", "controls", ["L1", "L5"], [160]; vectors = "d", frames = ["a"], h1_check = true, tau = [1, 2, 4])
    orbits = d125_panel_orbits()
    ctlex = Dict(o["id"] => Float64.(o["exact_exponents"]) for o in orbits if o["control"])
    run = d125_campaign("fix3-tau", d125_run(Any[maps, flow, ctl]); orbits = orbits)
    # the control rule reads the stored column: a tau-fold small value stops the campaign "control bound" at once (review H1)
    @test run.res.status == "complete"
    fin = Dict{Tuple, Vector{Float64}}()
    d125_each(run) do it, raw, c, file
        lam = raw["orbits/$(it.orbit)/lyap/$(it.method)"]
        @test Int(raw["orbits/$(it.orbit)/t"][end]) == it.horizon
        fin[(it.orbit, it.method, it.integrator, it.tau)] = lam[end, :]
        if haskey(ctlex, it.orbit)                                   # exact per-step exponents (maps), D126 item 2 tolerance C / (N tau h) with N tau = horizon, h = 1
            ex = ctlex[it.orbit]
            k = length(lam[end, :])
            @test all(j -> abs(lam[end, j] - ex[j]) <= D126_CTL_CONST / it.horizon + 64 * 4 * EX_EPS * max(1.0, abs(ex[j])), 1:k)
        end
    end
    nctl = count(key -> haskey(ctlex, key[1]), keys(fin))
    @test length(fin) == 3 * (6 + 3 + 2 * 2) && nctl == 2 * 2 * 3                  # 6 drawn map + 3 flow orbits + 2 controls x 2 methods, each at three tau
    # the same orbit, method and integrator at tau = 2 and 4 stores the tau = 1 value: the library's QR products are the same up to rounding (the unit does not depend on tau;
    # measured on the library alone, tau = 1 against 2 and 4: at most 3.2e-15 on both maps, the flow and the chain, so 1e-8 leaves a factor 3e6 and still separates the factor tau)
    ndiff = 0
    for ((o, m, ig, tau), v) in fin
        tau == 1 && continue
        base = get(fin, (o, m, ig, 1), nothing)
        base === nothing && continue
        ndiff += 1
        @test maximum(abs.(v .- base)) <= 1e-8
    end
    @test ndiff == 2 * (6 + 3 + 4)
end

# ---------------------------------------------------------------- H2: arms differing only in `vectors` (R35 items 1 and 2, E55)
@testset "D125H2 two arms that differ only in vectors plan distinct chunks and both complete" begin
    a2 = d125_arm("v2", "P", ["L5"], [100]; cells = ["y3a"], vectors = 2, frames = ["a"])
    ad = d125_arm("vd", "P", ["L5"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"])
    run = d125_run(Any[a2, ad])
    plan = d125_plan(d125_fix("fix3-vec", run))
    @test count(it -> it.vectors == 2, plan.items) >= 1 && count(it -> it.vectors == 4, plan.items) >= 1
    # one chunk holds one record per (orbit, method): a duplicate would be written to the same group `orbits/<id>` and the same `lyap/<method>` dataset
    @test all(c -> (its = [plan.items[i] for i in c.items]; allunique((it.orbit, it.method, it.tau) for it in its)), plan.chunks)
    res = try
        d125_campaign("fix3-vec", run)
    catch err
        (; res = (; status = "threw: " * sprint(showerror, err)), store = nothing)
    end
    @test res.res.status == "complete"
    seen = Set{Tuple{Int, Int}}()
    res.store === nothing || d125_each(res) do it, raw, c, file
        @test size(raw["orbits/$(it.orbit)/lyap/L5"], 2) == it.vectors
        push!(seen, (it.orbit, it.vectors))
    end
    n_or = length(unique(it.orbit for it in plan.items))
    @test length(seen) == 2 * n_or                                                 # both items of every orbit are stored
end

# ---------------------------------------------------------------- H3: the manifest defaults of a plan without a new-kind item (R43 item 1, I40)
@testset "D125H3 the manifest defaults table of an existing-kind plan has no pairing_const or control_const (I40)" begin
    fx = ex_fix(:small); res = ex_campaign(fx; store = ex_store("d125-fix3-old"), threads = 4)    # a campaign of the existing kinds (no ex_store.jl dependency)
    mo = EX.read_json(res.manifest)
    @test haskey(mo, "defaults") && haskey(mo["defaults"], "orthogonality_tol")
    @test !haskey(mo["defaults"], "pairing_const") && !haskey(mo["defaults"], "control_const")
end

# ---------------------------------------------------------------- H4: memory of a cqr item (E59, E62, R38 item 3, R42 item 5)
@testset "D125H4 a cqr item holds no record per Q-step: its allocation does not grow with the horizon" begin
    arm = d125_arm("cq", "P", nothing, [1000, 4000]; ests = ["cq"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])
    plan = d125_plan(d125_fix("fix3-mem", d125_run(Any[arm]; estimators = Any[d125_cqr(id = "cq", order = 2, vectors = 4)])))
    o = first(it.orbit for it in plan.items)
    its = Dict(N => first(it for it in plan.items if it.orbit == o && it.horizon == N) for N in (1000, 4000))
    ctx = EX.make_ctx(plan)
    bytes(it) = (EX.run_md_estimator_item(Float64, it, ctx); minimum(@allocated(EX.run_md_estimator_item(Float64, it, ctx)) for _ in 1:3))   # warm-up first
    b1, b4 = bytes(its[1000]), bytes(its[4000])
    # the targets of the D53 grid grow by about five per horizon quadrupling (a few kB at most); a record per Q-step (order 2, m = 1) adds 3000 entries of at least
    # (n, l, E, Q) = 8 + 8 k + 8 + 8 d k = 176 bytes each, above 500 kB. The bound of 100 kB separates the two by a factor of five.
    @test b4 - b1 <= 100_000
end

# ---------------------------------------------------------------- H5: tangent indicator specs on a new kind never reach the device (R41 item 1)
@testset "D125H5 a tangent spec item on a new system kind resolves to the CPU with the sixth reason under gpu and a simulated device" begin
    spec = d86_spec("tangent"; id = "tg", members = ["FLI", "SALI"])
    arms = Any[d125_arm("ind-maps", "P", nothing, [100]; inds = ["tg"], cells = ["y3a"], frames = ["a"]),
               d125_arm("ind-flow", "P", nothing, [160]; inds = ["tg"], cells = ["hh1"], frames = ["a"], integrators = ["lf"])]
    run = d125_run(arms; specs = Any[spec]); run["backend"]["Float64"] = "gpu"
    plan = d125_plan(d125_fix("fix3-gpu", run))
    tbl = ex_with_device(ExDev(true, true, true)) do
        EX.backend_table(plan; threads = 4)
    end
    row = tbl[("Float64", "tg")]
    @test row.backend == :cpu
    @test row.reason == Chaoslab.Foundation.FALLBACK_REASONS[6]
end
