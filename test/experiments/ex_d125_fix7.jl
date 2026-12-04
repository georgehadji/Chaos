# Amendment D125, stage 02, seventh correction round (owner at the fifth stage 04 checkpoint: "Στο 02: F1 και MEDIUM"; stage 04 review 5, findings F1 to F3): RED tests for the code defects.
# The testsets are named "D125F7R5 F<n> ..." (R5 = review 5). No random draws (the chaotic starts are the recorded ones of ex_d125_est.jl). Expected values come from the library
# (`propagate`, `ClvGinelli` / `propagate_clv_orbit` run directly on the item's system, start and frame in the element type) and from the spec, never from the runner.
# F1 depends on the proposed Amendment D130 items 1 and 2 (clv exponents), F2 on D130 item 3 (which d applies to an arm with orbits = "controls"), F3 on D130 item 4
# (what the OFLI start refusal names); see Amendment D130 in `workspaces/module-build/stages/01-spec/output/experiments-spec.md` (approved, owner: "Εγκρίνω").
# Campaign fixtures are cached by tag (D125_RUNS, D125_FIXES, D125_BUILDS), tags "f7-...".

d125f7_root(e) = e isa CompositeException ? d125f7_root(first(e.exceptions)) : e isa TaskFailedException ? d125f7_root(e.task.result) : e
d125f7_has(msg, keys) = all(k -> occursin(k, msg), keys)

# ---------------------------------------------------------------- F1: the clv path takes the exact step rounded once to T (E57 by D129 item 1, E60, D130 items 1 and 2)
# step 0.05 is not a dyadic number (with 0.0625 a division by Float64(h) and by the exact h are the same number); tau = 3 so that n tau h is not a power of two either
const D125F7_STEP = "0.05"
const D125F7_TAU = 3
const D125F7_PILOT = 300                                          # handoffs of the pilot: 300 x 3 x 0.05 = 45 time units
d125f7_integ() = Any[Dict{String, Any}("id" => "lf5", "method" => "Leapfrog", "scheme" => "DKD", "step" => D125F7_STEP)]
# the chaotic hh1 starts of ex_d125_est.jl (energy shell 1/12): U = {1} and positive remaining gaps
const D125F7_QP = ((0.35517382522548074, 0.21293617270365517), (-0.08063862014658105, 0.059252711687884374), (0.052220963251635166, -0.15125225979469725))
function d125f7_orbits()
    nh = 0
    return map(d125_panel_orbits()) do o
        o["cell"] == "hh1" || return o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, D125F7_QP[nh += 1]...)
        st === :ok || error("chaotic hh1 start not on the energy shell")
        return merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
end
function d125f7_clv_campaign()
    spec = d125_clv(id = "cl", storage = "store", store_angles = "series", pilot_handoffs = D125F7_PILOT, window = 40)
    arms = Any[d125_arm("clv", "P", nothing, [99]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], tau = [D125F7_TAU],
                        precisions = ["Float64", "Double64"])]          # BigFloat is not offered for a clv estimator (run block validation)
    return d125_campaign("f7-clv", d125_run(arms; integrators = d125f7_integ(), estimators = Any[spec]); orbits = d125f7_orbits(), threads = 4)
end
d125f7_in(label, f) = ((T, bits) = Chaoslab.parse_precision(label); bits === nothing ? f(T) : setprecision(() -> f(T), BigFloat, bits))
d125f7_h(T) = Chaoslab.exact(T, D125F7_STEP)
# the pilot of the item by the library (full spectrum of the item's orthonormalizer, `pilot_handoffs` handoffs, frame label a): growth G, per-step value, and the two forms of the exponent
function d125f7_pilot(it, T::Type)
    sys = d125_flow_map(d125f7_integ()[1], T)
    x = Chaoslab.SVector{4, T}(T.(d125_start(it))...)
    W = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(4), T)
    res = Chaoslab.propagate(sys, [x], D125F7_PILOT * it.tau; k = 4, tau = it.tau, seed = parse(Int, it.run_seed), reducers = (EX_RED["L5"](),), W0 = [W])
    f = res.finals[1][1]
    G = collect(f.sum .+ f.comp)
    one_div = Float64.(G ./ ((D125F7_PILOT * it.tau) * d125f7_h(T)))                    # E57 by D129 item 1: one division in T by n tau h, h the exact step rounded once to T
    two_round = Float64.(collect(f.lambda)) ./ Float64(d125f7_h(T))                      # the form of the defect: binary64 per-step value, then a division by the binary64 step
    return (; one_div, two_round)
end
# the covariant-vector run of the item by the library with the stored transients; `hx` = the step as given to ClvGinelli
function d125f7_lambda_fwd(it, raw, T::Type, hx)
    o = it.orbit; pre = "orbits/$o"
    nf = Int(raw[pre * "@n_f"]); nb = Int(raw[pre * "@n_b"]); u = Int(raw[pre * "@unstable_count"])
    clv = Chaoslab.ClvGinelli(d125_flow_map(d125f7_integ()[1], T); tau = it.tau, h = hx, orthonormalizer = Chaoslab.HouseholderQR(), storage = :store, block = 0)
    r = Chaoslab.propagate_clv_orbit(clv, Chaoslab.SVector{4, T}(T.(d125_start(it))...), nf, 40, nb; k = 4, seed = parse(Int, it.run_seed), orbit = o,
                                     W0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), o, Val(4), Val(4), T), outputs = (), angle_sets = (collect(1:u), collect((5 - u):4)))
    return Float64.(r.lambda_fwd)
end
function d125f7_clv_check(run, label, what)
    nbad = 0; nchecked = 0; ndiff = 0                       # ndiff: values where the form of the defect differs from the reference (non-vacuity)
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" && it.precision == label || return
        o = it.orbit; pre = "orbits/$o"
        @test haskey(raw, pre * "@pilot_lambda") && it.tau == D125F7_TAU && raw[pre * "@unstable_count"] >= 1       # fixture check: the item ran to the end (no pilot failure)
        if what == :pilot
            p = d125f7_in(label, T -> d125f7_pilot(it, T))
            got = Float64.(raw[pre * "@pilot_lambda"])
            nchecked += 4; nbad += count(got .!= p.one_div); ndiff += count(p.two_round .!= p.one_div)
        else
            want = d125f7_in(label, T -> d125f7_lambda_fwd(it, raw, T, d125f7_h(T)))                                 # h exact, rounded once to T, given to the library
            legacy = d125f7_in(label, T -> d125f7_lambda_fwd(it, raw, T, Float64(d125f7_h(T))))                      # the defect: the binary64 step
            got = vec(Float64.(raw[pre * "/estimators/cl/lambda_fwd"]))
            nchecked += 4; nbad += count(got .!= want); ndiff += count(legacy .!= want)
        end
    end
    return nbad, nchecked, ndiff
end

@testset "D125F7R5 F1a pilot_lambda of a flow clv item is G(n) / (n tau h) in one division in T, h the exact step rounded once to T, rounded once to binary64 (E57, D129 item 1, D130 item 1)" begin
    run = d125f7_clv_campaign()
    for label in ("Float64", "Double64")
        nbad, nchecked, ndiff = d125f7_clv_check(run, label, :pilot)
        @test nchecked == 12                                       # 3 orbits of hh1 x 4 exponents
        @test ndiff >= 1                                           # non-vacuous: the two-rounding form differs from the one-division form on this data
        @test nbad == 0                                            # RED: Float64(G / n) / h differs from Float64(G / (n tau h)) in a share of the values
    end
end

@testset "D125F7R5 F1b the stored forward exponents lambda_fwd of a flow clv item equal the library run with h the exact step rounded once to T (E57, D129 item 1, D130 item 2)" begin
    run = d125f7_clv_campaign()
    for label in ("Float64", "Double64")
        nbad, nchecked, ndiff = d125f7_clv_check(run, label, :fwd)
        @test nchecked == 12
        label == "Float64" || @test ndiff >= 1                     # non-vacuous above binary64: the binary64 step gives other stored values (in Float64 the two steps are the same number)
        @test nbad == 0                                            # RED above binary64: the item gives the library the Float64 step
    end
end

# ---------------------------------------------------------------- F2: vectors of an arm with orbits = "controls" against the d of each control (R34 item 2, R37, D130 item 3)
# controls are not cells: the d of an arm with orbits = "controls" is the d of each control of the panel, the integer vectors may not exceed the smallest
function d125f7_control(system, param, d, ex; id)
    return Dict{String, Any}("id" => id, "cell" => "controls", "class" => "control", "system" => system, "param" => param, "start" => zeros(d), "start_dec" => fill("0", d),
                             "control" => true, "control_kind" => system == "linear" ? "y5" : "chain_origin", "dimension" => d, "exact_exponents" => ex, "in_D" => false,
                             "run_seed" => string(EX_RUN_SEED), "orbit_seed" => string(EX.orbit_seed(EX_RUN_SEED, id)))
end
function d125f7_panel(controls::Symbol)
    orbs = d125_panel_orbits(; controls = false)
    n = length(orbs)
    mk = Dict(:d4 => [("linear", "3;5/2", 4, d125_exact_y5(["3", "5/2"]))],
              :d6 => [("linear", "3;5/2;4", 6, d125_exact_y5(["3", "5/2", "4"])), ("linear", "2;3/2;4", 6, d125_exact_y5(["2", "3/2", "4"]))],
              :d4d6 => [("linear", "3;5/2", 4, d125_exact_y5(["3", "5/2"])), ("linear", "3;5/2;4", 6, d125_exact_y5(["3", "5/2", "4"]))],
              :d2d4 => [("chain", "1;1.5;0;open", 2, d125_exact_chain_origin(1, "1.5")), ("linear", "3;5/2", 4, d125_exact_y5(["3", "5/2"]))])
    for (i, (sy, pa, d, ex)) in enumerate(mk[controls])
        push!(orbs, d125f7_control(sy, pa, d, ex; id = n + i))
    end
    return orbs
end
function d125f7_ctl_block(v)
    arms = Any[d125_arm("maps", "P", ["L1", "L3", "L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"]),
               d125_arm("ctl", "controls", ["L1", "L3", "L5"], [100]; vectors = v, frames = ["a"], h1_check = true)]
    return d125_run(arms)
end
# the plan of the block on the panel of `controls`: the error (or nothing)
function d125f7_plan_err(tag, controls::Symbol, v)
    try
        d125_plan(d125_fix(tag, d125f7_ctl_block(v); orbits = d125f7_panel(controls)))
        return nothing
    catch e
        return e
    end
end

@testset "D125F7R5 F2 an integer vectors of an arm with orbits = controls is compared with the d of each control, not with a fixed 4 (R34 item 2, R37, D130 item 3)" begin
    # guard: vectors = d is accepted on every panel
    for c in (:d4, :d6, :d4d6)
        @test d125f7_plan_err("f7-ctl-$c-d", c, "d") === nothing
    end
    # within: every control has d = 6, so vectors = 5 and 6 are valid
    for v in (5, 6)
        e = d125f7_plan_err("f7-ctl-d6-$v", :d6, v)
        @test e === nothing                                        # RED: ArgumentError "arm[2].vectors: 6 exceeds d = 4 of a selected cell"
    end
    # above: a control with d = 4 and one with d = 6, vectors = 5: refused naming the key path, the value and the control with the smaller d
    e = d125f7_plan_err("f7-ctl-d4d6-5", :d4d6, 5)
    @test e isa ArgumentError && d125f7_has(e.msg, ["vectors", "5", "d = 4"])                                      # guard: refused already (the wrong d, 4 by default, coincides here)
    @test e isa ArgumentError && occursin("control", e.msg) && !occursin("selected cell", e.msg)                  # RED: the message says "of a selected cell"
    # above and below 4: the smallest control has d = 2 (a chain of one site), vectors = 3 exceeds it
    e = d125f7_plan_err("f7-ctl-d2d4-3", :d2d4, 3)
    @test e isa ArgumentError && d125f7_has(e.msg, ["vectors", "3", "d = 2"]) && occursin("control", e.msg)      # RED: accepted at plan time (dmin = 4)
    # within the smallest d: vectors = 2 passes on the same panel
    @test d125f7_plan_err("f7-ctl-d2d4-2", :d2d4, 2) === nothing
end

# ---------------------------------------------------------------- F3: the OFLI frame check of an md item refuses the campaign start before the first chunk (R37 item 1, R5 item 4(e), D130 item 4)
# a start at the origin of the Henon-Heiles flow (an equilibrium: the vector field is zero) makes every frame column "parallel" to the field for the check (the sine is undefined,
# the check refuses); the frames of a block are seeded, a hand frame cannot be given, and the refusal of a truly parallel column is tested on the function in ex_d125_items.jl
function d125f7_ofli_orbits()
    n = 0
    return map(d125_panel_orbits()) do o
        (o["cell"] == "hh1" && (n += 1) == 2) || return o
        return merge(o, Dict{String, Any}("start" => zeros(4), "start_dec" => fill("0", 4)))
    end
end
@testset "D125F7R5 F3 an OFLI item whose frame is parallel to the field is refused at the campaign start naming the spec, the member and the orbit, with 0 chunk files (R37 item 1, D130 item 4)" begin
    spec = d86_spec("tangent"; id = "of", members = ["OFLI"])
    arms = Any[d125_arm("maps", "P", ["L5"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"]),                      # ordinal 1: runs before the OFLI chunk if the refusal comes late
               d125_arm("flow", "P", nothing, [160]; inds = ["of"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    fx = d125_fix("f7-ofli", d125_run(arms; specs = Any[spec]); orbits = d125f7_ofli_orbits())
    plan = d125_plan(fx)                                                                                                    # the plan is accepted (the check is a campaign-start check)
    @test length(plan.chunks) >= 2 && !occursin("kind=tangent", plan.chunks[1].key) && any(c -> occursin("kind=tangent", c.key), plan.chunks)   # fixture check: an earlier chunk exists
    bad = first(it for it in plan.items if it.system == "henon_heiles" && it.start == "0,0,0,0")
    store = ex_store("d125-f7-ofli")
    err = try
        ex_campaign(fx; store = store, threads = 1); nothing
    catch e
        e
    end
    @test err !== nothing
    root = err === nothing ? nothing : d125f7_root(err)
    @test root isa ArgumentError && d125f7_has(root.msg, ["OFLI", "parallel"])                                             # guard: the check fires (late, inside a task, today)
    @test root isa ArgumentError && occursin("`of`", root.msg)                                                            # RED: the message names no spec (as the message of the old kinds does, check_item_frame!)
    @test root isa ArgumentError && occursin(Regex("orbit $(bad.orbit)(?![0-9])"), root.msg)                      # RED: no orbit (D130 item 4 proposes it; the timing tests below need no D130)
    @test !isdir(store) || isempty(ex_chunk_files(store))                                                                   # RED: the chunk of the first arm was written before the refusal (the first item run raises it inside the loop)
end
