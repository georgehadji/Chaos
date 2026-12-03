# Amendment D125, stage 02, sixth correction round (owner: "τα MEDIUM πίσω στο 02"; stage 04 review 4, findings F1 to F6): RED tests for the code defects.
# The testsets are named "D125F6R4 F<n> ..." (R4 = review 4). No random draws. Expected values come from the spec (R29, R34, R35, E47, E57, I49, D128) and from the
# library, never from the runner. The key names of the manifest and of the panel are the implementation's (spec, Compute): F3 and F5 search by value or by the
# keys that D128c names (`pilot`, `unstable set`, `run`), as fix5 does.
# Campaign fixtures are cached by tag (D125_RUNS, D125_FIXES, D125_BUILDS), tags "f6-...".

d125f6_leaves(x) = x isa AbstractDict ? reduce(vcat, (d125f6_leaves(v) for v in values(x)); init = Any[]) :
                   x isa AbstractVector ? reduce(vcat, (d125f6_leaves(v) for v in x); init = Any[]) : Any[x]
d125f6_first(itr) = (r = iterate(itr); r === nothing ? nothing : first(r))
d125f6_root(e) = e isa CompositeException ? d125f6_root(first(e.exceptions)) : e isa TaskFailedException ? d125f6_root(e.task.result) : e
# a nested dictionary (anywhere in `x`) that has the key `k`
d125f6_finddict(x, k) = x isa AbstractDict ? (haskey(x, k) ? x : d125f6_first(r for r in (d125f6_finddict(v, k) for v in values(x)) if r !== nothing)) :
                        x isa AbstractVector ? d125f6_first(r for r in (d125f6_finddict(v, k) for v in x) if r !== nothing) : nothing

# ---------------------------------------------------------------- F1: a hyphenated cell id of the panel can be named by an arm (R29 item 1, R34 item 2)
@testset "D125F6R4 F1 an arm `cells` naming a cell id with a hyphen (valid in the panel, R29 item 1) is accepted and selects exactly that cell (R34 item 2)" begin
    # the fixture cell y3a is renamed y3-a (same kind and parameters), so the panel orbits and the arm use the hyphenated id
    D125_KIND["y3-a"] = "froeschle"; D125_PARAM["y3-a"] = D125_PARAM["y3a"]
    orbits = d125_panel_orbits([("y3-a", "reg", 2), ("y3-a", "st", 1), ("ch2", "reg", 1), ("ch2", "st", 2)])
    arms = Any[d125_arm("hy", "P", ["L5"], [100]; cells = ["y3-a"], vectors = "d", frames = ["a"]),
               d125_arm("both", "P", ["L1"], [100]; cells = ["ch2", "y3-a"], vectors = "d", frames = ["a"])]
    plan = d125_plan(d125_fix("f6-hyphen", d125_run(arms); orbits = orbits))                          # RED: ArgumentError, "arm[1].cells[1]: must be lowercase letters, digits and underscore"
    cells = Set(split(c.cell, ":")[1] for c in plan.chunks)
    @test cells == Set(["y3-a", "ch2"])
    l5 = [c for c in plan.chunks if occursin("method=L5 ", c.key)]
    @test !isempty(l5) && all(c -> startswith(c.cell, "y3-a:"), l5) && sum(c -> length(c.orbits), l5) == 3     # the arm with cells = ["y3-a"] selects the 3 orbits of that cell only
    l1 = [c for c in plan.chunks if occursin("method=L1 ", c.key)]
    @test Set(split(c.cell, ":")[1] for c in l1) == Set(["y3-a", "ch2"]) && sum(c -> length(c.orbits), l1) == 6
    # the hyphen does not make every id valid: a cell that is in no panel is still refused naming the key path (R34 item 4)
    bad = d125_run(Any[d125_arm("nohy", "P", ["L5"], [100]; cells = ["y3-b"], vectors = "d", frames = ["a"])])
    @test d125_block_refused(bad, ["cells", "y3-b"]; tag = "f6-hyphen-unknown")
end

# ---------------------------------------------------------------- F2: a non-health exception of a screening names the cell and the point (D128 item 1)
@testset "D125F6R4 F2 an exception that is no failure of a point propagates out of the screening naming the cell id and the point id, at 1 and 4 tasks (D128 item 1)" begin
    c = (id = "y3a", scr_steps = 40, scr_tau = 1, scr_back = 4)
    sys = EX.systems_map(Float64, "froeschle", "0.5;0.7;0.3", nothing; wrapped = true)
    pts = [collect(Float64, p) for p in EX.systems_points(1, "y3a", 4, 8)]
    wrong = deepcopy(pts); wrong[5] = [0.1, 0.2, 0.3]                       # point id 5 of 8: 3 components for d = 4 (DimensionMismatch), a programming error
    for nt in (1, 4)
        err = try
            EX._screen_points!(zeros(8), zeros(8), zeros(Bool, 8), c, sys, wrong, 1, Val(4), true, nt); nothing
        catch e
            e
        end
        @test err !== nothing
        err === nothing && continue
        # the documented form of an exception from a task (`_par`) is a CompositeException or TaskFailedException wrapping the one of the point: the message to read is the root's
        msg = sprint(showerror, d125f6_root(err))
        @test occursin("y3a", msg)                                          # RED: the raw DimensionMismatch names no cell
        @test occursin(r"(?<![0-9])5(?![0-9])", msg)                        # RED: nor the point id (no other number of the message is a 5)
    end
end

# ---------------------------------------------------------------- F3: the clv failure counts survive a resume (D128 item 3, criterion D128c)
const D125F6_CLV_KEYS = ("pilot", "unstable set", "run")
function d125f6_clv_arms()
    return Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"]),
               d125_arm("clvm", "P", nothing, [100]; ests = ["cl"], cells = ["y3a"], vectors = "d", frames = ["a"])]       # two more clv chunks, left pending by the failed first one
end
d125f6_clv_entries(man) = [c for c in man["chunks"] if occursin("kind=clv", c["key"])]
d125f6_counts(c) = (k = d125f6_finddict(c, "pilot"); k === nothing ? nothing : Tuple(get(k, x, nothing) for x in D125F6_CLV_KEYS))

@testset "D125F6R4 F3 the failure counts of a failed clv chunk are the same after a kill and a resume as in the uninterrupted campaign; every clv entry, pending ones too, holds the three keys (D128c)" begin
    # zero gap and gap_exclude empty: every orbit of the hh1 chunk fails at the pilot (fixture of D125F5 F4d); the failed chunk stops the campaign, the y3a clv chunks stay pending
    badspec = d125_clv(id = "cl", gap_exclude = Int[], pilot_handoffs = 60)
    run = d125_run(d125f6_clv_arms(); estimators = Any[badspec])
    fx = d125_fix("f6-clvcount", run)
    plan = d125_plan(fx)
    @test length(plan.chunks) == 3 && all(c -> occursin("kind=clv", c.key), plan.chunks)              # fixture check: the failed chunk is ordinal 1, two clv chunks follow
    # the uninterrupted campaign
    ref = ex_store("d125-f6-clvcount-ref")
    r0 = ex_campaign(fx; store = ref, threads = 4)
    @test r0.status != "complete"
    m0 = EX.read_json(ref * "-manifest.json")
    e0 = d125f6_clv_entries(m0)
    @test length(e0) == 3 && count(c -> c["status"] == "failed", e0) == 1
    f0 = first(c for c in e0 if c["status"] == "failed")
    n0 = d125f6_counts(f0)
    @test n0 !== nothing && n0[1] >= 1 && n0[2] == 0 && n0[3] == 0                                   # D128c: zero pilot gap counts pilot >= 1, the other two 0
    # every entry, pending ones too, holds the three keys (D128c: "every chunk of a clv item"); pending: 0 0 0
    for c in e0
        cnt = d125f6_finddict(c, "pilot")
        @test cnt !== nothing && all(k -> haskey(cnt, k), D125F6_CLV_KEYS)                           # guard: the live manifest writes the keys for pending clv entries (passes before stage 03)
    end
    @test all(c -> d125f6_counts(c) == (0, 0, 0), (c for c in e0 if c["status"] == "pending"))
    # killed after the failed chunk, resumed (the manifest is rebuilt from the chunk files, ex_campaign resets it): the same counts
    store = ex_store("d125-f6-clvcount-resume")
    @test ex_killed(() -> ex_campaign(fx; store = store, threads = 4, hooks = EX.RunHooks(kill = ex_kill_after(1))))
    ex_campaign(fx; store = store, threads = 2)
    m1 = EX.read_json(store * "-manifest.json")
    e1 = d125f6_clv_entries(m1)
    @test length(e1) == 3
    f1 = d125f6_first(c for c in e1 if c["status"] == "failed")
    @test f1 !== nothing && d125f6_counts(f1) == n0                                                  # RED: (0, 0, 0) after the resume
    for c in e1                                                                                      # RED: the pending entries rebuilt after the resume have no such keys
        cnt = d125f6_finddict(c, "pilot")
        @test cnt !== nothing && all(k -> haskey(cnt, k), D125F6_CLV_KEYS)
    end
end

# ---------------------------------------------------------------- F4: the exponent of a flow item is the total growth divided once by n h in the element type (E57)
# step 0.05 is not a dyadic number: with the dyadic 0.0625 of the other fixtures a division by Float64(h) and by the exact h are the same number
d125f6_integ() = Any[Dict{String, Any}("id" => "lf5", "method" => "Leapfrog", "scheme" => "DKD", "step" => "0.05")]
function d125f6_flow_campaign(methods, precisions)
    arms = Any[d125_arm("f4", "P", methods, [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], precisions = precisions)]
    return d125_campaign("f6-unit-" * join(methods, "-") * "-" * join(first.(precisions, 3), "-"), d125_run(arms; integrators = d125f6_integ()))
end
# library runs of the item (sum and comp of the compensated growth, lambda = total / n) in the element type of the item, h exact
function d125f6_lib(it, n::Integer, T::Type, k::Integer)
    sys = d125_flow_map(d125f6_integ()[1], T)
    d = 4
    x = Chaoslab.SVector{d, T}(T.(d125_start(it))...)
    W = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(d), Val(k), T)
    res = Chaoslab.propagate(sys, [x], n; k = k, tau = it.tau, seed = parse(Int, it.run_seed), reducers = (EX_RED[it.method](),), W0 = [W])
    f = res.finals[1][1]
    return (G = collect(f.sum .+ f.comp), lambda = collect(f.lambda), h = Chaoslab.exact(T, d125f6_integ()[1]["step"]))
end
# rows checked: the first, the middle and the last of the series
d125f6_rows(t) = unique([1, (length(t) + 1) ÷ 2, length(t)])

# `ref`: how the expected value is built from the library result `(G, lambda, h)` and n
function d125f6_check(run, label, ref)
    nbad = 0; nchecked = 0
    d125_each(run) do it, raw, c, file
        it.system == "henon_heiles" && it.precision == label || return
        o = it.orbit; pre = "orbits/$o/"
        lam, t = raw[pre * "lyap/" * it.method], raw[pre * "t"]
        k = size(lam, 2)
        @test raw["@exponent_unit"] == "time"
        for r in d125f6_rows(t)
            n = Int(t[r])
            T, bits = Chaoslab.parse_precision(label)
            exp = (bits === nothing ? d125f6_lib(it, n, T, k) : setprecision(() -> d125f6_lib(it, n, T, k), BigFloat, bits))
            want = bits === nothing ? ref(exp, n, T) : setprecision(() -> ref(exp, n, T), BigFloat, bits)
            for j in 1:k
                nchecked += 1
                lam[r, j] == want[j] || (nbad += 1)
            end
        end
    end
    return nbad, nchecked
end
# E57 as restated by D129 item 1 (the rule of the `cqr` sink): the total growth divided once by (n h) in the element type, rounded once to binary64
d125f6_ref_total(e, n, T) = Float64.(e.G ./ (n * e.h))

@testset "D125F6R4 F4a flow items in Double64 and BigFloat(256) store G(n) / (n tau h) in one division in T, rounded once to binary64 (E57 by D129 item 1, D129a)" begin
    run = d125f6_flow_campaign(["L1", "L4", "L5"], ["Float64", "Double64", "BigFloat(256)"])
    for label in ("Double64", "BigFloat(256)")
        nbad, nchecked = d125f6_check(run, label, d125f6_ref_total)
        @test nchecked >= 3 * (1 + 4 + 4) * 3                       # 3 orbits of hh1 x methods (k = 1, 4, 4) x 3 rows
        @test nbad == 0                                             # RED: Float64(lambda) / Float64(h) differs by one ulp in a share of the values
    end
end

@testset "D125F6R4 F4b Float64 flow items store G(n) / (n tau h) in one division (E57 by D129 item 1, D129a; the rule of the cqr sink)" begin
    run = d125f6_flow_campaign(["L1", "L4", "L5"], ["Float64", "Double64", "BigFloat(256)"])
    nbad, nchecked = d125f6_check(run, "Float64", d125f6_ref_total)
    @test nchecked >= 3 * (1 + 4 + 4) * 3
    @test nbad == 0                                                 # RED: the per-step lambda divided by h is two roundings
end

@testset "D125F6R4 F5 the panel records the energy defect |H(z) - E| of every flow start (E47), at most 16 eps_53 max(1, E) (I49), evaluated independently at 256 bits" begin
    c = d125_edit(D125_FA.cells[3], "n_start" => 60, "quota" => Dict("reg" => 6, "wk" => 0, "st" => 0))
    blk = d125_edit(d125_block(D125_FA), ("cell", 3) => c)
    b = d125_build("f6-f5", D125_FA; block = blk)
    flow = [o for o in b.panel["orbit"] if get(o, "cell", "") == "hh1"]
    @test length(flow) >= 4
    E = setprecision(() -> d125_big("1/12"), BigFloat, 256)
    defect(z) = setprecision(BigFloat, 256) do
        q2, p1, p2 = BigFloat(z[2]), BigFloat(z[3]), BigFloat(z[4])
        Float64(abs((p1^2 + p2^2) / 2 + q2^2 / 2 - q2^3 / 3 - E))
    end
    bound = 16 * ldexp(1.0, -52) * max(1.0, Float64(E))
    # leaves of the places a record could live: the orbit entry (without the start itself), the manifest cell entry, the pools sidecar; a text leaf is read as a number
    asnum(x) = x isa Real ? Float64(x) : x isa AbstractString ? something(tryparse(Float64, x), NaN) : NaN
    pool = reduce(vcat, (d125f6_leaves(x) for x in (b.panel["manifest"]["cell"]["hh1"], b.pools)); init = Any[])
    nrec = 0
    for o in flow
        z = Float64.(o["start"])
        e = defect(z)
        @test z[1] == 0.0 && z[3] > 0 && e <= bound                                        # E47 section condition; I49 (guard: passes before stage 03)
        e > 0 || continue
        own = d125f6_leaves(Dict(k => v for (k, v) in o if k != "start" && k != "start_dec"))
        hit = any(x -> (v = asnum(x); isfinite(v) && isapprox(v, e; rtol = 1e-6)), vcat(own, pool))
        hit && (nrec += 1)
    end
    @test nrec == count(o -> defect(Float64.(o["start"])) > 0, flow)                       # RED: no record of the defect of any start
end

# ---------------------------------------------------------------- F6: a chunk key of a map cell holds `integrator=-` (R35 item 2)
@testset "D125F6R4 F6 the chunk key of an item on a map cell holds `integrator=-`, the key of a flow item holds its canonical integrator text; both hold `frame=<label>` (R35 item 2)" begin
    plan = d125_plan(d125_fix("f6-key", d125_block_spectra()))
    maps = [c for c in plan.chunks if !startswith(c.cell, "hh1")]
    flows = [c for c in plan.chunks if startswith(c.cell, "hh1")]
    @test !isempty(maps) && !isempty(flows) && any(c -> c.cell == "controls", maps)                    # fixture check: y3a, ch2 and the controls on the map side
    for c in maps
        @test occursin(" frame=a", c.key)
        @test occursin(r" integrator=-( |$)", c.key)                                                  # RED: the key has no integrator part
    end
    for c in flows
        @test occursin(" frame=a", c.key) && occursin(" integrator=Leapfrog,DKD,0.0625", c.key) || occursin(" integrator=KahanLi,8,0.125", c.key)
        @test !occursin(" integrator=-", c.key)
    end
    # the keys stay pairwise different and the chunk of an item is still found by its key (ordinals unchanged by the extra part)
    @test length(unique(c.key for c in plan.chunks)) == length(plan.chunks)
end
