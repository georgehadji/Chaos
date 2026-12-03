# Amendment D125, stage 02, fifth correction round (owner: "Στο 02: MEDIUM"; stage 04 review 3, findings F1 to F4): RED tests for the code defects.
# No random draws. F1 and F2 go through the screening of a cell; F3 and F4 through the backend table and the manifest of the fixture campaigns "n-cqr" and "o-bad"
# of ex_d125_est.jl (same tags, so the campaigns are cached when both files run in one process).
# The key names of the manifest are the implementation's (spec, Compute: "Names in this section are the implementation's"); the tests pin the CONTENT of R43 item 1
# by value (a leaf search in the entry of the id) and only the keys `s` and `kind`/`d` (R43 item 1 notation, as D125t) and the section names of D125t.

d125f5_leaves(x) = x isa AbstractDict ? reduce(vcat, (d125f5_leaves(v) for v in values(x)); init = Any[]) :
                   x isa AbstractVector ? reduce(vcat, (d125f5_leaves(v) for v in x); init = Any[]) : Any[x]
d125f5_first(itr) = (r = iterate(itr); r === nothing ? nothing : first(r))
d125f5_entry(sec, id) = sec isa AbstractDict ? get(sec, id, nothing) : d125f5_first(e for e in sec if get(e, "id", nothing) == id)
d125f5_root(e) = e isa CompositeException ? d125f5_root(first(e.exceptions)) : e isa TaskFailedException ? d125f5_root(e.task.result) : e
# a nested dictionary (anywhere in `x`) that has the key `k`
d125f5_finddict(x, k) = x isa AbstractDict ? (haskey(x, k) ? x : d125f5_first(r for r in (d125f5_finddict(v, k) for v in values(x)) if r !== nothing)) :
                        x isa AbstractVector ? d125f5_first(r for r in (d125f5_finddict(v, k) for v in x) if r !== nothing) : nothing

# ---------------------------------------------------------------- F1: the failed flags of the screening do not depend on the thread count (I42, R30 item 1)
@testset "D125F5 F1 the failed count of a screened cell is the same for 1, 4 and 8 tasks, repeated (I42; a BitVector written from tasks loses flags)" begin
    # henon_heiles cell with a Leapfrog step of 2: the screening of (almost) every start fails with a health error (probe: 19998 of 20000 at 1 task)
    M = 30_000
    function failed_count(nt, rep)
        c = d125_edit(D125_FA.cells[3], ("integrator", "step") => "2", "n_start" => M, "scr_steps" => 40, "scr_tau" => 1, "scr_back" => 4,
                      "quota" => Dict("reg" => 1, "wk" => 1, "st" => 1))
        blk = d125_edit(d125_block(D125_FA), "cell" => Any[c], "control" => Any[])
        out = ex_path("d125-f5f1-nt$nt-r$rep-panel.toml")
        EX.build_panel(d125_prereg(blk, "f5f1"); out = out, ntasks = nt)
        return Int(TOML.parsefile(out)["manifest"]["cell"]["hh1"]["failed"])
    end
    ref = failed_count(1, 0)
    @test ref > M ÷ 2                                                    # the fixture fails most starts: the test is not vacuous
    for (nt, rep) in ((4, 1), (4, 2), (8, 1), (8, 2), (8, 3), (8, 4))
        @test failed_count(nt, rep) == ref
    end
end

# ---------------------------------------------------------------- F2: only the failures of R30 item 3 are failed points; any other exception propagates
@testset "D125F5 F2 a start with a non-finite coordinate is a failed point; an exception that is no numerical failure (a point of the wrong length) propagates" begin
    c = (id = "y3a", scr_steps = 40, scr_tau = 1, scr_back = 4)
    sys = EX.systems_map(Float64, "froeschle", "0.5;0.7;0.3", nothing; wrapped = true)
    good = [collect(Float64, p) for p in EX.systems_points(1, "y3a", 4, 6)]
    nonfinite = deepcopy(good); nonfinite[2] = [NaN, 0.1, 0.2, 0.3]; nonfinite[4] = [Inf, 0.1, 0.2, 0.3]
    wrong = deepcopy(good); wrong[3] = [0.1, 0.2, 0.3]                       # 3 components for d = 4: DimensionMismatch, a programming error
    for nt in (1, 4)
        G, Gb, failed = zeros(6), zeros(6), zeros(Bool, 6)
        EX._screen_points!(G, Gb, failed, c, sys, nonfinite, 1, Val(4), true, nt)
        @test findall(failed) == [2, 4]                                      # R30 item 3: a non-finite value or a health error is a failed point
        @test all(isfinite, G[[1, 3, 5, 6]]) && all(isfinite, Gb[[1, 3, 5, 6]])
        err = try
            EX._screen_points!(zeros(6), zeros(6), zeros(Bool, 6), c, sys, wrong, 1, Val(4), true, nt); nothing
        catch e
            e
        end
        @test err !== nothing && d125f5_root(err) isa DimensionMismatch      # RED: swallowed as a failed point
    end
end

# ---------------------------------------------------------------- F3: the note of R41 item 1 is recorded
@testset "D125F5 F3 an auto or gpu request on a new system kind resolves to the CPU with the sixth reason and the note `no device recorder path for the system kind`" begin
    R, want = Chaoslab.FALLBACK_REASONS, "no device recorder path for the system kind"
    for req in (:auto, :gpu), kind in ("md", "cqr", "clv")
        rr = ex_with_device(ExFakeDevice(true, true)) do
            EX.resolve_run_backend(req, Float64, "cq2"; threads = 4, kind = kind)
        end
        @test rr.backend == :cpu && rr.reason == R[6]
        @test occursin(want, rr.note)                                        # RED: the note is empty
    end
    ro = ex_with_device(ExFakeDevice(true, true)) do                         # an old kind with a CPU-only stage does not get the note (I40)
        EX.resolve_run_backend(:auto, Float64, "tg"; threads = 4, kind = "stretching")
    end
    @test ro.reason == R[6] && !occursin(want, ro.note)
    # the table of the plan (the manifest `backend_table` rows carry the note)
    spec = d86_spec("tangent"; id = "tg", members = ["FLI", "SALI"])
    for req in ("auto", "gpu")
        arms = Any[d125_arm("ind-maps", "P", nothing, [100]; inds = ["tg"], cells = ["y3a"], frames = ["a"]),
                   d125_arm("ind-flow", "P", nothing, [160]; inds = ["tg"], cells = ["hh1"], frames = ["a"], integrators = ["lf"])]
        run = d125_run(arms; specs = Any[spec]); run["backend"]["Float64"] = req
        plan = d125_plan(d125_fix("fix5-note-" * req, run))
        row = ex_with_device(() -> EX.backend_table(plan; threads = 4), ExDev(true, true, true))[("Float64", "tg")]
        @test row.backend == :cpu && row.reason == R[6] && occursin(want, row.note)
    end
end

# ---------------------------------------------------------------- F4: the content of R43 item 1 in the manifest
function d125f5_cqr_campaign()
    specs = Any[d125_cqr(id = "cq2", order = 2, vectors = 4), d125_cqr(id = "cq4", order = 4, vectors = 2), d125_cqr(id = "cq1", order = 4, vectors = 1)]
    arms = Any[d125_arm("cq", "P", ["L5"], [160]; ests = ["cq2", "cq4", "cq1"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    return d125_campaign("n-cqr", d125_run(arms; estimators = specs))
end

@testset "D125F5 F4a manifest `systems` holds s per mode, the state length (R43 item 1 and D128 item 2; E44: lifted s = d, wrapped s = 2 d)" begin
    man = EX.read_json(d125f5_cqr_campaign().res.manifest)
    for c in ("y3a", "ch2", "hh1")
        s = get(man["systems"][c], "s", nothing)
        @test s isa AbstractDict && Dict{String, Any}(s) == Dict{String, Any}("lifted" => 4)   # the fixture runs lifted only: one entry, s = d = 4
    end
end

@testset "D125F5 F4b manifest `integrators` holds the canonical text and the nominal order of every integrator (R43 item 1, R40)" begin
    run = d125f5_cqr_campaign()
    man = EX.read_json(run.res.manifest)
    e = d125f5_entry(man["integrators"], "lf")
    @test e !== nothing
    leaves = e === nothing ? Any[] : d125f5_leaves(e)
    @test "Leapfrog,DKD,0.0625" in leaves                                    # canonical text of the chunk attribute `integrator` (R40)
    @test 2 in leaves                                                        # nominal order of Leapfrog (and the `integrator_order` of the cqr chunk)
    f = first(f for f in ex_chunk_files(run.store) if EX.read_chunk(f).attrs["method"] == "cq2")
    @test EX.read_chunk(f).attrs["integrator"] == "Leapfrog,DKD,0.0625" && EX.read_chunk(f).attrs["integrator_order"] == 2
end

@testset "D125F5 F4c manifest `estimators` holds kind, canonical text, hash, bytes(orbit) and the fallback reason of every estimator (R43 item 1, E27, E62, R41 item 2)" begin
    run = d125f5_cqr_campaign()
    man = EX.read_json(run.res.manifest)
    plan = run.plan
    for id in ("cq2", "cq4", "cq1")
        e = d125f5_entry(man["estimators"], id)
        @test e !== nothing
        leaves = e === nothing ? Any[] : d125f5_leaves(e)
        f = first(f for f in ex_chunk_files(run.store) if EX.read_chunk(f).attrs["method"] == id)
        a = EX.read_chunk(f).attrs
        @test a["spec_sha256"] == ex_sha256(a["spec"])                       # E27: the hash is the SHA-256 of the canonical text (fixture check)
        @test "cqr" in leaves && a["spec"] in leaves && a["spec_sha256"] in leaves     # RED: text and hash missing
        it = first(i for i in plan.items if i.method == id)
        @test EX.orbit_bytes(plan, it).total in leaves                       # RED: bytes(orbit) missing (D125r pins the value)
        @test Chaoslab.FALLBACK_REASONS[6] in leaves                         # RED: the fallback reason is missing (R41 item 2: recorded in the manifest)
    end
end

@testset "D125F5 F4d every clv chunk entry of the manifest holds the counts pilot, unstable set, run (R43 item 1, R39 item 3, D128 item 3)" begin
    arm = Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]
    kinds = ("pilot", "unstable set", "run")
    # a failing chunk: the spectrum has a zero gap and gap_exclude is empty, so every orbit fails at the pilot
    badspec = d125_clv(id = "cl", gap_exclude = Int[], pilot_handoffs = 60)
    rb = d125_campaign("o-bad", d125_run(arm; estimators = Any[badspec]))
    man = EX.read_json(rb.res.manifest)
    ce = first(c for c in man["chunks"] if c["status"] == "failed")
    cnt = d125f5_finddict(ce, "pilot")
    @test cnt !== nothing && all(k -> haskey(cnt, k), kinds)
    if cnt !== nothing && all(k -> haskey(cnt, k), kinds)
        @test cnt["pilot"] >= 1 && cnt["unstable set"] == 0 && cnt["run"] == 0
    end
    # a chunk without failure: the three chaotic hh1 starts of D125o (positive remaining gaps, U = {1}); all three counts present and 0
    chaos_qp = ((0.35517382522548074, 0.21293617270365517), (-0.08063862014658105, 0.059252711687884374), (0.052220963251635166, -0.15125225979469725))
    nh = 0
    orbits = map(d125_panel_orbits()) do o
        o["cell"] == "hh1" || return o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, chaos_qp[nh += 1]...)
        st === :ok || error("chaotic hh1 start not on the energy shell")
        return merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
    okspec = d125_clv(id = "cl", storage = "store", store_angles = "summary", pilot_handoffs = 1000)
    ro = d125_campaign("o-okcnt", d125_run(arm; estimators = Any[okspec]); orbits = orbits)
    mo = EX.read_json(ro.res.manifest)
    oks = [c for c in mo["chunks"] if c["status"] != "failed"]
    @test !isempty(oks)
    for c in oks
        k = d125f5_finddict(c, "pilot")
        @test k !== nothing && all(x -> get(k, x, nothing) == 0, kinds)
    end
end
