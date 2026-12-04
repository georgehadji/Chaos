# Section FIX6 of experiments-d125.jl (fifth pass, code b251d4a): Amendment D129 (a, b, c) and the review-4 findings R4-F1 to R4-F6.
# Expected values come from the spec (R29 item 1 and R34 item 2; D128 item 1 and D129 item 3; D128c and D129c; E57 and D129 item 1; E47 and I49; R35 item 2 and D129 item 2),
# the library (`Chaoslab.propagate`, `propagate_cqr_series`, `exact`, `parse_precision`), the stored files (chunk attributes, `failure_reasons`, datasets) and a 256-bit evaluation
# of H written here, never from the runner's record or screening code. Reused from FIX5 (same file set): `f5_root`, `clv_expected`.
function sec_fix6()
    f6_hyphen(); f6_screen(); f6_clv(); f6_flow(); f6_cqr(); f6_energy(); f6_keys(); f6_pilot()
end

f6_nums(msg) = Set(parse(Int, m.match) for m in eachmatch(r"(?<![0-9A-Za-z_.-])[0-9]+(?![0-9A-Za-z_.])", msg))

# ---------------------------------------------------------------- R4-F1: a cell id with a hyphen (R29 item 1) is accepted by an arm key `cells` (R34 item 2)
function f6_hyphen()
    D125_KIND["y3-a"] = "froeschle"; D125_PARAM["y3-a"] = D125_PARAM["y3a"]
    orbits = d125_panel_orbits([("y3-a", "reg", 2), ("y3-a", "st", 1), ("ch2", "reg", 1), ("ch2", "st", 2)])
    arms = Any[d125_arm("hy", "P", ["L5"], [100]; cells = ["y3-a"], vectors = "d", frames = ["a"]), d125_arm("both", "P", ["L1"], [100]; cells = ["ch2", "y3-a"], vectors = "d", frames = ["a"])]
    plan = try; d125_plan(d125_fix("v-f6-hyphen", d125_run(arms); orbits = orbits)); catch e; e; end
    ok = !(plan isa Exception)
    emit("R4-F1", "plan of an arm with cells = [\"y3-a\"] (panel cell id with a hyphen)", ok ? "planned" : first(sprint(showerror, plan), 160), "planned", pf(ok))
    ok || return
    mine = Dict(c => count(o -> o["cell"] == c, orbits) for c in ("y3-a", "ch2"))                            # orbit counts from my own panel list
    l5 = [c for c in plan.chunks if occursin("method=L5 ", c.key)]; l1 = [c for c in plan.chunks if occursin("method=L1 ", c.key)]
    emit("R4-F1", "L5 chunks (arm cells = y3-a): cells, orbits", "$(sort(unique(split(c.cell, ":")[1] for c in l5))), $(sum(c -> length(c.orbits), l5))", "[\"y3-a\"], $(mine["y3-a"])",
         pf(!isempty(l5) && all(c -> startswith(c.cell, "y3-a:"), l5) && sum(c -> length(c.orbits), l5) == mine["y3-a"]))
    emit("R4-F1", "L1 chunks (arm cells = ch2, y3-a): cells, orbits", "$(sort(unique(split(c.cell, ":")[1] for c in l1))), $(sum(c -> length(c.orbits), l1))", "[\"ch2\", \"y3-a\"], $(mine["y3-a"] + mine["ch2"])",
         pf(Set(split(c.cell, ":")[1] for c in l1) == Set(["ch2", "y3-a"]) && sum(c -> length(c.orbits), l1) == mine["y3-a"] + mine["ch2"]))
    for (cell, tag) in (("y3-b", "unknown"), ("-y3a", "lead"), ("Y3-a", "upper"), ("y3 a", "space"))
        bad = d125_block_refused(d125_run(Any[d125_arm("nohy", "P", ["L5"], [100]; cells = [cell], vectors = "d", frames = ["a"])]), ["cells"]; tag = "v-f6-$tag")
        emit("R4-F1", "arm cells = [\"$cell\"] still refused naming the key `cells`", bad, "true", pf(bad))
    end
end

# ---------------------------------------------------------------- R4-F2, D129 item 3: a screening exception that is no failure of a point names the cell and the point, at 1 and 4 tasks
function f6_screen()
    sys = XP.systems_map(Float64, "froeschle", "0.5;0.7;0.3", nothing; wrapped = true)
    good = [collect(Float64, p) for p in XP.systems_points(1, "y3a", 4, 16)]
    for cell in ("y3a", "zz-7"), nt in (1, 4)
        res = Tuple[]
        for j in (1, 5, 12, 16)
            pts = deepcopy(good); pts[j] = [0.1, 0.2, 0.3]                                                      # d = 4 expected
            err = try; XP._screen_points!(zeros(16), zeros(16), zeros(Bool, 16), (id = cell, scr_steps = 40, scr_tau = 1, scr_back = 4), sys, pts, 1, Val(4), true, nt); nothing; catch e; e; end
            r = err === nothing ? nothing : f5_root(err)
            msg = r === nothing ? "" : sprint(showerror, r)
            push!(res, (j, (err === nothing ? Nothing : typeof(err)), r === nothing ? Nothing : typeof(r), occursin(cell, msg), j in f6_nums(msg)))
        end
        emit("D129c", "cell `$cell`, $nt task(s), a point of the wrong length at point id 1, 5, 12, 16: root message names the cell (4 of 4) and the point id as a number (4 of 4)",
             "cell $(count(r -> r[4], res)) of 4, point $(count(r -> r[5], res)) of 4; wrapper $(res[1][2]), root $(res[1][3])", "4, 4; root not NumericalHealthError",
             pf(all(r -> r[4] && r[5] && r[3] !== Nothing && r[3] != Chaoslab.NumericalHealthError, res)))
    end
end

# ---------------------------------------------------------------- R4-F3, D128c, D129 item 3: clv counts survive a kill and a resume; pending entries hold three keys at 0
const F6_CK = ("pilot", "unstable set", "run")
f6_clvmap(man) = Dict(Int(c["ordinal"]) => c for c in man["chunks"] if occursin("kind=clv", c["key"]))
function f6_f3_entries(label, man, store)
    es = f6_clvmap(man); bad = 0; cnts = Dict{Int, Any}()
    for (o, e) in es
        got = get(e, "clv", nothing); ok = got isa AbstractDict && length(got) == 3 && all(k -> haskey(got, k), F6_CK)
        if ok && e["status"] != "pending"                                                                       # a chunk that has a file: counts from the file
            want, _ = clv_expected(first(f for f in ex_chunk_files(store) if ex_ordinal(f) == o)); ok = all(k -> got[k] == want[k], F6_CK)
        elseif ok
            ok = all(k -> got[k] == 0, F6_CK)
        end
        bad += !ok; cnts[o] = got === nothing ? nothing : Tuple(get(got, k, nothing) for k in F6_CK)
    end
    emit("D129c", "$label: clv entries ($(length(es)): $(join(sort!(collect(Set(e["status"] for e in values(es)))), ", "))) hold exactly the three keys; counts equal the file counts, or 0 0 0 if pending", "$bad of $(length(es)) differ; $(sort!(collect(cnts)))", "0 differ", pf(length(es) == 3 && bad == 0))
    return cnts
end
function f6_clv()
    arms = Any[d125_arm("clv", "P", nothing, [100]; ests = ["cl"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"]),
               d125_arm("clvm", "P", nothing, [100]; ests = ["cl"], cells = ["y3a"], vectors = "d", frames = ["a"])]
    fx = d125_fix("v-f6-clv", d125_run(arms; estimators = Any[d125_clv(id = "cl", gap_exclude = Int[], pilot_handoffs = 60)]))
    ref = ex_store("v-f6-clv-ref"); r0 = ex_campaign(fx; store = ref, threads = 4); m0 = XP.read_json(r0.manifest)
    c0 = f6_f3_entries("uninterrupted run (status $(r0.status))", m0, ref)
    fail0 = [o for (o, e) in f6_clvmap(m0) if e["status"] == "failed"]
    emit("D129c", "uninterrupted run: one failed chunk with pilot >= 1, unstable set 0, run 0", string(fail0, " ", [c0[o] for o in fail0]), "[(>= 1, 0, 0)]", pf(length(fail0) == 1 && c0[fail0[1]][1] >= 1 && c0[fail0[1]][2:3] == (0, 0)))
    st = ex_store("v-f6-clv-resume")
    kill = ex_killed(() -> ex_campaign(fx; store = st, threads = 4, hooks = XP.RunHooks(kill = ex_kill_after(1))))
    emit("D129c", "campaign killed after the first chunk", kill, "true", pf(kill))
    mk = st * "-manifest.json"
    isfile(mk) ? f6_f3_entries("manifest on disk after the kill", XP.read_json(mk), st) : info("D129c", "no manifest file after the kill")
    r1 = ex_campaign(fx; store = st, threads = 2); m1 = XP.read_json(r1.manifest)
    c1 = f6_f3_entries("resumed run (status $(r1.status))", m1, st)
    emit("D129c", "counts of every clv chunk after kill and resume equal those of the uninterrupted run", string(sort!(collect(c1))), string(sort!(collect(c0))), pf(c1 == c0))
end

# ---------------------------------------------------------------- R4-F4, D129a: the exponent of a flow item = Float64(G(n) / (n tau h)) in T, step 0.05 (not a power of two)
const F6_INTEG = Any[Dict{String, Any}("id" => "lf5", "method" => "Leapfrog", "scheme" => "DKD", "step" => "0.05")]
function f6_lib(it, n, T, k)
    x = Chaoslab.SVector{4, T}(T.(d125_start(it))...); W = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(k), T)
    f = Chaoslab.propagate(d125_flow_map(F6_INTEG[1], T), [x], n; k = k, tau = it.tau, seed = parse(Int, it.run_seed), reducers = (EX_RED[it.method](),), W0 = [W]).finals[1][1]
    return (G = collect(f.sum .+ f.comp), lam = collect(f.lambda), h = Chaoslab.exact(T, "0.05"))
end
function f6_flow()
    arms = Any[d125_arm("f4", "P", ["L1", "L4", "L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], precisions = ["Float64", "Double64", "BigFloat(256)"])]
    run = d125_campaign("v-f6-flow", d125_run(arms; integrators = F6_INTEG))
    emit("D129a", "flow campaign (hh1, Leapfrog DKD step 0.05, L1 Benettin, L4 and L5 QR, three precisions): status", run.res.status, "complete", pf(run.res.status == "complete"))
    for label in ("Float64", "Double64", "BigFloat(256)")
        T, bits = Chaoslab.parse_precision(label); nrow = 0; nbad = 0; nold = 0; meths = Set{String}(); taus = Set{Int}(); unit = Set{String}()
        d125_each(run) do it, raw, c, file
            it.system == "henon_heiles" && it.precision == label || return
            pre = "orbits/$(it.orbit)/"; lam, t = raw[pre * "lyap/" * it.method], raw[pre * "t"]; k = size(lam, 2)
            push!(meths, it.method); push!(taus, it.tau); push!(unit, string(raw["@exponent_unit"]))
            for r in unique([1, (length(t) + 1) ÷ 2, length(t)])
                n = Int(t[r])
                body() = (e = f6_lib(it, n, T, k); (Float64.(e.G ./ (n * it.tau * e.h)), Float64.(collect(Float64, e.lam) ./ Float64(e.h))))   # D129a; the old rule (two or three roundings), for the count only
                want, old = bits === nothing ? body() : setprecision(body, BigFloat, bits)
                for j in 1:k
                    nrow += 1; nbad += lam[r, j] != want[j]; nold += old[j] != want[j]
                end
            end
        end
        emit("D129a", "$label: stored exponent = Float64(G(n) / (n tau h)), G from the library run of the same orbit and frame, h exact; rows (first, middle, last of each series) differing", "$nbad of $nrow rows (methods $(join(sort!(collect(meths)), ", ")), tau $(join(collect(taus), ", ")), unit $(join(collect(unit), ", ")))",
             "0 differ", pf(nrow >= 81 && nbad == 0 && unit == Set(["time"])))
        info("D129a", "$label: rows where the old rule Float64(lambda) / Float64(h) differs from the D129 value (shows the step 0.05 is not vacuous): $nold of $nrow")
    end
end

# the cqr sink on the same step: lambda<j> = l_j / (n h), l_j the library's total growth (Float64), one division
function f6_cqr()
    cq2 = d125_cqr(id = "cq2", order = 2, vectors = 4)
    arms = Any[d125_arm("cqr", "P", ["L5"], [2000]; ests = ["cq2"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf5"], coordinate_mode = ["lifted"])]
    run = d125_campaign("v-f6-cqr", d125_run(arms; integrators = F6_INTEG, estimators = Any[cq2])); h = Chaoslab.exact(Float64, "0.05"); nrow = 0; nbad = 0; nit = 0
    d125_each(run) do it, raw, c, file
        it.method == "cq2" || return
        nit += 1; pre = "orbits/$(it.orbit)/"; ser, t = raw[pre * "estimators/cq2/series"], Int.(raw[pre * "t"])
        cq = Chaoslab.ContinuousQR(d125_flow_map(F6_INTEG[1], Float64), Chaoslab.HenonHeilesFlow(); order = 2, orthogonality_tol = 1e-2)
        Q0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(4), Float64)
        lib = Dict(r.n => r for r in Chaoslab.propagate_cqr_series(cq, Chaoslab.SVector{4, Float64}(d125_start(it)...), Q0, it.horizon; every = 1, orbit = it.orbit)[4])
        for (i, n) in enumerate(t), j in 1:4
            nrow += 1; nbad += ser[i, j] != Float64(lib[n].l[j] / (n * it.tau * h))
        end
    end
    emit("D129a", "cqr items (step 0.05, Float64): stored lambda<j> = Float64(l_j / (n tau h)) from the library series at every target; values differing", "$nbad of $nrow ($nit items)", "0 differ", pf(nit >= 3 && nrow > 0 && nbad == 0))
end

# ---------------------------------------------------------------- R4-F5: energy defect |H(z) - E| of every flow start, recorded, at most 16 eps max(1, E), by my own 256-bit H
function f6_energy()
    c = d125_edit(D125_FA.cells[3], "n_start" => 200, "quota" => Dict("reg" => 12, "wk" => 0, "st" => 0))
    b = d125_build("v-f6-f5", D125_FA; block = d125_edit(d125_block(D125_FA), ("cell", 3) => c))
    flow = [o for o in b.panel["orbit"] if get(o, "cell", "") == "hh1"]
    E = setprecision(() -> d125_big("1/12"), BigFloat, 256)
    defect(z) = setprecision(BigFloat, 256) do
        q2, p1, p2 = BigFloat(z[2]), BigFloat(z[3]), BigFloat(z[4]); Float64(abs((p1^2 + p2^2) / 2 + q2^2 / 2 - q2^3 / 3 - E))
    end
    bound = 16 * ldexp(1.0, -52) * max(1.0, Float64(E))
    rec = [get(o, "energy_defect", nothing) for o in flow]; mine = [defect(Float64.(o["start"])) for o in flow]
    emit("R4-F5", "flow starts of the panel (hh1 cell, 12 regular quota), each with an `energy_defect` entry", "$(count(!isnothing, rec)) of $(length(flow))", "all", pf(length(flow) >= 12 && all(!isnothing, rec)))
    asnum(x) = x isa Real ? Float64(x) : x isa AbstractString ? something(tryparse(Float64, x), NaN) : NaN
    same = count(i -> rec[i] !== nothing && asnum(rec[i]) == mine[i], eachindex(flow)); close = count(i -> rec[i] !== nothing && isapprox(asnum(rec[i]), mine[i]; atol = 1e-30, rtol = 1e-9), eachindex(flow))
    emit("R4-F5", "recorded defect equals my 256-bit |H(z) - E| rounded once (bitwise; within 1e-9 relative)", "$same of $(length(flow)) bitwise, $close within", "all", pf(close == length(flow) && same == length(flow)))
    emit("R4-F5", "defect of every start within 16 eps_53 max(1, E) = $(fmt(bound)) (max of mine $(fmt(maximum(mine))), of the record $(fmt(maximum(asnum.(filter(!isnothing, rec))))))", "$(count(<=(bound), mine)) of $(length(mine))", "all", pf(all(<=(bound), mine)))
    emit("R4-F5", "E47 section condition of the starts: q1 = 0 and p1 > 0", "$(count(o -> Float64(o["start"][1]) == 0.0 && Float64(o["start"][3]) > 0, flow)) of $(length(flow))", "all", pf(all(o -> Float64(o["start"][1]) == 0.0 && Float64(o["start"][3]) > 0, flow)))
    info("R4-F5", "refusal of a start above the bound (I49) is not exercised here: the builder draws its own starts; covered by the package test D125F6R4 F5 guard only")
end

# ---------------------------------------------------------------- R4-F6, D129b: chunk keys of the new kinds end with ` frame=<label> vectors=<k> integrator=<text or ->`; old-kind keys unchanged (I40)
function f6_keys()
    plan = d125_plan(d125_fix("v-f6-key", all_run())); nflow = 0; nmap = 0; bad = String[]; kinds = Set{String}()
    for c in plan.chunks
        it = plan.items[c.items[1]]; flow = it.system == "henon_heiles"; tail = " frame=$(it.frame) vectors=$(it.vectors) integrator=" * (flow ? it.integrator : "-")
        flow ? (nflow += 1) : (nmap += 1); push!(kinds, occursin("kind=", c.key) ? match(r"kind=(\w+)", c.key).captures[1] : "spectrum")
        endswith(c.key, tail) && (flow ? !isempty(it.integrator) : true) || push!(bad, c.key)
    end
    emit("D129b", "chunks of a plan with spectra, tangent indicators, cqr and clv ($(length(plan.chunks)) chunks: $nmap map, $nflow flow; kinds $(join(sort!(collect(kinds)), ", "))): key ends with frame, vectors, integrator (`-` on a map, the canonical text on a flow)", "$(length(bad)) of $(length(plan.chunks)) differ", "0 differ", pf(isempty(bad) && nmap > 0 && nflow > 0))
    emit("D129b", "keys pairwise different", length(unique(c.key for c in plan.chunks)), "$(length(plan.chunks))", pf(length(unique(c.key for c in plan.chunks)) == length(plan.chunks)))
    emit("D129b", "no map key carries a flow integrator text and no flow key carries `integrator=-`", "$(count(c -> plan.items[c.items[1]].system != "henon_heiles" && !occursin(" integrator=-", c.key), plan.chunks)) map, $(count(c -> plan.items[c.items[1]].system == "henon_heiles" && occursin(" integrator=-", c.key), plan.chunks)) flow", "0, 0",
         pf(all(c -> (plan.items[c.items[1]].system == "henon_heiles") != occursin(" integrator=-", c.key), plan.chunks)))
    old = ex_plan(ex_fix(:small)); oldbad = count(c -> (it = old.items[c.items[1]]; c.key != "method=$(it.method) precision=$(it.precision) horizon=$(it.horizon) tau=$(it.tau) eps=$(it.eps === nothing ? "-" : it.eps) direction=$(it.direction === nothing ? "-" : it.direction) mode=$(it.coordinate_mode) cell=$(it.cell)"), old.chunks)
    emit("D129b", "standard-map plan (old kinds, I40): keys equal the D53 form rebuilt from the item fields, none holds frame=, vectors= or integrator=", "$oldbad of $(length(old.chunks)) differ; with new part $(count(c -> occursin(r"frame=|vectors=|integrator=", c.key), old.chunks))", "0, 0", pf(oldbad == 0 && !any(c -> occursin(r"frame=|vectors=|integrator=", c.key), old.chunks)))
    info("D129b", "golden keys of p1, p2, p3-abstention: suite file ex_d125_a.jl (I40), not repeated here")
end

# ---------------------------------------------------------------- observation (code reading, not a check): the clv pilot of run_systems_estimators.jl
# `_clv_pilot` returns Float64.(reducer_final(...).lambda) ./ h: the per-step value rounded to binary64, then one division by h. D129 item 1 states the one-division rule for the exponent columns of a flow item
# and for every estimator on a flow; the pilot spectrum is stored (attribute `pilot_lambda`) and feeds the gap and unstable-set tests (E60), but it is not an exponent column. Not a FAIL; a numeric
# reconstruction from the library was tried and dropped: the pilot's own deviation frame is not the item's `initial_deviations`, so the values do not agree beyond the first digits.
function f6_pilot()
    src = read(joinpath(ROOT, "src", "Experiments", "run_systems_estimators.jl"), String)
    lit = occursin("Float64.(collect(reducer_final(red[1], fin[1]).lambda)) ./ h", src)
    info("PILOT", "`_clv_pilot` (run_systems_estimators.jl:102) still has the two-step form `Float64.(collect(reducer_final(...).lambda)) ./ h` (per-step value in binary64, then / h): $lit; D129 item 1 names the exponent columns and the cqr sink, so this is reported for the owner, not scored (for a step that is a power of two the two forms agree)")
end
