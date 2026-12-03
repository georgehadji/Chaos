# Section FIX of experiments-d125.jl (second pass, code b9e54d7): findings H1, H2, H3, H5 of the first pass (H4 and C1 are in EST). Expected values come from the spec
# (E57 exponent per unit time h; E55 item text; I40 manifest keys of old plans; R41 backend) and the library's own calls, never from the runner code.
function sec_fix()
    h1(); h2(); h3(); h5()
end

# H1 (E57, D126 item 2, R42 item 4): a tau > 1 item stores the library's per-map-step lambda divided by h only; tau = 2 and 4 agree with tau = 1 and with the exact control exponents
function h1()
    maps = d125_arm("maps", "P", ["L5"], [160]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"], tau = [1, 2, 4])
    flow = d125_arm("flow", "P", ["L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"], tau = [1, 2, 4])
    ctl = d125_arm("ctl", "controls", ["L1", "L5"], [160]; vectors = "d", frames = ["a"], h1_check = true, tau = [1, 2, 4])
    orbs = chaos_orbits(); ctlex = Dict(o["id"] => Float64.(o["exact_exponents"]) for o in orbs if get(o, "control", false))
    run = d125_campaign("v-h1", d125_run(Any[maps, flow, ctl]); orbits = orbs, threads = 8)
    emit("H1", "campaign with tau = 1, 2, 4 on maps, flow and controls (h1_check: a tau-fold small value would stop the run)", run.res.status, "complete", pf(run.res.status == "complete"))
    fin = Dict{Tuple, Vector{Float64}}(); nitems = 0; nbit = 0; dmax = 0.0; ctlbad = 0; nctl = 0; tmax = Dict(2 => 0.0, 4 => 0.0); worst = ""
    d125_each(run) do it, raw, c, file
        o = it.orbit; lam = raw["orbits/$o/lyap/$(it.method)"][end, :]; k = length(lam); h = d125_item_h(it)
        if it.system != "linear"                       # the linear y5 control has no library system builder in the helpers: it is checked against its exact exponents only
            direct = d125_lambda(d125_item_system(it), d125_start(it), it.horizon, it.method, k, parse(Int, it.run_seed), o; tau = it.tau) ./ h   # library per-map-step lambda, divided by h once
            nitems += 1; nbit += lam == direct; d = maximum(abs.(lam .- direct)); d > dmax && (dmax = d; worst = "orbit $o $(it.method) tau $(it.tau)")
        end
        fin[(o, it.method, it.integrator, it.tau)] = lam
        if haskey(ctlex, o)
            ex = ctlex[o]; nctl += 1
            all(j -> abs(lam[j] - ex[j]) <= D126_CTL_CONST / it.horizon + 64 * 4 * EX_EPS * max(1.0, abs(ex[j])), 1:k) || (ctlbad += 1)
        end
    end
    emit("H1", "stored last row against the library's lambda / h (items at tau = 1, 2, 4): bitwise equal items, largest abs difference", "$nbit of $nitems, $(fmt(dmax)) ($worst)", "difference <= 1e-12", pf(dmax <= 1e-12 && nitems > 0))
    for ((o, m, ig, tau), v) in fin
        tau == 1 && continue
        b = get(fin, (o, m, ig, 1), nothing); b === nothing && continue
        tmax[tau] = max(tmax[tau], maximum(abs.(v .- b)))
    end
    emit("H1", "tau = 2 and tau = 4 against tau = 1 of the same orbit, method and integrator: largest abs difference", "tau 2 $(fmt(tmax[2])), tau 4 $(fmt(tmax[4]))", "<= 1e-8 (a factor tau error is O(1))", pf(max(tmax[2], tmax[4]) <= 1e-8 && length(fin) > 0))
    emit("H1", "control items (exact exponents, D126 item 2: C / N + 256 eps) outside the tolerance", "$ctlbad of $nctl", "0", pf(ctlbad == 0 && nctl > 0))
end

# H2 (R35 items 1 and 2, E55): two arms that differ only in `vectors` plan distinct chunks, both complete and both are stored with their own number of columns
function h2()
    a2 = d125_arm("v2", "P", ["L5"], [100]; cells = ["y3a", "ch2"], vectors = 2, frames = ["a"]); ad = d125_arm("vd", "P", ["L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"])
    run = d125_campaign("v-h2", d125_run(Any[a2, ad]); orbits = chaos_orbits(), threads = 8); plan = run.plan
    emit("H2", "campaign status", run.res.status, "complete", pf(run.res.status == "complete"))
    emit("H2", "no chunk mixes two vectors values; no chunk holds two items with the same (orbit, method, tau)", "$(count(c -> length(unique(plan.items[i].vectors for i in c.items)) == 1, plan.chunks)) and $(count(c -> allunique((plan.items[i].orbit, plan.items[i].method, plan.items[i].tau) for i in c.items), plan.chunks)) of $(length(plan.chunks)) chunks", "all", pf(all(c -> length(unique(plan.items[i].vectors for i in c.items)) == 1 && allunique((plan.items[i].orbit, plan.items[i].method, plan.items[i].tau) for i in c.items), plan.chunks)))
    seen = Set{Tuple{Int, Int}}(); nbad = 0
    d125_each(run) do it, raw, c, file
        lam = raw["orbits/$(it.orbit)/lyap/L5"]; push!(seen, (it.orbit, it.vectors))
        direct = d125_lambda(d125_item_system(it), d125_start(it), it.horizon, "L5", it.vectors, parse(Int, it.run_seed), it.orbit; tau = it.tau) ./ d125_item_h(it)
        size(lam, 2) == it.vectors && lam[end, :] == direct || (nbad += 1)
    end
    norb = length(unique(it.orbit for it in plan.items))
    emit("H2", "stored (orbit, vectors) pairs; each has the arm's number of columns and its last row equals the library lambda at k = vectors (bitwise)", "$(length(seen)) pairs for $norb orbits, $nbad bad", "2 per orbit, 0 bad", pf(length(seen) == 2 * norb && nbad == 0))
end

# H3 (R43 item 1, I40): the manifest `defaults` of a plan without a new-kind item has the key set of the real p1, p2, p3 manifests; a new-kind plan carries the two D126 keys
function h3()
    fx = ex_fix(:small); res = ex_campaign(fx; store = ex_store("v-h3-old"), threads = 4); mo = XP.read_json(res.manifest)
    fresh = Set(keys(mo["defaults"])); d126 = ("pairing_const", "control_const")
    emit("H3", "defaults of a fresh existing-kind manifest holds pairing_const or control_const", count(k -> k in fresh, d126), "0 of 2", pf(!any(k -> k in fresh, d126)))
    out = joinpath(ROOT, "workspaces", "study", "stages", "03-run", "output")
    for st in ("p1-le-benchmark", "p2-indicators", "p3-abstention")
        real = Set(keys(XP.read_json(joinpath(out, st * "-manifest.json"))["defaults"]))
        emit("H3", "$st: keys of the real manifest's defaults against the fresh existing-kind manifest (only in real / only in fresh)", "$(sort!(collect(setdiff(real, fresh)))) / $(sort!(collect(setdiff(fresh, real))))", "both empty (I40)", pf(real == fresh))
    end
    run = get_all(); mn = XP.read_json(run.res.manifest)["defaults"]
    emit("H3", "new-kind campaign: defaults hold pairing_const and control_const (values)", "$(get(mn, "pairing_const", "absent")), $(get(mn, "control_const", "absent"))", "37, 56 (D126)", pf(get(mn, "pairing_const", 0) == D126_PAIR_CONST && get(mn, "control_const", 0) == D126_CTL_CONST))
end

# H5 (R41 items 1 and 2): every item on a new kind (spectra, tangent spec, cqr, clv) resolves to the CPU; cpu has an empty reason, gpu and auto the sixth reason, also with a simulated device
function h5()
    R6 = Chaoslab.FALLBACK_REASONS[6]
    for req in ("cpu", "gpu", "auto")
        r = all_run(); r["backend"]["Float64"] = req; plan = d125_plan(d125_fix("v-be-$req", r; orbits = chaos_orbits()))
        tbl = ex_with_device(ExDev(true, true, true)) do
            XP.backend_table(plan; threads = 4)
        end
        want = req == "cpu" ? "" : R6
        ok = count(kv -> kv[2].backend == :cpu && kv[2].reason == want, tbl)
        emit("H5", "request $req: backend-table rows (per method, spec or estimator id) resolved to cpu with reason " * (req == "cpu" ? "empty" : "FALLBACK_REASONS[6]"), "$ok of $(length(tbl)) rows", "all", pf(ok == length(tbl) && !isempty(tbl)))
    end
end
