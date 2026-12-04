# Section FIX7 of experiments-d125.jl (sixth pass, code 0b294c5): Amendment D130 (a, b, c, d) and the review-5 findings R5-F1 (HIGH), R5-F2, R5-F3.
# Expected values come from the spec (E57 and D129 item 1, D130 items 1 to 4, R34 item 2, R37 item 1) and from the library run directly on the item's system, start and frame in the element
# type (`Chaoslab.propagate` with the L5 reducer for the pilot, `ClvGinelli` / `propagate_clv_orbit` for the forward exponents), with `exact(T, step)` for the step; never from the runner's record or
# its clv code. The stored files are read with the helpers of the package suite. Reused from FIX5 / FIX6 (same file set): `f5_root`, `f6_nums`.
function sec_fix7()
    f7_clv(); f7_ctl(); f7_ofli()
end

const F7_STEPS = ("0.03", "0.05")
const F7_NP = Dict("cl1" => 1800, "cl3" => 600)                         # handoffs of the pilot per estimator (tau 1, tau 3): about 55 to 90 time units, enough for a positive gap on the third hh1 orbit
const F7_INTEG = Any[Dict{String, Any}("id" => "lf3", "method" => "Leapfrog", "scheme" => "DKD", "step" => "0.03"),
                     Dict{String, Any}("id" => "lf5", "method" => "Leapfrog", "scheme" => "DKD", "step" => "0.05")]
f7_row(it) = first(r for r in F7_INTEG if d125_integ_text(r) == it.integrator)
# the chaotic hh1 starts of the est tests (energy shell 1/12), the same three orbits the amendment was measured on
const F7_QP = ((0.35517382522548074, 0.21293617270365517), (-0.08063862014658105, 0.059252711687884374), (0.052220963251635166, -0.15125225979469725))
function f7_orbits()
    nh = 0
    return map(d125_panel_orbits()) do o
        o["cell"] == "hh1" || return o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, F7_QP[nh += 1]...)
        st === :ok || error("hh1 start not on the energy shell")
        return merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
end
f7_in(label, f) = ((T, bits) = Chaoslab.parse_precision(label); bits === nothing ? f(T) : setprecision(() -> f(T), BigFloat, bits))
f7_flow(it) = it.system == "henon_heiles"
f7_sys(it, T) = f7_flow(it) ? d125_flow_map(f7_row(it), T) : d125_system(it.system, String.(split(it.param, ";")), T)
f7_h(it, T) = f7_flow(it) ? Chaoslab.exact(T, f7_row(it)["step"]) : one(T)

# ---------------------------------------------------------------- R5-F1 (HIGH), D130a, D130b: pilot_lambda and lambda_fwd of a clv item with a step that is not a power of two
function f7_pilot(it, T)                                              # library QR run of the item's orbit and frame, n_p handoffs; E57 form and the two-rounding form
    x = Chaoslab.SVector{4, T}(T.(d125_start(it))...); W = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(4), T); h = f7_h(it, T)
    f = Chaoslab.propagate(f7_sys(it, T), [x], F7_NP[it.method] * it.tau; k = 4, tau = it.tau, seed = parse(Int, it.run_seed), reducers = (EX_RED["L5"](),), W0 = [W]).finals[1][1]
    G = collect(f.sum .+ f.comp)
    return (one_div = Float64.(G ./ ((F7_NP[it.method] * it.tau) * h)), two_round = Float64.(collect(f.lambda)) ./ Float64(h))
end
function f7_fwd(it, raw, T, hx)                                       # covariant-vector run with the stored transients; `hx` the step given to ClvGinelli
    pre = "orbits/$(it.orbit)"; nf = Int(raw[pre * "@n_f"]); nb = Int(raw[pre * "@n_b"]); u = Int(raw[pre * "@unstable_count"])
    clv = Chaoslab.ClvGinelli(f7_sys(it, T); tau = it.tau, h = hx, orthonormalizer = Chaoslab.HouseholderQR(), storage = :store, block = 0)
    r = Chaoslab.propagate_clv_orbit(clv, Chaoslab.SVector{4, T}(T.(d125_start(it))...), nf, 40, nb; k = 4, seed = parse(Int, it.run_seed), orbit = it.orbit,
                                     W0 = Chaoslab.initial_deviations(parse(Int, it.run_seed), it.orbit, Val(4), Val(4), T), outputs = (), angle_sets = (collect(1:u), collect((5 - u):4)))
    return Float64.(r.lambda_fwd)
end
function f7_collect(run, what)
    acc = Dict{Tuple, Vector{Int}}()                                   # (precision, system, step, tau) => [values checked, values differing, values where the defect form differs, items skipped (no pilot)]
    d125_each(run) do it, raw, c, file
        pre = "orbits/$(it.orbit)"; key = (it.precision, it.system, f7_flow(it) ? f7_row(it)["step"] : "1", it.tau); a = get!(acc, key, [0, 0, 0, 0])
        haskey(raw, pre * "@pilot_lambda") && haskey(raw, pre * "@n_f") || (a[4] += 1; return)
        if what == :pilot
            p = f7_in(it.precision, T -> f7_pilot(it, T)); got = Float64.(raw[pre * "@pilot_lambda"])
            a[1] += 4; a[2] += count(got .!= p.one_div); a[3] += count(p.two_round .!= p.one_div)
        else
            want = f7_in(it.precision, T -> f7_fwd(it, raw, T, f7_h(it, T))); legacy = f7_in(it.precision, T -> f7_fwd(it, raw, T, Float64(f7_h(it, T))))
            got = vec(Float64.(raw[pre * "/estimators/$(it.method)/lambda_fwd"])); a[1] += 4; a[2] += count(got .!= want); a[3] += count(legacy .!= want)
        end
    end
    return acc
end
function f7_clv()
    specs = Any[d125_clv(id = "cl$t", storage = "store", store_angles = "series", pilot_handoffs = F7_NP["cl$t"], window = 40) for t in (1, 3)]
    arms = Any[d125_arm("clvf$t", "P", nothing, [99]; ests = ["cl$t"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf3", "lf5"], tau = [t], precisions = ["Float64", "Double64"]) for t in (1, 3)]
    append!(arms, Any[d125_arm("clvm$t", "P", nothing, [99]; ests = ["cl$t"], cells = ["y3a"], vectors = "d", frames = ["a"], tau = [t], precisions = ["Float64", "Double64"]) for t in (1, 3)])
    run = d125_campaign("v-f7-clv", d125_run(arms; integrators = F7_INTEG, estimators = specs); orbits = f7_orbits(), threads = 4)
    emit("D130a", "clv campaign (hh1: Leapfrog DKD steps 0.03 and 0.05, y3a map; tau 1 and 3; Float64 and Double64; 3 orbits each): status", run.res.status, "complete", pf(run.res.status == "complete"))
    for f in ex_chunk_files(run.store)                                  # a chunk that failed (a regular start has no gap, E60) stops the campaign; its reasons are reported, not hidden
        at = XP.read_chunk(f).attrs; String(get(at, "status", "")) == "failed" && info("D130a", "failed chunk $(ex_ordinal(f)): $(join(first.(String.(at["failure_reasons"]), 160), " || "))")
    end
    for (what, ac, qty) in ((:pilot, "D130a", "stored pilot_lambda = Float64(G(n_p) / ((n_p tau) h)), G from the library run, h the exact step rounded once to T (map: h = 1)"),
                            (:fwd, "D130b", "stored lambda_fwd = library covariant-vector run, ClvGinelli step the exact step rounded once to T, stored transients"))
        acc = f7_collect(run, what); tot = zeros(Int, 4)
        for key in sort!(collect(keys(acc)), by = k -> (k[2], k[1], k[3], k[4]))
            a = acc[key]; tot .+= a; prec, sys, step, tau = key
            dbl = prec == "Double64" || what == :pilot                  # the binary64 step is a different number from the exact step only above binary64
            emit(ac, "$sys step $step tau $tau $prec: $qty; values differing / checked (items without a pilot: $(a[4]))", "$(a[2]) of $(a[1])", "0 differ, 12 checked", pf(a[2] == 0 && a[1] == 12))
            info(ac, "$sys step $step tau $tau $prec: defect form ($(what == :pilot ? "Float64(per-step) / Float64(h)" : "binary64 step in ClvGinelli")) differs from the reference in $(a[3]) of $(a[1]) values")
        end
        flowD = [acc[k][3] for k in keys(acc) if k[2] == "henon_heiles" && (what == :pilot || k[1] == "Double64")]
        emit(ac, "$(what == :pilot ? "pilot" : "forward") exponents over all configurations: checked, differing", "$(tot[1]) checked, $(tot[2]) differ", "0 differ", pf(tot[1] >= 96 && tot[2] == 0))
        emit(ac, "non-vacuous: the two-rounding / binary64-step form differs from the reference on the same data (flow items$(what == :fwd ? ", Double64" : ""))", sum(flowD), ">= 1", pf(sum(flowD) >= 1))
    end
end

# ---------------------------------------------------------------- R5-F2, D130c: integer `vectors` of an arm with orbits = "controls" against the d of each control
function f7_control(system, param, d, ex; id)
    return Dict{String, Any}("id" => id, "cell" => "controls", "class" => "control", "system" => system, "param" => param, "start" => zeros(d), "start_dec" => fill("0", d),
                             "control" => true, "control_kind" => system == "linear" ? "y5" : "chain_origin", "dimension" => d, "exact_exponents" => ex, "in_D" => false,
                             "run_seed" => string(EX_RUN_SEED), "orbit_seed" => string(EX.orbit_seed(EX_RUN_SEED, id)))
end
const F7_CTL = Dict(:d4 => [("linear", "3;5/2", 4)], :d6 => [("linear", "3;5/2;4", 6), ("linear", "2;3/2;4", 6)], :d4d6 => [("linear", "3;5/2", 4), ("linear", "3;5/2;4", 6)],
                    :d2d4 => [("chain", "1;1.5;0;open", 2), ("linear", "3;5/2", 4)])
function f7_panel(c::Symbol)
    orbs = d125_panel_orbits(; controls = false); n = length(orbs)
    for (i, (sy, pa, d)) in enumerate(F7_CTL[c])
        ex = sy == "linear" ? d125_exact_y5(String.(split(pa, ";"))) : d125_exact_chain_origin(1, "1.5")
        push!(orbs, f7_control(sy, pa, d, ex; id = n + i))
    end
    return orbs
end
f7_ctlblock(v) = d125_run(Any[d125_arm("maps", "P", ["L1", "L3", "L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"]),
                              d125_arm("ctl", "controls", ["L1", "L3", "L5"], [100]; vectors = v, frames = ["a"], h1_check = true)])
f7_cellblock(v) = d125_run(Any[d125_arm("cells", "P", ["L1", "L5"], [100]; cells = ["y3a"], vectors = v, frames = ["a"])])
function f7_plan(tag, block, orbits)
    n0 = isdir(ex_path("d125-$tag-store")) ? 1 : 0
    err = try; d125_plan(d125_fix(tag, block; orbits = orbits)); nothing; catch e; e; end
    return err, !isdir(ex_path("d125-$tag-store")) && n0 == 0                                              # nothing written: a plan has no store
end
function f7_ctl()
    msg(e) = e isa ArgumentError ? e.msg : e === nothing ? "accepted" : first(sprint(showerror, e), 160)
    for c in (:d4, :d6, :d4d6, :d2d4)
        e, clean = f7_plan("v-f7-$c-d", f7_ctlblock("d"), f7_panel(c))
        emit("D130c", "controls arm, panel $(c) (control d = $(join([x[3] for x in F7_CTL[c]], ", "))), vectors = \"d\": accepted, nothing written", msg(e), "accepted", pf(e === nothing && clean))
    end
    for v in (5, 6)
        e, clean = f7_plan("v-f7-d6-$v", f7_ctlblock(v), f7_panel(:d6))
        emit("D130c", "controls arm, every control d = 6, vectors = $v (above 4): accepted", msg(e), "accepted", pf(e === nothing && clean))
    end
    e, _ = f7_plan("v-f7-d6-7", f7_ctlblock(7), f7_panel(:d6))
    emit("D130c", "controls arm, every control d = 6, vectors = 7: refused naming vectors, 7, d = 6", msg(e), "ArgumentError with arm[2].vectors, 7, control, d = 6",
         pf(e isa ArgumentError && all(k -> occursin(k, e.msg), ["arm[2].vectors", "7", "control", "d = 6"])))
    e, clean = f7_plan("v-f7-d4d6-5", f7_ctlblock(5), f7_panel(:d4d6)); orb = Set(string(o["id"]) for o in f7_panel(:d4d6) if get(o, "dimension", 0) == 4)
    emit("D130c", "controls d = 4 and 6, vectors = 5: refused naming `vectors`, 5, `control`, d = 4 and the d = 4 control's orbit id ($(join(orb, ", ")))", msg(e), "all named",
         pf(e isa ArgumentError && all(k -> occursin(k, e.msg), ["vectors", "5", "control", "d = 4"]) && !occursin("selected cell", e.msg) && any(i -> occursin(Regex("(?<![0-9])$i(?![0-9])"), e.msg), orb) && clean))
    e, _ = f7_plan("v-f7-d2d4-3", f7_ctlblock(3), f7_panel(:d2d4)); orb = Set(string(o["id"]) for o in f7_panel(:d2d4) if get(o, "dimension", 0) == 2)
    emit("D130c", "controls d = 2 and 4, vectors = 3: refused naming `vectors`, 3, `control`, d = 2 and the d = 2 control's orbit id ($(join(orb, ", ")))", msg(e), "all named",
         pf(e isa ArgumentError && all(k -> occursin(k, e.msg), ["vectors", "3", "control", "d = 2"]) && any(i -> occursin(Regex("(?<![0-9])$i(?![0-9])"), e.msg), orb)))
    e, clean = f7_plan("v-f7-d2d4-2", f7_ctlblock(2), f7_panel(:d2d4))
    emit("D130c", "controls d = 2 and 4, vectors = 2: accepted", msg(e), "accepted", pf(e === nothing && clean))
    # cell arms are unchanged (R34 item 2): the d of the selected cells decides, the controls of the panel do not
    e, _ = f7_plan("v-f7-cell-5", f7_cellblock(5), f7_panel(:d6))
    emit("D130c", "cell arm (cells = y3a, d = 4) on a panel whose controls have d = 6, vectors = 5: still refused naming vectors, 5, d = 4", msg(e), "refused",
         pf(e isa ArgumentError && all(k -> occursin(k, e.msg), ["vectors", "5", "d = 4"])))
    e, clean = f7_plan("v-f7-cell-4", f7_cellblock(4), f7_panel(:d2d4))
    emit("D130c", "cell arm (cells = y3a, d = 4) on a panel with a d = 2 control, vectors = 4: accepted", msg(e), "accepted", pf(e === nothing && clean))
    e, clean = f7_plan("v-f7-cell-d", f7_cellblock("d"), f7_panel(:d2d4))
    emit("D130c", "cell arm, vectors = \"d\": accepted", msg(e), "accepted", pf(e === nothing && clean))
end

# ---------------------------------------------------------------- R5-F3, D130d: the OFLI frame check of an md item runs at the campaign start, naming spec, member and orbit, before any chunk
function f7_ofli_orbits(which)
    n = 0
    return map(d125_panel_orbits()) do o
        (o["cell"] == "hh1" && (n += 1) == which) || return o
        return merge(o, Dict{String, Any}("start" => zeros(4), "start_dec" => fill("0", 4)))           # an equilibrium of the flow: the field is zero, every column is refused
    end
end
function f7_ofli_block()
    spec = d86_spec("tangent"; id = "of", members = ["OFLI"])
    return d125_run(Any[d125_arm("maps", "P", ["L5"], [100]; cells = ["y3a"], vectors = "d", frames = ["a"]),
                        d125_arm("flow", "P", nothing, [160]; inds = ["of"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"])]; specs = Any[spec])
end
function f7_ofli()
    for (which, nt) in ((2, 1), (2, 4), (3, 4))
        tag = "v-f7-ofli-$which-$nt"; fx = d125_fix(tag, f7_ofli_block(); orbits = f7_ofli_orbits(which)); plan = d125_plan(fx)
        bad = [it for it in plan.items if it.system == "henon_heiles" && all(==(0.0), d125_start(it))]
        first_ord = findfirst(c -> !occursin("kind=tangent", c.key), plan.chunks)
        emit("D130d", "$tag: plan accepted, an earlier chunk (ordinal $first_ord, the map arm) exists before the OFLI chunks; items on the equilibrium start", "$(length(plan.chunks)) chunks, $(length(bad)) bad item(s)", "earlier chunk, 1 bad orbit",
             pf(first_ord == 1 && any(c -> occursin("kind=tangent", c.key), plan.chunks) && length(Set(it.orbit for it in bad)) == 1))
        store = ex_store("v-f7-ofli-$which-$nt"); err = try; ex_campaign(fx; store = store, threads = nt); nothing; catch e; e; end
        nfiles = isdir(store) ? length(ex_chunk_files(store)) : 0
        m = err isa ArgumentError ? err.msg : ""; orb = isempty(bad) ? "?" : string(bad[1].orbit)
        emit("D130d", "$tag ($nt thread(s)): run_campaign throws an ArgumentError itself (not wrapped)", err === nothing ? "no error" : string(typeof(err)), "ArgumentError", pf(err isa ArgumentError))
        emit("D130d", "$tag: message names spec id `of`, member OFLI and orbit $orb", first(m, 220), "all three named",
             pf(occursin("`of`", m) && occursin("OFLI", m) && occursin(Regex("orbit $orb(?![0-9])"), m)))
        emit("D130d", "$tag: chunk files in the store after the refusal", nfiles, "0", pf(nfiles == 0))
    end
    # a valid OFLI item still runs, and the whole campaign (map arm included) completes
    run = d125_campaign("v-f7-ofli-ok", f7_ofli_block(); threads = 4)
    nof = count(it -> it.method == "of", run.plan.items)
    emit("D130d", "valid OFLI items ($nof) on the default panel: campaign status, chunk files", "$(run.res.status), $(length(ex_chunk_files(run.store))) files", "complete, = $(length(run.plan.chunks)) chunks",
         pf(run.res.status == "complete" && nof >= 1 && length(ex_chunk_files(run.store)) == length(run.plan.chunks)))
end
