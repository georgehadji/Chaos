# Common printing, orbits and the shared campaign of experiments-d125.jl (D125 verification).
fmt(x::AbstractFloat) = @sprintf("%.4g", x)
fmt(x) = string(x)
const COUNTS = Dict("PASS" => 0, "FAIL" => 0, "INFO" => 0)
say(s) = (println(s); println(LOG, s); flush(stdout); flush(LOG))
function emit(ac, quantity, value, bound, verdict)
    v = startswith(verdict, "FAIL") ? "FAIL" : startswith(verdict, "PASS") ? "PASS" : "INFO"
    COUNTS[v] += 1
    say(string(ac, " | ", quantity, " | ", fmt(value), " | ", bound, " | ", verdict))
end
pf(ok::Bool) = ok ? "PASS" : "FAIL"
info(ac, msg) = (COUNTS["INFO"] += 1; say("$ac | INFO | $msg"))
function section(f, name)
    wants(name) || return
    t0 = time()
    try
        f()
    catch e
        emit(name, "ERROR", sprint(showerror, e, catch_backtrace())[1:min(end, 1200)], "-", "FAIL")
    end
    say(@sprintf("# section %s took %.1f s", name, time() - t0))
end

# panel orbits of the hand panel (helpers) with starts from a verify-only stream (seeds EX_SEED + 68000 + off, disjoint from the package seeds 63000..64299 and 65000, 67000)
function v_orbits(spec; off = 0, window = nothing)
    orbs = d125_panel_orbits(spec; controls = false)
    rng = StableRNG(EX_SEED + 68000 + off)
    for o in orbs
        st = if o["cell"] == "hh1"
            z = nothing
            while z === nothing
                z, s = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, -0.3 + 0.7 * rand(rng), -0.25 + 0.5 * rand(rng)); s === :ok || (z = nothing)
            end
            Float64.(collect(z))
        elseif window === nothing
            [2pi * rand(rng) for _ in 1:4]
        else
            [mod(window * (2rand(rng) - 1), 2pi) for _ in 1:4]
        end
        o["start"] = st; o["start_dec"] = string.(st)
    end
    return orbs
end

# the three chaotic start (q2, p2) of the package test D125o (found offline there), so that clv and cqr items have positive pilot gaps
const CHAOS_QP = ((0.35517382522548074, 0.21293617270365517), (-0.08063862014658105, 0.059252711687884374), (0.052220963251635166, -0.15125225979469725))
function chaos_orbits()
    nh = 0
    return map(d125_panel_orbits()) do o
        o["cell"] == "hh1" || return o
        z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 12, CHAOS_QP[nh += 1]...)
        merge(o, Dict{String, Any}("start" => Float64.(collect(z)), "start_dec" => string.(Float64.(collect(z)))))
    end
end

# one campaign with every new item kind: spectra, cqr (orders 2 and 4), clv (summary and series), indicators; used by EST, STORE and HASH
function all_run()
    cq2, cq4 = d125_cqr(id = "cq2", order = 2, vectors = 4), d125_cqr(id = "cq4", order = 4, vectors = 2)
    cls = d125_clv(id = "cls", store_angles = "summary", pilot_handoffs = 1000)
    clr = d125_clv(id = "clr", store_angles = "series", pilot_handoffs = 1000)
    tg = d86_spec("tangent"; id = "tg", members = ["FLI", "MEGNO", "SALI"]); ga = d86_spec("tangent"; id = "ga", members = ["GALI"], gali_k = 4)
    of = d86_spec("tangent"; id = "of", members = ["FLI", "OFLI", "SALI"])
    arms = Any[d125_arm("maps", "P", ["L1", "L3", "L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"]),
               d125_arm("flow", "P", ["L5"], [160]; cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"]),
               d125_arm("ctl", "controls", ["L1", "L3", "L5"], [100]; vectors = "d", frames = ["a"]),
               d125_arm("cqr", "P", ["L5"], [2000]; ests = ["cq2", "cq4"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"]),
               d125_arm("clv", "P", nothing, [100]; ests = ["cls", "clr"], cells = ["hh1"], vectors = "d", frames = ["a"], integrators = ["lf"]),
               d125_arm("ind-maps", "P", nothing, [100]; inds = ["tg", "ga"], cells = ["y3a", "ch2"], frames = ["a"]),
               d125_arm("ind-flow", "P", nothing, [160]; inds = ["tg", "ga", "of"], cells = ["hh1"], frames = ["a"], integrators = ["lf"])]
    return d125_run(arms; estimators = Any[cq2, cq4, cls, clr], specs = Any[tg, ga, of])
end
const ALLRUN = Ref{Any}(nothing)
get_all() = (ALLRUN[] === nothing && (ALLRUN[] = d125_campaign("v-all", all_run(); orbits = chaos_orbits(), threads = 8)); ALLRUN[])
