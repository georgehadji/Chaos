# Amendment D136 (study p3-higher-dimensions-2), stage 02: helpers. The store is written by the real runner (lesson of D97: a fixture written by the test side hides reading errors):
# the preregistration text of the study with a small run block (four cells, short horizons), a test panel drawn here (seed below, no orbit of the study panel), one campaign per tag.
# The helpers of the Experiments suite are loaded into a private module, as in an_p3t_shape.jl. Nothing here calls Chaoslab.Analysis.

module HDFix
using Test, Chaoslab, StaticArrays, LinearAlgebra, StableRNGs, TOML, SHA
const XT = joinpath(@__DIR__, "..", "experiments")
include(joinpath(XT, "ex_helpers.jl"))
include(joinpath(XT, "ex_run_helpers.jl"))
include(joinpath(XT, "ex_d86_helpers.jl"))
include(joinpath(XT, "ex_d94_helpers.jl"))
include(joinpath(XT, "ex_d125_helpers.jl"))

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const PREREG = joinpath(ROOT, "workspaces", "study", "stages", "01-design", "output", "p3-higher-dimensions-2-preregistration.md")
const TABLE = joinpath(ROOT, "workspaces", "study", "stages", "04-analyze", "references", "p3-higher-dimensions-2-analysis-parameters.toml")
const SEED = 20261012 + 91000                                       # test starts only; the study panel uses the streams of 20261012
const CELLS = ["y3-b", "y4-n2-w", "y4-n3-w", "f3-e8"]
const PARAM = Dict("y3-b" => "2.0;0.5;0.1", "y4-n2-w" => "2;0.5;0.1;open", "y4-n3-w" => "3;0.5;0.1;open", "f3-e8" => "1/8")
const KIND = Dict("y3-b" => "froeschle", "y4-n2-w" => "chain", "y4-n3-w" => "chain", "f3-e8" => "henon_heiles")
const DIM = Dict("y3-b" => 4, "y4-n2-w" => 4, "y4-n3-w" => 6, "f3-e8" => 4)
const LAMBDA = Dict("y3-b" => "1.42", "y4-n2-w" => "0.32", "y4-n3-w" => "0.43", "f3-e8" => "0.21")      # chosen so that both W and S have orbits
const PER_CLASS = ("R" => 3, "C" => 4)                              # orbits per cell and design class
# horizons of the fixture and the keys of the parameter table that follow from them
const HORIZON = Dict(1048576 => 32768, 204800 => 25600, 500000 => 15625, 1000000 => 31250, 2000000 => 62500, 100000 => 2000)
const SCALED = Dict{String, Any}("N_1" => 32768, "t_scr" => 10000, "n_h2" => 1000, "N_c" => 25600, "budgets" => [200 * 2^k for k in 0:7], "T_f_integrator" => 1562.5,
                                 "min_set" => 2, "bootstrap_resamples" => 400)

function start(cell, cls, rng)
    if cell == "f3-e8"
        while true
            q2, p2 = cls == "R" ? (0.25 + 0.1 * rand(rng), 0.05 * rand(rng)) : rand(rng, [(-0.2, 0.0), (0.3, 0.3), (0.4, 0.3)]) .+ 1e-3 .* (rand(rng), rand(rng))
            z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), 1 / 8, q2, p2)
            st === :ok && return Float64.(collect(z))
        end
    end
    n = DIM[cell] ÷ 2
    cell == "y3-b" && cls == "R" && return mod2pi.(0.6 .* (rand(rng, 4) .- 0.5))
    return cls == "R" ? [fill(Float64(pi), n) .+ 0.2 .* rand(rng, n); 0.1 .* rand(rng, n)] : [2pi * rand(rng) for _ in 1:(2n)]
end

function orbits()
    rng, out = StableRNG(SEED), Dict{String, Any}[]
    push_orbit(o) = push!(out, merge(Dict{String, Any}("id" => length(out) + 1, "run_seed" => string(EX_RUN_SEED), "in_D" => false,
                                                       "orbit_seed" => string(EX.orbit_seed(EX_RUN_SEED, length(out) + 1))), o))
    for cell in CELLS, (cls, m) in PER_CLASS, j in 1:m
        x = start(cell, cls, rng)
        push_orbit(Dict{String, Any}("cell" => cell, "class" => cls, "system" => KIND[cell], "param" => PARAM[cell], "start" => x, "start_dec" => string.(BigFloat.(x)),
                                     "control" => false, "control_kind" => "none", "point_id" => length(out) + 1, "draw_index" => j))
    end
    for (kind, sys, param, d, ex) in (("y5", "linear", "3;2", 4, d125_exact_y5(["3", "2"])), ("chain_origin", "chain", "3;3.0;0;open", 6, d125_exact_chain_origin(3, "3.0")))
        push_orbit(Dict{String, Any}("cell" => "controls", "class" => "control", "system" => sys, "param" => param, "start" => zeros(d), "start_dec" => fill("0", d),
                                     "control" => true, "control_kind" => kind, "dimension" => d, "exact_exponents" => ex))
    end
    return out
end

const BLOCKS = r"(?ms)^```toml\n(.*?)^```"
accepted() = only(run_block()["panel_prereg_sha256_accepted"])
text() = replace(read(PREREG, String), "\r\n" => "\n")
run_block() = TOML.parse(collect(eachmatch(BLOCKS, text()))[2].captures[1])["run"]

# the run block of the study: cells cut to CELLS, arms without a cell dropped, horizons mapped by HORIZON, short CLV windows
function small_block()
    r = run_block()
    arms = Any[]
    for a in r["arm"]
        if haskey(a, "cells")
            a["cells"] = [c for c in a["cells"] if c in CELLS]
            isempty(a["cells"]) && continue
        end
        a["horizons"] = [get(HORIZON, n, n) for n in a["horizons"]]
        push!(arms, a)
    end
    r["arm"] = arms
    used = Set(e for a in arms for e in get(a, "estimators", String[]))
    r["estimator"] = [e for e in r["estimator"] if e["id"] in used]
    for e in r["estimator"]
        e["kind"] == "clv" && merge!(e, Dict("window" => 2000, "pilot_handoffs" => 500, "transient_cap" => 500))
    end
    merge!(r["pilot"], Dict("horizon" => 1000, "clv_window" => 500))
    r["health"]["stop_failed_fraction"] = 0.9
    r["health"]["control_bound"] *= 1048576 / HORIZON[1048576]      # the error of a control falls as 1 / N
    return r
end

# the preregistration of the study with another run block, hashed by its own header rule (the whole cell becomes SELF)
function write_prereg(path, block)
    t = text()
    m = collect(eachmatch(BLOCKS, t))[2]
    body = sprint(io -> TOML.print(io, Dict("run" => block)))
    t = replace(t, m.match => "```toml\n" * body * "```"; count = 1)
    row = r"(?m)^\| SHA-256 of this file \|.*$"
    t = replace(t, row => "| SHA-256 of this file | SELF |")
    write(path, replace(t, "| SHA-256 of this file | SELF |" => "| SHA-256 of this file | $(bytes2hex(sha256(t))) |"))
    return path
end

function write_panel(path, orbs)
    cells = Dict{String, Any}(c => Dict{String, Any}("Lambda_q" => LAMBDA[c], "d" => DIM[c], "kind" => KIND[c], "param" => PARAM[c]) for c in CELLS)
    man = Dict{String, Any}("format_version" => 1, "scheme" => "systems", "cell_order" => CELLS, "cell" => cells, "controls" => [o["id"] for o in orbs if o["control"]],
                            "prereg" => Dict{String, Any}("header_sha256" => accepted(), "computed_sha256" => accepted()))
    open(io -> TOML.print(io, Dict{String, Any}("manifest" => man, "orbit" => orbs)), path, "w")
    return path
end

# the parameter table of the study with the keys of `over` replaced (machine = true: the scaled values stand in no sentence)
function write_table(path, over = SCALED)
    d = TOML.parsefile(TABLE)
    for (k, v) in over
        d[k] = Dict{String, Any}("value" => v, "section" => d[k]["section"], "machine" => true)
    end
    open(io -> TOML.print(io, d), path, "w")
    return path
end

const RUNS = Dict{String, Any}()
"One campaign of the runner per tag; `hooks` injects faults. The manifest is marked clean, because the repository under test is dirty."
function campaign(tag = "main"; hooks = EX.RunHooks())
    return get!(RUNS, tag) do
        orbs = orbits()
        panel = write_panel(ex_path("hd-$tag-panel.toml"), orbs)
        prereg = write_prereg(ex_path("hd-$tag-prereg.md"), small_block())
        store = ex_store("hd-$tag")
        fx = (; prereg, panel)
        res = ex_campaign(fx; store = store, hooks = hooks)
        man = store * "-manifest.json"
        edit_json(man) do m
            m["git"]["clean"] = true
            foreach(s -> (s["clean"] = true), m["sessions"])
        end
        params = write_table(ex_path("hd-$tag-params.toml"))
        (; prereg, panel, store, manifest = man, params, orbits = orbs, status = res.status)
    end
end
function edit_json(f, path)
    m = Chaoslab.Experiments.read_json(path)
    f(m)
    Chaoslab.Experiments._write_json(path, m)
    return path
end
"The input paths of a copy of a campaign that a test may damage."
function copy_of(c, name)
    dir = joinpath(EX_DIR, "hd-copy-" * name)
    rm(dir; recursive = true, force = true); mkpath(dir)
    f(p) = cp(p, joinpath(dir, basename(p)))
    return (prereg = f(c.prereg), panel = f(c.panel), store = f(c.store), manifest = f(c.manifest), params = f(c.params), orbits = c.orbits, status = c.status, dir = dir)
end
# hooks of a campaign in which the chunks (arm, cell:class, text of the chunk key) fail in both attempts; the ordinals come from a finished campaign with the same plan
function failing(c, which)
    m = Chaoslab.Experiments.read_json(c.manifest)
    ords = [only(e["ordinal"] for e in m["chunks"] if arm in e["arms"] && e["cell"] == cell && occursin(frag, e["key"])) for (arm, cell, frag) in which]
    bad(info, orbits) = info.ordinal in ords && (orbits[1].state[1, 1] = NaN)
    return EX.RunHooks(mutate = bad)
end
end # module

# the values of the parameter table of the study as a NamedTuple, for the unit tests of the rules
hd_p(; over...) = merge(NamedTuple(Symbol(k) => v["value"] for (k, v) in TOML.parsefile(HDFix.TABLE)), values(over))
# analyze on the files of a campaign
hd_run(c, out; kw...) = AN.analyze(; prereg = c.prereg, manifest = c.manifest, panel = c.panel, params = c.params, store = c.store, out = out, kw...)
# every lyap table and cqr series of a store, read with HDF5 alone: (name, frame, integrator, horizon, orbit) => (t, lam)
function hd_raw(c)
    out = Dict{Any, Any}()
    for f in readdir(c.store; join = true)
        endswith(f, ".h5") || continue
        AX.HDF5.h5open(f, "r") do h
            a = AX.HDF5.attributes(h); g(k) = haskey(a, k) ? read(a[k]) : ""
            g("status") == "ok" || return
            for id in keys(h["orbits"])
                o, me = h["orbits"][id], g("method")
                lam = haskey(o, "lyap") ? read(o["lyap"][me]) : haskey(o, "estimators") && haskey(o["estimators"][me], "series") ? read(o["estimators"][me]["series"])[:, 1:(end - 1)] : nothing
                lam === nothing || (out[(me, g("frame"), g("integrator"), g("horizon"), parse(Int, id))] = (t = read(o["t"]), lam = lam))
            end
        end
    end
    return out
end
hd_tree(c) = Dict(f => an_sha256(read(f)) for f in vcat([c.prereg, c.manifest, c.panel, c.params], readdir(c.store; join = true)))
