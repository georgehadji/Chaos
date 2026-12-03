# Stage 04, D125w (V): the independent reimplementation O29 on a reduced real panel built from the cells of the draft preregistration
# workspaces/study/stages/01-design/output/p3-higher-dimensions-preregistration.md ("Systems and cells", "Orbit classes"); the draft has no machine-readable block,
# so the panel block below is its proposed form: every value from the draft prose, scaled where stated, and every assumption listed (printed as INFO lines).
# Run from the repo root:  julia --project=verify -t 20 verify/experiments-d125-panel.jl      Output: EXV_V scratch folder (panel, sidecar, block, oracle logs).
using Test, Chaoslab, StaticArrays, StableRNGs, TOML, SHA, Printf
const XP = Chaoslab.Experiments
const TDIR = joinpath(dirname(@__DIR__), "test", "experiments")
const V = get(ENV, "EXV_V", raw"C:\Users\tesse\AppData\Local\Temp\claude\e067a475d5e91db2\5df15ee1-47df-4875-85bd-1bd4d7c665a6\scratchpad\d125-verify")
for f in ("ex_helpers.jl", "ex_run_helpers.jl", "ex_d86_helpers.jl", "ex_d94_helpers.jl", "ex_d125_helpers.jl")
    include(joinpath(TDIR, f))
end
say(s) = (println(s); flush(stdout))
const NSTART = parse(Int, get(ENV, "EXV_NSTART", "1024")); const SCR = parse(Int, get(ENV, "EXV_SCR", "2000")); const NCLS = parse(Int, get(ENV, "EXV_NCLS", "8"))
cellc(id, kind; kw...) = merge(Dict{String, Any}("id" => id, "kind" => kind, "n_start" => NSTART, "scr_steps" => SCR, "scr_tau" => 1, "scr_back" => 10,
    "quota" => Dict("R" => NCLS, "T" => NCLS, "C" => NCLS), "d_fraction" => Dict("R" => "1/10", "T" => "1/10", "C" => "1/10"), "d_min" => 2), Dict{String, Any}(string(k) => v for (k, v) in kw))
kl = Dict{String, Any}("method" => "KahanLi", "scheme" => "8", "step" => "1/20")
cells = Any[cellc("y3-a", "froeschle"; nu = "0.5", kappa = "0.1", mu = "0.001"), cellc("y3-b", "froeschle"; nu = "2.0", kappa = "0.5", mu = "0.1")]
for n in 2:5, (t, K, e) in (("w", "0.5", "0.1"), ("s", "3.0", "0.2"))
    push!(cells, cellc("y4-n$n-$t", "chain"; N = n, K = K, eps = e, boundary = "open"))
end
push!(cells, cellc("f3-e8", "henon_heiles"; energy = "1/8", q2_lo = "-0.5", q2_hi = "0.5", p2_lo = "-0.5", p2_hi = "0.5", integrator = kl),
             cellc("f3-e12", "henon_heiles"; energy = "1/12", q2_lo = "-0.45", q2_hi = "0.45", p2_lo = "-0.45", p2_hi = "0.45", integrator = kl))
block = Dict{String, Any}("scheme" => "systems", "seed" => 20261012, "classes" => Dict("regular" => "R", "weak" => "T", "strong" => "C"),
    "rules" => Dict{String, Any}("ratio_regular_max" => 3.0, "ratio_chaotic_min" => 5.0, "ratio_weak_min" => 50.0, "floor_abs" => 1e-4, "floor_log" => 3.0, "weak_fraction" => 0.25, "weak_quantile" => "9/10"),
    "cell" => cells, "control" => Any[Dict{String, Any}("id" => "c_y5_d4", "kind" => "y5", "dimension" => 4, "mu" => ["3", "5/2"]),
                                       Dict{String, Any}("id" => "c_y5_d10", "kind" => "y5", "dimension" => 10, "mu" => ["2", "3/2", "4", "5/2", "3"]),
                                       Dict{String, Any}("id" => "c_chain_n3", "kind" => "chain_origin", "N" => 3, "K" => "1.5", "boundary" => "open", "eps" => "0")])
for l in ("seed 20261012, 12 cells of the draft (Y3-a, Y3-b, Y4-N2..5 weak K = 0.5 eps = 0.1 and strong K = 3.0 eps = 0.2 open chains, F3 at E = 1/8 and 1/12; ids in lower case)",
          "rules from the draft: ratio_regular_max 3, ratio_chaotic_min 5, ratio_weak_min 50, floor 1e-4 and 3 ln t / t, weak_fraction 0.25, weak_quantile 9/10; class ids R, T, C",
          "scaled: n_start $NSTART (draft 4096, 16384 for F3-E12), scr_steps $SCR with scr_back 10 and scr_tau 1 (draft 1e5), quota $NCLS per class (draft 40), d_fraction 1/10 and d_min 2 (draft: 10 percent, at least 2)",
          "assumed (not in the draft): flow windows q2, p2 in [-0.5, 0.5] at E = 1/8 and [-0.45, 0.45] at E = 1/12; screening integrator KahanLi 8 step 1/20; controls y5 d = 4 (mu 3, 5/2), y5 d = 10 (mu 2, 3/2, 4, 5/2, 3), chain origin N = 3 K = 1.5")
    say("D125w | INFO | $l")
end
mkpath(V)
pre = joinpath(V, "d125w-prereg.md"); isfile(pre) && rm(pre); ex_write_prereg(pre, block)
open(joinpath(V, "d125w-block.toml"), "w") do io; TOML.print(io, block); end
out = joinpath(V, "d125w-panel.toml"); foreach(f -> rm(f; force = true), (out, out * ".pools.toml", out * ".provenance.toml"))
t = @elapsed XP.build_panel(pre; out = out, ntasks = parse(Int, get(ENV, "EXV_NTASKS", string(Threads.nthreads()))))
P = TOML.parsefile(out)
say(@sprintf("D125w | build of the reduced panel completed | %.1f s on %d threads | 12 cells, %d orbits (%d drawn, %d controls) | PASS", t, Threads.nthreads(), length(P["orbit"]), P["manifest"]["totals"]["drawn"], P["manifest"]["totals"]["controls"]))
for cid in P["manifest"]["cell_order"]
    m = P["manifest"]["cell"][cid]; cl = m["class"]
    say("D125w | INFO | $cid: regular $(m["regular"]) chaotic $(m["chaotic"]) weak $(m["weak"]) strong $(m["strong"]) ambiguous $(m["ambiguous"]) no_ratio $(m["no_ratio"]) failed $(m["failed"]) Lambda_q $(get(m, "Lambda_q", "-")); " *
        join(["$c: pool $(v["pool"]) drawn $(v["drawn"])/$(v["size"]) $(v["status"]) in_D $(v["in_D"])" for (c, v) in sort(collect(cl); by = first)], "; ") * (haskey(m, "pairs_consumed") ? "; pairs $(m["pairs_consumed"]) rejected $(m["pairs_rejected"])" : ""))
end
# generator data for the oracle: 4 seeds x (250 words + 250 floats) from the installed StableRNGs
open(joinpath(V, "generator.txt"), "w") do io
    println(io, "# StableRNGs $(pkgversion(StableRNGs)), julia $VERSION; line: <seed> <kind> <index> <value>")
    for s in (0, 1, 20261012, UInt64(2)^63 + 5)
        r = StableRNG(s); for (i, w) in enumerate([rand(r, UInt64) for _ in 1:250]); println(io, s, " u64 ", i, " ", w); end
        r = StableRNG(s); for (i, f) in enumerate([rand(r) for _ in 1:250]); println(io, s, " f64 ", i, " ", @sprintf("%.17g", f)); end
    end
end
# fixtures A and B as further inputs of the oracle
for (tag, fx) in (("A", D125_FA), ("B", D125_FB))
    r = d125_build(tag, fx); cp(r.path, joinpath(V, "fix$tag-panel.toml"); force = true); cp(r.path * ".pools.toml", joinpath(V, "fix$tag-panel.toml.pools.toml"); force = true)
    open(joinpath(V, "fix$tag-block.toml"), "w") do io; TOML.print(io, r.block); end
end
if get(ENV, "EXV_REBUILD", "") == "1"                        # another thread count and chunk: byte-identical panel and sidecar (I42, process level)
    out2 = joinpath(V, "d125w-panel-b.toml"); t2 = @elapsed XP.build_panel(pre; out = out2, ntasks = 4, chunk = 256)
    same = read(out) == read(out2) && read(out * ".pools.toml") == read(out2 * ".pools.toml")
    say(@sprintf("D125w | rebuild with ntasks 4 and chunk 256 (%.1f s): panel and pool sidecar byte-identical | %s | true | %s", t2, same, same ? "PASS" : "FAIL"))
end
