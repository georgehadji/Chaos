# Stage 04 evidence of Amendment D133 (criterion D133d and the "Evidence" list of the spec).
# Reads the frozen preregistration, the accepted panel, the manifest and the stored chunks of the stopped run of p3-higher-dimensions; writes nothing but its output.
# Run from the repository root: julia --project=verify -t 16 verify/experiments-d133.jl [log file]
using Chaoslab, StaticArrays, LinearAlgebra, Printf, HDF5, DoubleFloats, Random
const EX = Chaoslab.Experiments; const LY = Chaoslab.Lyapunov; const SY = Chaoslab.Systems
const ROOT = pkgdir(Chaoslab)
const PRE = joinpath(ROOT, "workspaces/study/stages/01-design/output/p3-higher-dimensions-preregistration.md")
const PAN = joinpath(ROOT, "workspaces/study/stages/02-panel/output/p3-higher-dimensions-panel.toml")
const MAN = joinpath(ROOT, "workspaces/study/stages/03-run/output/p3-higher-dimensions-manifest.json")
const STORE = joinpath(ROOT, "data/p3-higher-dimensions")
const NAMED = (724, 848, 931, 1045)
const NFAIL = Ref(0)
const OUT = isempty(ARGS) ? stdout : open(ARGS[1], "w")
say(a...) = (println(OUT, a...); flush(OUT))
check(ok, text) = (ok || (NFAIL[] += 1); say(ok ? "PASS " : "FAIL ", text))

# thresholds written out again from the spec, no library threshold code
thr_det(d, M, e) = d == 2 ? 4e * (1 + M) : 4e * (d ÷ 2)^2 * (1 + M)^2
thr_orth(m, k, G, e) = 8e * k * (m == "L3" ? (k >= 3 ? G^2 : G) : 1.0)

plan = EX.plan_run(PRE, PAN)
failed = [c for c in EX.read_json(MAN)["chunks"] if c["status"] == "failed"]
say("plan items ", length(plan.items), "; failed chunks of the stopped run ", length(failed))

say("\nD133f, counting of starts (review finding M1): 36 starts of one cell, 10 run variants each, records made by hand")
let rec(id, v, fail) = EX.OrbitRecord(id, Dict{String, Any}(), Int64[1], zeros(1, 4), nothing, Dict{String, Matrix{Float64}}(), Dict("det" => [v]), Dict("det" => 1.0),
                                      Dict("det" => 0), Dict{String, Vector{Float64}}(), fail)
    gr(j, f) = (its = [(method = "L5", precision = "Float64", cell = "pilot:c1", orbit = i) for i in 1:36], recs = [f(i, j) for i in 1:36])
    rows, w = EX._pilot_cells(plan, [gr(j, (i, j) -> rec(i, j == 3 && i <= 18 ? 2.0 : 0.5, "")) for j in 1:10])
    check(length(rows) == 1 && rows[1]["starts"] == 36 && rows[1]["exceeded"] == 18 && length(w) == 1, "18 starts exceeded in one variant only: $(rows[1]["exceeded"]) of $(rows[1]["starts"]), $(length(w)) warning")
    rows, w = EX._pilot_cells(plan, [gr(1, (i, j) -> rec(i, 0.5, i <= 2 ? "numerical health error" : ""))])
    check(rows[1]["exceeded"] == 2 && length(w) == 1, "2 of 36 starts with a health error only: $(rows[1]["exceeded"]), $(length(w)) warning (0.056 above 0.05)")
    gq = (its = [(method = "L5", precision = "Float64", cell = "pilot:c1", orbit = i) for i in 1:40], recs = [rec(i, i <= 2 ? 2.0 : 0.5, "") for i in 1:40])
    rows, w = EX._pilot_cells(plan, [gq])
    check(rows[1]["share"] == 0.05 && isempty(w), "2 of 40 starts, share equal to fail_fraction: $(length(w)) warnings (strict)")
end
say("\nD133d, the 12 failed chunks of the stopped run, same items, new code")

"Items of one failed chunk: the plan items whose chunk key is the stored one."
chunk_items(c) = [it for it in plan.items if EX._chunk_key(it) == c["key"]]
worst = Dict{Tuple{String, String}, Float64}()       # (method, diagnostic) => largest value / threshold
norb = 0; bad = String[]; dif = String[]; compared = 0; blank = 0
named = Dict{Tuple{Int, String}, Any}()
t0 = time()
for c in failed
    its = chunk_items(c)
    length(its) == c["orbits"] || check(false, "chunk $(c["ordinal"]): $(length(its)) items for $(c["orbits"]) orbits")
    ctx = EX.make_ctx(plan, its)
    recs = EX.compute_records(ctx, its, Threads.nthreads())
    raw = h5open(joinpath(STORE, "chunk-" * lpad(c["ordinal"], 5, '0') * ".h5"), "r")
    for (it, r) in zip(its, recs)
        global norb += 1
        isempty(r.failure) || push!(bad, "$(it.method) $(it.orbit): $(r.failure)")
        for (nm, v) in r.diagnostics
            q = v[end] / r.thresholds[nm]
            worst[(it.method, nm)] = max(get(worst, (it.method, nm), 0.0), q)
            q <= 1 || push!(bad, "$(it.method) $(it.orbit) $nm: $(v[end]) over $(r.thresholds[nm])")
        end
        it.orbit in NAMED && (named[(it.orbit, it.method)] = (it, r))
        g = raw["orbits/$(it.orbit)"]                  # old run, same arithmetic: every stored finite value of det must come back bit for bit
        old = read(g["diagnostics/det"]); new = r.diagnostics["det"]
        for i in eachindex(old)
            if isnan(old[i]); global blank += 1
            else
                global compared += 1
                old[i] === new[i] || push!(dif, "$(it.method) $(it.orbit) det[$i]")
            end
        end
    end
    close(raw)
    say(@sprintf("  chunk %d (%s, %d orbits) done at %.0f s", c["ordinal"], c["cell"], length(its), time() - t0))
end
say(@sprintf("%d orbit runs of 2^20 steps in %.0f s", norb, time() - t0))
check(isempty(bad), "every item of the 12 failed chunks: no health error, no exceeded diagnostic ($(length(bad)) offending)")
foreach(b -> say("  ", b), first(bad, 20))
check(isempty(dif) && compared > 0, "det series equal the stored ones bit for bit: $compared values compared, $blank blank in the old run (after a health error), $(length(dif)) different")
for k in sort!(collect(keys(worst))); say(@sprintf("  largest value / threshold  %-3s %-5s %.4f", k..., worst[k])); end

say("\nD133d, the four named orbits")
for id in NAMED, m in ("L1", "L3")
    if !haskey(named, (id, m))
        # not in a failed chunk of this method: take it from the plan
        its = [it for it in plan.items if it.orbit == id && it.method == m && it.precision == "Float64" && it.horizon == 2^20 && it.tau == 1]
        isempty(its) && (check(false, "orbit $id $m: no item in the plan"); continue)
        named[(id, m)] = (first(its), EX.compute_records(EX.make_ctx(plan, its[1:1]), its[1:1], 1)[1])
    end
    it, r = named[(id, m)]
    ok = isempty(r.failure) && !EX.exceeded(r) && r.t[end] == 2^20
    check(ok, "orbit $id $m $(it.cell) k=$(it.vectors) steps=$(r.t[end]): " *
              join([@sprintf("%s %.3e / %.3e", nm, r.diagnostics[nm][end], r.thresholds[nm]) for nm in sort!(collect(keys(r.diagnostics)))], ", "))
end

say("\nIndependent replay (thresholds of this file, largest matrix entry and window growth of this file)")
function replay(::Type{T}, it, ::Val{d}) where {T, d}
    o = only(x for x in plan.panel.orbits if x["id"] == it.orbit); e = Float64(Chaoslab.Foundation.effective_eps(T))
    m = EX.systems_map(T, o["system"], o["param"], nothing; wrapped = true)
    z = EX._torus_of(m, SVector{d}(T.(Float64.(o["start"]))))
    Q = EX.seeded_frame(T, parse(Int, it.run_seed), it.orbit, "a", Val(d), Val(d))
    M = 0.0; det_w = 0.0; W_w = nothing; loss = 0.0; q = 0.0; old = 0.0; Gm = 0.0
    for n in 1:2^20
        J = SY.tangent(m, z); A = SMatrix{d, d, T}(J); M = max(M, Float64(maximum(abs, A)))
        r = Float64(SY.det_residual(A)); r > det_w && (det_w = r; W_w = A)
        f = LY.orthonormalize(LY.CGS(), J * Q)      # the structured product of the runner: the CGS loss is rounding, a dense product gives another one
        z = SY.forward(m, z); Q = f[1]
        l = Float64(maximum(abs, Q' * Q - I)); s = Float64.(diag(f[2])); G = Float64(LY.window_Gw(f[2]))
        loss = max(loss, l); Gm = max(Gm, G); q = max(q, l / thr_orth("L3", d, G, e)); old = max(old, l / (8e * d * G))
    end
    ex = Float64(abs(det(big.(Matrix(W_w))) - 1))
    return (; M, det = det_w, exact = ex, loss, Gm, q, old, qdet = det_w / thr_det(d, M, e), olddet = det_w / (4e * (1 + M)))
end
for id in NAMED
    it = named[(id, "L3")][1]; p = replay(Float64, it, Val(it.vectors)); r = named[(id, "L3")][2]
    say(@sprintf("  orbit %d d=%d: max|M| %.3f; det %.3e (exact determinant of that matrix off by %.1e), over new threshold %.4f, over old %.3f; CGS loss %.3e, max G_w %.1f, per handoff over new threshold %.4f, over old %.3f",
                 id, it.vectors, p.M, p.det, p.exact, p.qdet, p.olddet, p.loss, p.Gm, p.q, p.old))
    check(p.qdet <= 1 && p.q <= 1, "orbit $id: replay within both thresholds at every handoff")
    # orth: |Q'Q - I| is itself rounded in units of eps, so the maxima agree to eps, not always bit for bit (orbit 724 differs by 3.5e-18)
    check(p.det == r.diagnostics["det"][end] && abs(p.loss - r.diagnostics["orth"][end]) <= eps(),
          @sprintf("orbit %d: replay gives the runner's det maximum bit for bit and its orth maximum to eps (%.17g, %.17g)", id, p.loss, r.diagnostics["orth"][end]))
    check(isapprox(r.thresholds["det"], thr_det(it.vectors, p.M, eps()); rtol = 1e-12), "orbit $id: recorded det threshold equals the spec formula")
end

say("\nSensitivity: a tangent of each named orbit with one entry changed by delta, over the new threshold (flagged when above 1)")
for id in NAMED
    o = only(x for x in plan.panel.orbits if x["id"] == id); d = length(o["start"])
    m = EX.systems_map(Float64, o["system"], o["param"], nothing; wrapped = true)
    A = Matrix(SY.tangent(m, EX._torus_of(m, SVector{d}(Float64.(o["start"])))))
    B = copy(A); B[1, 1] += 1e-6
    f(X) = Float64(SY.det_residual(SMatrix{d, d}(X))) / thr_det(d, maximum(abs, X), eps())
    check(f(A) <= 1 < f(B), @sprintf("orbit %d d=%d: unchanged %.3g, delta 1e-6 %.3g", id, d, f(A), f(B)))
end
say("\nfailures: ", NFAIL[])
OUT === stdout || close(OUT)
exit(NFAIL[] == 0 ? 0 : 1)
