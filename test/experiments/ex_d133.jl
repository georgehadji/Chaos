# Amendment D133 (health thresholds for state dimension above 2; the pilot report per cell): RED tests. Spec: `experiments-spec.md`, "Amendment D133".
# Expected values are the formulas of the spec or a library run (`propagate`) on the item's system, start and frame, never the runner. Criterion D133d is stage 04.

const D133_DET_TOL = 4.0     # numerics-defaults.toml, det_residual_tol
const D133_ORTH_TOL = 8.0    # numerics-defaults.toml, orthogonality_tol
d133_det(T, d, M) = T(D133_DET_TOL) * Chaoslab.effective_eps(T) * (d ÷ 2)^2 * (1 + T(M))^2

@testset "D133a determinant threshold: N^2 (1 + M)^2 above d = 2, the old rule at d = 2" begin
    for T in (Float64, Double64)
        for d in (4, 6, 10, 20), M in (1.0, 4.4, 12.0)
            A = fill(T(M), d, d)
            @test Chaoslab.det_threshold(D133_DET_TOL, T, A) == d133_det(T, d, M)
            th = EX.diagnostic_thresholds(d, T; G_max = 10.0, tau = 1, M_max = M, n = 200, h = 1.0, pair_const = D126_PAIR_CONST)
            @test th.det == Float64(d133_det(T, d, M))
        end
        for M in (1.0, 4.4, 12.0)
            @test Chaoslab.det_threshold(D133_DET_TOL, T, fill(T(M), 2, 2)) == T(D133_DET_TOL) * Chaoslab.effective_eps(T) * (1 + T(M))     # guard
        end
    end
end

@testset "D133b the wider determinant threshold still flags a changed entry" begin
    rng = StableRNG(EX_SEED + 133)
    for N in (2, 10)
        d = 2N
        sys = d125_system("chain", ["$N", "3.0", "0.2", "open"], Float64)
        M = Matrix{Float64}(Chaoslab.tangent(sys, Chaoslab.SVector{d}(2pi .* rand(rng, d))))
        S = Chaoslab.SMatrix{d, d, Float64}
        @test Chaoslab.eps_det(S(M)) <= Chaoslab.det_threshold(D133_DET_TOL, Float64, S(M))
        # the entry the determinant is most sensitive to: d det / d M_ij = (M^-1)_ji
        i, j = Tuple(argmax(abs.(permutedims(inv(M)))))
        M[i, j] += 1e-6
        @test Chaoslab.eps_det(S(M)) > Chaoslab.det_threshold(D133_DET_TOL, Float64, S(M))
    end
end

# ---------------------------------------------------------------- items 1 and 2 in the runner
# Chain N = 5, K = 3, eps = 0.2, tau = 3: the CGS loss is above the G_w rule and far below the G_w^2 rule (asserted on the library run below).
const D133_TAU = 3
const D133_N = 90
function d133_orbits()
    rng = StableRNG(EX_SEED + 134)
    return map(d125_panel_orbits([("ch2", "st", 3)]; controls = false)) do o
        x = [2pi * rand(rng) for _ in 1:10]
        merge(o, Dict{String, Any}("param" => "5;3.0;0.2;open", "start" => x, "start_dec" => string.(x)))
    end
end
function d133_run()
    spec = d86_spec("tangent"; id = "tg", members = ["FLI", "MEGNO", "SALI"])
    arms = Any[d125_arm("qr", "P", ["L3", "L4", "L5"], [D133_N]; cells = ["ch2"], vectors = "d", frames = ["a"], tau = [D133_TAU], coordinate_mode = ["wrapped"]),
               d125_arm("ind", "P", nothing, [D133_N]; inds = ["tg"], cells = ["ch2"], frames = ["a"])]
    run = d125_run(arms; integrators = Any[], specs = Any[spec])
    run["pilot"]["horizon"] = 60                                                      # a multiple of 10 tau
    return d125_campaign("d133", run; orbits = d133_orbits())
end
function d133_library(o, alg)
    sys = d125_system("chain", String.(split(o["param"], ";")), Float64; wrapped = true)
    x = Chaoslab.torus_state(sys, Chaoslab.SVector{10, Float64}(o["start"]))
    W = Chaoslab.initial_deviations(parse(Int, o["run_seed"]), o["id"], Val(10), Val(10), Float64)
    red = Chaoslab.QRSpectrum(alg; orthogonality_tol = Inf)
    return Chaoslab.propagate(sys, [x], D133_N; k = 10, tau = D133_TAU, seed = parse(Int, o["run_seed"]), reducers = (red,), W0 = [W]).finals[1][1]
end

@testset "D133c QRSpectrum gw_power: default 1, the runner uses 2 for CGS on the new kinds with k >= 3" begin
    e = eps(Float64)
    @test Chaoslab.QRSpectrum(Chaoslab.CGS()).gw_power == 1
    @test Chaoslab.QRSpectrum(Chaoslab.CGS(); gw_power = 2).gw_power == 2
    @test Chaoslab.orthogonality_threshold(Chaoslab.CGS(), D133_ORTH_TOL, Float64, 10, 100.0) ≈ 8 * e * 10 * 100.0 rtol = 1e-12       # guard: the default
    @test Chaoslab.orthogonality_threshold(Chaoslab.CGS(), D133_ORTH_TOL, Float64, 10, 100.0, 2) ≈ 8 * e * 10 * 100.0^2 rtol = 1e-12
    @test Chaoslab.orthogonality_threshold(Chaoslab.HouseholderQR(), D133_ORTH_TOL, Float64, 10, 100.0, 2) ≈ 8 * e * 10 rtol = 1e-12
    # which rule the runner takes, by dimension and method
    thr(d, alg) = EX.diagnostic_thresholds(d, Float64; G_max = 100.0, tau = 1, M_max = 4.0, n = 200, h = 1.0, pair_const = D126_PAIR_CONST, alg = alg).orth
    Gw = 100.0 + 1 / 100.0
    @test thr(10, Chaoslab.CGS()) ≈ 8 * e * 10 * Gw^2 rtol = 1e-12
    @test thr(2, Chaoslab.CGS()) ≈ 8 * e * 2 * Gw rtol = 1e-12           # guard: k = 2
    @test thr(10, Chaoslab.MGS()) ≈ 8 * e * 10 * Gw rtol = 1e-12         # guard: MGS
    @test thr(10, Chaoslab.HouseholderQR()) ≈ 8 * e * 10 rtol = 1e-12    # guard
    @test EX.diagnostic_thresholds(10, Float64; G_max = 100.0, tau = 1, M_max = 4.0, n = 200, h = 1.0, pair_const = D126_PAIR_CONST, alg = Chaoslab.CGS(), k = 4).orth ≈ 8 * e * 4 * Gw^2 rtol = 1e-12
    # the provenance names the power only where it is not the default, so every earlier record is unchanged
    prov(; kw...) = Chaoslab.reducer_provenance(Chaoslab.QRSpectrum(Chaoslab.CGS(); kw...))
    @test prov(gw_power = 2) == merge(prov(), (gw_power = 2,))
    @test !haskey(prov(), :gw_power) && prov(gw_power = 1) == prov()
end

@testset "D133c the pilot spectrum of a clv item with L3 takes the same rule" begin
    e = Dict{String, Any}("orthonormalizer" => "L3", "pilot_handoffs" => D133_N ÷ D133_TAU)
    ctx = (df = Dict{String, Any}("orthogonality_tol" => D133_ORTH_TOL),)
    for o in d133_orbits()
        sys = d125_system("chain", String.(split(o["param"], ";")), Float64; wrapped = true)
        x = Chaoslab.torus_state(sys, Chaoslab.SVector{10, Float64}(o["start"]))
        W = Chaoslab.initial_deviations(parse(Int, o["run_seed"]), o["id"], Val(10), Val(10), Float64)
        # non-vacuity: the default rule stops this orbit
        @test_throws Chaoslab.NumericalHealthError Chaoslab.Tangent.propagate_orbit(sys, x, W, D133_N, D133_TAU, (Chaoslab.QRSpectrum(Chaoslab.CGS()),))
        lam = EX._clv_pilot(Float64, (tau = D133_TAU,), e, ctx, sys, x, W, 1.0)
        ref = d133_library(o, Chaoslab.CGS())
        @test isapprox(lam, collect((ref.sum .+ ref.comp) ./ D133_N); rtol = 1e-12)
    end
end

@testset "D133c a campaign with L3 on a strong chain: no health error, no failed chunk" begin
    e = eps(Float64)
    orbs = d133_orbits(); fin = Dict(o["id"] => d133_library(o, Chaoslab.CGS()) for o in orbs)
    G(id) = fin[id].G_max + 1 / fin[id].G_max
    @test all(id -> fin[id].orth_max > 8 * e * 10 * G(id), keys(fin))                # non-vacuity: the G_w rule stops these orbits
    @test all(id -> fin[id].orth_max < 0.1 * 8 * e * 10 * G(id)^2, keys(fin))
    run = d133_run(); seen = Dict{String, Int}()
    d125_each(run) do it, raw, c, file
        pre = "orbits/$(it.orbit)"; seen[it.method] = get(seen, it.method, 0) + 1
        @test all(isfinite, raw["$pre/diagnostics/det"])
        if it.method == "L3"
            @test all(isfinite, raw["$pre/lyap/L3"])                                  # no health error: the per-handoff check uses the same rule
            @test isapprox(raw["$pre/diagnostics/orth"][end], fin[it.orbit].orth_max; rtol = 1e-12)
            @test raw["$pre/diagnostics/orth@threshold"] ≈ 8 * e * 10 * G(it.orbit)^2 rtol = 1e-12      # the stored threshold is that of the check
        end
    end
    @test get(seen, "L3", 0) == 3 && get(seen, "tg", 0) == 3
    entries = EX.read_json(run.res.manifest)["chunks"]
    @test all(x -> x["status"] == "ok" && x["attempt"] == 1, entries)
end

# ---------------------------------------------------------------- item 3: the pilot report per method, precision and cell
@testset "D133f pilot report: diagnostics_cells and diagnostics_warnings" begin
    base = read(joinpath(pkgdir(Chaoslab), "_config", "numerics-defaults.toml"), String)
    # det_residual_tol so small that every map orbit exceeds it
    tiny = ex_path("d133-defaults.toml"); write(tiny, replace(base, r"(?m)^det_residual_tol = \S+" => "det_residual_tol = 1e-9"))
    @test TOML.parsefile(tiny)["det_residual_tol"] == 1e-9
    arms = Any[d125_arm("maps", "P", ["L1", "L5"], [100]; cells = ["y3a", "ch2"], vectors = "d", frames = ["a"])]
    fx = d125_fix("d133-pilot", d125_run(arms; integrators = Any[]))
    pre = ex_write_prereg_run(ex_path("d125-d133-pilot-prereg.md"), fx.run; panel = d125_block(D125_FA))
    pilot(tag; kw...) = (out = ex_path(tag); rm(out; recursive = true, force = true);
        EX.run_pilot(pre, fx.panel; out = out, threads = 1, thread_override = true, allow_dirty = true, code_version = EX_CODE, capacity = 64, kw...).report)
    good, bad = pilot("d133-good"), pilot("d133-bad"; defaults = tiny)
    for rep in (good, bad)
        rows = rep["diagnostics_cells"]
        keys_ = [(r["method"], r["precision"], r["cell"]) for r in rows]
        @test allunique(keys_) && Set(keys_) == Set((m, "Float64", c) for m in ("L1", "L5"), c in ("y3a", "ch2"))
        ncell = Dict(c => count(s -> s["cell"] == c, rep["starts"]) for c in ("y3a", "ch2"))
        @test all(r -> r["starts"] == ncell[r["cell"]] && r["share"] == r["exceeded"] / r["starts"], rows)
        for m in ("L1", "L5")                                                         # the pooled share is the same data
            rs = [r for r in rows if r["method"] == m]
            @test sum(r -> r["exceeded"], rs) / sum(r -> r["starts"], rs) == rep["diagnostics_share"][m]
        end
    end
    @test all(r -> r["exceeded"] == 0, good["diagnostics_cells"]) && isempty(good["diagnostics_warnings"])
    @test all(r -> r["exceeded"] == r["starts"], bad["diagnostics_cells"])
    @test length(bad["diagnostics_warnings"]) == 4
    @test all(r -> count(w -> occursin(r["method"], w) && occursin(r["precision"], w) && occursin(r["cell"], w), bad["diagnostics_warnings"]) == 1, bad["diagnostics_cells"])
end

@testset "D133f rows count starts, not runs; health errors; strict fail_fraction" begin
    plan = (block = (raw = Dict{String, Any}("health" => Dict{String, Any}("fail_fraction" => 0.05)),),)
    rec(id, det, fail = "") = EX.OrbitRecord(id, Dict{String, Any}(), Int64[1], zeros(1, 4), nothing, Dict{String, Matrix{Float64}}(), Dict("det" => [det]), Dict("det" => 1.0),
                                             Dict("det" => 0), Dict{String, Vector{Float64}}(), fail)
    group(recs) = (its = [(method = "L5", precision = "Float64", cell = "pilot:c1", orbit = r.id) for r in recs], recs = recs)
    # 36 starts run with 10 variants each (integrators, frames), 18 of them exceeded in one variant only: half of the starts, not 5% of the runs
    rows, warn = EX._pilot_cells(plan, [group([rec(i, v == 3 && i <= 18 ? 2.0 : 0.5) for i in 1:36]) for v in 1:10])
    @test only(rows)["starts"] == 36 && only(rows)["exceeded"] == 18 && only(rows)["share"] == 0.5 && length(warn) == 1
    # a health error counts, with every diagnostic below its threshold
    rows, warn = EX._pilot_cells(plan, [group([rec(i, 0.5, i <= 2 ? "numerical health error" : "") for i in 1:36])])
    @test only(rows)["exceeded"] == 2 && length(warn) == 1
    # a share equal to fail_fraction gives no warning
    rows, warn = EX._pilot_cells(plan, [group([rec(i, i <= 2 ? 2.0 : 0.5) for i in 1:40])])
    @test only(rows)["share"] == 0.05 && isempty(warn)
end
