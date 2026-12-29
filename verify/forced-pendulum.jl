# Stage 04 verification of module forced-pendulum (catalog F7: `ForcedPendulum`, `PeriodMap`). Spec: workspaces/module-build/stages/01-spec/output/forced-pendulum-spec.md
# Run from the repo root, one process per group (independent; FP_LOG names the log):
#   FP_ONLY=SUITE    julia --project=verify -t 2 verify/forced-pendulum.jl   (the package suite: all criteria except 17, threads and GPU)
#   FP_ONLY=O1       (Taylor reference in 256 bits: criteria 3 and 6, criterion 17 with a third code, order plot; use -t 3)
#   FP_ONLY=O4       (SciPy, verify/forced-pendulum-oracle.py: criterion 17, Jacobian, Equations 11, 13, 14)
#   FP_ONLY=VALUES   (measured values of criteria 1, 2, 4, 5, 7 to 12, 14)
#   FP_ONLY=LAYER    (measured values of criteria 15 and 16, layer plot)
#   FP_ONLY=THREADS  (criterion 18: 1, 2 and 4 threads, bitwise; spawns children)
#   FP_ONLY=GPU      (CPU against GPU on the local device; spec "Compute")
# One printed line per measurement:  AC<n> | quantity | value | bound | PASS/FAIL/INFO
using Printf, Test
const GROUP = get(ENV, "FP_ONLY", "SUITE")
if GROUP == "GPU"
    import CUDA
elseif GROUP in ("O1", "LAYER")
    import CairoMakie as CM
end
import TaylorIntegration                 # loads ChaoslabTaylorExt
const ROOT = dirname(@__DIR__)
const OUT = joinpath(ROOT, "workspaces", "module-build", "stages", "04-verify", "output")
include(joinpath(ROOT, "test", "forced-pendulum", "fp_helpers.jl"))

if GROUP == "CHILD"                      # criterion 18: hashes of ensemble runs, see THREADS
    f = ForcedPendulum(3.0, 0.2); m = PEFRL(Float64); xs = [fp_section(0.05 * j, 0.01 * j) for j in 1:97]
    r = propagate(PeriodMap(m, f, 0.3, 40), xs, 500; k = 2, tau = 1, seed = fp_seed(18, 1), reducers = (QRSpectrum(RGS()), FLI(), MEGNO()))
    zs = [SVector(0.05 * j, 0.3, 0.01 * j, 0.0) for j in 1:97]
    s = propagate(IntegratorMap(m, f, 0.05), zs, 5000; k = 4, tau = 5, seed = fp_seed(18, 2), reducers = (QRSpectrum(RGS()),))
    fd = ForcedPendulum(Double64(3), Double64(1) / 5)
    t = propagate(PeriodMap(PEFRL(Double64), fd, 0.3, 40), [Double64.(x) for x in xs], 50; k = 2, tau = 1, seed = fp_seed(18, 3), reducers = (QRSpectrum(RGS()),))
    print(Threads.nthreads(), " ", join(string.(hash.(((r.x, r.W, r.finals), (s.x, s.W, s.finals), (t.x, t.W, t.finals)))), " "))
    exit(0)
end

const LOG = open(get(ENV, "FP_LOG", joinpath(tempdir(), "fp-$(lowercase(GROUP)).txt")), "w")
fmt(x::AbstractFloat) = @sprintf("%.3g", x)
fmt(x) = x isa Union{Tuple, AbstractVector} ? join(fmt.(x), ", ") : string(x)
const NFAIL = Ref(0)
say(s) = (println(s); println(LOG, s); flush(stdout); flush(LOG))
function emit(ac, what, value, bound, ok)
    ok === false && (NFAIL[] += 1)
    say(join((ac, what, fmt(value), bound isa AbstractFloat ? fmt(bound) : bound, ok === nothing ? "INFO" : ok ? "PASS" : "FAIL"), " | "))
end
atmost(ac, what, value, bound) = emit(ac, what, value, float(bound), all(value .<= bound))
say("# forced-pendulum verification, group $GROUP, julia $VERSION, threads $(Threads.nthreads()), seeds $FP_BASE + 40 n + sub")
const F = ForcedPendulum(3.0, 0.2)
const M8 = KahanLi(Float64, 8)           # table S12, order 8
const ORBITS = ((0.5, 0.3), (1.0, -0.7), (0.2, 3.5))
lifted(P, q, p, n) = (s = fp_iterate(P, fp_section(q, p), n); (fp_lift(s), s[2], s[4]))
taylor(omega, e, z, periods) = setprecision(BigFloat, FP_BITS) do       # O1; the exact binary64 parameters
    taylor_reference(ForcedPendulum(big(omega), big(e)), BigFloat.(z), 2 * big(pi) * periods / big(omega))
end

if GROUP == "SUITE"
    ts = @testset "forced-pendulum" begin
        include(joinpath(ROOT, "test", "forced-pendulum", "runtests.jl"))
    end
    c = Test.get_test_counts(ts)
    emit("suite", "$(c.cumulative_passes) pass, broken $(c.cumulative_broken): fail + error", c.cumulative_fails + c.cumulative_errors, "0", c.cumulative_fails + c.cumulative_errors == 0)
elseif GROUP == "O1"
    z0 = SVector(0.7, 0.3, 1.1, 0.0)
    ref = setprecision(() -> taylor_reference(ForcedPendulum(big(3.0), big(0.2)), BigFloat.(z0), big(8)), BigFloat, FP_BITS)
    fig = CM.Figure(size = (720, 480)); ax = CM.Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "step", ylabel = "largest error of the state at t = 8", title = "Forced pendulum, omega = 3, eps = 0.2, against the 256-bit Taylor reference")
    for (name, m, order, n0) in (("leapfrog", Leapfrog(Float64), 2, 80), ("Forest-Ruth", ForestRuth(Float64), 4, 80), ("PEFRL", PEFRL(Float64), 4, 40), ("SABAC2", SABAC(Float64, 2), 4, 80),
                                 ("Yoshida 6", Yoshida(Float64, 6), 6, 40), ("Kahan-Li 8", M8, 8, 20))
        ns = n0 .* 2 .^ (0:5); errs = [fp_err(advance_n(m, F, z0, 8.0 / n, n), ref) for n in ns]
        CM.scatterlines!(ax, 8.0 ./ ns, errs; label = name)
        k = findall(>(1e-12), errs)[1:min(end, 4)]                    # above the round-off floor
        s = fp_slopes(errs[k]); order == 8 ? emit("AC3", "$name slopes (not a criterion)", s, "8", nothing) :
            emit("AC3", "$name slopes of the halvings", s[2:end], "$order within 0.15", all(abs.(s[2:end] .- order) .<= 0.15))
    end
    CM.Legend(fig[1, 2], ax); CM.save(joinpath(OUT, "forced-pendulum-order.png"), fig)
    r10 = taylor(3.0, 0.2, SVector(0.5, 0.3, 0.3, 0.0), 10); e(m, N) = fp_err(lifted(PeriodMap(m, F, 0.3, N), 0.5, 0.3, 10), (r10[1], r10[3], r10[4]))
    atmost("AC6", "period map, 10 periods, S12 with 40 steps", e(M8, 40), 1e-12)
    for (name, m, order) in (("leapfrog", Leapfrog(Float64), 2), ("Forest-Ruth", ForestRuth(Float64), 4))
        s = fp_slopes([e(m, N) for N in (80, 160, 320, 640)]); emit("AC6", "$name slopes of the period map", s[2:end], "$order within 0.1", all(abs.(s[2:end] .- order) .<= 0.1))
    end
    refs = [Threads.@spawn taylor(3.0, 0.2, SVector(q, 0.3, p, 0.0), 20) for (q, p) in ORBITS]      # 100 periods take several minutes per orbit
    for ((q, p), t) in zip(ORBITS, refs)
        local r = fetch(t)
        atmost("AC17", "S12 (N = 100) against the Taylor reference, 20 periods, start ($q, $p)", fp_err(lifted(PeriodMap(M8, F, 0.3, 100), q, p, 20), (r[1], r[3], r[4])), 1e-8)
    end
elseif GROUP == "O4"
    lines = split.(readlines(`python $(joinpath(@__DIR__, "forced-pendulum-oracle.py"))`)); say("# SciPy $(lines[1][2])")
    O = Dict(l[1] => parse.(Float64, l[2:end]) for l in lines[2:end])
    for (i, (q, p)) in enumerate(ORBITS)
        atmost("AC17", "S12 (N = 100) against DOP853, 100 periods, start ($q, $p)", fp_err(lifted(PeriodMap(M8, F, 0.3, 100), q, p, 100), O["orbit$i"]), 1e-8)
    end
    for (i, (q, p)) in enumerate(((0.5, 0.3), (3.1, 0.0)))
        J = tangent(PeriodMap(M8, F, 0.3, 100), fp_section(q, p)); R = reshape(O["jac$i"], 2, 2)'
        atmost("AC7", "Jacobian against the variational equations in SciPy, relative, start ($q, $p)", opnorm(J - R) / opnorm(R), 1e-10)
    end
    for (i, (om, ep)) in enumerate(((3.0, 0.2), (5.0, 0.5), (2.0, 0.2)))
        local r = fp_rate(tr(tangent(PeriodMap(M8, ForcedPendulum(om, ep), 0.0, 400), fp_section(Float64(pi), 0.0))), 2pi / om)
        atmost("AC9", "saddle rate against SciPy, omega = $om, eps = $ep", abs(r - O["rate$i"][1]), 1e-10)
        atmost("AC9", "Equation 11 against SciPy, in units of eps^4", abs(O["rate$i"][1] - (1 - ep^2 / (4 * (om^2 + 4)))) / ep^4, 5e-3)
    end
    for (i, om) in enumerate((2.0, 3.0, 5.0))
        atmost("Eq13", "integral by quadrature against -A/eps, omega = $om, relative", abs(O["melnikov$i"][1] / -fp_A(om, 1.0) - 1), 1e-9)
    end
    for k in ("half", "full")
        atmost("Eq14", "ln(32/|w|) against the elliptic integral, |w| = 1e-4, $k, relative", abs(log(32 / 1e-4) / O[k][1] - 1), 1e-3)
    end
elseif GROUP == "VALUES"
    setprecision(BigFloat, FP_BITS) do
        for (T, sub) in ((Float64, 3), (Double64, 4))
            rng = StableRNG(fp_seed(1, sub)); w1 = 0.0; w2 = 0.0; w14 = 0.0
            for _ in 1:1000
                om = T(1 + 5 * rand(rng)); ep = T(rand(rng)); z = SVector{4, T}(6 .* rand(rng, 4) .- 3); q = z[SVector(1, 2)]; t = T(2 * rand(rng) - 1)
                f = ForcedPendulum(om, ep); qb = fp_big.(q); zb = fp_big.(z); eb = fp_big(ep); ob = fp_big(om); tb = fp_big(t)
                w1 = max(w1, fp_err(force(f, q), ForwardDiff.gradient(x -> fp_V(eb, x), qb)), fp_err(force_jacobian(f, q), ForwardDiff.hessian(x -> fp_V(eb, x), qb)),
                         fp_err(corrector_force(f, z), ForwardDiff.gradient(x -> fp_W(eb, x), qb)), fp_err(corrector_hessian(f, z), ForwardDiff.hessian(x -> fp_W(eb, x), qb)))
                d = fp_drift(ob, zb, tb); k = fp_kick(eb, zb, tb); big = Float64(max(1, maximum(abs, zb), maximum(abs, d), maximum(abs, k)))
                w2 = max(w2, fp_err(drift(f, z, t), d) / big, fp_err(kick(f, z, t), k) / big, fp_err(drift(f, drift(f, z, t), -t), zb) / big, fp_err(kick(f, kick(f, z, t), -t), zb) / big)
                w = T(rand(rng, (-1, 1)) * 10.0^(-12 * rand(rng))); s, status = energy_start(f, w, z[1], z[2])
                status === :ok && (w14 = max(w14, abs(Float64(fp_w(fp_big(s[1]), fp_big(s[3])) - fp_big(w))) / max(1, abs(Float64(w)))))
            end
            for (ac, what, v, b) in (("AC1", "gradient, Hessian, corrector pair", w1, 16), ("AC2", "partial flows, relative to the largest component", w2, 16), ("AC14", "w of a start", w14, 8))
                atmost(ac, "$what, $T, in eps_T (new seed)", v / fp_eps(T), b)
            end
        end
    end
    h0 = fp_H(3.0, 0.2, SVector(0.5, 0.3, 0.3, 0.0))
    for (name, m, lim) in (("PEFRL", PEFRL(Float64), 1e-6), ("S12", M8, 1e-10))
        z = SVector(0.5, 0.3, 0.3, 0.0); seg = zeros(4)
        for j in 1:4, _ in 1:40_000                                   # 4000 periods, four times the criterion: growth shows a drift
            z = advance(m, F, z, 2pi / 120); seg[j] = max(seg[j], abs(fp_H(3.0, 0.2, z) - h0))
        end
        atmost("AC4", "$name, largest error of H, 1000 periods", seg[1], lim)
        emit("AC4", "$name, the same in four consecutive blocks of 1000 periods (I1)", seg, "no growth", seg[4] <= 2 * seg[1] + 1e-11)
    end
    m = PEFRL(Float64); P0(phi0) = PeriodMap(m, F, phi0, 100)
    back(q, p, phi0) = (s = fp_iterate(P0(phi0), fp_section(q, p), 200); r = fp_iterate(P0(phi0), fp_section(s[1], -s[2]), 200); max(abs(rem2pi(r[1] - q, RoundNearest)), abs(r[2] + p)))
    atmost("AC5", "P R P = R, 200 periods, three starts, phi0 = 0 and pi", maximum(back(q, p, a) for (q, p) in ORBITS, a in (0.0, Float64(pi))), 1e-10)
    for (what, q, p) in (("regular", 0.5, 0.3), ("chaotic", 3.1, 0.0))
        s = fp_section(q, p); worst = 0.0
        for _ in 1:1000
            J = tangent(P0(0.3), s); worst = max(worst, abs(det(J) - 1) / max(1, opnorm(J)^2)); s = forward(P0(0.3), s)
        end
        atmost("AC7", "determinant, $what, 1000 periods, in eps", worst / eps(), 64)
    end
    for (name, mm) in (("leapfrog", Leapfrog(Float64)), ("PEFRL", m), ("S12", M8)), N in (100, 400)
        atmost("AC8", "phase after a period, $name, N = $N, in eps", abs(advance_n(mm, F, SVector(0.5, 0.3, 0.3, 0.0), 2pi / (3.0 * N), N)[2] - 0.3 - 2pi) / eps(), 4 * count(!iszero, mm.c) * N)
    end
    cell(om, ep, q, N) = tangent(PeriodMap(M8, ForcedPendulum(om, ep), 0.0, N), fp_section(q, 0.0))
    atmost("AC9", "saddle rate at eps = 0, omega = 2, 3, 5", [abs(fp_rate(tr(cell(om, 0.0, Float64(pi), 400)), 2pi / om) - 1) for om in (2.0, 3.0, 5.0)], 1e-12)
    atmost("AC10", "trace of the centre at eps = 0, omega = 2, 3, 5", [abs(tr(cell(om, 0.0, 0.0, 400)) - 2cos(2pi / om)) for om in (2.0, 3.0, 5.0)], 1e-12)
    for ep in (0.1, 0.02)
        g(om) = abs(tr(cell(om, ep, 0.0, 200))) - 2
        atmost("AC10", "edges near omega = 2, eps = $ep, in eps^2", [abs(fp_bisect(g, 2 - ep, 2.0) - 2 + ep / 2), abs(fp_bisect(g, 2.0, 2 + ep) - 2 - ep / 2)] ./ ep^2, 0.1)
    end
    for om in (2.0, 3.0, 5.0)
        w = map((0.01, 0.001)) do ep
            f = ForcedPendulum(om, ep); on(a, s) = fp_bisect(p -> fp_passes(M8, f, p, a, s) ? 1.0 : -1.0, 1.8, 2.2)
            maximum(abs((on(a, -1)^2 - on(a, 1)^2) / 2 + fp_A(om, ep) * sin(a)) for a in (0:7) .* (pi / 4))
        end
        atmost("AC11", "splitting residual in A, omega = $om, eps = 0.01", w[1] / fp_A(om, 0.01), 0.02)
        emit("AC11", "its ratio to eps = 0.001", w[1] / w[2], "80 to 120", 80 <= w[1] / w[2] <= 120)
    end
    for tau in (0.2, 0.05)
        _, W = tangent_advance(Leapfrog(Float64), ForcedPendulum(3.0, 0.0), SVector(Float64(pi), 0.0, 0.0, 0.0), one(SMatrix{4, 4, Float64}), tau)
        atmost("AC12", "leapfrog rate at the saddle, tau = $tau", abs(fp_rate(W[1, 1] + W[3, 3], tau) - 2asinh(tau / 2) / tau), 1e-11)
    end
elseif GROUP == "LAYER"
    cases = ((3.0, 0.1), (5.0, 0.1), (5.0, 0.5), (7.0, 0.5)); r = Vector{Any}(undef, 4)
    Threads.@threads for i in 1:4
        om, ep = cases[i]; r[i] = fp_layer(PEFRL(Float64), ForcedPendulum(om, ep), om, 100_000)
    end
    for (i, (om, ep)) in enumerate(cases)
        local est = om * fp_A(om, ep); v = [r[i].rot, -r[i].lib] ./ est
        emit("AC15", "largest w at q = pi and smallest w at p = 0 in units of omega A, omega = $om, eps = $ep", v, "1/3 to 3", all(1 / 3 .<= v .<= 3))
        atmost("AC16", "largest |I| over the bound of Equation 9", r[i].mI / ((r[i].hi - r[i].lo + 2ep) / om), 1)
    end
    fig = CM.Figure(size = (1000, 420))
    for (j, (om, ep)) in enumerate(((3.0, 0.1), (3.0, 0.2)))
        local ax = CM.Axis(fig[1, j]; xlabel = "q", ylabel = "p", title = "Period map, omega = $om, eps = $ep, phi0 = 0", limits = (0, 2pi, -4.5, 4.5))
        local P = PeriodMap(PEFRL(Float64), ForcedPendulum(om, ep), 0.0, 100)
        for (q, p) in [[(0.35 * i, 0.0) for i in 1:8]; [(0.0, s * (2.3 + 0.35 * i)) for i in 0:5 for s in (1, -1)]; [(pi - 1e-7, 0.0)]]
            s = fp_section(q, p); chaotic = q > 3; pts = [(s = forward(P, s); CM.Point2f(s[1], s[2])) for _ in 1:(chaotic ? 8000 : 500)]
            CM.scatter!(ax, pts; markersize = 1.5, color = chaotic ? :firebrick : :steelblue)
        end
    end
    CM.save(joinpath(OUT, "forced-pendulum-section.png"), fig)
elseif GROUP == "THREADS"
    cmd(n) = addenv(`$(Base.julia_cmd()) -t $n --project=$(dirname(Base.active_project())) $(@__FILE__)`, "FP_ONLY" => "CHILD")
    h = Dict(n => split(read(cmd(n), String)) for n in (1, 2, 4))
    for (i, what) in enumerate(("period map, Float64, 97 orbits, three estimators", "flow, Float64, 97 orbits, four exponents", "period map, Double64, 97 orbits"))
        v = [h[n][i + 1] for n in (1, 2, 4)]
        emit("AC18", "$what: hash of states, frames and results with $(join((h[n][1] for n in (1, 2, 4)), ", ")) threads", v, "equal", allequal(v) && [h[n][1] for n in (1, 2, 4)] == ["1", "2", "4"])
    end
elseif GROUP == "GPU"
    say("# device $(CUDA.name(CUDA.device()))")
    m = PEFRL(Float64); est = (QRSpectrum(RGS()),)
    run(P, xs, n, b; k = 2) = propagate(P, xs, n; k = k, tau = 1, seed = fp_seed(18, 4), reducers = est, backend = b)
    dev(r) = r.provenance.backend in ("gpu", :gpu)
    note(r) = dev(r) ? "" : " [fallback: $(r.provenance.backend_fallback_reason)]"
    # Regular orbits over at most 10 time units, the horizon of the budget B(n) of integrator-catalog-spec: 4 periods of 100 steps.
    P = PeriodMap(m, F, 0.3, 100); reg = [fp_section(1.5 * j / 10^5, 0.0) for j in 1:10^5]; a = run(P, reg, 4, :gpu); b = run(P, reg, 4, :cpu); n = 400; t = 4 * 2pi / 3
    B = 16 * eps() * (0.3 + 2pi) * n * (1 + t)
    emit("GPU", "10^5 regular orbits, 4 periods: largest difference of the states over B(n)$(note(a))", maximum(maximum(abs, x - y) for (x, y) in zip(a.x, b.x)) / B, "1", dev(a) && all(maximum(abs, x - y) <= B for (x, y) in zip(a.x, b.x)))
    emit("GPU", "the same orbits: largest difference of the finite-time exponents", maximum(maximum(abs, x[1].lambda - y[1].lambda) for (x, y) in zip(a.finals, b.finals)), "-", nothing)
    # Chaotic layer: statistics only.
    P3 = PeriodMap(m, ForcedPendulum(3.0, 0.5), 0.0, 100); lay = [fp_section(pi - 1e-7 * j, 0.0) for j in 1:4096]
    run(P3, lay, 2, :gpu); tg = @elapsed g = run(P3, lay, 1000, :gpu); tc = @elapsed c = run(P3, lay, 1000, :cpu)
    st(r) = (l = [x[1].lambda[1] for x in r.finals]; u = sum(l) / length(l); (u, sqrt(sum(abs2, l .- u) / (length(l) - 1) / length(l))))
    (ug, sg), (uc, sc) = st(g), st(c)
    emit("GPU", "4096 layer orbits, 1000 periods: mean exponent per period, GPU and CPU$(note(g))", (ug, uc), "4 standard errors, $(fmt(4 * hypot(sg, sc)))", dev(g) && abs(ug - uc) <= 4 * hypot(sg, sc))
    emit("GPU", "largest |lambda_1 + lambda_2| on the device", maximum(abs(sum(x[1].lambda)) for x in g.finals), "1e-10", all(abs(sum(x[1].lambda)) <= 1e-10 for x in g.finals))
    emit("GPU", "seconds, GPU and CPU with $(Threads.nthreads()) threads", (tg, tc), "-", nothing)
    fd = ForcedPendulum(Double64(3), Double64(1) / 5); Pd = PeriodMap(PEFRL(Double64), fd, 0.3, 20); xd = [Double64.(x) for x in reg[1:1000:end]]
    d = run(Pd, xd, 4, :gpu); e = run(Pd, xd, 4, :cpu)
    emit("GPU", "100 regular orbits in Double64, 4 periods of 20 steps: largest difference$(note(d))", Float64(maximum(maximum(abs, x - y) for (x, y) in zip(d.x, e.x))), "2^-90", dev(d) ? all(maximum(abs, x - y) <= 2.0^-90 for (x, y) in zip(d.x, e.x)) : nothing)
end
say("# SUMMARY $GROUP FAIL=$(NFAIL[])")
exit(NFAIL[] == 0 ? 0 : 1)
