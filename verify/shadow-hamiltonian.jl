# Stage 04 verification of module shadow-hamiltonian (`Chaoslab.Shadow`, `EffectiveFlow`). Spec: workspaces/module-build/stages/01-spec/output/shadow-hamiltonian-spec.md
# Run from the repo root, one process per group (independent; SH_LOG names the log):
#   SH_ONLY=SUITE    julia --project=verify -t 2 verify/shadow-hamiltonian.jl   (the package suite)
#   SH_ONLY=O7       (second code in Python, verify/shadow-hamiltonian-oracle.py: criteria 1, 3, 11, and h H_1 to h^4 H_4 of 51 methods)
#   SH_ONLY=VALUES   (measured values of criteria 1 to 7, 11, 14, 15, on a second seed where states are seeded)
#   SH_ONLY=ORBITS   (measured values of criteria 8 to 10, plot)
#   SH_ONLY=TRACES   (criteria 12 and 13 with the Taylor reference in 256 bits)
#   SH_ONLY=THREADS  (criterion 16: 1, 2 and 4 threads, bitwise; spawns children)
#   SH_ONLY=GPU      (spec "Compute": values and effective orbits on the local device)
# One printed line per measurement:  AC<n> | quantity | value | bound | PASS/FAIL/INFO
using Printf, Test
const GROUP = get(ENV, "SH_ONLY", "SUITE")
GROUP == "GPU" && import CUDA
GROUP == "ORBITS" && import CairoMakie as CM
GROUP == "TRACES" && import TaylorIntegration          # loads ChaoslabTaylorExt
const ROOT = dirname(@__DIR__)
const OUT = joinpath(ROOT, "workspaces", "module-build", "stages", "04-verify", "output")
include(joinpath(ROOT, "test", "shadow-hamiltonian", "sh_helpers.jl"))
const F = ForcedPendulum(3.0, 0.2)

if GROUP == "CHILD"                      # criterion 16: hashes of ensemble runs, see THREADS
    m = Leapfrog(Float64, :KDK); g = effective_flow(m, F, 2pi / 120); xs = [SVector(0.05 * j, 0.01 * j, 0.0, 0.0) for j in 1:97]
    r = propagate(PeriodMap(PEFRL(Float64), g, 0.3, 40), xs, 500; k = 2, tau = 1, seed = sh_seed(16, 1), reducers = (QRSpectrum(RGS()), FLI()))
    zs = [SVector(0.05 * j, 0.3, 0.01 * j, 0.0) for j in 1:97]
    s = propagate(IntegratorMap(m, g, 0.05), zs, 5000; k = 4, tau = 5, seed = sh_seed(16, 2), reducers = (QRSpectrum(RGS()),))
    S = ModifiedHamiltonian(m, F, 0.05); d = Vector{Any}(undef, 97)
    Threads.@threads for j in 1:97
        d[j] = (shadow_coefficients(m), energy_deviation(S, zs[j], 5000))
    end
    print(Threads.nthreads(), " ", join(string.(hash.(((r.x, r.W, r.finals), (s.x, s.W, s.finals), d))), " "))
    exit(0)
end

const LOG = open(get(ENV, "SH_LOG", joinpath(tempdir(), "sh-$(lowercase(GROUP)).txt")), "w")
fmt(x::AbstractFloat) = @sprintf("%.3g", x)
fmt(x) = x isa Union{Tuple, AbstractVector} ? join(fmt.(x), ", ") : string(x)
const NFAIL = Ref(0)
say(s) = (println(s); println(LOG, s); flush(stdout); flush(LOG))
function emit(ac, what, value, bound, ok)
    ok === false && (NFAIL[] += 1)
    say(join((ac, what, fmt(value), bound isa AbstractFloat ? fmt(bound) : bound, ok === nothing ? "INFO" : ok ? "PASS" : "FAIL"), " | "))
end
atmost(ac, what, value, bound) = emit(ac, what, value, float(bound), all(value .<= bound))
near(ac, what, value, order, tol) = emit(ac, what, Float64.(value), "$(fmt(order)) within $tol", all(abs.(value .- order) .<= tol))
say("# shadow-hamiltonian verification, group $GROUP, julia $VERSION, threads $(Threads.nthreads()), seeds $SH_BASE + 40 n + sub")
name(m) = replace(string(method_name(m)), " " => "_")

if GROUP == "SUITE"
    ts = @testset "shadow-hamiltonian" begin
        include(joinpath(ROOT, "test", "shadow-hamiltonian", "runtests.jl"))
    end
    c = Test.get_test_counts(ts)
    emit("suite", "$(c.cumulative_passes) pass, broken $(c.cumulative_broken): fail + error", c.cumulative_fails + c.cumulative_errors, "0", c.cumulative_fails + c.cumulative_errors == 0)
elseif GROUP == "O7"
    cases = joinpath(mktempdir(), "cases.txt"); rng = StableRNG(sh_seed(3, 30))
    setprecision(BigFloat, SH_BITS) do
        open(cases, "w") do io
            for m in vcat(sh_tables(BigFloat), sh_corrected(BigFloat))
                c, d = coefficients(m); println(io, join(("M", name(m), m isa SplittingMethod ? 0 : -m.c / 2, c..., ";", d...), " "))
                for _ in 1:4
                    omega, e, z = sh_point(rng); u = big.(6 .* rand(rng, 4) .- 3); w = big.(0.5 .+ rand(rng, 2)); h = big(rand(rng)) / 2 + big"0.01"; zb = big.(z)
                    for (tag, f, par, y) in (("F7", ForcedPendulum(big(omega), big(e)), (big(omega), big(e)), zb), ("F4", Pendulum(big(e)), (big(e),), zb[SVector(1, 3)]),
                                             ("HO", HarmonicOscillator(SVector(w...)), Tuple(w), SVector{4}(u)))
                        v = [shadow_correction(ModifiedHamiltonian(m, f, h; power = p), y) for p in 0:4]
                        println(io, join(("P", tag, h, par..., y..., ";", diff(v)...), " "))
                    end
                end
            end
        end
    end
    p = open(pipeline(ignorestatus(`python -I $(joinpath(@__DIR__, "shadow-hamiltonian-oracle.py")) $cases`); stderr = stderr))
    foreach(say, eachline(p)); wait(p); success(p) || (NFAIL[] += 1)
elseif GROUP == "VALUES"
    setprecision(BigFloat, SH_BITS) do
        T = BigFloat
        for U in (Float64, Double64)
            atmost("AC1", "leapfrog, both forms, against Equation 7 in $U, in eps", maximum(Float64(abs(sh_big(shadow_coefficients(Leapfrog(U, o))[k]) - sh_leapfrog(T, o)[k])) / sh_eps(U) for o in (:DKD, :KDK), k in SH_NAMES), 4)
        end
        atmost("AC2", "largest |w - c| of the 20 entries of Table II", maximum(Float64(abs(shadow_coefficients(b(T, n)).w - c(T, n).c)) for n in 1:10 for (b, c) in ((SABA, SABAC), (SBAB, SBABC))), 1e-34)
        for (U, n) in ((Float64, 1000), (Double64, 200))
            rng = StableRNG(sh_seed(3, 31)); worst = 0.0
            for _ in 1:n
                omega, e, z = sh_point(rng); zt = U.(z); r = shadow_functions(ForcedPendulum(U(omega), U(e)), zt); zb = sh_big.(zt)
                ref = sh_functions(x -> sh_V(big(e), x), SVector(zb[1], zb[2]), SVector(zb[3], big(omega)), SMatrix{2, 2, T}(1, 0, 0, 0))
                worst = max(worst, maximum(Float64(abs(sh_big(r[k]) - ref[k])) for k in keys(ref)) / sh_eps(U) / max(1, Float64(maximum(abs, values(ref)))))
            end
            atmost("AC3", "nine functions against automatic differentiation, second seed, $n points in $U, in eps times the largest term", worst, 64)
        end
        for U in (Float64, T)
            used = map(vcat(sh_tables(U), sh_corrected(U))) do m
                r = shadow_coefficients(m); d = min(table_digits(m), m isa SplittingMethod ? Inf : 36, floor(-log10(sh_eps(U)))); p = nominal_order(m); c, k = coefficients(m)
                low = (p > 1 ? (r.n,) : (), p > 2 ? (r.b, r.w) : (), p > 3 ? (r.c1, r.c2) : (), is_palindromic(m) ? (r.n, r.c1, r.c2) : ())
                x = maximum(Float64(abs(y)) for y in (sum(c) - 1, sum(k) - 1, (y for t in low for y in t)...)); (x / 10.0^(2 - d), x, name(m))
            end
            emit("AC4", "$(length(used)) methods in $U: largest residue over 10^(2 - d), the residue, the method", maximum(used), "1", first(maximum(used)) <= 1)
        end
        f = HarmonicOscillator(SVector(big"1.0")); e1 = SVector(big"1.0", big"0.0"); e2 = SVector(big"0.0", big"1.0")
        for (m, order) in ((SymplecticEuler(T, :DK), 5), (Leapfrog(T, :DKD), 6), (Leapfrog(T, :KDK), 6), (ForestRuth(T), 6), (SABA(T, 2), 6), (SABAC(T, 2), 6))
            errs = map((big"0.125", big"0.0625")) do h
                M = hcat(advance(m, f, e1, h), advance(m, f, e2, h)); c = (M[1, 1] + M[2, 2]) / 2; th = acos(c); L = th / sin(th) * (M - c * I) / h
                S = ModifiedHamiltonian(m, f, h); Q(z) = modified_hamiltonian(S, z)
                max(abs(2 * Q(e2) - L[1, 2]), abs(2 * Q(e1) + L[2, 1]), abs(Q(e1 + e2) - Q(e1) - Q(e2) - L[1, 1]))
            end
            near("AC5", "$(name(m)): order against the matrix logarithm", sh_slopes(errs), order, 0.1)
        end
        f = ForcedPendulum((sqrt(big"5") - 1) / 2, big"0.1"); rng = StableRNG(sh_seed(6, 31)); Z = [SVector{4, T}((6 .* rand(rng, 3) .- 3)..., 0) for _ in 1:20]
        z7 = SVector(big"1.3", big"0.7", big"0.9", big"0.2"); y7 = SVector(big"-0.8", big"2.1", big"1.4", big"0.2")      # the state of the suite, and a second one
        for (m, orders) in ((SymplecticEuler(T, :DK), 2:6), (Leapfrog(T, :DKD), (3, 3, 5, 5, 7)), (Leapfrog(T, :KDK), (3, 3, 5, 5, 7)), (SABA(T, 2), (3, 3, 5, 5, 7)),
                            (ForestRuth(T), (5, 5, 5, 5, 7)), (SABAC(T, 2), (5, 5, 5, 5, 7)))
            one_step = map(0:4) do power
                only(sh_slopes([maximum(abs(modified_hamiltonian(S, advance(m, f, z, h)) - modified_hamiltonian(S, z)) for z in Z)
                                for h in (big"0.0625", big"0.03125") for S in (ModifiedHamiltonian(m, f, h; power = power),)]))
            end
            near("AC6", "$(name(m)): order of the change in one step, truncations 0 to 4, second seed", one_step, collect(orders), 0.3)
            m isa SplittingMethod && nominal_order(m) == 1 && continue
            m == SABA(T, 2) && continue
            err(z, h, p) = (S = ModifiedHamiltonian(m, f, h; power = p); maximum(abs, advance(m, f, z, h) - sh_flow(y -> modified_hamiltonian(S, y), z, h)))
            near("AC7", "$(name(m)): order of one step minus the exact flow, truncations 0, 2, 4", [only(sh_slopes([err(z7, h, p) for h in (big"0.125", big"0.0625")])) for p in (0, 2, 4)], (orders[1], orders[3], orders[5]), 0.2)
            # at another state the order can come nearer to its limit only at smaller steps: the halvings from 1/8 to 1/256
            for p in (0, 2, 4)
                v = Float64.(sh_slopes([err(y7, big(2.0)^-j, p) for j in 3:8]))
                emit("AC7", "$(name(m)), second state, truncation $p: orders of the halvings from h = 1/8 to 1/256", v, "last within 0.1 of $(orders[p + 1])", abs(v[end] - orders[p + 1]) <= 0.1)
            end
        end
        for m in (SABA(T, 2), Leapfrog(T, :KDK))
            emit("AC11", "beta of $(name(m)) times 24", Float64(24 * invariant_part(m).beta), "-", nothing)
        end
        atmost("AC11", "|beta of SABA2 - (2 - sqrt 3)/24|", Float64(abs(invariant_part(SABA(T, 2)).beta - (2 - sqrt(big"3")) / 24)), 1e-70)
        for m in (ForestRuth(T), PEFRL(T), CalvoSanzSerna4(T), ABA864(T), ABAH864(T), SABAC(T, 2), SBABC(T, 2))
            i = invariant_part(m); emit("AC11", "$(name(m)): g2, g3", Float64.((i.g2, i.g3)), "reported", nothing)
        end
        f = Pendulum(big"1.0"); m = Leapfrog(T, :KDK)
        errs = map((big"0.2", big"0.1")) do h
            g = effective_flow(m, f, h)
            (abs(sqrt(force_jacobian(g, SVector(big"0.0"))[1]) - 2 * asin(h / 2) / h), abs(sqrt(-force_jacobian(g, SVector(T(pi)))[1]) - 2 * asinh(h / 2) / h))
        end
        near("AC14", "order of the centre frequency and of the saddle rate", [log2(errs[1][j] / errs[2][j]) for j in 1:2], 4, 0.1)
        rng = StableRNG(sh_seed(15, 31)); worst = Dict(k => 0.0 for k in ("leapfrog", "SABAC2", "leapfrog, Pendulum(0.7)"))
        for (k, mf, mb, fl, fb, D) in (("leapfrog", Leapfrog(Float64, :KDK), Leapfrog(T, :KDK), F, ForcedPendulum(big(3.0), big(0.2)), 4), ("SABAC2", SABAC(Float64, 2), SABAC(T, 2), F, ForcedPendulum(big(3.0), big(0.2)), 4),
                                       ("leapfrog, Pendulum(0.7)", Leapfrog(Float64, :KDK), Leapfrog(T, :KDK), Pendulum(0.7), Pendulum(big(0.7)), 2))
            S = ModifiedHamiltonian(mf, fl, 0.25); B = ModifiedHamiltonian(mb, fb, big"0.25")
            for _ in 1:3000
                z = SVector{D}(6 .* rand(rng, D) .- 3); worst[k] = max(worst[k], Float64(abs(shadow_correction(S, z) - shadow_correction(B, big.(z)))) / eps())
            end
            atmost("AC15", "$k: rounding of the correction at h = 1/4, second seed, 3000 states, in eps", worst[k], 4)
        end
    end
elseif GROUP == "ORBITS"
    z = Float64.(sh_z0())
    for (m, orders) in ((Leapfrog(Float64, :DKD), (2, 4, 6)), (Leapfrog(Float64, :KDK), (2, 4, 6)), (SABAC(Float64, 2), (4, 4, 6)), (ForestRuth(Float64), (4, 4, 6)))
        s = [only(sh_slopes([energy_deviation(ModifiedHamiltonian(m, F, 2pi / (3 * N); power = p), z, 100 * N).largest for N in (32, 64)])) for p in (0, 2, 4)]
        near("AC8", "$(name(m)): order of the largest deviation over 100 periods, truncations 0, 2, 4", s, collect(orders), 0.15)
    end
    for m in (Leapfrog(Float64, :KDK), SABAC(Float64, 2))
        local dev = [energy_deviation(ModifiedHamiltonian(m, F, 2pi / 48; power = p), z, 16 * per).largest for p in (0, 2, 4), z in sh_layer_starts(), per in (200, 2000, 20000)]
        for (i, what) in enumerate(("librating", "layer", "rotating"))
            atmost("AC9", "$(name(m)), $what: largest deviation over 2000 periods against 200, truncations 0, 2, 4", dev[:, i, 2] ./ dev[:, i, 1], 1.5)
            emit("AC9", "$(name(m)), $what: the same, 20000 periods against 200", dev[:, i, 3] ./ dev[:, i, 1], "beyond the criterion", nothing)
        end
        r = dev[1, 2, 2] ./ (dev[2, 2, 2], dev[3, 2, 2])
        m isa SplittingMethod ? emit("AC10", "$(name(m)), layer: gain of truncations 2 and 4 over H", r, "50, 2000", r[1] >= 50 && r[2] >= 2000) : emit("AC10", "$(name(m)), layer: gain of truncations 2 and 4 over H", r, "-", nothing)
    end
    fig = CM.Figure(size = (900, 420))
    for (i, m) in enumerate((Leapfrog(Float64, :KDK), SABAC(Float64, 2)))
        ax = CM.Axis(fig[1, i]; xscale = log10, yscale = log10, xlabel = "steps per period", xticks = [4, 8, 16, 32, 64, 128], ylabel = i == 1 ? "largest change over 100 periods" : "", title = i == 1 ? "leapfrog (kick, drift, kick)" : "SABAC2 (H and through h^2 coincide)")
        Ns = [4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]
        for (p, mark) in ((0, :circle), (2, :rect), (4, :utriangle))
            CM.scatterlines!(ax, Ns, [energy_deviation(ModifiedHamiltonian(m, F, 2pi / (3 * N); power = p), z, 100 * N).largest for N in Ns]; marker = mark, label = p == 0 ? "H" : "through h^$p")
        end
        i == 1 && CM.axislegend(ax; position = :lb)
    end
    CM.Label(fig[0, :], "Forced pendulum, omega = 3, eps = 0.2: change of the truncated modified Hamiltonian")
    CM.save(joinpath(OUT, "shadow-hamiltonian-order.png"), fig; px_per_unit = 2)
elseif GROUP == "TRACES"
    setprecision(BigFloat, SH_BITS) do
        T = BigFloat; f = ForcedPendulum(big"3.0", big"0.2"); m = Leapfrog(T, :KDK); period = 2 * T(pi) / 3; d = big"1e-20"
        # trace of the exact period map of a flow at (q, 0) by central differences of the Taylor reference
        exact(fl, q) = (y(a, b) = taylor_reference(fl, SVector(q + a, zero(T), b, zero(T)), period); o = zero(T); (y(d, o)[1] - y(-d, o)[1] + y(o, d)[3] - y(o, -d)[3]) / (2 * d))
        for (where, q) in (("centre orbit", zero(T)), ("saddle orbit", T(pi)))
            gap = maximum(Float64(abs(sh_trace(PeriodMap(Leapfrog(T, :KDK), f, big"0.3", N), q) - sh_trace(PeriodMap(Leapfrog(T, :DKD), f, big"0.3" + T(pi) / N, N), q))) for N in (16, 32))
            atmost("AC12", "$where: traces of the two leapfrogs", gap, 1e-25)
            t0 = exact(f, q)
            r = map((16, 32, 64)) do N
                a = sh_trace(PeriodMap(m, f, zero(T), N), q); b = exact(effective_flow(m, f, period / N), q); (abs(a - b), Float64((a - t0) / (b - t0)))
            end
            near("AC13", "$where: order of leapfrog minus the effective system, Taylor reference", sh_slopes(first.(r)), 4, 0.1)
            atmost("AC13", "$where: share of the change of the trace that is not explained at 16 steps", abs(r[1][2] - 1), 0.005)
        end
    end
elseif GROUP == "THREADS"
    cmd(n) = addenv(`$(Base.julia_cmd()) -t $n --project=$(dirname(Base.active_project())) $(@__FILE__)`, "SH_ONLY" => "CHILD")
    h = Dict(n => split(read(cmd(n), String)) for n in (1, 2, 4))
    for (i, what) in enumerate(("period map of the effective system, 97 orbits", "leapfrog on the effective system, 97 orbits, four exponents", "coefficients and energy deviation, 97 orbits"))
        v = [h[n][i + 1] for n in (1, 2, 4)]
        emit("AC16", "$what: hash with $(join((h[n][1] for n in (1, 2, 4)), ", ")) threads", v, "equal", allequal(v) && [h[n][1] for n in (1, 2, 4)] == ["1", "2", "4"])
    end
elseif GROUP == "GPU"
    say("# device $(CUDA.name(CUDA.device()))")
    for T in (Float64, Float32), m in (Leapfrog(T, :KDK), SABAC(T, 2))
        f = ForcedPendulum(T(3), T(0.2)); S = ModifiedHamiltonian(m, f, T(0.1)); local rng = StableRNG(sh_seed(16, 30)); Z = [SVector{4, T}(6 .* rand(rng, T, 4) .- 3) for _ in 1:10^5]
        for (what, fun) in (("correction", shadow_correction), ("modified Hamiltonian", modified_hamiltonian))
            local c = fun.(Ref(S), Z); local g = Array(fun.(Ref(S), CUDA.CuArray(Z)))
            atmost("GPU", "$what, $(name(m)), $T, 10^5 states: largest difference over 64 eps max(1, |H|)", maximum(abs(a - b) / (64 * eps(T) * max(1, abs(hamiltonian(f, z)))) for (a, b, z) in zip(c, g, Z)), 1)
        end
    end
    m = PEFRL(Float64); g = effective_flow(Leapfrog(Float64, :KDK), F, 2pi / 48); reg = [SVector(1.5 * j / 10^5, 0.0, 0.0, 0.0) for j in 1:10^5]
    run(b) = propagate(PeriodMap(m, g, 0.3, 100), reg, 4; k = 2, tau = 1, seed = sh_seed(16, 31), reducers = (QRSpectrum(RGS()),), backend = b)
    a = run(:gpu); b = run(:cpu); n = 400; t = 4 * 2pi / 3; dev = a.provenance.backend in ("gpu", :gpu)
    B = 16 * eps() * (0.3 + 2pi) * n * (1 + t)                          # the budget B(n) of integrator-catalog-spec, as in verify/forced-pendulum.jl
    worst = maximum(maximum(abs, x - y) for (x, y) in zip(a.x, b.x)) / B
    emit("GPU", "10^5 regular orbits of the effective system, 4 periods: largest difference of the states over B(n)$(dev ? "" : " [fallback: $(a.provenance.backend_fallback_reason)]")", worst, "1", dev && worst <= 1)
end
say("# SUMMARY $GROUP FAIL=$(NFAIL[])")
exit(NFAIL[] == 0 ? 0 : 1)
