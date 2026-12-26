# Stage 04 of module lyap-eckmann-ruelle. Writes the series and the library's results for verify/lyap-eckmann-ruelle-oracle.py.
#   julia --project=verify -t 4 verify/lyap-eckmann-ruelle.jl <out dir>        criteria 12 and 14
#   julia --project=verify -t 4 verify/lyap-eckmann-ruelle.jl exact <out dir>  the cases of exact.txt in double-double
#   julia --project=verify -t 8 verify/lyap-eckmann-ruelle.jl lorenz <figure>  criterion 15
#   julia --project=verify -t 8 verify/lyap-eckmann-ruelle.jl report           criterion 16 and the two findings of stage 03
# Raw little-endian files: per case the counts and ranks (Int64), then radius, residual and exponents (Float64).
include("lyap-wolf.jl")   # henon, standard, logistic, tangent_exponent, range_of
using DoubleFloats, LinearAlgebra, Printf
using Random: shuffle

er(s, d; tau = 1, w = 9, q = d + 4, kw...) = eckmann_ruelle_spectrum(s, d; tau, w, neighbours = q, kw...)

function export_spectra(dir, N = 10^4)
    mkpath(dir)
    x = logistic(N)
    series = ["logistic" => x, "henon" => henon(N)[1], "noise" => rand(StableRNG(20261012), N),
              "regular-05" => standard(0.5, SVector(pi + 1, 0.0), N), "regular-1" => standard(1.0, SVector(pi + 1, 0.0), N),
              "regular-2" => standard(2.0, SVector(pi + 0.3, 0.0), N), "rounded" => trunc.(5000 .* (1 .- 2 .* x)),
              "standard-2" => standard(2.0, SVector(0.3, 0.2), N), "standard-10" => standard(10.0, SVector(0.3, 0.2), N)]
    open(joinpath(dir, "cases.txt"), "w") do io
        for (name, s) in series
            write(joinpath(dir, "$name.f64"), s)
            for d in 1:5, tau in (1, 2), w in (0, 9), q in (d + 4, 20)
                file = "$name-d$d-t$tau-w$w-q$q"
                try
                    r = er(s, d; tau, w, q)
                    write(joinpath(dir, "$file.bin"), Int64.(r.count), Int64.(r.rank), r.radius, r.residual, r.exponents)
                    println(io, join((name, d, tau, w, q, file, "ok"), ' '))
                catch err
                    err isa ArgumentError || rethrow()
                    println(io, join((name, d, tau, w, q, file, "error"), ' '))
                end
            end
        end
    end
    println("wrote $(length(readdir(dir))) files, $(Threads.nthreads()) threads")
end

"The cases that the oracle lists in exact.txt again, with the same samples in double-double."
function export_exact(dir)
    for line in eachline(joinpath(dir, "exact.txt"))
        name, d, tau, w, q, file = split(line)
        s = reinterpret(Float64, read(joinpath(dir, "$name.f64")))
        r = er(Double64.(s), parse(Int, d); tau = parse(Int, tau), w = parse(Int, w), q = parse(Int, q))
        write(joinpath(dir, "$file.dd"), Float64.(r.exponents))
    end
end

# --- Criterion 15: Figure 2 of Eckmann1986 -----------------------------------------------------------------------------
"x of the Lorenz equations every 0.03 time units and the largest exponent of the same orbit: RK4 for state and deviation."
function lorenz(N, steps; sigma = 16.0, b = 4.0, r = 45.92)
    f(u, v) = (SVector(sigma * (u[2] - u[1]), u[1] * (r - u[3]) - u[2], u[1] * u[2] - b * u[3]),
               SVector(sigma * (v[2] - v[1]), v[1] * (r - u[3]) - u[1] * v[3] - v[2], v[1] * u[2] + u[1] * v[2] - b * v[3]))
    u, v, h, out, total = SVector(1.0, 1.0, 40.0), SVector(1.0, 0.0, 0.0), 0.03 / steps, Float64[], 0.0
    for n in 1:N+1000
        for _ in 1:steps
            a1, d1 = f(u, v); a2, d2 = f(u + h / 2 * a1, v + h / 2 * d1); a3, d3 = f(u + h / 2 * a2, v + h / 2 * d2); a4, d4 = f(u + h * a3, v + h * d3)
            u += h / 6 * (a1 + 2a2 + 2a3 + a4); v += h / 6 * (d1 + 2d2 + 2d3 + d4)
        end
        g = norm(v); v /= g
        n > 1000 && (push!(out, u[1]); total += log(g))
    end
    return out, total / (0.03 * N)
end

function lorenz_figure(figure, N = 64000)
    x, reference = lorenz(N, 10)
    fine = lorenz(N, 20)[2]                          # another chaotic orbit after a while: the spread of the finite-time value
    s = round.(10^4 .* (x .- minimum(x)) ./ range_of(x))
    @printf("(15) Lorenz, N = %d, variational exponent %.4f per unit time (half the step: %.4f)\n", N, reference, fine)
    fig = Figure(size = (720, 480)); ax = Axis(fig[1, 1]; xlabel = "matrix dimension d", ylabel = "exponents per unit time", title = "Lorenz equations, 64000 samples rounded to 0..10000", limits = (nothing, (-28, 14)))
    for d in 2:8
        r = er(s, d; w = 0, q = 2d); e = r.exponents ./ 0.03
        println("  d = $d, q = $(2d): ", join((@sprintf("%.3f", v) for v in e), " "), "  | left out: ", length(r.rank) .- r.count, " | median residual/std ", round(median(r.residual) / std(s); sigdigits = 2))
        d == 5 && println("criterion 15: ", abs(e[1] - reference) <= 0.1 && abs(e[2]) <= 0.1 ? "PASS" : "FAIL", @sprintf(", first %.4f off the variational value, second %.4f", e[1] - reference, e[2]))
        scatter!(ax, fill(d, d), e; color = :navy)
    end
    hlines!(ax, [reference, 0]; color = :orange); save(figure, fig)
end

# --- Criterion 16, report only -----------------------------------------------------------------------------------------
"(a) segments of one orbit, beside the other estimators with the ranges of their own reports."
function short_segments()
    println("(16a) 20 segments, w = 9, errors in % of the exponent: mean, worst, segments within 10%")
    h, lambda = henon(20 * 500)
    line(e) = "$(round(mean(e); digits = 1)), $(round(e[argmax(abs.(e))]; digits = 1)), $(count(v -> abs(v) <= 10, e)) of $(length(e))"
    for (name, s, exact, d, near, ball) in (("logistic", logistic(20 * 500), log(2), 1, 0:3, 0:3), ("Henon", h, lambda, 2, 0:6, 0:5)), N in (100, 200, 500)
        methods = ("Eckmann-Ruelle d = $d, q = 5" => v -> er(v, d; q = 5).exponents[1],
                   "Eckmann-Ruelle d = $(d + 1), q = $(d + 5), largest" => v -> maximum(er(v, d + 1).exponents),
                   "Wolf k = 2, 0.05 R" => v -> wolf_exponent(v, 2; tau = 1, evolve = 1, w = 9, dmin = 0, dmax = 0.05 * range_of(v)).exponent,
                   "Rosenstein k = 2" => v -> curve_slope(rosenstein_curve(v, 2; tau = 1, w = 9, n = 10).divergence, near),
                   "Kantz k = 2, 0.05 R" => v -> curve_slope(kantz_curve(v, 2; tau = 1, w = 9, n = 10, radius = 0.05 * range_of(v), min_neighbours = 1).divergence, ball))
        for (method, f) in methods
            println(rpad(name, 9), lpad(N, 4), "  ", rpad(method, 38), line([100 * (f(s[N*c+1:N*c+N]) / exact - 1) for c in 0:19]))
        end
    end
end

shown(v) = join((@sprintf("%6.2f", e) for e in v), " ")
half(r, s) = round(median(r.residual) / std(s); sigdigits = 2)

"(b) standard map, median of 4 chaotic orbits, and the first orbit with its samples in random order."
function standard_table()
    println("(16b) standard map, sin x + 0.6 cos x, w = 9, q = d + 4: exponents, median of 4 orbits | median residual / std | random order: exponents | residual / std")
    for K in (2.0, 10.0)
        rng, orbits = StableRNG(20261012), SVector{2,Float64}[]
        while length(orbits) < 4                     # start points in regular islands are left out
            z = SVector(2pi * rand(rng), 2pi * rand(rng))
            tangent_exponent(K, z, 10^4) > 0.5 * log(K / 2 + 0.6) && push!(orbits, z)
        end
        for N in (10^3, 10^4, 3 * 10^4)
            println("K = $K, N = $N, tangent exponents ", [round(tangent_exponent(K, z, N); digits = 3) for z in orbits])
            for d in 1:5
                all_s = [standard(K, z, N) for z in orbits]; r = [er(s, d) for s in all_s]
                mixed = shuffle(StableRNG(1), all_s[1]); m = er(mixed, d)
                println("  d = $d: ", shown([median(x.exponents[j] for x in r) for j in 1:d]), " | ", median(half.(r, all_s)), " | ", shown(m.exponents), " | ", half(m, mixed))
            end
        end
    end
end

"(c) linear recursion with noise, as in D144."
function linear_noise(N = 10^4)
    println("(16c) s' = phi s + noise, N = $N, w = 9, q = d + 4: exponents | median residual / std")
    for phi in (0.9, 0.99)
        rng = StableRNG(20261012); s = zeros(N + 1000)
        for i in 2:length(s); s[i] = phi * s[i-1] + randn(rng); end
        s = s[1001:end]
        for d in 1:5
            r = er(s, d); println("  phi = $phi, d = $d: ", shown(r.exponents), " | ", half(r, s))
        end
    end
end

"(d) one call at N = 10^4, best of 3, after a warm-up call."
function run_time()
    s = standard(10.0, SVector(0.3, 0.2), 10^4)
    for d in (1, 3, 5), ntasks in unique((1, Threads.nthreads()))
        call() = er(s, d; ntasks); call()
        println("(16d) N = 10^4, d = $d, q = $(d + 4), $ntasks tasks: $(round(minimum(@elapsed(call()) for _ in 1:3); digits = 3)) s")
    end
end

"The two defects that the review of stage 03 found and that no package test covers."
function repaired()
    r = er([0, 1e-160, 3e-160, 7e-160, 1], 1; w = 0, q = 1); exact = (3log(2) + log(big"2.5e159")) / 4
    println("slope above 1e154: ", only(r.exponents), " against ", Float64(exact), ", count ", r.count, abs(only(r.exponents) - exact) < 1e-12 && r.count == [4] ? "  PASS" : "  FAIL")
    s = vcat(1e-200 .* rand(StableRNG(5), 40), 1.0); a, b = er(s, 1; w = 0, q = 4), er(big.(s), 1; w = 0, q = 4)
    dev = maximum(abs.(a.residual[1:30] ./ b.residual[1:30] .- 1))
    println("residuals near 1e-200 against arbitrary precision: smallest ", minimum(a.residual), @sprintf(", largest relative difference %.1e", dev), dev < 1e-9 ? "  PASS" : "  FAIL")
end

if ARGS[1] == "report"
    repaired(); short_segments(); linear_noise(); run_time(); standard_table()
elseif ARGS[1] == "exact"
    export_exact(ARGS[2])
elseif ARGS[1] == "lorenz"
    lorenz_figure(ARGS[2])
else
    export_spectra(ARGS[1])
end
