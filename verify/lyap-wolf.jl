# Stage 04 of module lyap-wolf. Writes the series and the library's step records for verify/lyap-wolf-oracle.py.
#   julia --project=verify -t 4 verify/lyap-wolf.jl <out dir>           criteria 10, 12 and 13
#   julia --project=verify -t 8 verify/lyap-wolf.jl report <figure>     criterion 14: finite N, run time, figure
# Raw little-endian Float64 files; indices are written 0-based, as in the spec.
using Chaoslab, StaticArrays, StableRNGs, Statistics
using CairoMakie

# Series and tangent-map exponent of the Henon recursion.
function henon(N; a = 0.1, b = 0.1)
    da, db, out, total = 0.0, 1.0, Float64[], 0.0
    for n in 1:N+200
        a, b, da, db = b, 1 - 1.4 * b^2 + 0.3 * a, db, -2.8 * b * db + 0.3 * da
        r = hypot(da, db)
        da, db = da / r, db / r
        n > 200 && (push!(out, b); total += log(r))
    end
    return out, total / N
end

function standard(K, z, N)
    out = Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

function logistic(N)
    x, out = 0.3, Float64[]
    for _ in 1:N
        x = 4 * x * (1 - x)
        push!(out, x)
    end
    return out
end

range_of(s) = maximum(s) - minimum(s)
const KIND = Dict(:first => 0, :direct => 1, :relaxed => 2, :kept => 3)

function export_results(dir, N = 10^4)
    mkpath(dir)
    series = ["logistic" => logistic(N), "henon" => henon(N)[1], "noise" => rand(StableRNG(20261012), N),
              "regular-05" => standard(0.5, SVector(pi + 1, 0.0), N), "regular-1" => standard(1.0, SVector(pi + 1, 0.0), N),
              "regular-2" => standard(2.0, SVector(pi + 0.3, 0.0), N),
              "standard-2" => standard(2.0, SVector(0.3, 0.2), N), "standard-10" => standard(10.0, SVector(0.3, 0.2), N)]
    foreach(((name, s),) -> write(joinpath(dir, "$name.f64"), s), series)
    # cut = 1: without the last tau samples and with a small d_min, for the program of the source (criterion 13)
    cases = [(name, s, k, E, w, cut) for (name, s) in series for k in (1, 2, 3, 5) for E in (1, 4) for w in (0, 9)
             for cut in 0:(k > 1 && w == 9)]
    lines = Vector{String}(undef, length(cases))
    Threads.@threads :dynamic for c in eachindex(cases)
        name, s, k, E, w, cut = cases[c]
        dmin, dmax = cut * 1e-12 * range_of(s), 0.05 * range_of(s)
        r = wolf_exponent(s[1:end-cut], k; tau = 1, evolve = E, w, dmin, dmax)
        write(joinpath(dir, "$name-k$k-E$E-w$w-c$cut.f64"), Float64.(r.i .- 1), Float64.(r.j .- 1), r.distance, r.growth, [Float64(KIND[x]) for x in r.kind])
        lines[c] = join((name, k, E, w, cut, length(r.i), r.early, r.exponent, dmin, dmax), ' ')
    end
    write(joinpath(dir, "cases.txt"), join(lines, '\n') * "\n")
    println("wrote $(length(readdir(dir))) files, $(Threads.nthreads()) threads")
end

# Tangent-map exponent of the same orbit, by the verified Benettin method.
function tangent_exponent(K, z, N)
    states = propagate_orbit(StandardMap(K), z, SMatrix{2,1}(1.0, 0.0), N, 1, (Benettin(),))[3]
    return reducer_final(Benettin(), states[1]).lambda[1]
end

# (a) 128 samples of the Henon recursion, 20 segments of one orbit.
function short_series()
    s, lambda = henon(20 * 128)
    println("Henon, tangent exponent $(round(lambda; digits = 4)); 20 segments of 128 samples, k = 2, E = 1, w = 9, d_max = 0.05 R")
    seg = [s[128c+1:128c+128] for c in 0:19]
    e = [wolf_exponent(x, 2; tau = 1, evolve = 1, w = 9, dmin = 0, dmax = 0.05 * range_of(x)).exponent / lambda - 1 for x in seg]
    println("  relative errors in %: ", round.(100 .* e; digits = 1))
    println("  within 5%: $(count(x -> abs(x) <= 0.05, e)) of 20, largest $(round(100 * maximum(abs, e); digits = 1))%, mean $(round(100 * mean(e); digits = 1))%")
end

# (b) ratio to the tangent exponent of the same samples, median of 4 chaotic orbits.
function finite_n(figure)
    lengths, ks, fractions = (10^3, 3 * 10^3, 10^4, 3 * 10^4), (2, 3, 5), (0.1, 0.05, 0.01)
    fig = Figure(size = (950, 420))
    for (c, K) in enumerate((2.0, 10.0))
        rng, orbits = StableRNG(20261012), SVector{2,Float64}[]
        while length(orbits) < 4   # start points in regular islands are left out
            z = SVector(2pi * rand(rng), 2pi * rand(rng))
            tangent_exponent(K, z, 10^4) > 0.5 * log(K / 2 + 0.6) && push!(orbits, z)
        end
        cases = [(N, k, E, f, o) for N in reverse(lengths) for k in ks for E in (1, 4) for f in fractions for o in 1:4]
        ratio, relaxed = zeros(length(cases)), zeros(length(cases))
        Threads.@threads :dynamic for q in eachindex(cases)
            N, k, E, f, o = cases[q]
            s = standard(K, orbits[o], N)
            r = wolf_exponent(s, k; tau = 1, evolve = E, w = 9, dmin = 0, dmax = f * range_of(s))
            ratio[q] = r.exponent / tangent_exponent(K, orbits[o], N)
            relaxed[q] = count(!=(:direct), r.kind) / length(r.kind)
        end
        at(v, key) = [v[q] for q in eachindex(cases) if cases[q][1:4] == key]
        println("K = $K, tangent exponents at N = 3*10^4: ", [round(tangent_exponent(K, z, 3 * 10^4); digits = 3) for z in orbits])
        println("  k E d_max/R | ratio, median [min, max] of 4 orbits, for N = ", join(lengths, ", "), " | share of steps not accepted at first, last N")
        for k in ks, E in (1, 4), f in fractions
            cells = [(v = at(ratio, (N, k, E, f)); "$(round(median(v); digits = 2)) [$(round(minimum(v); digits = 2)), $(round(maximum(v); digits = 2))]") for N in lengths]
            println("  $k $E $f | ", join(cells, " | "), " | ", round(median(at(relaxed, (lengths[end], k, E, f))); digits = 2))
        end
        ax = Axis(fig[1, c]; title = "standard map, K = $K, E = 1", xlabel = "samples N", ylabel = "estimate / tangent exponent", xscale = log10)
        for (k, color) in zip(ks, (:steelblue, :darkorange, :seagreen)), (f, marker) in zip(fractions, (:circle, :utriangle, :rect))
            scatterlines!(ax, collect(lengths), [median(at(ratio, (N, k, 1, f))) for N in lengths]; color, marker, label = "k = $k, d_max = $f R")
        end
        hlines!(ax, 1; color = :gray, linestyle = :dash)
        c == 2 && Legend(fig[1, 3], ax)
    end
    save(figure, fig)
end

# (c) one call at N = 10^4 on one thread, best of 3, after a warm-up call.
function run_time()
    for (name, s) in ("standard map, K = 10" => standard(10.0, SVector(0.3, 0.2), 10^4), "noise" => rand(StableRNG(20261012), 10^4)), k in (1, 3, 5)
        call() = wolf_exponent(s, k; tau = 1, evolve = 1, w = 9, dmin = 0, dmax = 0.05 * range_of(s))
        call()
        println("N = 10^4, E = 1, $name, k = $k: $(round(minimum(@elapsed(call()) for _ in 1:3); digits = 2)) s")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__   # verify/lyap-rosenstein.jl includes this file for its series
    if ARGS[1] == "report"
        short_series(); run_time(); finite_n(ARGS[2])
    else
        export_results(ARGS[1])
    end
end
