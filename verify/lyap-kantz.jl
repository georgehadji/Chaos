# Stage 04 of module lyap-kantz. Writes the series and the library's curves for verify/lyap-kantz-oracle.py.
#   julia --project=verify -t 4 verify/lyap-kantz.jl <out dir>           criteria 10 and 12
#   julia --project=verify -t 8 verify/lyap-kantz.jl report <figure>     criterion 14: short series, run time, figure
# Raw little-endian files: per case the numbers of neighbours and the counts (Int64), then the curve (Float64).
include("lyap-wolf.jl")   # henon, standard, logistic, tangent_exponent, range_of
using Random: shuffle

function export_curves(dir, N = 10^4)
    mkpath(dir)
    series = ["logistic" => (logistic(N), 14, 1:4), "henon" => (henon(N)[1], 20, 1:6),
              "noise" => (rand(StableRNG(20261012), N), 14, 1:14),
              "regular-05" => (standard(0.5, SVector(pi + 1, 0.0), N), 100, 1:100),
              "regular-1" => (standard(1.0, SVector(pi + 1, 0.0), N), 100, 1:100),
              "regular-2" => (standard(2.0, SVector(pi + 0.3, 0.0), N), 100, 1:100),
              "standard-2" => (standard(2.0, SVector(0.3, 0.2), N), 20, 1:6),
              "standard-10" => (standard(10.0, SVector(0.3, 0.2), N), 20, 1:3)]
    open(joinpath(dir, "cases.txt"), "w") do io
        for (name, (s, n, steps)) in series
            write(joinpath(dir, "$name.f64"), s)
            for (k, tau) in ((1, 1), (2, 1), (3, 1), (5, 1), (3, 2)), share in (0.03, 0.01), w in (0, 9), least in (1, 5)
                radius, slope = share * range_of(s), "error"
                file = "$name-k$k-t$tau-r$share-w$w-m$least"
                try
                    r = kantz_curve(s, k; tau, w, n, radius, min_neighbours = least)
                    write(joinpath(dir, "$file.bin"), Int64.(r.neighbours), Int64.(r.count), r.divergence)
                    slope = curve_slope(r.divergence, steps)
                catch err
                    err isa ArgumentError || rethrow()
                end
                println(io, join((name, k, tau, w, n, radius, least, first(steps), last(steps), slope, file), " "))
            end
        end
    end
    println("wrote $(length(readdir(dir))) files, $(Threads.nthreads()) threads")
end

"Curve and slope of a segment or `nothing` when no vector has enough neighbours."
function slope_or_nothing(s, k, share, least, steps)
    try
        return curve_slope(kantz_curve(s, k; tau = 1, w = 9, n = 10, radius = share * range_of(s), min_neighbours = least).divergence, steps)
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
end

# (a) segments of one orbit, beside the nearest-neighbour method with the ranges of its own report.
function short_segments()
    println("(a) 20 segments, k = 2, w = 9, errors in % of the exponent: mean, worst, segments within 10%")
    h, lambda = henon(20 * 500)
    line(e) = "$(round(mean(e); digits = 1)), $(round(e[argmax(abs.(e))]; digits = 1)), $(count(x -> abs(x) <= 10, e)) of $(length(e))"
    for (name, s, exact, steps, near) in (("logistic", logistic(20 * 500), log(2), 0:3, 0:3), ("Henon", h, lambda, 0:5, 0:6)), N in (100, 200, 500)
        segments = [s[N*c+1:N*c+N] for c in 0:19]
        e = [100 * (curve_slope(rosenstein_curve(x, 2; tau = 1, w = 9, n = 10).divergence, near) / exact - 1) for x in segments]
        println(rpad(name, 9), lpad(N, 4), "  nearest neighbour, steps $near: ", line(e))
        for share in (0.1, 0.05, 0.02), least in (1, 5)
            found = filter(!isnothing, [slope_or_nothing(x, 2, share, least, steps) for x in segments])
            println(rpad(name, 9), lpad(N, 4), "  radius $share R, least $least, steps $steps: ", isempty(found) ? "none" : line(100 .* (found ./ exact .- 1)))
        end
    end
end

# (b) local slopes S(i+1) - S(i): median of 4 chaotic orbits, and the first orbit with its samples in random order.
function local_slopes(figure)
    settings, ks, n = ((10^3, 0.1), (10^3, 0.03), (10^4, 0.03), (10^4, 0.01), (10^5, 0.01), (10^5, 0.003)), (2, 3, 5), 14
    fig = Figure(size = (1100, 620))
    for (row, K) in enumerate((2.0, 10.0))
        rng, orbits = StableRNG(20261012), SVector{2,Float64}[]
        while length(orbits) < 4   # start points in regular islands are left out
            z = SVector(2pi * rand(rng), 2pi * rand(rng))
            tangent_exponent(K, z, 10^4) > 0.5 * log(K / 2 + 0.6) && push!(orbits, z)
        end
        lambda = Dict((N, o) => tangent_exponent(K, orbits[o], N) for N in (10^3, 10^4, 10^5) for o in 1:4)
        cases = [(q, k, o) for q in reverse(eachindex(settings)) for k in ks for o in 0:4]   # o = 0: random order
        slopes, used = [fill(NaN, n) for _ in cases], zeros(Int, length(cases))
        Threads.@threads :dynamic for c in eachindex(cases)
            q, k, o = cases[c]
            N, share = settings[q]
            s = standard(K, orbits[max(o, 1)], N)
            o == 0 && (s = shuffle(StableRNG(1), s))
            try
                r = kantz_curve(s, k; tau = 1, w = 9, n, radius = share * range_of(s), min_neighbours = 1, ntasks = 1)
                slopes[c], used[c] = diff(r.divergence) ./ lambda[N, max(o, 1)], r.count[1]
            catch err
                err isa ArgumentError || rethrow()   # no vector has a neighbour
            end
        end
        at(q, k, o) = findfirst(==((q, k, o)), cases)
        println("(b) K = $K, tangent exponents at N = 10^5: ", [round(lambda[10^5, o]; digits = 3) for o in 1:4])
        println("k  N radius/R | local slope / tangent exponent at steps 0 to 7, median of 4 orbits | largest spread, steps 0 to 7 | share of vectors with a neighbour | same samples in random order, steps 0 to 7 | share")
        for (c, k) in enumerate(ks)
            ax = Axis(fig[row, c]; title = "K = $(Int(K)), k = $k", xlabel = "step i", ylabel = "local slope / tangent exponent", limits = (nothing, (-0.5, 3)))
            for (q, color) in zip(eachindex(settings), (:palegreen3, :seagreen, :orange, :chocolate, :skyblue, :navy))
                N, share = settings[q]
                v = [[slopes[at(q, k, o)][i] for o in 1:4] for i in 1:n]
                m, r = median.(v), slopes[at(q, k, 0)]
                spread = maximum(maximum(x) - minimum(x) for x in v[1:8])
                println(k, " ", lpad(N, 6), " ", share, " | ", join(round.(m[1:8]; digits = 2), " "), " | ", round(spread; digits = 2), " | ",
                        round(median(used[at(q, k, o)] for o in 1:4) / N; digits = 3), " | ", join(round.(r[1:8]; digits = 2), " "), " | ", round(used[at(q, k, 0)] / N; digits = 4))
                scatterlines!(ax, 0:n-1, m; color, label = "N = $N, $share R")
                N == 10^5 && lines!(ax, 0:n-1, r; color, linestyle = :dash, label = "random order, $share R")
            end
            hlines!(ax, 1; color = :black, linewidth = 0.8)
            row == 1 && c == 1 && Legend(fig[1:2, 4], ax)
        end
    end
    save(figure, fig)
end

# (c) one call at N = 10^4, n = 20, best of 3, after a warm-up call.
function curve_time()
    s = standard(10.0, SVector(0.3, 0.2), 10^4)
    for k in (1, 3, 5), share in (0.03, 0.01), ntasks in unique((1, Threads.nthreads()))
        call() = kantz_curve(s, k; tau = 1, w = 9, n = 20, radius = share * range_of(s), min_neighbours = 1, ntasks)
        call()
        println("(c) N = 10^4, n = 20, k = $k, radius $share R, $ntasks tasks: $(round(minimum(@elapsed(call()) for _ in 1:3); digits = 3)) s")
    end
end

if ARGS[1] == "report"
    short_segments(); curve_time(); local_slopes(ARGS[2])
else
    export_curves(ARGS[1])
end
