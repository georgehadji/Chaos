# Stage 04 of module lyap-rosenstein. Writes the series and the library's curves for verify/lyap-rosenstein-oracle.py.
#   julia --project=verify -t 4 verify/lyap-rosenstein.jl <out dir>           criteria 10 and 12
#   julia --project=verify -t 8 verify/lyap-rosenstein.jl report <figure>     criterion 14: short series, run time, figure
# Raw little-endian files, Float64 and Int64; indices are written 0-based, as in the spec.
include("lyap-wolf.jl")   # henon, standard, logistic, tangent_exponent
using Random: shuffle

function export_curves(dir, N = 10^4)
    mkpath(dir)
    series = ["logistic" => (logistic(N), 14, 1:6), "henon" => (henon(N)[1], 20, 1:8),
              "noise" => (rand(StableRNG(20261012), N), 14, 4:14),
              "regular-05" => (standard(0.5, SVector(pi + 1, 0.0), N), 100, 0:100),
              "regular-1" => (standard(1.0, SVector(pi + 1, 0.0), N), 100, 0:100),
              "regular-2" => (standard(2.0, SVector(pi + 0.3, 0.0), N), 100, 0:100),
              "standard-2" => (standard(2.0, SVector(0.3, 0.2), N), 20, 1:6),
              "standard-10" => (standard(10.0, SVector(0.3, 0.2), N), 20, 0:3)]
    open(joinpath(dir, "cases.txt"), "w") do io
        for (name, (s, n, steps)) in series
            write(joinpath(dir, "$name.f64"), s)
            for k in (1, 2, 3, 5), w in (0, 9)
                r = rosenstein_curve(s, k; tau = 1, w, n)
                file = joinpath(dir, "$name-k$k-w$w")
                write("$file.f64", r.divergence)
                write("$file-count.i64", Int64.(r.count))
                write("$file-index.i64", Int64.(r.index .- 1))
                println(io, join((name, k, w, n, first(steps), last(steps), curve_slope(r.divergence, steps)), " "))
            end
        end
    end
    println("wrote $(length(readdir(dir))) files, $(Threads.nthreads()) threads")
end

# (a) segments of one orbit; the source gives one value per case and not its fit range.
function short_segments()
    source = Dict(("logistic", 100, 2) => -4.9, ("logistic", 200, 2) => 1.7, ("logistic", 500, 2) => -1.0,   # Table III
                  ("Henon", 100, 2) => 1.9, ("Henon", 200, 2) => -0.5, ("Henon", 500, 2) => -1.4,
                  ("logistic", 500, 1) => -2.6, ("logistic", 500, 3) => -1.9, ("logistic", 500, 4) => -1.9,  # Table II
                  ("logistic", 500, 5) => -6.1, ("Henon", 500, 1) => -53.3, ("Henon", 500, 3) => -2.9,
                  ("Henon", 500, 4) => -4.5, ("Henon", 500, 5) => -6.2)
    println("(a) 20 segments, w = 9, errors in % of the exponent; source: Tables II and III, one series each")
    println("system    N   k  range | mean, worst, within 10% | source")
    h, lambda = henon(20 * 500)
    for (name, s, exact, steps) in (("logistic", logistic(20 * 500), log(2), 0:3), ("Henon", h, lambda, 0:6)),
        (N, k) in ((100, 2), (200, 2), (500, 2), (500, 1), (500, 3), (500, 4), (500, 5))

        e = [100 * (curve_slope(rosenstein_curve(s[N*c+1:N*c+N], k; tau = 1, w = 9, n = 10).divergence, steps) / exact - 1) for c in 0:19]
        println(rpad(name, 9), lpad(N, 4), "  ", k, "  ", steps, "   | ", round(mean(e); digits = 1), ", ",
                round(e[argmax(abs.(e))]; digits = 1), ", ", count(x -> abs(x) <= 10, e), " of 20 | ", source[name, N, k])
    end
end

# (b) local slopes S(i+1) - S(i): median of 4 chaotic orbits, and the first orbit with its samples in random order.
function local_slopes(figure)
    lengths, ks, n = (10^3, 10^4, 10^5), (2, 3, 5, 8), 14
    fig = Figure(size = (1100, 620))
    for (row, K) in enumerate((2.0, 10.0))
        rng, orbits = StableRNG(20261012), SVector{2,Float64}[]
        while length(orbits) < 4   # start points in regular islands are left out
            z = SVector(2pi * rand(rng), 2pi * rand(rng))
            tangent_exponent(K, z, 10^4) > 0.5 * log(K / 2 + 0.6) && push!(orbits, z)
        end
        lambda = Dict((N, o) => tangent_exponent(K, orbits[o], N) for N in lengths for o in 1:4)
        cases = [(N, k, o) for N in reverse(lengths) for k in reverse(ks) for o in 0:4]   # o = 0: random order
        slopes = Vector{Vector{Float64}}(undef, length(cases))
        Threads.@threads :dynamic for q in eachindex(cases)
            N, k, o = cases[q]
            s = standard(K, orbits[max(o, 1)], N)
            o == 0 && (s = shuffle(StableRNG(1), s))
            slopes[q] = diff(rosenstein_curve(s, k; tau = 1, w = 9, n, ntasks = 1).divergence)
        end
        at(N, k, o) = slopes[findfirst(==((N, k, o)), cases)]
        middle(N, k) = [median(at(N, k, o)[i] / lambda[N, o] for o in 1:4) for i in 1:n]
        spread(N, k) = maximum(maximum(at(N, k, o)[i] / lambda[N, o] for o in 1:4) - minimum(at(N, k, o)[i] / lambda[N, o] for o in 1:4) for i in 1:n)
        println("(b) K = $K, tangent exponents at N = 10^5: ", [round(lambda[10^5, o]; digits = 3) for o in 1:4])
        println("k  N | local slope / tangent exponent at steps 0 to 9, median of 4 orbits | largest spread | same samples in random order")
        for (c, k) in enumerate(ks)
            ax = Axis(fig[row, c]; title = "K = $(Int(K)), k = $k", xlabel = "step i", ylabel = "local slope / tangent exponent")
            vspan!(ax, -0.5, k - 0.5; color = (:gray, 0.15))
            for (N, color) in zip(lengths, (:seagreen, :darkorange, :steelblue))
                m, r = middle(N, k), at(N, k, 0) ./ lambda[N, 1]
                println(k, " ", lpad(N, 6), " | ", join(round.(m[1:10]; digits = 2), " "), " | ", round(spread(N, k); digits = 2), " | ", join(round.(r[1:10]; digits = 2), " "))
                scatterlines!(ax, 0:n-1, m; color, label = "N = $N")
                lines!(ax, 0:n-1, r; color, linestyle = :dash, label = "N = $N, random order")
            end
            hlines!(ax, 1; color = :black, linewidth = 0.8)
            row == 1 && c == 1 && Legend(fig[1:2, 5], ax)
        end
    end
    save(figure, fig)
end

# (c) one call at N = 10^4, n = 20, one task, best of 3, after a warm-up call.
function curve_time()
    s = standard(10.0, SVector(0.3, 0.2), 10^4)
    for k in (1, 3, 5), ntasks in unique((1, Threads.nthreads()))
        call() = rosenstein_curve(s, k; tau = 1, w = 9, n = 20, ntasks)
        call()
        println("(c) N = 10^4, n = 20, k = $k, $ntasks tasks: $(round(minimum(@elapsed(call()) for _ in 1:3); digits = 3)) s")
    end
end

if ARGS[1] == "report"
    short_segments(); curve_time(); local_slopes(ARGS[2])
else
    export_curves(ARGS[1])
end
