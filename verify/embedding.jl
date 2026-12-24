# Stage 04 of module embedding. Writes the series and the library's results for the independent oracle verify/embedding-oracle.py.
#   julia --project=verify -t 4 verify/embedding.jl <out dir>           criteria 10 and 12
#   julia --project=verify -t 8 verify/embedding.jl report <figure>     criterion 13: finite-N shares, run time, figure
# Raw little-endian Float64 and Int64 files; indices are written 0-based, as in the spec.
using Chaoslab, StaticArrays, StableRNGs
using CairoMakie

function quadratic(N)
    a, b, out = 0.1, 0.1, Float64[]
    for i in 1:N+200
        a, b = b, 1 - 1.4 * b^2 + 0.3 * a
        i > 200 && push!(out, b)
    end
    return out
end

function standard(K, N)
    z, out = SVector(0.3, 0.2), Float64[]
    for _ in 1:N
        z = forward(StandardMap(K), z)
        push!(out, sin(z[1]) + 0.6 * cos(z[1]))
    end
    return out
end

shares(s, w; r_tol = 15, a_tol = 2) = false_neighbours(s; tau = 1, w, kmax = 6, r_tol, a_tol, p = 0.01)

function export_results(dir, N = 10^4)
    mkpath(dir)
    omega = 2pi * (sqrt(5) - 1) / 2
    series = ["quadratic" => quadratic(N), "cosine" => cos.(omega .* (0:N-1) .+ 0.4),
              "noise" => rand(StableRNG(20261012), N), "standard-2" => standard(2.0, N), "standard-10" => standard(10.0, N)]
    open(joinpath(dir, "shares.txt"), "w") do io
        for (name, s) in series
            write(joinpath(dir, "$name.f64"), s)
            for w in (0, 20)
                f = shares(s, w)
                for k in 1:6
                    nb = nearest_neighbours(s, k; tau = 1, w, L = N - k)
                    write(joinpath(dir, "$name-w$w-k$k.i64"), nb.index .- 1)
                    write(joinpath(dir, "$name-w$w-k$k.f64"), nb.distance)
                    println(io, join((name, w, k, f.n[k], f.share[k], f.share_ratio[k], f.share_size[k]), ' '))
                end
            end
        end
    end
    println("wrote $(length(readdir(dir))) files, $(Threads.nthreads()) threads")
end

function report(figure)
    fig = Figure(size = (900, 380))
    shares(standard(2.0, 100), 0)
    for (c, K) in enumerate((2.0, 10.0))
        ax = Axis(fig[1, c]; title = "standard map, K = $K", xlabel = "embedding dimension k", ylabel = "share of false neighbours", yscale = log10)
        for (N, marker) in ((10^3, :circle), (10^4, :utriangle), (10^5, :rect))
            s = standard(K, N)
            t = @elapsed f = shares(s, 0)
            println("K = $K  N = $N  F(k) = ", round.(f.share; sigdigits = 3), "  first test alone ", round.(f.share_ratio; sigdigits = 3),
                    "  selected ", f.dimension, "  $(round(t; digits = 2)) s on $(Threads.nthreads()) threads")
            # a share of 0 cannot be drawn on the log axis: it is drawn at half a vector
            scatterlines!(ax, 1:6, max.(f.share, 0.5 ./ f.n); marker, label = "N = 10^$(round(Int, log10(N)))")
        end
        hlines!(ax, 0.01; color = :gray, linestyle = :dash)
        axislegend(ax; position = :lb)
    end
    save(figure, fig)
end

ARGS[1] == "report" ? report(ARGS[2]) : export_results(ARGS[1])
