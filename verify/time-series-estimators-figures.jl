# Study time-series-estimators, stage 04: figures F1 to F4. F1, F2 and F4 draw the tables and decisions and recompute no estimate.
#   julia -t 8 --project=verify verify/time-series-estimators-figures.jl <data directory> <output directory>
# Run verify/time-series-estimators-tables.py first: it writes the decisions. The run stored no curves, so F3 computes those of four
# series again and stops if their estimates are not the ones of the run.
push!(LOAD_PATH, normpath(joinpath(@__DIR__, "..")))      # JSON is a dependency of the root project only
using CairoMakie, DelimitedFiles
include(x -> Meta.isexpr(x, :if) ? nothing : x, joinpath(@__DIR__, "time-series-estimators.jl"))    # without its last line, the command line
const DATA, OUT = ARGS
const BLUE, ORANGE, GREEN, PINK, GRAY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#777777"
const TITLE = Dict("wolf" => "Wolf", "rosenstein" => "Rosenstein", "kantz" => "Kantz", "eckmann-ruelle" => "Eckmann-Ruelle")
const FIT = JSON.parsefile(joinpath(ROOT, "workspaces/study/stages/01-design/references/$SLUG-settings.json"))["all"]
set_theme!(Theme(fontsize = 11, Axis = (xgridvisible = false, ygridvisible = false, topspinevisible = false, rightspinevisible = false)))
savefig(name, f) = save(joinpath(OUT, "$SLUG-fig-$name.pdf"), f)
load(part) = (d = readdlm(joinpath(DATA, "$SLUG-$part.tsv"), '\t', String); [NamedTuple{Symbol.(Tuple(d[1, :]))}(Tuple(d[i, :])) for i in 2:size(d, 1)])
num(x) = parse(Float64, x)

rows = map(filter(r -> r.set in ("M", "S") && r.sticky == "0", load("run-accuracy"))) do r
    lambda, estimate, N, noise = num(r.lambda_T), num(r.estimate), parse(Int, r.N), num(r.noise)
    (; r.set, K = num(r.cell), N, noise, r.method, lambda, estimate, e = isnan(estimate) ? 1.0 : min(1.0, abs(estimate - lambda) / lambda),
     A = -log(sqrt(1 / N + noise^2)) / lambda)
end

let f = Figure(size = (820, 430))      # F1: estimate against lambda_T at N = 8192
    for (j, m) in enumerate(METHODS), (i, noise) in enumerate((0.0, 0.03))
        a = Axis(f[i, j]; title = i == 1 ? TITLE[m] : "", xlabel = i == 2 ? "lambda_T (per step)" : "", ylabel = j == 1 ? "estimate, noise $noise" : "")
        band!(a, [0, 1.6], [0, 1.2], [0, 2.0]; color = (:black, 0.07)); lines!(a, [0, 1.6], [0, 1.6]; color = GRAY, linewidth = 1)
        for (set, colour, mark) in (("M", BLUE, :circle), ("S", ORANGE, :rect))
            x = filter(r -> r.method == m && r.noise == noise && r.N == NMAX && r.set == set, rows); gone = isnan.(getfield.(x, :estimate))
            scatter!(a, [r.lambda for r in x[.!gone]], [r.estimate for r in x[.!gone]]; color = (colour, 0.7), marker = mark, markersize = 5)
            scatter!(a, [r.lambda for r in x[gone]], fill(-0.06, count(gone)); color = colour, marker = :vline, markersize = 7)
        end
        a.xticks = 0:0.5:1.5; xlims!(a, 0, 1.6); ylims!(a, -0.12, 1.7); hidexdecorations!(a; ticks = false, label = false, ticklabels = i == 1); hideydecorations!(a; ticks = false, label = false, ticklabels = j > 1)
    end
    Legend(f[3, 1:4], [MarkerElement(color = BLUE, marker = :circle), MarkerElement(color = ORANGE, marker = :rect), MarkerElement(color = :black, marker = :vline), PolyElement(color = (:black, 0.07))],
           ["set M", "set S", "abstention", "within 25 percent of lambda_T"]; orientation = :horizontal, framevisible = false)
    savefig("F1", f)
end

let f = Figure(size = (820, 270)), Ks = sort(unique(r.K for r in rows)), ramp = ["#9ecae1", "#6baed6", "#3182bd", "#08519c", "#08264d"]     # F2: e against A
    for (j, m) in enumerate(METHODS)
        a = Axis(f[1, j]; title = TITLE[m], xlabel = "A (steps)", ylabel = j == 1 ? "relative error e" : "", xscale = log10, xticks = [2, 5, 10, 20])
        x = filter(r -> r.method == m, rows)
        scatter!(a, [r.A for r in x], [r.e for r in x]; color = ("#999999", 0.25), markersize = 2, rasterize = 4)
        hlines!(a, 0.25; color = GRAY, linestyle = :dash); vlines!(a, FIT["limits"][m]["A"]; color = :black, linestyle = :dot)
        for (K, colour) in zip(Ks, ramp)
            cell = [filter(r -> r.K == K && r.N == N && r.noise == noise, x) for N in LENGTHS for noise in NOISES]
            scatter!(a, [median(r.A for r in c) for c in cell], [median(r.e for r in c) for c in cell]; color = colour, markersize = 8, strokecolor = :white, strokewidth = 0.8)
        end
        ylims!(a, -0.03, 1.05); hideydecorations!(a; ticks = false, label = false, ticklabels = j > 1)
    end
    Legend(f[2, 1:4], [[MarkerElement(color = c, marker = :circle) for c in ramp]; MarkerElement(color = "#999999", marker = :circle, markersize = 4); LineElement(color = GRAY, linestyle = :dash); LineElement(color = :black, linestyle = :dot)],
           [["K = $K" for K in Ks]; "one series"; "success limit 0.25"; "limit A_c"]; orientation = :horizontal, framevisible = false)
    savefig("F2", f)
end

let f = Figure(size = (820, 480)), stored = load("run-labels")     # F3: first orbit of M at K = 2.3, its surrogate, first series of N2 and N3
    orbit1 = draw(2.3, :chaotic, 40, PANEL.seed, 1, 2).orbits[1]
    series(set, clean, id, number, cell) = (; set, clean, id, unit = randn(stream(PANEL.seed, number, cell, id, 2), NMAX))
    items = (series("M", orbit1.s, orbit1.id, 1, 2), series("N2", phase_noise(10.0, stream(PANEL.seed, 5, 1, 1, 1)), 1, 5, 1), series("N3", random_kicks(2.3, stream(PANEL.seed, 6, 2, 1, 1)), 1, 6, 2))
    cellname = Dict("M" => "2.3", "N2" => "10.0", "N3" => "2.3")
    for (i, m) in enumerate(("rosenstein", "kantz")), (l, N) in enumerate(LENGTHS)
        c = GRID[m][Int(FIT["settings"][m][string(N)])]
        a = Axis(f[i, l]; title = i == 1 ? "N = $N" : "", xlabel = i == 2 ? "steps" : "", ylabel = l == 1 ? "$(TITLE[m]): S(i) - S(0)" : "")
        function curve!(s, w, colour, style)
            S = (m == "rosenstein" ? rosenstein_curve(s, c.k; tau = 1, w, n = STEPS, ntasks = 1) : kantz_curve(s, c.k; tau = 1, w, n = STEPS, radius = c.radius * std(s), min_neighbours = 1, ntasks = 1)).divergence
            lines!(a, 0:STEPS, S .- S[1]; color = colour, linestyle = style, linewidth = 2)
        end
        for (it, colour, style) in zip(items, (BLUE, GREEN, PINK), (:solid, :dash, :dashdot))
            s = observed(it.clean, it.unit, N, LABEL_NOISE); w = window(s); curve!(s, w, colour, style)
            old = nothing
            if N > 512
                old = only(r for r in stored if r.set == it.set && r.cell == cellname[it.set] && r.orbit == string(it.id) && r.N == string(N) && r.method == m)
                isequal(number(only(estimates(m, s, w, [c]))[1]), old.estimate) || error("$(it.set), N = $N, $m: the estimate is not the one of the run")
            end
            it.set == "M" || continue
            sur = surrogate(s, stream(PANEL.seed, 90, l, 41, 101)); curve!(sur.series, w, ORANGE, :dot)     # the first of the run: M holds 40 orbits before K = 2.3
            N == 512 || (@sprintf "%.4g" sur.error) == first(split(old.spectrum_errors, ',')) || error("N = $N: the surrogate is not the one of the run")
        end
        xlims!(a, 0, STEPS)
    end
    Legend(f[3, 1:3], [LineElement(color = c, linestyle = s, linewidth = 2) for (c, s) in ((BLUE, :solid), (ORANGE, :dot), (GREEN, :dash), (PINK, :dashdot))],
           ["chaotic orbit, K = 2.3", "its surrogate", "N2, t_c = 10", "N3, K = 2.3"]; orientation = :horizontal, framevisible = false)
    savefig("F3", f)
end

let f = Figure(size = (820, 430)), t5 = JSON.parsefile(joinpath(DATA, "$SLUG-run-decisions.json"))["T5"], sets = ("M", "R", "N1", "N2", "N3", "M-shuffled")     # F4
    for (j, m) in enumerate(METHODS), (i, N) in enumerate((2048, 8192))
        a = Axis(f[i, j]; title = i == 1 ? TITLE[m] : "", ylabel = j == 1 ? "share of series, N = $N" : "", xticks = (1:6, ["M", "R", "N1", "N2", "N3", "shuffled"]), xticklabelrotation = pi / 4)
        hlines!(a, 0.2; color = GRAY, linestyle = :dash)
        share(s, key) = only(r[key] for r in t5 if r["set"] == s && r["method"] == m && r["N"] == N)
        barplot!(a, 1:6, [share(s, "both") for s in sets]; color = BLUE, width = 0.6)
        scatter!(a, 1:6, [share(s, "(a)") for s in sets]; color = ORANGE, marker = :utriangle, markersize = 9, strokecolor = :white, strokewidth = 0.8)
        scatter!(a, 1:6, [share(s, "(b)") for s in sets]; color = :black, marker = :hline, markersize = 14)
        ylims!(a, 0, 1.06); hidexdecorations!(a; ticks = false, ticklabels = i == 1); hideydecorations!(a; ticks = false, label = false, ticklabels = j > 1)
    end
    Legend(f[3, 1:4], [PolyElement(color = BLUE), MarkerElement(color = ORANGE, marker = :utriangle), MarkerElement(color = :black, marker = :hline), LineElement(color = GRAY, linestyle = :dash)],
           ["chaos detected, (a) and (b)", "(a) above lambda_min", "(b) outside the surrogates", "0.20"]; orientation = :horizontal, framevisible = false)
    savefig("F4", f)
end
