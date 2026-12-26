# Study moon-obliquity, stage 04: figures F1 to F5 from the run tables; recomputes no orbit.
#   julia --project=verify verify/moon-obliquity-figures.jl <run directory> <output directory>
using CairoMakie, DelimitedFiles
run_dir, out = ARGS
load(name) = (d = readdlm(joinpath(run_dir, "moon-obliquity-$name.tsv"), '\t'); Dict(string(d[1, j]) => d[2:end, j] for j in axes(d, 2)))
pick(t, m, k) = Float64.(t[k][m])
const BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"
set_theme!(Theme(fontsize = 11, Axis = (xgridvisible = false, ygridvisible = false)))

grid = load("grid")
for (fig, case, title) in (("F1", "moon", "With the Moon"), ("F2", "1.22", "Without the Moon, spin rate 1.22"), ("F3", "1.6", "Without the Moon, spin rate 1.6"),
                           ("F4", "1.0", "Without the Moon, present spin rate"))
    m = (grid["run"] .== "base") .& (string.(grid["case"]) .== case); e = pick(grid, m, "eps0")
    f = Figure(size = (430, 520))
    a = Axis(f[1, 1]; ylabel = "p (arcsec/yr)", title = title); b = Axis(f[2, 1]; xlabel = "initial obliquity (deg)", ylabel = "obliquity in 18 Myr (deg)")
    scatter!(a, e, pick(grid, m, "p1"); markersize = 2, color = :black)
    for (k, c) in (("max", ORANGE), ("mean", :black), ("min", BLUE))
        scatter!(b, e, pick(grid, m, k); markersize = 2, color = c)
    end
    linkxaxes!(a, b); hidexdecorations!(a; ticks = false); xlims!(b, 0, 125); ylims!(b, 0, 130)
    case == "moon" ? ylims!(a, -35, 60) : ylims!(a, -20, 30)
    axislegend(b, [MarkerElement(marker = :circle, markersize = 7, color = c) for c in (ORANGE, :black, BLUE)], ["max", "mean", "min"]; position = :lt, framevisible = false)
    save(joinpath(out, "moon-obliquity-fig-$fig.pdf"), f)
end

long = load("long"); f = Figure(size = (430, 300))
ax = Axis(f[1, 1]; xlabel = "initial obliquity (deg)", ylabel = "largest obliquity in 249.9 Myr (deg)")
hlines!(ax, [60, 85]; color = :gray, linestyle = :dash, linewidth = 0.8)
for (case, c, mk) in (("moon", :black, :circle), ("1.0", GREEN, :diamond), ("1.22", BLUE, :utriangle), ("1.6", ORANGE, :xcross))
    m = string.(long["case"]) .== case
    scatter!(ax, pick(long, m, "eps0"), pick(long, m, "max"); color = c, marker = mk, markersize = 5, label = case == "moon" ? "with the Moon" : "no Moon, $case")
end
ylims!(ax, 0, 95); Legend(f[1, 2], ax; framevisible = false)
save(joinpath(out, "moon-obliquity-fig-F5.pdf"), f)
