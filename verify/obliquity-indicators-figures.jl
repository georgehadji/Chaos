# Study obliquity-indicators, stage 04: figures F1 to F3 from the tables; recomputes no orbit. F4 (exploratory) is F3 for a second run table.
#   julia --project=verify verify/obliquity-indicators-figures.jl <run table> <tables.md> <output directory> <second run table>
using CairoMakie, DelimitedFiles
path, tables, out, second = ARGS
const SLUG = "obliquity-indicators"
const BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"
const NAMES = Dict("moon" => "with the Moon", "1.0" => "no Moon, spin 1.0", "1.22" => "no Moon, spin 1.22", "1.6" => "no Moon, spin 1.6")
const CASES = ("moon", "1.0", "1.22", "1.6")
set_theme!(Theme(fontsize = 11, Axis = (xgridvisible = false, ygridvisible = false)))
d = readdlm(path, '\t'); case = string.(d[2:end, 1]); col(name, m, d = d) = Float64.(d[2:end, findfirst(==(name), d[1, :])][m])
function diffusion(m, T)
    p, p2 = col("p1_$T", m), col("p2_$T", m); n = length(p)
    return [max(abs(p[i] - p2[i]), 1 < i < n ? abs(p[i + 1] - 2p[i] + p[i - 1]) : 0.0) for i in 1:n]
end

f = Figure(size = (760, 620))   # F1: both methods at 36 Myr against the initial obliquity
for (j, c) in enumerate(CASES)
    m = case .== c; e = col("eps0", m); r, s = fldmod1(j, 2)
    g = f[r, s] = GridLayout(); a = Axis(g[1, 1]; title = NAMES[c], ylabel = "FLI", yscale = log10); b = Axis(g[2, 1]; ylabel = "diffusion (arcsec/yr)", xlabel = "initial obliquity (deg)", yscale = log10)
    scatter!(a, e, max.(col("fli_36.0", m), 0.3); markersize = 2.5, color = BLUE); hlines!(a, 12.0; color = :gray, linestyle = :dash)
    scatter!(b, e, max.(diffusion(m, "36.0"), 1e-4); markersize = 2.5, color = ORANGE); hlines!(b, 0.2; color = :gray, linestyle = :dash)
    linkxaxes!(a, b); hidexdecorations!(a; ticks = false); xlims!(b, 0, 170); ylims!(a, 0.25, 300); ylims!(b, 5e-5, 100); rowgap!(g, 4)
end
save(joinpath(out, "$SLUG-fig-F1.pdf"), f)

rows = [strip.(split(l, '|'))[2:end-1] for l in eachline(tables) if occursin(r"^\| \S+ \| (FLI|MEGNO|diffusion) \|", l)]   # F2: table T4
f = Figure(size = (640, 520)); times = [2.25, 4.5, 9.0, 18.0, 36.0]
for (j, c) in enumerate(CASES)
    r, s = fldmod1(j, 2)
    a = Axis(f[r, s]; title = NAMES[c], xscale = log2, xticks = (times, string.(times)), xlabel = "observation time (Myr)", ylabel = "balanced accuracy"); ylims!(a, 0.45, 1.02)
    hlines!(a, 0.9; color = :gray, linestyle = :dash)
    for (n, colour, mark) in (("FLI", BLUE, :circle), ("MEGNO", GREEN, :utriangle), ("diffusion", ORANGE, :rect))
        x = only(x for x in rows if x[1] == c && x[2] == n); scatterlines!(a, times, [parse(Float64, first(split(v))) for v in x[4:8]]; color = colour, marker = mark, label = n)
    end
    j == 1 && axislegend(a; position = :rb, framevisible = false)
end
save(joinpath(out, "$SLUG-fig-F2.pdf"), f)

for (name, d) in (("F3", d), ("F4", readdlm(second, '\t')))   # the largest line at low obliquity, spin 1.0
m = (string.(d[2:end, 1]) .== "1.0") .& (Float64.(d[2:end, 2]) .<= 35); e = col("eps0", m, d); local f = Figure(size = (430, 460))
a = Axis(f[1, 1]; ylabel = "largest line (arcsec/yr)"); b = Axis(f[2, 1]; ylabel = "FLI", xlabel = "initial obliquity (deg)")
hlines!(a, [17.758, 18.845]; color = :gray, linestyle = :dash)
scatter!(a, e, col("p1_36.0", m, d); markersize = 5, color = BLUE, label = "first 18 Myr"); scatter!(a, e, col("p2_36.0", m, d); markersize = 5, marker = :xcross, color = ORANGE, label = "second 18 Myr")
scatter!(b, e, col("fli_36.0", m, d); markersize = 4, color = :black); hlines!(b, 12.0; color = :gray, linestyle = :dash)
linkxaxes!(a, b); hidexdecorations!(a; ticks = false); Legend(f[0, 1], a; orientation = :horizontal, framevisible = false)
save(joinpath(out, "$SLUG-fig-$name.pdf"), f)
end
