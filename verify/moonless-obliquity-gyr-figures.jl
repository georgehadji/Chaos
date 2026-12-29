# Study moonless-obliquity-gyr, stage 04: figures F1 to F3; recomputes no orbit.
#   julia --project=verify verify/moonless-obliquity-gyr-figures.jl <data directory> <directory of the analysis tables, also the output directory>
using CairoMakie, DelimitedFiles
const SLUG = "moonless-obliquity-gyr"
const SPINS = (1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4)
const BLUE, ORANGE = "#0072B2", "#D55E00"
data, out = ARGS
rows(path) = readdlm(path, '\t'; skipstart = 1)
set_theme!(Theme(fontsize = 11, Axis = (xgridvisible = false, ygridvisible = false)))

c = rows(joinpath(out, "$SLUG-curves.tsv")); f = Figure(size = (760, 420))
for (i, s) in enumerate(SPINS)
    a = Axis(f[fldmod1(i, 4)...]; title = "spin $s", xlabel = i > 4 ? "time (Gyr)" : "", ylabel = i in (1, 5) ? "share of the starts" : "", xticks = 0:4)
    for (v, col, style) in ((60, BLUE, :solid), (85, ORANGE, :dash))
        q = c[(c[:, 1] .== v) .& (c[:, 2] .== s), :]
        band!(a, q[:, 3], q[:, 5], q[:, 6]; color = (col, 0.2)); lines!(a, q[:, 3], q[:, 4]; color = col, linestyle = style, linewidth = 2, label = "above $v deg")
    end
    xlims!(a, 0, 4.5); ylims!(a, -0.02, 1.02)
    i == 8 && Legend(f[3, 1:4], a; orientation = :horizontal, framevisible = false)
end
save(joinpath(out, "$SLUG-fig-F1.pdf"), f)

q = rows(joinpath(out, "$SLUG-solutions.tsv")); f = Figure(size = (560, 340))
a = Axis(f[1, 1]; xlabel = "spin rate (present = 1)", ylabel = "share above 85 deg in 4.5 Gyr", xticks = (1:8, collect(string.(SPINS))))
for (i, s) in enumerate(SPINS)
    y = Float64.(q[q[:, 2] .== s, 3])
    scatter!(a, i .+ range(-0.3, 0.3, length(y)), y; color = (BLUE, 0.6), markersize = 7, label = "one solution")
    lines!(a, [i - 0.35, i + 0.35], fill(sum(y) / length(y), 2); color = :black, linewidth = 2, label = "mean")
end
ylims!(a, -0.02, 1.02); axislegend(a; position = :rt, framevisible = false, merge = true)
save(joinpath(out, "$SLUG-fig-F2.pdf"), f)

files = filter(startswith("$SLUG-base-"), filter(endswith("-density.tsv"), readdir(data)))
f = Figure(size = (560, 340)); a = Axis(f[1, 1]; xlabel = "obliquity (deg)", ylabel = "share of the time per degree", title = "spin 1.22")
d = [(b = rows(joinpath(data, p)); v = Float64.(b[b[:, 1] .== 1.22, 2:end][:]); v ./ sum(v)) for p in files]
foreach(v -> lines!(a, 0.5:1:99.5, v[1:100]; color = (:gray, 0.5), linewidth = 0.7, label = "one solution"), d)
lines!(a, 0.5:1:99.5, (sum(d) ./ length(d))[1:100]; color = BLUE, linewidth = 2, label = "mean of $(length(d)) solutions")
vspan!(a, 45, 65; color = (:black, 0.06), label = "bridge of LiBatygin2014a"); axislegend(a; position = :rt, framevisible = false, merge = true)
xlims!(a, 0, 100)
save(joinpath(out, "$SLUG-fig-F3.pdf"), f)
