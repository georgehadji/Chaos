# Study moon-obliquity-epochs, stage 04: figures F1 and F2 from <slug>-zones.tsv; recomputes no orbit.
#   julia --project=verify verify/moon-obliquity-epochs-figures.jl <directory of the zones table> <output directory>
using CairoMakie, DelimitedFiles
const SLUG = "moon-obliquity-epochs"
const BEAT = 1296000 / (26.348 - 18.848) / 1000        # kyr
dir, out = ARGS
d = readdlm(joinpath(dir, "$SLUG-zones.tsv"), '\t')
t = Dict(string(d[1, j]) => d[2:end, j] for j in axes(d, 2))
pick(k, case, psi) = Float64.(t[k][(t["run"] .== "epochs") .& (string.(t["case"]) .== case) .& (t["psi0"] .== psi)])
const BLUE, ORANGE = "#0072B2", "#D55E00"
set_theme!(Theme(fontsize = 11, Axis = (xgridvisible = false, ygridvisible = false)))

f = Figure(size = (640, 520))        # bands: the tolerance of the rule for each edge; no rule for the lower edge at 1.6 and for 1.0
for (i, (case, title, lo, up)) in enumerate((("moon", "With the Moon", (55, 65), (85, 95)), ("1.0", "No Moon, spin 1.0", nothing, nothing),
                                            ("1.22", "No Moon, spin 1.22", (0, 5), (75, 90)), ("1.6", "No Moon, spin 1.6", nothing, (80, 90))))
    a = Axis(f[fldmod1(i, 2)...]; title, xlabel = "start (Myr from J2000)", ylabel = "edge of the main zone (deg)")
    for (k, band, c, m) in (("upper", up, ORANGE, :utriangle), ("lower", lo, BLUE, :circle))
        band === nothing || hspan!(a, band...; color = (c, 0.15))
        scatter!(a, pick("epoch", case, 0) ./ 1000, pick(k, case, 0); color = c, marker = m, markersize = 6, label = "$k edge")
    end
    xlims!(a, -14.4, 0); ylims!(a, -3, 130)
    i == 1 && axislegend(a; position = :lt, framevisible = false, orientation = :horizontal)
end
save(joinpath(out, "$SLUG-fig-F1.pdf"), f)

f = Figure(size = (640, 480))
for (i, psi) in enumerate((0, 90, 180, 270))
    a = Axis(f[fldmod1(i, 2)...]; title = "initial angle $psi deg", xlabel = "phase of the 172.8 kyr beat (deg)", ylabel = "entry above 25 deg (deg)", xticks = 0:90:360)
    y = pick("entry25", "1.6", psi); x = 360 .* mod.(pick("epoch", "1.6", psi) ./ BEAT, 1)
    scatter!(a, x, y; color = :black, markersize = 6); xlims!(a, 0, 360); ylims!(a, 0, 46)
    any(isnan, y) && text!(a, 10, 42; text = "no entry: $(count(isnan, y)) epochs")
end
save(joinpath(out, "$SLUG-fig-F2.pdf"), f)
