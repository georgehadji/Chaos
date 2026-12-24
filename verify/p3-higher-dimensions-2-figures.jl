# Study p3-higher-dimensions-2, stage 04: figures F1 to F4 of the Analysis plan, drawn from the data sections of the tables file (the analysis draws no figure, reading P150).
# Nothing is recomputed. Run from the repo root (verify environment):  julia --project=verify verify/p3-higher-dimensions-2-figures.jl
import CairoMakie as CM
const OUT = joinpath(dirname(@__DIR__), "workspaces", "study", "stages", "04-analyze", "output")
const LINES = readlines(joinpath(OUT, "p3-higher-dimensions-2-tables.md"))
const SETS = (("R", "#0072B2"), ("W", "#E69F00"), ("S", "#D55E00"))

# rows of the data table under the heading that starts with `## <name> ` (header and separator dropped)
function rows(name)
    i = findfirst(startswith("## $name "), LINES)
    i === nothing && error("no section $name")
    out = Vector{Vector{String}}()
    for l in LINES[i+1:end]
        startswith(l, "## ") && break
        startswith(l, "|") && push!(out, String.(strip.(split(strip(l, '|'), '|'))))
    end
    return out[3:end]
end
num(s) = s == "-" ? NaN : parse(Float64, s)
save(name, fig) = CM.save(joinpath(OUT, "p3-higher-dimensions-2-fig-$name.pdf"), fig)
setlegend(pos) = CM.Legend(pos, [CM.LineElement(color = c, linewidth = 2) for (_, c) in SETS], [s for (s, _) in SETS], "set")

# F1: one orbit per class and cell. All members; the lines of the QR members lie on each other (H1a), so members differ by line style only.
f1 = rows("F1")
cells = unique(getindex.(f1, 1))
fig = CM.Figure(size = (1250, 260 * length(cells)), fontsize = 12)
styles = Dict("L1" => :dot, "L3" => :solid, "L4" => :dash, "L4b" => :dashdot, "L5" => :dashdotdot)
for (r, c) in enumerate(cells), (k, (s, col)) in enumerate(SETS)
    d = [x for x in f1 if x[1] == c && x[2] == s]
    if isempty(d)
        CM.Label(fig[r, k], "$c, set $s: no orbit"; color = :gray50, tellwidth = false, tellheight = false)
        continue
    end
    ax = CM.Axis(fig[r, k]; xscale = log10, title = "$c, set $s, orbit $(d[1][3])", xlabel = r == length(cells) ? "n (steps)" : "", ylabel = k == 1 ? "λ_i(n)" : "")
    for m in unique(getindex.(d, 4))
        e = [x for x in d if x[4] == m]
        n = parse.(Float64, getindex.(e, 5)); L = [parse.(Float64, split(x[6])) for x in e]
        for i in eachindex(L[1])
            CM.lines!(ax, n, getindex.(L, i); color = (col, 0.7), linestyle = styles[m], linewidth = 1)
        end
    end
end
CM.Legend(fig[length(cells)+1, 1:3], [CM.LineElement(color = :black, linestyle = styles[m]) for m in ("L1", "L3", "L4", "L4b", "L5")], ["L1 (λ_1 only)", "L3", "L4", "L4b", "L5"]; orientation = :horizontal, tellwidth = false)
save("F1", fig)

# F2: (a, b) deviation d(A) of the set mean from the reference arm, by step and method; (c) bias of the continuous QR against h
f2 = rows("F2")
fig = CM.Figure(size = (1250, 400), fontsize = 13)
step(s) = parse(Int, match(r"1/(\d+)", s)[1])
for (k, s) in enumerate(("W", "S"))
    local ax = CM.Axis(fig[1, k]; title = "F2: integrator deviation, set $s of F3", xlabel = "step h", ylabel = "d(A) with interval",
        xscale = log10, xticks = ([1 / 40, 1 / 20, 1 / 10], ["1/40", "1/20", "1/10"]))
    CM.hlines!(ax, [0]; color = :gray60, linestyle = :dash)
    for (j, (m, col)) in enumerate((("Leapfrog", "#D55E00"), ("PEFRL", "#009E73"), ("KahanLi", "#0072B2")))
        d = [x for x in f2 if x[1] == s && x[2] == "d" && startswith(x[3], m)]
        m == "Leapfrog" && append!(d, [[x[1], x[2], "Leapfrog,DKD,1/10", x[4:end]...] for x in f2 if x[1] == s && x[2] == "d" && x[3] == "all"])   # d(all) is the arm S2 at 1/10 (A1, item 3)
        h = [1 / step(x[3]) for x in d] .* 1.06^(j - 2)
        v, lo, hi = (num.(getindex.(d, q)) for q in 4:6)
        CM.rangebars!(ax, h, lo, hi; color = col, whiskerwidth = 6)
        CM.scatter!(ax, h, v; color = col, label = m)
    end
    k == 1 && CM.axislegend(ax; position = :lt, framevisible = false)
end
ax = CM.Axis(fig[1, 3]; title = "F2: bias of the continuous QR at T_c = 125", xlabel = "step h", ylabel = "median b_q(h)", xscale = log10, yscale = log10, xticks = ([1 / 40, 1 / 20, 1 / 10], ["1/40", "1/20", "1/10"]))
sets2 = [s for s in unique(getindex.(f2, 1)) if any(x -> x[1] == s && x[2] == "b_2", f2)]
cols = Dict("R" => "#0072B2", "W" => "#E69F00", "S" => "#D55E00", "U" => "#999999", "all" => "#000000")
for s in sets2, (q, mk) in (("b_2", :circle), ("b_4", :utriangle))
    d = sort([x for x in f2 if x[1] == s && x[2] == q && !occursin("reported", x[3])]; by = x -> -step(x[3]))
    CM.scatterlines!(ax, [1 / step(x[3]) for x in d], num.(getindex.(d, 4)); color = get(cols, s, "#000000"), marker = mk, label = "$s, order $(q[3])")
end
CM.axislegend(ax; position = :rb, framevisible = false, labelsize = 10, nbanks = 2)
save("F2", fig)

# F3: GALI_k(n), median with the 5 to 95 percent band, and the slope predicted for a regular orbit on a 2-torus
f3 = rows("F3")
fams = ("Y3", "Y4", "F3")
fig = CM.Figure(size = (1150, 950), fontsize = 13)
for (r, fam) in enumerate(fams), k in 2:4
    local ax = CM.Axis(fig[r, k-1]; xscale = log10, yscale = log10, title = "GALI_$k, $fam" * (fam == "Y4" ? " (all N)" : ""), xlabel = r == 3 ? "n (steps)" : "", ylabel = k == 2 ? "median, 5 to 95 %" : "", limits = (1, nothing, 1e-16, 10))
    CM.vspan!(ax, 100, 1000; color = (:gray60, 0.2))                        # slope window of H3c
    for (s, col) in SETS
        d = [x for x in f3 if x[1] == fam && x[2] == s && x[3] == string(k)]
        isempty(d) && continue
        n = num.(getindex.(d, 4)); lo, md, hi = (max.(num.(getindex.(d, q)), 1e-16) for q in 6:8)
        CM.band!(ax, n, lo, hi; color = (col, 0.15))
        CM.lines!(ax, n, md; color = col, linewidth = 1.6)
        if s == "R" && k > 2
            j = argmin(abs.(n .- 1e3)); p = -2.0 * (k - 2)
            x = [30.0, 1e5]; y = md[j] .* (x ./ n[j]) .^ p
            CM.lines!(ax, x, max.(y, 1e-16); color = :black, linestyle = :dash, linewidth = 1)
        end
    end
end
setlegend(fig[1:3, 4])
CM.Label(fig[4, 1:3], "grey: slope window [100, 1000] of H3c; dashed: predicted slope -2(k - 2), drawn through the median of R at n = 1000"; tellwidth = false)
save("F3", fig)

# F4: empirical distribution functions of theta_min
f4 = rows("F4")
cells = unique(getindex.(f4, 1))
fig = CM.Figure(size = (1150, 250 * cld(length(cells), 4)), fontsize = 12)
for (i, c) in enumerate(cells)
    r, k = fldmod1(i, 4)
    local ax = CM.Axis(fig[r, k]; title = c, xlabel = "log10 θ_min", ylabel = k == 1 ? "share below" : "", limits = (-6, 0.2, 0, 1))
    for (s, col) in SETS
        d = [x for x in f4 if x[1] == c && x[2] == s]
        isempty(d) || CM.lines!(ax, num.(getindex.(d, 3)), num.(getindex.(d, 4)); color = col, linewidth = 1.6)
    end
end
setlegend(fig[1:cld(length(cells), 4), 5])
save("F4", fig)
println("F1 $(length(f1)) rows, F2 $(length(f2)), F3 $(length(f3)), F4 $(length(f4)); 4 figures written")
