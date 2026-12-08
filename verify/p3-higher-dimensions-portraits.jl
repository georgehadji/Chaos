# Study p3-higher-dimensions, stage 02 (checkpoint): portraits of the panel of scheme `systems`, one axis per cell, orbits coloured by class.
# Maps (froeschle, chain): the first 1000 iterates projected on (x_1, p_1) modulo 2 pi. Flow (henon_heiles): the first 1000 integrator steps projected on (q_2, p_2).
# Run from the repo root (verify environment, plotting stays out of the package):  julia --project=verify verify/p3-higher-dimensions-portraits.jl <panel file> <png>
using TOML, StaticArrays, Chaoslab
import CairoMakie as CM
const EX = Chaoslab.Experiments
const TWO_PI = 2 * pi
const N_PLOT = 1000
const COLORS = Dict("T" => "#0072B2", "R" => "#E69F00", "C" => "#D55E00")
panel, png = ARGS
occursin("/data/", replace(abspath(png), "\\" => "/")) && error("refused: $png is inside data/")
pan = TOML.parsefile(panel)
man = pan["manifest"]
orbits = [o for o in pan["orbit"] if !o["control"]]

# Iterates of one orbit, projected; maps advance with the unwrapped map and are reduced modulo 2 pi for the plot only.
function projection(o, cell)
    flow = o["system"] == "henon_heiles"
    m = EX.systems_map(Float64, o["system"], o["param"], flow ? cell["integrator"] : nothing)
    z = SVector{length(o["start"])}(Float64.(o["start"]))
    xs, ys = Float64[], Float64[]
    d = length(z) ÷ 2
    for _ in 1:N_PLOT
        flow ? (push!(xs, z[2]); push!(ys, z[d + 2])) : (push!(xs, mod(z[1], TWO_PI)); push!(ys, mod(z[d + 1], TWO_PI)))
        z = Chaoslab.Systems.forward(m, z)
    end
    return xs, ys
end

cells = man["cell_order"]
fig = CM.Figure(size = (2600, 2600), fontsize = 13)
for (n, c) in enumerate(cells)
    cell = man["cell"][c]
    r, col = fldmod1(n, 5)
    flow = cell["kind"] == "henon_heiles"
    counts = join(("$k $(count(o -> o["cell"] == c && o["class"] == k, orbits))" for k in ("R", "T", "C")), ", ")
    ax = CM.Axis(fig[r, col]; title = "$c (d = $(cell["d"]))", subtitle = counts, subtitlesize = 11,
                 xlabel = flow ? "q2" : "x1 mod 2π", ylabel = flow ? "p2" : "p1 mod 2π")
    flow || CM.limits!(ax, 0, TWO_PI, 0, TWO_PI)
    for cls in ("C", "T", "R")
        for o in orbits
            (o["cell"] == c && o["class"] == cls) || continue
            xs, ys = projection(o, cell)
            CM.scatter!(ax, xs, ys; markersize = 1.2, color = (COLORS[cls], 0.5))
        end
    end
end
CM.Legend(fig[5, 3:5], [CM.MarkerElement(color = COLORS[k], marker = :circle) for k in ("R", "T", "C")], ["R regular", "T weak", "C strong"]; orientation = :horizontal)
CM.save(png, fig)
println("portraits: ", png, " (", length(cells), " cells, ", length(orbits), " orbits)")
