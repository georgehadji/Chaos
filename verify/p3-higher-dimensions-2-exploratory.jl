# Study p3-higher-dimensions-2, stage 04, EXPLORATORY (not in the frozen plan, decides nothing): why RP4 and H3c fail (E1, E2), and one borderline interval (E3).
# Reads the store, the panel file and table T12 (regular orbits); writes nothing, prints the numbers quoted in the findings.
# Run from the repo root:  julia --project=. verify/p3-higher-dimensions-2-exploratory.jl
using HDF5, Statistics, Printf, Random, TOML
using Chaoslab.Analysis: hd_label
const ROOT = dirname(@__DIR__)
const STORE = joinpath(ROOT, "data", "p3-higher-dimensions-2")
const TABLES = joinpath(ROOT, "workspaces", "study", "stages", "04-analyze", "output", "p3-higher-dimensions-2-tables.md")

# regular orbits of T12: id => (cell, slopes)
const T12 = Dict{Int, Tuple{String, Vector{Float64}}}()
let on = false
    for l in eachline(TABLES)
        startswith(l, "## ") && (on = l == "## T12 H3c")
        on || continue
        c = strip.(split(strip(l, '|'), '|'))
        length(c) == 11 && all(isdigit, c[1]) && c[3] == "2" && c[4] != "-" && (T12[parse(Int, c[1])] = (c[2], parse.(Float64, c[4:6])))
    end
end
slope(x, y) = (mx = mean(x); sum((x .- mx) .* (y .- mean(y))) / sum(abs2, x .- mx))
family(cell) = startswith(cell, "f3") ? "F3" : startswith(cell, "y3") ? "Y3" : "Y4"

gali, spec = Dict{Int, Any}(), Dict{Int, Any}()
for f in readdir(STORE; join = true)
    h5open(f, "r") do h
        a = attributes(h)
        arms, cell = read(a["arms"]), String(split(read(a["cell"]), ':')[1])
        isg = any(startswith("ind4"), arms); iss = read(a["method"]) == "L5" && any(startswith("est1"), arms)
        (isg || iss) && cell != "controls" || return
        for k in keys(h["orbits"])
            o = h["orbits"][k]
            if isg
                g = o["indicators"][only(keys(o["indicators"]))]
                gali[parse(Int, k)] = (cell = cell, t = read(o["t"]), G = hcat((read(g["GALI.gali$q"]) for q in 2:4)...))
            else
                spec[parse(Int, k)] = (cell = cell, t = read(o["t"]), L = read(o["lyap/L5"]))
            end
        end
    end
end

fit(o, k, a, b) = (i = findall(j -> a <= o.t[j] <= b && o.G[j, k] > 0, eachindex(o.t)); length(i) < 3 ? NaN : slope(log.(o.t[i]), log.(o.G[i, k])))
@assert all(((id, (c, s)),) -> all(k -> isapprox(fit(gali[id], k, 100, 1000), s[k]; atol = 1e-6), 1:3), collect(T12)) "slopes differ from T12"
println("slopes of T12 recomputed: equal for ", length(T12), " orbits\n")

println("E1. Regular orbits, N = 2: median slope of ln GALI_k (k = 2, 3, 4) and share with all three within 0.5 of 0, -2, -4, by window in steps")
for fam in ("Y3", "Y4", "F3"), (a, b) in (fam == "F3" ? ((100, 1000), (1000, 10000), (2000, 20000), (10000, 100000)) : ((100, 1000), (100, 2000), (300, 2000)))
    ids = [id for (id, (c, _)) in T12 if family(c) == fam]
    S = [[fit(gali[id], k, a, b) for k in 1:3] for id in ids]
    S = [s for s in S if all(isfinite, s)]
    ok = count(s -> all(abs.(s .- [0, -2, -4]) .<= 0.5), S)
    lo = [median(minimum(gali[id].G[(a .<= gali[id].t .<= b), k]) for id in ids) for k in 1:3]
    @printf("  %s [%6d, %6d] n = %3d  median %6.2f %6.2f %6.2f  share %.3f  median smallest GALI_4 %.1e\n", fam, a, b, length(S), (median(getindex.(S, k)) for k in 1:3)..., ok / length(S), lo[3])
end

println("\nE2. Orbits of the RP4b cells that are not in set R (rho C, and the 6 orbits with rho U, which RP4b leaves out): rate of ln GALI_k over 1e-12 < GALI_k < 1e-3 against the gap sum")
println("    ratio = measured / predicted; 'end' uses the spectrum at N_1, 'local' the finite-time spectrum at the end of the fit range")
for cells in (("y3-a", "y3-b"), ("y4-n2-w",)), k in 1:3
    R, Q, len = Float64[], Float64[], Float64[]
    for (id, g) in gali
        g.cell in cells && !haskey(T12, id) && haskey(spec, id) || continue
        # the fit range ends at the first value below 1e-12, so that the floor does not enter
        stop = something(findfirst(<(1e-12), g.G[:, k]), length(g.t) + 1) - 1
        i = [j for j in 1:stop if 1e-12 < g.G[j, k] < 1e-3]
        length(i) >= 3 || continue
        r = -slope(Float64.(g.t[i]), log.(g.G[i, k]))
        s = spec[id]; L = sort(s.L[end, :]; rev = true); m = findlast(<=(g.t[i[end]]), s.t); l = sort(s.L[m, :]; rev = true)
        gap(x) = sum(x[1] - x[j] for j in 2:k+1)
        push!(R, r / gap(L)); push!(Q, r / gap(l)); push!(len, g.t[i[end]])
    end
    q(x) = quantile(x, [0.25, 0.5, 0.75])
    @printf("  %-12s k = %d  n = %3d  end: quartiles %5.2f %5.2f %5.2f, within 30%% %.2f   local: %5.2f %5.2f %5.2f, within 30%% %.2f   median end of range %d steps\n",
            join(cells, "+"), k + 1, length(R), q(R)..., mean(abs.(R .- 1) .<= 0.3), q(Q)..., mean(abs.(Q .- 1) .<= 0.3), round(Int, median(len)))
end

println("\nE3. H2a M_W of Y3: is the lower end of the interval (threshold 0.05) sensitive to the bootstrap seed? Level 1 - 0.05/11.")
# set W of Y3 by the rule of table "Panel" (maps: h = 1), Lambda_q from the panel manifest
P = (phi_min = 1e-4, phi_factor = 3.0, regular_ratio = 3.0, chaotic_ratio = 5.0, N_1 = 1048576, t_scr = 100000, weak_growth = 0.2, weak_quantile_fraction = 0.25)
cellq = TOML.parsefile(joinpath(ROOT, "workspaces", "study", "stages", "02-panel", "output", "p3-higher-dimensions-panel.toml"))["manifest"]["cell"]
W = Set(id for (id, s) in spec if startswith(s.cell, "y3") &&
    hd_label(s.t, s.L[:, 1], 1, parse(Float64, string(cellq[s.cell]["Lambda_q"])), P).set === :W)
runs = Dict(id => Vector{Float64}[] for id in W)
for f in readdir(STORE; join = true)
    h5open(f, "r") do h
        a = attributes(h)
        startswith(read(a["cell"]), "y3") && any(startswith("est2"), read(a["arms"])) || return
        for k in keys(h["orbits"])
            id = parse(Int, k)
            id in W && push!(runs[id], (o = h["orbits"][k]; read(o["lyap/" * read(a["method"])])[findfirst(==(10000), read(o["t"])), :]))
        end
    end
end
spread(M) = maximum(i -> (x = [m[i] for m in M if length(m) >= i]; maximum(x) - minimum(x)), 1:4)
R = [spread(runs[id]) / spec[id].L[end, 1] for id in sort!(collect(W))]
@assert length(R) == 30 && isapprox(median(R), 0.127875012741; rtol = 1e-9) "M_W of Y3 differs from T6"
lower(seed, B) = (g = Xoshiro(seed); quantile([median(rand(g, R, 30)) for _ in 1:B], 0.05 / 22))
@printf("  2000000 replicates: lower end %.5f; share of 400 seeds with 10000 replicates whose lower end is >= 0.05: %.2f\n", lower(1, 2_000_000), mean(lower(s, 10_000) >= 0.05 for s in 1:400))
