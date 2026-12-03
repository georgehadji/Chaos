# Stage 04, Amendment D126, criterion D126d (V): the K24 calibration repeated on verify-only starts with the study's cells at full size, up to N_1 = 2^20.
# Run from the repo root:  EXV_NSTART=60 julia --project=verify -t 23 --check-bounds=no verify/experiments-d125-calib.jl
# Cells: the 12 cells of the draft preregistration "Systems and cells" (Y3-a, Y3-b, Y4-N{2..5}-{w,s}, F3-E8, F3-E12; KahanLi 8, step 1/20) and the controls of its "Panel".
# Starts: seeds EX_SEED + 67000 + j (disjoint from the package seeds 63000..64299 and the stage 02 calibration block 65000). Method L5 (k = d) of the lower layers.
# Output (stdout and EXV_CSV): CALIB lines  <cell> | N | starts | worst C | bound constant | worst ratio to the bound | verdict ; rows of the CSV for the plot.
using Test, Chaoslab, StaticArrays, StableRNGs, TOML, SHA, Printf, LinearAlgebra
const TDIR = joinpath(dirname(@__DIR__), "test", "experiments")
for f in ("ex_helpers.jl", "ex_run_helpers.jl", "ex_d86_helpers.jl", "ex_d94_helpers.jl", "ex_d125_helpers.jl")
    include(joinpath(TDIR, f))
end
const NSTART = parse(Int, get(ENV, "EXV_NSTART", "60"))
const NS = parse.(Int, split(get(ENV, "EXV_NLIST", "1024,4096,16384,65536,262144,1048576"), ","))
const CSV = open(get(ENV, "EXV_CSV", "d126d.csv"), "w")
const LK = ReentrantLock()
const PAIRC, CTLC = D126_PAIR_CONST, D126_CTL_CONST
println(CSV, "kind,cell,N,starts,worst_C,worst_ratio,bound_const")
say(s) = (lock(LK) do; println(s); flush(stdout); end)

ymap(mus) = begin
    d = 2 * length(mus); A = zeros(d, d)
    setprecision(BigFloat, 256) do
        for (i, m) in enumerate(mus)
            A[2i-1:2i, 2i-1:2i] .= Float64.(Chaoslab.Experiments.hyperbolic_block(BigFloat, log(d125_big(m))))
        end
    end
    Chaoslab.LinearSymplecticMap(Chaoslab.SMatrix{d, d, Float64}(A))
end
kl = Dict{String, Any}("method" => "KahanLi", "scheme" => "8", "step" => "0.05")
cells = Any[("Y3-a", 4, () -> d125_system("froeschle", ["0.5", "0.1", "0.001"], Float64), 1.0, nothing),
            ("Y3-b", 4, () -> d125_system("froeschle", ["2.0", "0.5", "0.1"], Float64), 1.0, nothing)]
for n in 2:5, (tag, K, e) in (("w", "0.5", "0.1"), ("s", "3.0", "0.2"))
    push!(cells, ("Y4-N$n-$tag", 2n, () -> d125_system("chain", [string(n), K, e, "open"], Float64), 1.0, nothing))
end
push!(cells, ("F3-E8", 4, () -> d125_flow_map(kl, Float64), 0.05, ("1/8", 0.5)), ("F3-E12", 4, () -> d125_flow_map(kl, Float64), 0.05, ("1/12", 0.45)))
controls = Any[("y5-d4", () -> ymap(["3", "5/2"]), d125_exact_y5(["3", "5/2"])), ("y5-d10", () -> ymap(["2", "3/2", "4", "5/2", "3"]), d125_exact_y5(["2", "3/2", "4", "5/2", "3"])),
               ("chain-N3-K1.5", () -> d125_system("chain", ["3", "1.5", "0", "open"], Float64), d125_exact_chain_origin(3, "1.5")),
               ("chain-N3-K0", () -> d125_system("chain", ["3", "0", "0", "open"], Float64), zeros(6))]

function starts_of(name, d, ef)
    rng = StableRNG(EX_SEED + 67000 + sum(codeunits(name)))
    out = Vector{Vector{Float64}}()
    while length(out) < NSTART
        if ef === nothing
            push!(out, [2pi * rand(rng) for _ in 1:d])
        else
            E, w = ef
            q2 = w * (2rand(rng) - 1); p2 = w * (2rand(rng) - 1)
            z, st = Chaoslab.energy_start(Chaoslab.HenonHeilesFlow(), d125_f64(E), q2, p2)
            st === :ok && push!(out, Float64.(collect(z)))
        end
    end
    return out
end

bound_pair(d, N, h) = PAIRC / (N * h) + 64 * d * EX_EPS                  # D126 item 1 with the rounding term at its lower bound (as the package test)
bound_ctl(d, N, h, ex) = CTLC / (N * h) + 64 * d * EX_EPS * max(1.0, abs(ex))

t00 = time()
for (name, d, sf, h, ef) in cells
    xs = starts_of(name, d, ef)
    res = zeros(length(NS), NSTART, 2)                                   # pair (per unit), ratio
    for (iN, N) in enumerate(NS)
        Threads.@threads :dynamic for j in 1:NSTART
            sys = sf()
            lam = d125_lambda(sys, xs[j], N, "L5", d, EX_SEED + 67000 + j, j) ./ h
            pair = maximum(abs(lam[i] + lam[d + 1 - i]) for i in 1:(d ÷ 2))
            res[iN, j, 1] = pair * N * h; res[iN, j, 2] = pair / bound_pair(d, N, h)
        end
        wC, wR = maximum(res[iN, :, 1]), maximum(res[iN, :, 2])
        say(@sprintf("D126d | pairing %s | N = %d | starts %d | worst C_pair %.4g | worst ratio to bound %.4g | const %g | %s", name, N, NSTART, wC, wR, PAIRC, wR < 1 ? "PASS" : "FAIL"))
        println(CSV, "pair,$name,$N,$NSTART,$wC,$wR,$PAIRC"); flush(CSV)
    end
end
say(@sprintf("# pairing section %.1f s", time() - t00)); t01 = time()
for (name, sf, ex) in controls
    d = length(ex)
    for (m, k) in (("L5", d), ("L1", 1))
        for N in NS
            wC = zeros(NSTART); wR = zeros(NSTART)
            Threads.@threads :dynamic for j in 1:NSTART
                lam = d125_lambda(sf(), zeros(d), N, m, k, EX_RUN_SEED, j)
                wC[j] = maximum(abs(lam[i] - ex[i]) for i in 1:k) * N
                wR[j] = maximum(abs(lam[i] - ex[i]) / bound_ctl(d, N, 1.0, ex[i]) for i in 1:k)
            end
            say(@sprintf("D126d | control %s %s | N = %d | frames %d | worst C_ctl %.4g | worst ratio to tolerance %.4g | const %g | %s", name, m, N, NSTART, maximum(wC), maximum(wR), CTLC, maximum(wR) < 1 ? "PASS" : "FAIL"))
            println(CSV, "ctl,$name-$m,$N,$NSTART,$(maximum(wC)),$(maximum(wR)),$CTLC"); flush(CSV)
        end
    end
end
say(@sprintf("# control section %.1f s, total %.1f s", time() - t01, time() - t00)); close(CSV)
