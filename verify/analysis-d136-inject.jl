# D136o: failure injection. Each defect is one text replacement in one hd_*.jl file, evaluated into the loaded module (the files on disk do not change); the D136 tests then run and at least
# one must fail. The testset of the refusals (inputs only) is left out: it is slow and reads no statistic.
# Run: julia --project=<test environment> -t 5 verify/analysis-d136-inject.jl [part/parts]
using Test, Chaoslab
const REPO = pwd()
const T = joinpath(REPO, "test", "analysis")
include(joinpath(T, "an_helpers.jl")); include(joinpath(T, "an_hd_helpers.jl"))
const MODULE = Chaoslab.Analysis
src(f) = replace(read(joinpath(REPO, "src", "Analysis", "hd_$f.jl"), String), "\r\n" => "\n")
# required by D136o
const DEFECTS = [
    ("wrong frame: est2 also takes the frame of est1", "reduce", "    hd_member!(get!(() -> hd_members(length(it.t), d), D, :est2), it.lyap)", "    hd_member!(get!(() -> hd_members(length(it.t), d), D, :est2), haskey(D, (:l1, it.key.name)) ? repeat(D[(:l1, it.key.name)].v, 1, size(it.lyap, 2)) : it.lyap)"),
    ("L1 used for all i in Delta_QR", "orbits", "hd_delta_qr([D[(:end, m)] for m in HD_DISCRETE])", "hd_delta_qr([D[(:end, m)][1:1] for m in HD_MEMBERS])"),
    ("per-step and per-time units swapped in the label", "rules", "lref, t = lambda_1[i], p.N_1 * h", "lref, t = lambda_1[i], p.N_1"),
    ("2 N_c as the censored value of H3b", "stats", "cens = floor(Int, ncx * p.detect_fraction)", "cens = 2 * Int(ncx)"),
    ("pooled instead of family rule: one family decides", "rules", "length(d) < min_families && return :inconclusive\n    :falsified in d && return :falsified\n    return all(==(:supported), d)", "length(d) < min_families && return :inconclusive\n    return any(==(:supported), d)"),
# further defects
    ("sets W and S swapped in H2a", "h2", "W, Sx, R = (_hd_pick(os, (x,), (:sigma_h2,)) for x in (:W, :S, :R))", "W, Sx, R = (_hd_pick(os, (x,), (:sigma_h2,)) for x in (:S, :W, :R))"),
    ("LE as a member of I_X", "orbits", "const HD_INDICATORS = (:FLI,", "const HD_INDICATORS = (:LE, :FLI,"),
    ("OFLI missing on F3", "orbits", "fam == \"F3\" ? (HD_INDICATORS..., :OFLI) : HD_INDICATORS", "HD_INDICATORS"),
    ("U starts left out of H2c", "h2", "f3 = [o for o in _hd_fam(orbits, \"F3\") if o.label !== nothing]", "f3 = [o for o in _hd_fam(orbits, \"F3\") if o.label !== nothing && o.label.rho !== :U]"),
    ("H2c read at the reported time", "h2", "pooled = _hd_h2c_set!(S, \"all\", f3, :Tc, p)", "pooled = _hd_h2c_set!(S, \"all\", f3, :Tr, p)"),
    ("m_H of H1 used in H3", "h3", "p.m_h[3]", "p.m_h[1]"),
    ("bootstrap level without m_H", "rules", "a = 0.05 / m\n", "a = 0.05\n"),
    ("weak set by criterion 1 only", "rules", "(w1 || w2 ? :W : :S)", "(w1 ? :W : :S)"),
    ("chaotic label without the threshold phi", "rules", "r >= p.chaotic_ratio && lref >= phi ? :C", "r >= p.chaotic_ratio ? :C"),
    ("agreement time: first entry instead of last", "stats", "k = findlast(!, ok)\n    k === nothing && return n[1]\n    return k == length(n) ? nothing : n[k + 1]", "k = findfirst(ok)\n    return k === nothing ? nothing : n[k]"),
    ("null arm ignored in H2b", "stats", "(d0[1] > 0 || d0[2] < 0) && return :inconclusive", "false && return :inconclusive"),
    ("d against the wrong reference arm", "h2", "const HD_REF_ARM = \"KahanLi,8,1/40\"", "const HD_REF_ARM = \"KahanLi,8,1/20\""),
    ("E_eff from the mean of absolute differences", "h2", "maximum(abs(_hd_mean([r[j] for r in s[1]])) for j in 4:8)", "maximum(_hd_mean([abs(r[j]) for r in s[1]]) for j in 4:8)"),
    ("GALI_k exponent k - 1", "stats", "a <= p.zeta / float(n)^(2 * (k - 2))", "a <= p.zeta / float(n)^(2 * (k - 1))"),
    ("undecided rows kept in H3a", "h3", "if all(_decided, r)]", "if true]"),
    ("largest agreement instead of the smallest", "h3", "_hd_amin(s) = minimum(", "_hd_amin(s) = maximum("),
    ("H3c on every N", "h3", "if o.N in p.h3c_n]", "if true]"),
    ("H3b on W instead of S", "h3", "_hd_pick(os, (:S,), _hd_vkeys(I))", "_hd_pick(os, (:W,), _hd_vkeys(I))"),
    ("RP4b rate with lambda_1 + lambda_j", "h3", "sum(lam[1] - lam[j] for j in 2:k)", "sum(lam[1] + lam[j] for j in 2:k)"),
    ("lower bound of the band rule dropped", "rules", "lo >= b[1] && hi <= b[2] ? :supported", "hi <= b[2] ? :supported"),
    ("failed clv chunk counted as data", "reduce", "if it.chunk[\"status\"] != HD_STATUS_OK && !(id in kept)", "if false"),
    ("control orbits mixed with the panel", "reduce", "(role === :controls) == ctx.panel.orbits[it.key.orbit][\"control\"] || continue", "true || continue"),
    ("b_q on the last component only", "h2", "maximum(abs.(o.d[(:hc, q, g, tag)] .- o.d[(:hc, :L5, g, tag)]))", "abs(o.d[(:hc, q, g, tag)][end] - o.d[(:hc, :L5, g, tag)][end])"),
]
const WIRE = get(ENV, "WIRE", joinpath(T, "an_hd_wiring.jl"))
const ONLY = haskey(ENV, "ONLY") ? parse.(Int, split(ENV["ONLY"], ",")) : collect(eachindex(DEFECTS))     # numbers of the defects to run
const FAST = haskey(ENV, "FAST")                                    # the tests of stage 04 alone (with the helpers of the store file)
part, parts = length(ARGS) > 0 ? parse.(Int, split(ARGS[1], "/")) : (1, 1)
put(f, text) = Base.include_string(MODULE, text, "hd_$f.jl")
# the store tests without the refusals
store_tests() = join([s for s in split(read(joinpath(T, "an_hd_store.jl"), String), r"(?m)^(?=@testset )") if !occursin(r"^@testset \"D136a(, D136b refusals| parameters)", s)])
function outcome()
    try
        redirect_stdio(stdout = devnull, stderr = devnull) do
            @testset "inject" begin
                FAST || include(joinpath(T, "an_hd_rules.jl")); include_string(Main, store_tests(), joinpath(T, "an_hd_store.jl"))
                FAST || include(joinpath(T, "an_hd_sets.jl")); FAST || include(joinpath(T, "an_hd_values.jl"))
                include(WIRE)
            end
        end
        return (0, 0)
    catch e
        e isa Test.TestSetException || rethrow()
        return (e.fail, e.error)
    end
end
t0 = time(); base = outcome()
println("no defect | failures $(base[1]), errors $(base[2]) | ", base == (0, 0) ? "PASS" : "FAIL", " | ", round(Int, time() - t0), " s"); flush(stdout)
for (k, (name, f, a, b)) in enumerate(DEFECTS)
    (k in ONLY && k % parts == part % parts) || continue
    text = src(f)
    occursin(a, text) || (println(k, " | ", name, " | text not found | FAIL"); continue)
    global t0 = time()
    put(f, replace(text, a => b)); r = outcome(); put(f, text)
    println(k, " | ", name, " | failures $(r[1]), errors $(r[2]) | ", sum(r) > 0 ? "caught" : "NOT CAUGHT", " | ", round(Int, time() - t0), " s"); flush(stdout)
end
