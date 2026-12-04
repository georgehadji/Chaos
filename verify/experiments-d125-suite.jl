# Stage 04 verification of module experiments, Amendments D125 and D126: fresh run of the (S) test files, one verbose testset per file.
# Run from the repo root:  julia --project=verify -t 4 --check-bounds=yes verify/experiments-d125-suite.jl
# The helper files are the package suite's own; nothing is written under data/ (the golden file reads workspaces/study only).
using Test, Chaoslab, StaticArrays, StableRNGs, TOML, SHA, Printf
const ROOT = dirname(@__DIR__)
const TDIR = joinpath(ROOT, "test", "experiments")
println("# experiments D125/D126 suite run, julia $(VERSION), threads $(Threads.nthreads()), bounds $(Base.JLOptions().check_bounds)")
for f in ("ex_helpers.jl", "ex_run_helpers.jl", "ex_d86_helpers.jl", "ex_d94_helpers.jl", "ex_d125_helpers.jl", "ex_d125_ref.jl", "ex_d125_golden_fn.jl")
    include(joinpath(TDIR, f))
end
# ex_small_run lives in the package suite's ex_store.jl (a testset file, not a helper file); its definition is copied here unchanged for ex_d125_store.jl line 154
const EX_SMALL = Dict{String, Any}()
function ex_small_run(tag::AbstractString; kind::Symbol = :small, threads::Integer = 4, hooks = nothing, kw...)
    return get!(EX_SMALL, tag) do
        fx = ex_fix(kind)
        store = ex_store("small-$tag")
        res = hooks === nothing ? ex_campaign(fx; store = store, threads = threads, kw...) :
                                  ex_campaign(fx; store = store, threads = threads, hooks = hooks, kw...)
        (; fx, store, res, plan = ex_plan(fx))
    end
end
const FILES = ["ex_d125_a.jl", "ex_d125_grammar.jl", "ex_d125_panel.jl", "ex_d125_items.jl", "ex_d125_est.jl", "ex_d125_store.jl", "ex_d125_fix3.jl", "ex_d125_fix4.jl", "ex_d125_fix5.jl", "ex_d125_fix6.jl", "ex_d125_fix7.jl", "ex_d125_fix8.jl", "ex_d126_bounds.jl"]
SEL = filter(!isempty, split(get(ENV, "EXV_FILES", ""), ","))
@testset verbose = true "D125 and D126 files" begin
    for f in FILES
        isempty(SEL) || f in SEL || continue
        t0 = time()
        @testset verbose = true "$f" begin
            include(joinpath(TDIR, f))
        end
        @printf("# file %s took %.1f s\n", f, time() - t0)
        flush(stdout)
    end
end
