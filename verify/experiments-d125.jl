# Stage 04 verification of module experiments, Amendments D125 and D126 (runner for higher-dimensional maps and flows; finite-time bounds).
# Run from the repo root, one section per process or all:  EXV_ONLY="IND" julia --project=verify -t 8 verify/experiments-d125.jl
# Sections: IND (D125m full size, O33)  EST (D125n, O34, cqr series reading R38 and E59)  FIX8 (seventh pass: D131a to D131d, R6-F1 to R6-F4)  FIX7 (sixth pass: D130a to D130d, R5-F1 to R5-F3)  FIX6 (fifth pass: D129a to D129c, R4-F1 to R4-F6)  FIX5 (fourth pass: D128a to D128c, R3-F1 to R3-F4)  FIX4 (third pass: D127a K24 ratio table, D127b, R2-F2, R2-F4, R2-F8)  FIX (second pass: H1 tau > 1, H2 vectors, H3 manifest defaults, H5 backend)  STORE (O35, HDF5.jl and h5dump)  HASH (O30)  SRC (D125u)  DOCS (D125v)
#   The (S) test files are run by experiments-d125-suite.jl, D126d by experiments-d125-calib.jl, D125w and O29 by experiments-d125-panel.jl and experiments-d125-oracle.py.
# One printed line per check:  <id> | quantity | value | bound | PASS/FAIL/INFO    Environment: EXV_V scratch folder, EXV_LOG log file (appended).
using Test, Chaoslab, StaticArrays, StableRNGs, TOML, SHA, Printf, LinearAlgebra, Statistics, HDF5
const XP = Chaoslab.Experiments
const ROOT = dirname(@__DIR__)
const TDIR = joinpath(ROOT, "test", "experiments")
const OUT = joinpath(ROOT, "workspaces", "module-build", "stages", "04-verify", "output")
const V = get(ENV, "EXV_V", raw"C:\Users\tesse\AppData\Local\Temp\claude\e067a475d5e91db2\5df15ee1-47df-4875-85bd-1bd4d7c665a6\scratchpad\d125-verify")
const SECS = filter(!isempty, split(get(ENV, "EXV_ONLY", ""), ","))
wants(s) = isempty(SECS) ? s in ("IND", "EST", "FIX", "FIX4", "FIX5", "FIX6", "FIX7", "FIX8", "STORE", "HASH", "SRC", "DOCS") : s in SECS
mkpath(V)
const LOG = open(get(ENV, "EXV_LOG", joinpath(V, "experiments-d125-verify.txt")), "a")
for f in ("ex_helpers.jl", "ex_run_helpers.jl", "ex_d86_helpers.jl", "ex_d94_helpers.jl", "ex_d125_helpers.jl")
    include(joinpath(TDIR, f))
end
include(joinpath(@__DIR__, "experiments-d125-common.jl"))
include(joinpath(@__DIR__, "experiments-d125-ind.jl"))
include(joinpath(@__DIR__, "experiments-d125-est.jl"))
include(joinpath(@__DIR__, "experiments-d125-fix.jl"))
include(joinpath(@__DIR__, "experiments-d125-fix4.jl"))
include(joinpath(@__DIR__, "experiments-d125-fix5.jl"))
include(joinpath(@__DIR__, "experiments-d125-fix6.jl"))
include(joinpath(@__DIR__, "experiments-d125-fix7.jl"))
include(joinpath(@__DIR__, "experiments-d125-fix8.jl"))
include(joinpath(@__DIR__, "experiments-d125-misc.jl"))
say("# experiments D125 verification, julia $(VERSION), threads $(Threads.nthreads()), sections $(isempty(SECS) ? "default" : join(SECS, ","))")
section("IND") do; sec_ind(); end
section("EST") do; sec_est(); end
section("FIX") do; sec_fix(); end
section("FIX4") do; sec_fix4(); end
section("FIX5") do; sec_fix5(); end
section("FIX6") do; sec_fix6(); end
section("FIX7") do; sec_fix7(); end
section("FIX8") do; sec_fix8(); end
section("STORE") do; sec_store(); end
section("HASH") do; sec_hash(); end
section("SRC") do; sec_src(); end
section("DOCS") do; sec_docs(); end
say(@sprintf("# totals PASS %d, FAIL %d, INFO %d", COUNTS["PASS"], COUNTS["FAIL"], COUNTS["INFO"]))
