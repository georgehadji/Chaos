# forced-pendulum suite (module-build stage 02). Spec: workspaces/module-build/stages/01-spec/output/forced-pendulum-spec.md
# API: workspaces/module-build/stages/02-tests/output/forced-pendulum-test-plan.md. Every testset names the new symbols it uses, so a missing module errors that
# testset and nothing else. Stage 04 only (verify/forced-pendulum.jl): the Taylor reference O1, the second code O4 (criterion 17), GPU, 1, 2 and 4 threads.
include(joinpath(@__DIR__, "fp_helpers.jl"))
include(joinpath(@__DIR__, "fp_ac01_06.jl"))
include(joinpath(@__DIR__, "fp_ac07_12.jl"))
include(joinpath(@__DIR__, "fp_ac13_18.jl"))
include(joinpath(@__DIR__, "fp_stage04.jl"))
