# tangent-core suite (stage 02, RED). Spec: workspaces/module-build/stages/01-spec/output/tangent-core-spec.md
# AC12 to AC14 and the two per-chunk fallback reasons are stage 04 (see output/tangent-core-test-plan.md).
include(joinpath(@__DIR__, "tc_helpers.jl"))
include(joinpath(@__DIR__, "tc_ac01_04.jl"))
include(joinpath(@__DIR__, "tc_ac05_08.jl"))
include(joinpath(@__DIR__, "tc_ac09_11.jl"))
include(joinpath(@__DIR__, "tc_state_length.jl"))
include(joinpath(@__DIR__, "tc_device.jl"))

# Amendment D34 (reducer_provenance, NumericalHealthError.column): workspaces/module-build/stages/02-tests/output/tangent-core-test-plan.md
include(joinpath(@__DIR__, "tc_d34.jl"))

# Amendment D44 (step-chunked relaunch; _LAUNCH_STEPS, _before_launch, _budget_steps, launch provenance, ninth reason): output/tangent-core-d44-test-plan.md
include(joinpath(@__DIR__, "tc_d44.jl"))

# Amendment D115 (frame product with explicit fma, Foundation.fused_product): output/tangent-core-d115-test-plan.md
include(joinpath(@__DIR__, "tc_d115.jl"))

# Amendment D168 (step and tangent in one call, Systems.tangent_forward): tangent-core-spec.md, "Amendment D168"
include(joinpath(@__DIR__, "tc_d168.jl"))
