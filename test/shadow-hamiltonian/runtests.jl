# shadow-hamiltonian suite (module-build stage 02). Spec: workspaces/module-build/stages/01-spec/output/shadow-hamiltonian-spec.md
# API: workspaces/module-build/stages/02-tests/output/shadow-hamiltonian-test-plan.md. Every testset names the new symbols it uses, so a missing module errors that
# testset and nothing else. Stage 04 only (verify/): the symbolic oracle O7, 1, 2 and 4 threads, GPU.
include(joinpath(@__DIR__, "sh_helpers.jl"))
include(joinpath(@__DIR__, "sh_ac01_05.jl"))
include(joinpath(@__DIR__, "sh_ac06_10.jl"))
include(joinpath(@__DIR__, "sh_ac11_16.jl"))
