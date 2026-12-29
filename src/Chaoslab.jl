"""
    Chaoslab

Lyapunov exponents, chaos indicators and symplectic integration for Hamiltonian maps and flows.
Architecture, module map and layering: `_config/architecture.md`. Each submodule lives in
`src/<Module>/` and is added by a module-build run.
"""
module Chaoslab

include("Foundation/Foundation.jl")
include("Systems/Systems.jl")
include("Integrators/Integrators.jl")
include("Tangent/Tangent.jl")
include("Diagnostics/Diagnostics.jl")
include("Lyapunov/Lyapunov.jl")
include("Indicators/Indicators.jl")
include("Shadow/Shadow.jl")
include("TimeSeries/TimeSeries.jl")
include("Experiments/Experiments.jl")
include("Analysis/Analysis.jl")

using .Foundation, .Systems, .Integrators, .Tangent, .Diagnostics, .Lyapunov, .Indicators, .Shadow, .TimeSeries, .Experiments, .Analysis

# Re-export every name a submodule exports, so users and tests need only `using Chaoslab`.
for m in (Foundation, Systems, Integrators, Tangent, Diagnostics, Lyapunov, Indicators, Shadow, TimeSeries, Experiments, Analysis), n in names(m)
    n === nameof(m) || @eval export $n
end
include("precompile.jl")
end
