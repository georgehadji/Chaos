"""
    Shadow

The modified (shadow) Hamiltonian of the splitting methods, through the fourth power of the step (module shadow-hamiltonian, catalog integrators section F2): its
coefficients for a method, its value at a state, the part of its leading term that can change transport, and the effective system of the methods of order 2.
Imports Systems and Integrators.
"""
module Shadow

using StaticArrays
using ..Systems
using ..Systems: _sq, _q, _p, _sin, _cos, EffectiveFlow
using ..Integrators

export shadow_coefficients, invariant_part, shadow_functions
export ModifiedHamiltonian, shadow_correction, modified_hamiltonian, energy_deviation, effective_flow

include("coefficients.jl")
include("functions.jl")
include("modified.jl")

end
