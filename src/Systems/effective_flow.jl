# The effective system of a method of order 2 (shadow-hamiltonian spec, Equation 10). It is built by `effective_flow` in Shadow; the type is here, because the period
# map in Integrators accepts it.

"""
    EffectiveFlow(flow, s)

The separable flow `K + V + s W`, with `K` and `V` those of `flow` and `W` the double bracket whose gradient and Hessian are the corrector pair of `flow`. It has no
corrector pair of its own, so the corrected methods do not run on it.
"""
struct EffectiveFlow{F <: AbstractSeparableFlow, T <: AbstractFloat} <: AbstractSeparableFlow
    flow::F
    s::T
end

dimension(g::EffectiveFlow) = dimension(g.flow)
_forcing_frequency(g::EffectiveFlow) = _forcing_frequency(g.flow)
@inline _velocity(g::EffectiveFlow, z::SVector) = _velocity(g.flow, z)
@inline _velocity_jacobian(g::EffectiveFlow, z::SVector, ::Type{T}) where {T} = _velocity_jacobian(g.flow, z, T)

# the corrector pair is that of V without its perturbation scale, and it reads the positions of a full state
@inline _corrector_scale(g::EffectiveFlow) = g.s * _sq(perturbation_scale(g.flow))
force(g::EffectiveFlow, q::SVector) = force(g.flow, q) + _corrector_scale(g) * corrector_force(g.flow, vcat(q, zero(q)))
force_jacobian(g::EffectiveFlow, q::SVector) = force_jacobian(g.flow, q) + _corrector_scale(g) * corrector_hessian(g.flow, vcat(q, zero(q)))
function hamiltonian(g::EffectiveFlow, z::SVector)
    dV = force(g.flow, _q(z))
    return hamiltonian(g.flow, z) + g.s * sum(dV .* (_velocity_jacobian(g.flow, z, eltype(dV)) * dV))
end
