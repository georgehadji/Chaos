# The truncated modified Hamiltonian along orbits, and the effective system of order 2 (spec Algorithm 2 to 6).

_flow_type(f::ForcedPendulum) = typeof(f.omega)
_flow_type(f::Pendulum) = typeof(f.eps)
_flow_type(f::HarmonicOscillator) = eltype(f.w)
_flow_type(f) = throw(ArgumentError("the modified Hamiltonian is available for ForcedPendulum, Pendulum and HarmonicOscillator, not for $(nameof(typeof(f)))"))

# the step in the element type T of the flow; the coefficients of the method must have that type
function _checked_step(coefficient, flow, h::Real)
    T = _flow_type(flow)
    typeof(coefficient) === T || throw(ArgumentError("a method in $(typeof(coefficient)) and a flow in $T: build both in one element type"))
    step = T(h); isfinite(step) || throw(ArgumentError("the step must be finite, got $h"))
    return step
end

"""
    ModifiedHamiltonian(m, flow, h; power = 4)

The modified Hamiltonian of the method `m` (order at most 4) on `flow` with the step `h`, truncated after the given power of the step (0 to 4; 0 is `H` itself). Read it
with [`modified_hamiltonian`](@ref), [`shadow_correction`](@ref) and [`energy_deviation`](@ref). The series is formal: the truncated value is conserved up to the next
power only, and beyond some step more terms give no gain.
"""
struct ModifiedHamiltonian{M <: AbstractIntegrator, F <: AbstractSeparableFlow, T <: AbstractFloat}
    method::M
    flow::F
    h::T
    terms::NTuple{9, T}          # the coefficients times their power of h, 0 beyond the truncation
    function ModifiedHamiltonian(m::M, flow::F, h::Real; power::Integer = 4) where {M <: AbstractIntegrator, F <: AbstractFlow}
        r = shadow_coefficients(m); step = _checked_step(r.b, flow, h); T = typeof(step)
        0 <= power <= 4 || throw(ArgumentError("the truncation is a power from 0 to 4, got $power"))
        degree = (1, 2, 2, 3, 3, 4, 4, 4, 4)
        return new{M, F, T}(m, flow, step, ntuple(i -> degree[i] <= power ? r[i] * step^degree[i] : zero(T), 9))
    end
end

"`shadow_correction(S, z)`: `H_h(z) - H(z)` of a [`ModifiedHamiltonian`](@ref), formed without `H`."
shadow_correction(S::ModifiedHamiltonian, z::SVector) = sum(S.terms .* values(shadow_functions(S.flow, z)))

"`modified_hamiltonian(S, z)`: the truncated modified Hamiltonian at the state `z`."
modified_hamiltonian(S::ModifiedHamiltonian, z::SVector) = hamiltonian(S.flow, z) + shadow_correction(S, z)

"""
    energy_deviation(S, z, n)

`(largest, last)`: the absolute change of the [`ModifiedHamiltonian`](@ref) `S` from its value at `z`, over the ends of `n >= 1` steps of the method. A non-finite orbit
gives `NaN`. `H` includes the action, so start a [`ForcedPendulum`](@ref) orbit with `I = 0`: a large action costs digits.
"""
function energy_deviation(S::ModifiedHamiltonian, z::SVector, n::Integer)
    n >= 1 || throw(ArgumentError("at least one step is needed, got n = $n"))
    start = modified_hamiltonian(S, z); largest = last = zero(start)
    for _ in 1:n
        z = advance(S.method, S.flow, z, S.h)          # one step at a time: inside merged kicks the modified Hamiltonian is not defined
        last = abs(modified_hamiltonian(S, z) - start); largest = max(largest, last)
    end
    return (largest = largest, last = last)
end

"""
    effective_flow(m, flow, h)

The separable flow `K + V + h^2 beta W`, `beta` from [`invariant_part`](@ref), for a method `m` of order 2: up to terms of order `h^4` the method is conjugate to its
exact motion. The leading effect of the step on exponents, rotation numbers and areas is therefore that of this change of the potential. The splitting methods, their
tangents and [`PeriodMap`](@ref) run on it like on any separable flow.
"""
function effective_flow(m::AbstractIntegrator, flow::AbstractFlow, h::Real)
    part = invariant_part(m); step = _checked_step(part.beta, flow, h)
    part.power == 2 || throw(ArgumentError("the effective system exists for methods of order 2, this one has order $(part.power)"))
    return EffectiveFlow(flow, step^2 * part.beta)
end
