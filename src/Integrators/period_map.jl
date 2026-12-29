# The period map of the forced pendulum (forced-pendulum spec, Algorithm 2 to 4): N equal steps over one period of the forcing, so the section phi = phi0 is
# always a step boundary and no root search is needed.

"""
    PeriodMap(m, flow, phi0, N)

The map of one forcing period of a [`ForcedPendulum`](@ref) from the phase `phi0`, `N >= 1` steps of the method `m`, as an `AbstractMap` of dimension 2. State
`SVector(q, p, turns, I)`: `q` in `[0, 2 pi)` with its integer count of turns (rule D28), and the action `I`, which is carried along and not reset; start with
`turns = 0`. The phase is set to `phi0` at each period, so every period applies the same map. `tangent` is the exact 2 x 2 Jacobian in `(q, p)`. A count that
reaches `maxintfloat` gives an all-NaN state. The method and the state must have the element type of the flow.
"""
struct PeriodMap{M <: AbstractIntegrator, T} <: AbstractMap
    method::M
    flow::ForcedPendulum{T}
    phi0::T
    N::Int
    tau::T
    function PeriodMap(m::M, flow::ForcedPendulum{T}, phi0::Real, N::Integer) where {M <: AbstractIntegrator, T}
        isfinite(phi0) || throw(ArgumentError("the section phase must be finite, got $phi0"))
        N >= 1 || throw(ArgumentError("a period needs at least one step, got N = $N"))
        return new{M, T}(m, flow, T(phi0), Int(N), 2 * _pi(flow.omega) / (flow.omega * N))
    end
end

dimension(::PeriodMap) = 2

@inline _flow_state(P::PeriodMap, s::SVector{4}) = SVector(s[1], P.phi0, s[2], s[4])
@inline function _section_state(z::SVector{4, T}, turns) where {T}
    q, a = _reduce(z[1], 2 * _pi(z[1])); n = turns + a
    return abs(n) < maxintfloat(T) ? SVector(q, z[3], n, z[4]) : SVector{4, T}(NaN, NaN, NaN, NaN)
end

# The columns of q and p of the 4 x 4 frame; their entries in q and p are the Jacobian (the phase never changes, I does not act back). Also the end point.
function _period_jacobian(m, P::PeriodMap, s::SVector{4, T}, tau) where {T}
    z = _flow_state(P, s); W = SMatrix{4, 2, T}(1, 0, 0, 0, 0, 0, 1, 0)
    for _ in 1:P.N
        z, W = tangent_advance(m, P.flow, z, W, tau)
    end
    return SMatrix{2, 2, T}(W[1, 1], W[3, 1], W[1, 2], W[3, 2]), z
end

forward(P::PeriodMap, s::SVector{4}) = _section_state(advance_n(P.method, P.flow, _flow_state(P, s), P.tau, P.N), s[3])
inverse(P::PeriodMap, s::SVector{4}) = _section_state(advance_n(adjoint_method(P.method), P.flow, _flow_state(P, s), -P.tau, P.N), s[3])
tangent(P::PeriodMap, s::SVector{4}) = first(_period_jacobian(P.method, P, s, P.tau))
inverse_tangent(P::PeriodMap, s::SVector{4}) = first(_period_jacobian(adjoint_method(P.method), P, s, -P.tau))
function tangent_forward(P::PeriodMap, s::SVector{4})
    J, z = _period_jacobian(P.method, P, s, P.tau)
    return J, _section_state(z, s[3])
end
