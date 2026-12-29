# Forced pendulum in autonomous form (catalog F7). Spec: workspaces/module-build/stages/01-spec/output/forced-pendulum-spec.md (Equations 1 to 8).
# The period map is in Integrators (period_map.jl).

"""
    ForcedPendulum(omega, eps)

F7: `H = p^2/2 + omega I - cos q (1 - eps cos phi)`, state `(q, phi, p, I)`: a pendulum whose strength is modulated with frequency `omega > 0` and amplitude
`0 <= eps < 1` (`ArgumentError` otherwise). `phi` grows as `omega t`, `I` is the action conjugate to it and does not act on `(q, p)`. Starts: [`energy_start`](@ref);
the pendulum energy relative to the separatrix: [`relative_energy`](@ref); the section `phi = phi0`: `PeriodMap` in Integrators.
"""
struct ForcedPendulum{T <: AbstractFloat} <: AbstractSeparableFlow
    omega::T
    eps::T
    function ForcedPendulum(omega::T, eps::T) where {T <: AbstractFloat}
        (isfinite(omega) && omega > 0) || throw(ArgumentError("the forcing frequency must be finite and positive, got $omega"))
        0 <= eps < 1 || throw(ArgumentError("the forcing amplitude must be in [0, 1), got $eps"))
        return new{T}(omega, eps)
    end
end
ForcedPendulum(omega::Real, eps::Real) = ForcedPendulum(promote(float(omega), float(eps))...)

dimension(::ForcedPendulum) = 4
_forcing_frequency(f::ForcedPendulum) = f.omega          # read by the period map

@inline _strength(f::ForcedPendulum, phi) = 1 - f.eps * _cos(phi)

hamiltonian(f::ForcedPendulum, z::SVector) = _sq(z[3]) / 2 + f.omega * z[4] - _cos(z[1]) * _strength(f, z[2])
force(f::ForcedPendulum, q::SVector) = SVector(_sin(q[1]) * _strength(f, q[2]), -f.eps * _cos(q[1]) * _sin(q[2]))
function force_jacobian(f::ForcedPendulum, q::SVector)
    s = _sin(q[1]); c = _cos(q[1]); x = f.eps * s * _sin(q[2])
    return SMatrix{2, 2}(c * _strength(f, q[2]), x, x, -f.eps * c * _cos(q[2]))
end
@inline _velocity(f::ForcedPendulum, z::SVector) = SVector(z[3], f.omega + zero(z[3]))             # K = p^2/2 + omega I; the zero keeps the number type (Taylor)
@inline _velocity_jacobian(::ForcedPendulum, ::SVector, ::Type{T}) where {T} = SMatrix{2, 2, T}(1, 0, 0, 0)

# W = V_q^2 only (Equation 5): K has no second derivative in I
function corrector_force(f::ForcedPendulum, z::SVector)
    s = _sin(z[1]); b = _strength(f, z[2])
    return SVector(2 * s * _cos(z[1]) * _sq(b), 2 * _sq(s) * b * f.eps * _sin(z[2]))
end
function corrector_hessian(f::ForcedPendulum, z::SVector)
    s = _sin(z[1]); c = _cos(z[1]); b = _strength(f, z[2]); bp = f.eps * _sin(z[2]); x = 4 * s * c * b * bp      # bp = db/dphi
    return SMatrix{2, 2}(2 * (_sq(c) - _sq(s)) * _sq(b), x, x, 2 * _sq(s) * (_sq(bp) + b * f.eps * _cos(z[2])))
end

"""
    relative_energy(flow::ForcedPendulum, z)

`w = p^2/2 - 2 cos^2(q/2)`, the pendulum energy relative to the separatrix of `eps = 0` (Equation 7, the form without cancellation beside the saddle):
`w > 0` rotation, `w < 0` libration.
"""
relative_energy(::ForcedPendulum, z::SVector) = _sq(z[3]) / 2 - 2 * _sq(_cos(z[1] / 2))

"""
    energy_start(flow::ForcedPendulum, w, q, phi; branch = 1) -> (z, status)

The start `z = (q, phi, p, 0)` with [`relative_energy`](@ref) `w` and `p` of the sign of `branch` (1 or -1), `status = :ok` (Equation 8). `(nothing, :outside)`
where no such `p` exists, `(nothing, :nonfinite)` for a non-finite argument or momentum.
"""
function energy_start(::ForcedPendulum{F}, w, q, phi; branch::Integer = 1) where {F}
    abs(branch) == 1 || throw(ArgumentError("branch must be 1 or -1, got $branch"))
    T = float(promote_type(F, typeof(w), typeof(q), typeof(phi)))
    r = 2 * T(w) + 4 * _sq(_cos(T(q) / 2))
    (isfinite(r) && isfinite(phi)) || return (nothing, :nonfinite)
    r < 0 && return (nothing, :outside)
    return (SVector{4, T}(q, phi, branch * sqrt(r), 0), :ok)
end
