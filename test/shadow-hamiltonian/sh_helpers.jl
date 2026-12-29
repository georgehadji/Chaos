# Helpers of the shadow-hamiltonian suite (prefix sh_). Definitions only: no top-level call of a new Chaoslab name. The physics below is written out from the
# spec equations, independent of the module. F7 state (q, phi, p, I).
using Test, Chaoslab, StaticArrays, LinearAlgebra, StableRNGs, DoubleFloats, ForwardDiff

const SH_SEED = 20261012                  # _config/numerics-defaults.toml, key `seed`
const SH_BASE = SH_SEED + 50000           # this slug uses 20261012 + 50000 .. 50999; testset AC<n> uses 40 n + sub (sub < 40)
sh_seed(ac::Integer, sub::Integer = 0) = SH_BASE + 40 * ac + sub
const SH_BITS = 256                       # numerics-defaults.toml, key `bigfloat_bits`
const SH_NAMES = (:n, :b, :w, :c1, :c2, :e1, :e2, :e3, :e4)

sh_eps(::Type{T}) where {T} = Float64(effective_eps(T))
sh_big(x::Double64) = BigFloat(x.hi) + BigFloat(x.lo)
sh_big(x::Real) = BigFloat(x)
sh_slopes(errs) = [log2(errs[j] / errs[j + 1]) for j in 1:(length(errs) - 1)]
sh_alloc(f, args...) = (f(args...); f(args...); @allocated f(args...))

# Equation 7: (b, w, e1, e2, e3, e4) of the two leapfrogs
sh_leapfrog(::Type{T}, order) where {T} = order === :DKD ?
    (n = T(0), b = -T(1) / 24, w = T(1) / 12, c1 = T(0), c2 = T(0), e1 = T(7) / 5760, e2 = -T(1) / 80, e3 = -T(1) / 240, e4 = T(1) / 60) :
    (n = T(0), b = T(1) / 12, w = -T(1) / 24, c1 = T(0), c2 = T(0), e1 = -T(1) / 720, e2 = T(1) / 120, e3 = T(1) / 60, e4 = -T(1) / 240)

sh_V(eps, x) = -cos(x[1]) * (1 - eps * cos(x[2]))
sh_H(omega, eps, z) = z[3]^2 / 2 + omega * z[4] + sh_V(eps, z)

# D^nV(u1, ..., un) at x by nested automatic differentiation (Equation 4)
sh_D(V, x) = V(x)
sh_D(V, x, u, us...) = ForwardDiff.derivative(s -> sh_D(V, x .+ s .* u, us...), zero(eltype(x)))

# the nine functions of Equation 4 for V, velocity v and the constant matrix M
function sh_functions(V, x, v, M)
    a = M * ForwardDiff.gradient(V, x); Hv = ForwardDiff.jacobian(y -> ForwardDiff.gradient(V, y), x) * v
    return (N1 = sh_D(V, x, v), B1 = sh_D(V, x, v, v), W = sh_D(V, x, a), C1 = sh_D(V, x, v, v, v), C2 = sh_D(V, x, v, a),
            E1 = sh_D(V, x, v, v, v, v), E2 = sh_D(V, x, v, v, a), E3 = dot(Hv, M * Hv), E4 = sh_D(V, x, a, a))
end

# a seeded F7 point: omega in 1 to 6, eps in 0 to 1, |q|, |phi|, |p|, |I| <= 3
sh_point(rng) = (1 + 5 * rand(rng), rand(rng), SVector{4}(6 .* rand(rng, 4) .- 3))

# the exact flow of a Hamiltonian over the time h, by Runge-Kutta steps with two extrapolations; the gradient comes from automatic differentiation
function sh_flow(H, z::SVector{4}, h)
    X(y) = (g = ForwardDiff.gradient(H, y); SVector(g[3], g[4], -g[1], -g[2]))
    function rk(N)
        y = z; k = h / N
        for _ in 1:N
            k1 = X(y); k2 = X(y + k / 2 * k1); k3 = X(y + k / 2 * k2); k4 = X(y + k * k3)
            y += k / 6 * (k1 + 2k2 + 2k3 + k4)
        end
        return y
    end
    r = rk.((1, 2, 4)); a = (16r[2] - r[1]) / 15; b = (16r[3] - r[2]) / 15
    return (32b - a) / 31
end

# the methods of the scope, sections A and B of the catalog up to order 4
sh_tables(::Type{T}) where {T} = Any[SymplecticEuler(T, :DK), SymplecticEuler(T, :KD), Leapfrog(T, :DKD), Leapfrog(T, :KDK), McLachlan2(T), Ruth3(T), ForestRuth(T),
    PEFRL(T), CalvoSanzSerna4(T), ABA864(T), ABAH864(T), (SABA(T, n) for n in 1:10)..., (SBAB(T, n) for n in 1:10)...]
sh_corrected(::Type{T}) where {T} = Any[(SABAC(T, n) for n in 1:10)..., (SBABC(T, n) for n in 1:10)...]

sh_z0() = SVector(big"0.5", big"0.3", big"0.0", big"0.0")
sh_layer_starts() = (SVector(0.5, 0.3, 0.0, 0.0), SVector(pi - 1e-3, 0.0, 0.0, 0.0), SVector(0.0, 0.0, 2.6, 0.0))     # libration, layer, rotation (criterion 9)
sh_trace(P, q) = (J = tangent(P, SVector(q, zero(q), zero(q), zero(q))); J[1, 1] + J[2, 2])
