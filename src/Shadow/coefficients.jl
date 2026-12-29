# Coefficients of the modified Hamiltonian (spec Equations 2, 5, 6 and Algorithm 1). One step is a product of exponentials of the two letters K and V. The product and
# its logarithm are computed in the free algebra on words of at most five letters; each word of the logarithm then becomes its right-nested bracket divided by the
# word length (Dynkin), and the table of Equation 5 gives the value of that bracket.

# Limit for the checks of a table: above the rounding of any published table in any precision, far below a wrong table.
const TABLE_TOL = 1e-4

# A word is an integer: a leading 1, then one bit per letter, 0 for K and 1 for V; the empty word is 1. A polynomial is the vector of its 63 coefficients.
const WORD_LENGTH = 5
const WORD_COUNT = 2^(WORD_LENGTH + 1) - 1
_letters(w::Int) = 8 * sizeof(Int) - 1 - leading_zeros(w)
_concat(u::Int, v::Int) = (u << _letters(v)) | (v - (1 << _letters(v)))

function _word_product(a::Vector{T}, b::Vector{T}) where {T <: Real}
    r = zeros(T, WORD_COUNT)
    for u in 1:WORD_COUNT, v in 1:WORD_COUNT
        (_letters(u) + _letters(v) > WORD_LENGTH || iszero(a[u]) || iszero(b[v])) && continue
        r[_concat(u, v)] += a[u] * b[v]
    end
    return r
end

# exponential of a polynomial without constant term, and logarithm of one with constant term 1
function _word_exp(X::Vector{T}) where {T <: Real}
    r = copy(X); r[1] += 1; term = X
    for n in 2:WORD_LENGTH
        term = _word_product(term, X) ./ T(n); r += term
    end
    return r
end
function _word_log(P::Vector{T}) where {T <: Real}
    X = copy(P); X[1] -= 1; r = copy(X); term = X
    for n in 2:WORD_LENGTH
        term = _word_product(term, X); r += term ./ T(isodd(n) ? n : -n)
    end
    return r
end

# Equation 5. Order of the functions: K, V, N1, B1, W, C1, C2, E1, E2, E3, E4. Entry i holds the pairs (function, factor) of L_K f_i and of L_V f_i.
const ACTION_K = ((), ((3, 1),), ((4, 1),), ((6, 1),), ((7, 2),), ((8, 1),), ((9, 1), (10, 1)))
const ACTION_V = (((3, -1),), (), ((5, -1),), ((7, -2),), (), ((9, -3),), ((11, -1),))

# the right-nested bracket [l1, [l2, ... [l(n-1), ln]]] of the letters of a word, in the eleven functions
function _bracket(w::Int)
    f = zeros(Int, 11); f[(w & 1) + 1] = 1
    for j in 1:(_letters(w) - 1)
        action = iszero((w >> j) & 1) ? ACTION_K : ACTION_V; g = zeros(Int, 11)
        for i in eachindex(action), (k, x) in action[i]
            g[k] += x * f[i]
        end
        f = g
    end
    return f
end

"""
    shadow_coefficients(m)
    shadow_coefficients(c, d; corrector = 0)

The nine numbers `(n, b, w, c1, c2, e1, e2, e3, e4)` of the modified Hamiltonian

`H_h = H + h n N1 + h^2 (b B1 + w W) + h^3 (c1 C1 + c2 C2) + h^4 (e1 E1 + e2 E2 + e3 E3 + e4 E4) + ...`

of a splitting or corrected method `m` of order at most 4 (functions: [`shadow_functions`](@ref)), valid for a kinetic part that is quadratic in the momenta. The second
form takes drift weights `c` and kick weights `d`, first stage first; `corrector` is the factor `kappa` of a kick with the potential `kappa h^3 W` before and after the
step. Rational weights give exact results. The drift weights and the kick weights must each sum to 1.
"""
function shadow_coefficients(c::AbstractVector, d::AbstractVector; corrector::Real = 0)
    length(c) == length(d) || throw(ArgumentError("a splitting table needs as many kick as drift weights, got $(length(c)) and $(length(d))"))
    T = promote_type(eltype(c), eltype(d), typeof(corrector), Rational{Int})           # Rational{Int}: integer weights must divide
    cT = collect(T, c); dT = collect(T, d)
    max(abs(sum(cT) - 1), abs(sum(dT) - 1)) <= TABLE_TOL || throw(ArgumentError("the drift weights and the kick weights must each sum to 1, got $(sum(cT)) and $(sum(dT))"))
    return _series_coefficients(cT, dT, T(corrector))
end

function _series_coefficients(c::Vector{T}, d::Vector{T}, kappa::T) where {T <: Real}
    monomial(w, x) = (X = zeros(T, WORD_COUNT); X[w] = x; X)
    kick = _word_exp(monomial(0b1110, kappa) + monomial(0b1101, -2 * kappa) + monomial(0b1011, kappa))      # W = [V, [V, K]]
    P = kick
    for i in eachindex(c, d)
        iszero(c[i]) || (P = _word_product(P, _word_exp(monomial(0b10, c[i]))))
        iszero(d[i]) || (P = _word_product(P, _word_exp(monomial(0b11, d[i]))))
    end
    Z = _word_log(_word_product(P, kick)); r = zeros(T, 11)
    for w in 2:WORD_COUNT
        iszero(Z[w]) || (r += (Z[w] / T(_letters(w))) .* _bracket(w))
    end
    return (n = r[3], b = r[4], w = r[5], c1 = r[6], c2 = r[7], e1 = r[8], e2 = r[9], e3 = r[10], e4 = r[11])
end

function _check_order(m::AbstractIntegrator)
    nominal_order(m) <= 4 || throw(ArgumentError("the leading term of a method of order $(nominal_order(m)) is beyond the fourth power of the step"))
    return nothing
end
shadow_coefficients(m::AbstractIntegrator) = throw(ArgumentError("the modified Hamiltonian is available for the splitting and the corrected methods, not for $(typeof(m))"))
shadow_coefficients(m::SplittingMethod) = (_check_order(m); shadow_coefficients(collect(m.c), collect(m.d)))
shadow_coefficients(m::CorrectedMethod) = (_check_order(m); shadow_coefficients(collect(m.base.c), collect(m.base.d); corrector = -m.c / 2))

"""
    invariant_part(m)

`(power, beta, g2, g3)`: the power of the step of the leading term of `H_h - H` for a method `m` of order at most 4, and the coefficients of its part that is not a
total time derivative: `h^2 beta W` at order 2, `h^4 (g2 E2 + g3 E3)` at order 4. The rest is removed by a canonical change of variables, so it changes no Lyapunov
exponent, rotation number or area of an invariant region at that power. Numbers that do not apply are 0; at orders 1 and 3 all of them are. A table with terms below its
declared order is an `ArgumentError`.
"""
function invariant_part(m::AbstractIntegrator)
    r = shadow_coefficients(m); p = nominal_order(m); o = zero(r.b)
    low = (p > 1 ? abs(r.n) : o, p > 2 ? max(abs(r.b), abs(r.w)) : o, p > 3 ? max(abs(r.c1), abs(r.c2)) : o)
    maximum(low) <= TABLE_TOL || throw(ArgumentError("the table is declared of order $p, but its modified Hamiltonian has a term of size $(maximum(low)) below that order"))
    return (power = p, beta = p == 2 ? r.b + r.w : o, g2 = p == 4 ? 3 * r.e1 + r.e2 + r.e4 : o, g3 = p == 4 ? r.e3 + r.e4 : o)
end
