# The nine functions of Equation 4 for the flows of the scope. Notation: v = dK/dp, M = d2K/dp2 (constant), a = M grad V.

"""
    shadow_functions(flow, z)

The functions of the modified Hamiltonian at the state `z`, with `v = dK/dp`, `M` the matrix of the kinetic part and `a = M grad V`: `N1 = DV(v)`, `B1 = D2V(v, v)`,
`W = DV(a)`, `C1 = D3V(v, v, v)`, `C2 = D2V(v, a)`, `E1 = D4V(v, v, v, v)`, `E2 = D3V(v, v, a)`, `E3 = D2V(v, M D2V v)`, `E4 = D2V(a, a)`. For
[`ForcedPendulum`](@ref), [`Pendulum`](@ref) and [`HarmonicOscillator`](@ref).
"""
function shadow_functions(f::ForcedPendulum, z::SVector)
    # V = -cos q + (eps/2) (cos(q + phi) + cos(q - phi)): three cosines of linear phases with the rates p, x = p + omega, y = p - omega
    s = _sin(z[1]); c = _cos(z[1]); sphi = _sin(z[2]); cphi = _cos(z[2]); e = f.eps / 2
    p = z[3]; x = p + f.omega; y = p - f.omega; p2 = _sq(p); x2 = _sq(x); y2 = _sq(y)
    sx = s * cphi + c * sphi; sy = s * cphi - c * sphi; cx = c * cphi - s * sphi; cy = c * cphi + s * sphi
    a = s - e * (sx + sy)                                  # V_q
    hv = p * c - e * (x * cx + y * cy)                     # the q component of D2V v
    return (N1 = p * s - e * (x * sx + y * sy), B1 = p2 * c - e * (x2 * cx + y2 * cy), W = _sq(a),
            C1 = e * (x * x2 * sx + y * y2 * sy) - p * p2 * s, C2 = hv * a,
            E1 = e * (_sq(x2) * cx + _sq(y2) * cy) - _sq(p2) * c, E2 = (e * (x2 * sx + y2 * sy) - p2 * s) * a, E3 = _sq(hv), E4 = (c - e * (cx + cy)) * _sq(a))
end
function shadow_functions(f::Pendulum, z::SVector)
    s = f.eps * _sin(z[1]); c = f.eps * _cos(z[1]); p = z[2]; p2 = _sq(p)
    return (N1 = p * s, B1 = p2 * c, W = _sq(s), C1 = -p * p2 * s, C2 = p * c * s, E1 = -_sq(p2) * c, E2 = -p2 * _sq(s), E3 = p2 * _sq(c), E4 = c * _sq(s))
end
function shadow_functions(f::HarmonicOscillator, z::SVector)
    p = _p(z); w2 = f.w .* f.w; a = w2 .* _q(z); o = zero(eltype(a))
    return (N1 = sum(p .* a), B1 = sum(w2 .* p .* p), W = sum(a .* a), C1 = o, C2 = sum(w2 .* p .* a), E1 = o, E2 = o, E3 = sum(w2 .* w2 .* p .* p), E4 = sum(w2 .* a .* a))
end
