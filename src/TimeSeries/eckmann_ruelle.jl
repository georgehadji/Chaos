# Exponents of a series from linear fits around each delay vector, the method of Eckmann1986 (spec
# lyap-eckmann-ruelle-spec.md, E1 to E8, A1 to A4, D145, D163). `k` is the matrix dimension d, `q` the number of neighbours.

# E1 to E3 for the vector a: writes D(a, b) to `D` for every b and returns r_a, the q-th smallest distance above 0 outside
# the window, or 0 when there are fewer. `nearest` is a work vector of length q. An entry above r_a may be a lower bound of
# the distance, because its loop stops above the q-th smallest so far; excluded b get 0.
function _ball!(D::Vector{T}, nearest, x, a, reach, w) where {T}
    fill!(nearest, typemax(T))
    q = length(nearest)
    @inbounds for b in eachindex(D)
        d = zero(T)
        if abs(a - b) > w
            for j in 0:reach
                d = max(d, abs(x[a+j] - x[b+j]))
                d > nearest[q] && break
            end
        end
        D[b] = d
        0 < d < nearest[q] || continue
        i = q
        while i > 1 && nearest[i-1] > d
            nearest[i] = nearest[i-1]
            i -= 1
        end
        nearest[i] = d
    end
    return isfinite(nearest[q]) ? nearest[q] : zero(T)
end

# E4, A2: least-squares solution of A alpha = y, of least norm below full rank; returns alpha, the rank and the residual E8.
function _fit(A::Matrix{T}, y::Vector{T}) where {T}
    m, k = size(A)
    F = qr(A, ColumnNorm())
    pivots = abs.(diag(F.R))
    r = count(>(max(m, k) * eps(T) * pivots[1]), pivots)
    alpha = zeros(T, k)
    if r > 0
        c = (F.Q' * y)[1:r]
        if r == k
            alpha[F.p] = UpperTriangular(F.R) \ c
        else
            G = qr(Matrix(F.R[1:r, :]'))                     # the truncated system is G.R' G.Q' alpha = c
            alpha[F.p] = Matrix(G.Q)[:, 1:r] * (UpperTriangular(G.R[1:r, 1:r])' \ c)
        end
    end
    return alpha, r, norm(A * alpha - y) / sqrt(T(m))
end

# E2 to E4 and E8 for every reference vector, in contiguous parts; each task writes its own entries. A radius of 0 marks a
# vector with too few neighbours.
function _local_maps(x::Vector{T}, k::Int, tau::Int, w::Int, q::Int, L::Int, ntasks) where {T<:Real}
    K = cld(L, tau)
    radius, residual, alpha = zeros(T, K), zeros(T, K), zeros(T, k, K)
    rank, size = zeros(Int, K), zeros(Int, K)
    # shortcut: direct search over all pairs, a tree search when a study needs series well above 10^4 samples
    @sync for part in Iterators.partition(1:K, cld(K, ntasks))
        Threads.@spawn begin
            D, nearest = zeros(T, L), zeros(T, q)
            for t in part
                a = 1 + (t - 1) * tau
                radius[t] = _ball!(D, nearest, x, a, (k - 1) * tau, w)
                radius[t] > 0 || continue
                ball = findall(d -> 0 < d <= radius[t], D)
                A = [x[b+m*tau] - x[a+m*tau] for b in ball, m in 0:k-1]
                alpha[:, t], rank[t], residual[t] = _fit(A, [x[b+k*tau] - x[a+k*tau] for b in ball])
                size[t] = length(ball)
            end
        end
    end
    return radius, residual, rank, alpha, size
end

# E5 to E7, A3 (D145), A4: recursion over the companion matrices with last rows alpha[:, t], fitted to size[t] neighbours.
function _companion_exponents(alpha::Matrix{T}, size, tau) where {T}
    k = Base.size(alpha, 1)
    Q, sum_log, count = Matrix{T}(I, k, k), fill(CompensatedSum{T}(), k), zeros(Int, k)
    for (t, row) in enumerate(eachcol(alpha))
        F = qr([Q[2:end, :]; row' * Q])
        r = diag(F.R)
        limit = max(size[t], k) * eps(T) * max(one(T), hypot(sqrt(T(k - 1)), norm(row)))
        for j in 1:k
            abs(r[j]) > limit && ((sum_log[j], count[j]) = (add(sum_log[j], log(abs(r[j]))), count[j] + 1))
        end
        Q = Matrix(F.Q) .* ifelse.(r .< 0, -one(T), one(T))'
    end
    _require(all(>(0), count), "an exponent has no diagonal entry above 0: the fitted maps are singular")
    return total.(sum_log) ./ (count .* tau), count
end

"""
    eckmann_ruelle_spectrum(s, k; tau, w, neighbours, ntasks = Threads.nthreads())

The `k` exponents of the series `s` by the method of Eckmann, Oliffson Kamphorst, Ruelle and Ciliberto (1986). Around
every `tau`-th vector `(s[a], s[a+tau], ..., s[a+(k-1)tau])` the change over `tau` samples is fitted by a linear map, and
a QR recursion over these `K` maps gives the exponents per sample (natural logarithm), in the order of the recursion.

The fit uses the `neighbours` nearest vectors with `|a - b| > w`, and all others at the same distance. The distance is the
largest difference over all samples from the first to the last coordinate, also those between the multiples of `tau`;
vectors at distance 0 are left out. Below full rank the solution of least norm is taken. A diagonal entry that is 0 up to
rounding is left out of its average; the recursion after it is not unique, so rounding can then change the exponents.

Returns `(; exponents, count, radius, residual, rank)`: `count[j]` is the number of maps in exponent `j`; `radius[t]`,
`residual[t]` and `rank[t]` belong to the fit around vector `1 + (t-1)tau`: distance of the farthest neighbour, root mean
square residual and numerical rank. Needs `neighbours >= k` and `length(s) - k*tau >= 2w + 1 + neighbours`. The computation
runs in `Float64` or wider, so integers above 2^53 are rounded; differences more than about 1e285 times smaller than the
largest sample (in `Float64`) lose digits or vanish. Direct search, cost about `K (length(s) - k*tau) ((k-1)tau + 1)`.

Not every output is an exponent of the system. When `k` exceeds its dimension, spurious values appear, which can be larger
than the true ones, and none is marked. Noise gives large positive exponents when `neighbours` is small and none when it is
large, so a positive exponent, or none, does not tell chaos from noise: look at the residual, and compare with a control
series that has the same correlations. Negative exponents are weakly determined (spec, L1 to L7, D163).

Pass rounded data as integers in units of the rounding step. Distances that are equal in decimal can differ in the last bit
as floating-point numbers; the ties, and with them the neighbours and the exponents, then depend on offset and unit.
"""
function eckmann_ruelle_spectrum(s::AbstractVector{<:Real}, k::Integer; tau::Integer, w::Integer, neighbours::Integer,
                                 ntasks::Integer = Threads.nthreads())
    x, k, tau = _checked(s, k, tau)
    L = length(x) - k * tau
    _require(k <= neighbours < L, "neighbours must lie between k = $k and $(L - 1), got $neighbours")
    _require(0 <= w <= (L - 1 - neighbours) ÷ 2, "the exclusion window must lie between 0 and (L - 1 - neighbours) / 2, got w = $w for L = $L vectors")
    _require(ntasks >= 1, "ntasks must be at least 1, got $ntasks")
    q, w = Int(neighbours), Int(w)
    e = _exponent(x)
    x .= ldexp.(x, -e)                                       # no difference leaves the range
    radius, residual, rank, alpha, size = _local_maps(x, k, tau, w, q, L, ntasks)
    _require(all(>(0), radius), "a vector has fewer than $q neighbours at a distance above 0: the series repeats itself")
    exponents, count = _companion_exponents(alpha, size, tau)
    radius .= ldexp.(radius, e)
    residual .= ldexp.(residual, e)
    _require(all(isfinite, radius) && all(isfinite, residual), "a distance is larger than the largest $(eltype(x))")
    return (; exponents, count, radius, residual, rank)
end
