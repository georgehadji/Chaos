# Study p3-higher-dimensions-2 (Amendment D136): the statistics of E95 to E100 on the recorded series of one orbit or one set. Pure functions.

# Numbers that the amendment states and the parameter table has no key for.
const HD_RATE_WINDOW = (1e-12, 1e-3)        # E100 RP4b: GALI_k values that enter the decay fit
const HD_RATE_POINTS = 3                    # E100 RP4b: fewest points of a fit
const HD_H4_WINDOW = (1e-4, 1e-1)           # E100 H4: range of the slope of the distribution function

"Delta_QR of E95: the largest over i of max minus min over the spectra."
hd_delta_qr(vs) = maximum(i -> maximum(v[i] for v in vs) - minimum(v[i] for v in vs), eachindex(vs[1]))

# Running maximum and minimum of every index over the members; a member with fewer columns (L1) enters its own only.
hd_members(n::Int, d::Int) = (hi = fill(-Inf, n, d), lo = fill(Inf, n, d))
function hd_member!(m, lam::AbstractMatrix)
    for i in axes(lam, 2), k in axes(lam, 1)
        m.hi[k, i] = max(m.hi[k, i], lam[k, i])
        m.lo[k, i] = min(m.lo[k, i], lam[k, i])
    end
    return m
end
hd_sigma(m) = [maximum(m.hi[k, i] - m.lo[k, i] for i in axes(m.hi, 2)) for k in axes(m.hi, 1)]

"Spread sigma(n) of E95 over the member tables (steps x exponents)."
function hd_spread(mats)
    m = hd_members(size(mats[1], 1), maximum(x -> size(x, 2), mats))
    foreach(x -> hd_member!(m, x), mats)
    return hd_sigma(m)
end

# First recorded step from which `ok` holds at every later step; `nothing` if it does not hold at the end.
function hd_from(n::AbstractVector, ok::AbstractVector{Bool})
    k = findlast(!, ok)
    k === nothing && return n[1]
    return k == length(n) ? nothing : n[k + 1]
end

"Agreement time of E95: `(n, reached)`; an orbit that never agrees gets N_1."
function hd_n_agr(n::AbstractVector, s::AbstractVector, lref::Real, p)
    x = hd_from(n, [v <= p.agree_tol * lref for v in s])
    return x === nothing ? (n = p.N_1, reached = false) : (n = Int(x), reached = true)
end

# n_conv of the old text (E95, reported): every member and index inside conv_tol max(|ref_i|, conv_floor lambda_ref) of the `est1` L5 value.
function hd_n_conv(n, m, ref, p)
    band = [p.conv_tol * max(abs(r), p.conv_floor * ref[1]) for r in ref]
    x = hd_from(n, [all(i -> m.hi[k, i] - ref[i] <= band[i] && ref[i] - m.lo[k, i] <= band[i], eachindex(ref)) for k in eachindex(n)])
    return x === nothing ? p.N_1 : Int(x)
end

"H2b verdict of one set (E96): intervals of d and d_0, upper end of E_eff, m_ref."
function hd_h2b(d, d0, e_hi, m_ref, p)
    (d0[1] > 0 || d0[2] < 0) && return :inconclusive
    lo, hi = d
    (lo > 0 || hi < 0) && min(abs(lo), abs(hi)) >= p.effect_factor * e_hi && return :supported
    lo <= 0 <= hi && max(abs(lo), abs(hi)) <= p.null_band * m_ref && return :falsified
    return :inconclusive
end

"Least-squares slope of `y` on `x`."
function hd_slope(x::AbstractVector, y::AbstractVector)
    mx, my = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- mx) .* (y .- my)) / sum(abs2, x .- mx)
end

_hd_gali_k(X::Symbol) = X === :GALI_2 ? 2 : X === :GALI_3 ? 3 : X === :GALI_4 ? 4 : 0
_hd_floor(k) = 2k * eps(Float64)

"Resolvable horizon of GALI_k (E98)."
hd_n_res(k::Integer, p) = k == 2 ? Inf : (p.floor_factor * _hd_floor(k))^(-1 / (2 * (k - 2)))

"N_c(X): the largest budget not above n_res(k) for GALI_k with k >= 3, N_c otherwise."
function hd_n_c(X::Symbol, p)
    k = _hd_gali_k(X)
    k >= 3 || return p.N_c
    lim = hd_n_res(k, p)
    return maximum(b for b in p.budgets if b <= lim)
end

"""
    hd_verdict(X, n, a, b, p; h) -> :chaotic, :regular or :undecided

Table V1 at the recorded step `n`: `a` is the value at `n`, `b` the value at n'(n) (ratio rules; `g` for LE).
"""
function hd_verdict(X::Symbol, n, a, b, p; h::Real = 1.0)
    isfinite(a) || return :undecided
    k = _hd_gali_k(X)
    if k > 0
        a < _hd_floor(k) && n > hd_n_res(k, p) && return :undecided
        return a <= p.zeta / float(n)^(2 * (k - 2)) ? :chaotic : :regular
    end
    (isfinite(b) && b > 0) || return :undecided
    chaos = a / b >= p.ratio_chaotic
    X === :LE && (t = n * h; chaos &= a / t >= hd_phi(t, p))
    return chaos ? :chaotic : :regular
end

# The verdicts of one indicator at every recorded step: values `v` (g for LE).
function hd_verdicts(X::Symbol, n, v, p; h = 1.0)
    return Symbol[hd_verdict(X, n[i], v[i], _hd_gali_k(X) > 0 ? NaN : v[hd_nearest(n, n[i] / 10)], p; h = h) for i in eachindex(n)]
end

"Verdict at budget `b`: at the first recorded step not before it."
function hd_at(n, vs, b)
    i = findfirst(>=(b), n)
    return i === nothing ? :undecided : vs[i]
end

"Detection time of H3b (E99): `(n, censored)`."
function hd_t_det(n::AbstractVector, vs::AbstractVector, rho::Symbol, ncx::Real, p)
    want = rho === :R ? :regular : :chaotic
    cens = floor(Int, ncx * p.detect_fraction)
    keep = [i for i in eachindex(n) if p.detect_from <= n[i] <= ncx]
    isempty(keep) && return (n = cens, censored = true)
    x = hd_from(n[keep], vs[keep] .== want)
    return x === nothing || x > ncx * p.detect_fraction ? (n = cens, censored = true) : (n = Int(x), censored = false)
end

"Q of H3b: the largest median over the smallest uncensored one; `nothing` (replicate: 1) if every median is censored."
function hd_q_det(M::AbstractDict, cens::AbstractDict; replicate::Bool = false)
    open_ = [M[X] for X in keys(M) if M[X] < cens[X]]
    isempty(open_) && return replicate ? 1.0 : nothing
    return maximum(values(M)) / minimum(open_)
end

"Slopes (s_2, s_3, s_4) of ln GALI_k on ln n over `slope_window` (E99); `nothing` with a non-finite or non-positive value in the window."
function hd_gali_slopes(m::AbstractVector, G::AbstractMatrix, p)
    w = [i for i in eachindex(m) if p.slope_window[1] <= m[i] <= p.slope_window[2]]
    (length(w) >= 2 && all(x -> isfinite(x) && x > 0, view(G, w, :))) || return nothing
    x = log.(m[w])
    return ntuple(k -> hd_slope(x, log.(G[w, k])), 3)
end

# Standard errors of the three slopes of `hd_gali_slopes` (M7), or `nothing` where the slopes are.
function hd_gali_slope_errors(m::AbstractVector, G::AbstractMatrix, p)
    sl = hd_gali_slopes(m, G, p)
    w = [i for i in eachindex(m) if p.slope_window[1] <= m[i] <= p.slope_window[2]]
    (sl === nothing || length(w) < 3) && return nothing
    x = log.(m[w])
    dx = x .- sum(x) / length(x)
    return ntuple(3) do k
        y = log.(G[w, k])
        sqrt(sum(abs2, y .- sum(y) / length(y) .- sl[k] .* dx) / (length(w) - 2) / sum(abs2, dx))
    end
end

_hd_fits(sl, s, p) = all(k -> abs(sl[k - 1] - (k <= s ? 0.0 : -2.0 * (k - s))) <= p.slope_tol, 2:4)
"Identified torus dimension: the s in 1 to 4 whose pattern fits all three slopes, or `nothing`."
hd_torus(sl, p) = (i = findfirst(s -> _hd_fits(sl, s, p), 1:4); i)
"The pattern of a regular orbit with N = 2 (slopes 0, -2, -4)."
hd_pattern(sl, p) = _hd_fits(sl, 2, p)

"RP4b decay rate: minus the slope of ln GALI_k on n inside the window, or `nothing` with fewer than three points."
function hd_rate(n::AbstractVector, g::AbstractVector)
    w = [i for i in eachindex(n) if HD_RATE_WINDOW[1] <= g[i] <= HD_RATE_WINDOW[2]]
    return length(w) < HD_RATE_POINTS ? nothing : -hd_slope(Float64.(n[w]), log.(g[w]))
end

# Distribution function at the bin edges of a stored histogram (underflow, bins, overflow): log10 theta and the share below it.
function hd_cdf_edges(hist, lo, hi)
    nb, tot = length(hist) - 2, sum(hist)
    return [lo + (hi - lo) * j / nb for j in 0:nb], cumsum(hist)[1:(nb + 1)] ./ tot
end

"Quantile `q` of theta from a pooled histogram (bin edges, linear interpolation in log10)."
function hd_hist_quantile(hist, lo::Real, hi::Real, q::Real)
    x, F = hd_cdf_edges(hist, lo, hi)
    j = findfirst(>=(q), F)
    j === nothing && return 10.0^hi
    j == 1 && return 10.0^lo
    return 10.0^(x[j - 1] + (x[j] - x[j - 1]) * (q - F[j - 1]) / (F[j] - F[j - 1]))
end

# Slope of log10 F against log10 theta over the bin edges inside HD_H4_WINDOW where F > 0.
function hd_cdf_slope(hist, lo, hi)
    x, F = hd_cdf_edges(hist, lo, hi)
    w = [i for i in eachindex(x) if log10(HD_H4_WINDOW[1]) - 1e-9 <= x[i] <= log10(HD_H4_WINDOW[2]) + 1e-9 && F[i] > 0]
    return length(w) < 2 ? nothing : hd_slope(x[w], log10.(F[w]))
end

"Orbits of a failed `clv` chunk that H4 keeps (E91): every reason a health error of kind `pilot` or `unstable set` (known before the covariant-vector run), none naming the orbit."
function hd_clv_kept(reasons, ids)
    own(r) = startswith(r, "numerical health error: ") && occursin(r"NumericalHealthError: (pilot|unstable set)\b", r)
    (!isempty(reasons) && all(own, reasons)) || return Int[]
    named = Set(parse(Int, m.captures[1]) for r in reasons for m in eachmatch(r"orbit (\d+)", r))
    return Int[i for i in ids if !(i in named)]
end
