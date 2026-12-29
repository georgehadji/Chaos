# Streams, predicates and draws of the panel scheme `systems` (Amendment D125, E46 to E54): pure functions of (seed, text) and of the rule values.
# Nothing here depends on threads, devices or time. Notation: E46 map points, E47 flow starts, E48 floor and ratio, E49 classes, E50 Lambda_q,
# E51 draw, E53 subset D, E54 control exponents.

const SYS_STREAM_RULE = "first 8 bytes, big-endian, of SHA-256 over the UTF-8 text \"chaoslab-screen-md-1|<seed>|<cell id>\" (screening points and flow starts), " *
    "\"chaoslab-screen-md-1|<seed>|<cell id>|dev\" (deviation seed), \"chaoslab-panel-md-1|<seed>|<cell id>|<class id>\" (draw) and " *
    "\"chaoslab-d-md-1|<seed>|<cell id>|<class id>\" (subset D); StableRNGs.StableRNG (package version in stablerngs_version)"

const SYS_BIT_REGULAR, SYS_BIT_CHAOTIC, SYS_BIT_WEAK, SYS_BIT_STRONG = 0x01, 0x02, 0x04, 0x08

screen_stream_text(seed, cell) = "chaoslab-screen-md-1|$(seed)|$(cell)"
screen_dev_seed(seed, cell) = _seed64("chaoslab-screen-md-1|$(seed)|$(cell)|dev")
systems_draw_seed(seed, cell, cls) = _seed64("chaoslab-panel-md-1|$(seed)|$(cell)|$(cls)")
systems_d_seed(seed, cell, cls) = _seed64("chaoslab-d-md-1|$(seed)|$(cell)|$(cls)")
pilot_stream_seed(label, cell) = _seed64("chaoslab-pilot-md-1|$(label)|$(cell)")

# ---------------------------------------------------------------- exact texts
const _EXACT_TEXT = r"^[+-]?\d+(\.\d+)?([eE][+-]?\d+)?(/\d+)?$"

"True for an exact text of the grammar of the panel and run block: a decimal (with optional exponent) or an integer-over-integer rational."
exact_text_ok(s) = s isa AbstractString && occursin(_EXACT_TEXT, strip(s))

"Value of an exact text at the ambient BigFloat precision (`NaN` or `Inf` for a zero denominator); the text must satisfy [`exact_text_ok`](@ref)."
function exact_big(s::AbstractString)
    t = strip(s)
    occursin('/', t) || return parse(BigFloat, t)
    a, b = split(t, '/')
    return parse(BigFloat, a) / parse(BigFloat, b)
end

"The exact text `s` rounded once into the element type `T` (the rule of E0: no binary64 detour for a wider type)."
function exact_text(::Type{T}, s::AbstractString) where {T}
    t = strip(s)
    if occursin('/', t)
        a, b = split(t, '/')
        return exact(T, parse(BigInt, a)) / exact(T, parse(BigInt, b))
    end
    return exact(T, String(t))
end

"Exact rational of a text such as `\"9/10\"` or `\"0.25\"`, or `nothing` when the text is not exact."
function exact_rational(s::AbstractString)
    exact_text_ok(s) || return nothing
    t = strip(s)
    occursin(r"[eE]", t) && return nothing
    if occursin('/', t)
        a, b = tryparse.(BigInt, split(t, '/'))
        (a === nothing || b === nothing || b == 0) && return nothing      # "1.5/3" is not a quotient of integers
        return Rational{BigInt}(a, b)
    end
    neg = startswith(t, "-")
    u = lstrip(t, ['+', '-'])
    ip, fp = occursin('.', u) ? split(u, '.') : (u, "")
    num = parse(BigInt, ip * fp)
    r = Rational{BigInt}(num, BigInt(10)^length(fp))
    return neg ? -r : r
end

# ---------------------------------------------------------------- E46, E47
"""
    systems_points(seed, cell, d, M) -> Vector{Vector{Float64}}

The first `M` screening points of a map cell (E46): coordinate `i` of point `j` is `RN(2 pi u)` for the `((j - 1) d + i)`-th uniform of the stream of the
cell, `RN` the binary64 nearest to the 256-bit product. All coordinates, momenta included, lie in `[0, 2 pi)`.
"""
function systems_points(seed::Integer, cell::AbstractString, d::Integer, M::Integer; stream::AbstractString = screen_stream_text(seed, cell))
    rng = StableRNG(_seed64(stream))
    return setprecision(BigFloat, 256) do
        tp = 2 * BigFloat(pi)
        [[Float64(tp * BigFloat(rand(rng))) for _ in 1:d] for _ in 1:M]
    end
end

"""
    systems_flow_starts(seed, cell, energy, window, M; stream = <E46 text>) -> (starts, pairs)

The first `M` starts `(0, q2, p1, p2)` of a Henon-Heiles cell (E47): pairs `(u1, u2)` of the stream give `q2` and `p2` in the window (4 exact texts
`q2_lo, q2_hi, p2_lo, p2_hi`, evaluated at 256 bits, rounded once); a pair is accepted when `energy_start` gives `:ok`. `pairs` counts the pairs consumed.
An `ArgumentError` after more than `1000 M` pairs (a window outside the energy surface).
"""
function systems_flow_starts(seed::Integer, cell::AbstractString, energy::AbstractString, window, M::Integer; stream::AbstractString = screen_stream_text(seed, cell))
    rng = StableRNG(_seed64(stream))
    E = setprecision(() -> Float64(exact_big(energy)), BigFloat, 256)
    lo1, hi1, lo2, hi2 = setprecision(() -> map(exact_big, collect(window)), BigFloat, 256)
    starts = Vector{Float64}[]
    pairs = 0
    while length(starts) < M
        pairs > 1000 * M && throw(ArgumentError("cell `$cell`: too many rejections: $pairs (q2, p2) pairs consumed for $M starts (the window is outside the energy surface)"))
        u1, u2 = rand(rng), rand(rng)
        pairs += 1
        q2, p2 = setprecision(BigFloat, 256) do
            (Float64(lo1 + (hi1 - lo1) * BigFloat(u1)), Float64(lo2 + (hi2 - lo2) * BigFloat(u2)))
        end
        z, st = energy_start(HenonHeilesFlow(), E, q2, p2)
        st === :ok && push!(starts, Float64.(collect(z)))
    end
    return starts, pairs
end

# ---------------------------------------------------------------- E48, E49, E50
"""
    screen_floor(floor_abs, floor_log, t) -> Float64

`max(floor_abs, floor_log ln(t) / t)` evaluated at 256 bits and rounded once (E48); `t` an integer or a BigFloat.
"""
screen_floor(floor_abs::Real, floor_log::Real, t::Union{Integer, BigFloat}) =
    setprecision(() -> Float64(max(BigFloat(floor_abs), BigFloat(floor_log) * log(BigFloat(t)) / BigFloat(t))), BigFloat, 256)

"`r = G(N_scr) / G(N_scr / back)`, or `nothing` when `G(N_scr / back) <= 0` or a value is not finite (E48)."
screen_ratio(GN::Real, Gb::Real) = (isfinite(GN) && isfinite(Gb) && Gb > 0) ? Float64(GN / Gb) : nothing

"""
    class_bits(lambda, r, phi, rules, Lq) -> UInt8

The class bits of one screened point (E49): regular `0x01`, chaotic `0x02`, weak `0x04`, strong `0x08` (the last two only with chaotic). `r === nothing`: no bits.
`rules` has `ratio_regular_max`, `ratio_chaotic_min`, `ratio_weak_min`, `weak_fraction`; `Lq` is `nothing` when the cell quantile is undefined.
"""
function class_bits(lam::Float64, r, phi::Float64, rules, Lq)
    r === nothing && return 0x00
    bits = 0x00
    (r <= rules.ratio_regular_max && lam < phi) && (bits |= SYS_BIT_REGULAR)
    if r >= rules.ratio_chaotic_min && lam >= phi
        weak = r >= rules.ratio_weak_min
        if !weak && Lq !== nothing
            thr = setprecision(() -> Float64(BigFloat(rules.weak_fraction) * BigFloat(Lq)), BigFloat, 256)
            weak = lam <= thr
        end
        bits |= SYS_BIT_CHAOTIC | (weak ? SYS_BIT_WEAK : SYS_BIT_STRONG)
    end
    return bits
end

"""
    cell_quantile(lambdas, q) -> Union{Float64, Nothing}

Lambda_q of a cell (E50): the value of rank `ceil(q M_c)` (nearest rank, exact integer arithmetic, `q` an exact text) of the ascending list; `nothing` for an empty list.
"""
function cell_quantile(lams::AbstractVector, q::AbstractString)
    isempty(lams) && return nothing
    qr = something(exact_rational(q))
    M = length(lams)
    rank = Int(cld(numerator(qr) * M, denominator(qr)))
    return Float64(sort(Float64.(lams))[clamp(rank, 1, M)])
end

# ---------------------------------------------------------------- E51, E53
"The draw of a class pool (E51): partial Fisher-Yates of the ascending `pool` on the stream of (seed, cell, class); `size <= 0` draws nothing."
systems_draw(seed::Integer, cell, cls, pool, size::Integer) = size <= 0 ? Int[] : draw_candidates(StableRNG(systems_draw_seed(seed, cell, cls)), pool, size)

"Sorted draw indices of subset D (E53) of a cell and class with `n` drawn orbits, fraction `f` (an exact text) and `d_min`."
function systems_dsubset(seed::Integer, cell, cls, n::Integer, f::AbstractString, dmin::Integer)
    n == 0 && return Int[]
    m = min(n, max(dmin, d_size(something(exact_rational(f)), n)))
    return sort!(draw_candidates(StableRNG(systems_d_seed(seed, cell, cls)), 1:n, m))
end

# ---------------------------------------------------------------- E54
"""
    control_exponents(control) -> Vector{Float64}

The exact exponents of a control of the panel (E54): `y5` (`dimension`, `mu`): `+ln mu_i` and `-ln mu_i`; `chain_origin` (`N`, `K`): `N` copies of `+x` and of `-x`,
`x = ln((2 + K + sqrt((2 + K)^2 - 4)) / 2)`; evaluated at 256 bits, rounded once, descending.
"""
function control_exponents(c::AbstractDict)
    kind = get(c, "kind", "")
    return setprecision(BigFloat, 256) do
        if kind == "y5"
            dim = c["dimension"]
            (dim isa Integer && dim >= 2 && iseven(dim)) || throw(ArgumentError("control `$(c["id"])`: `dimension` must be an even integer of at least 2, got $(repr(dim))"))
            mu = c["mu"]
            (mu isa AbstractVector && length(mu) == dim ÷ 2) || throw(ArgumentError("control `$(c["id"])`: `mu` must list dimension / 2 = $(dim ÷ 2) exact texts"))
            v = BigFloat[]
            for m in mu
                x = exact_text_ok(m) ? exact_big(m) : BigFloat(NaN)
                (isfinite(x) && x > 1) || throw(ArgumentError("control `$(c["id"])`: `mu` entry $(repr(m)) must be an exact text above 1"))
                push!(v, log(x), -log(x))
            end
            return Float64.(sort(v; rev = true))
        end
        K = exact_big(c["K"])
        x = log((2 + K + sqrt((2 + K)^2 - 4)) / 2)
        return Float64.(vcat(fill(x, c["N"]), fill(-x, c["N"])))
    end
end
