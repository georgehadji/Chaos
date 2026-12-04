# System kinds in the element type of an item (Amendment D125, E44, E45, E55, E56): maps and one-step maps built from the exact texts of the panel,
# starts, integrator texts and seeded frames. A system kind is carried by an item as (`system`, `param`, `start`, `integrator`) texts only.

"Canonical text of an integrator (E45, E55): `method,scheme,step`, the scheme empty for a method without table choice."
integrator_text(integ) = join((integ.method, integ.scheme === nothing ? "" : integ.scheme, integ.step), ",")

"The `(method, scheme, step)` named tuple of a canonical integrator text."
function parse_integrator_text(s::AbstractString)
    m, sch, step = split(s, ","; limit = 3)
    return (method = String(m), scheme = isempty(sch) ? nothing : String(sch), step = String(step))
end

"Exact step `h` of a canonical integrator text in the element type `T`."
integrator_step(::Type{T}, s::AbstractString) where {T} = exact_text(T, parse_integrator_text(s).step)

# The y5 linear map of the control (E54): blocks of eigenvalues mu_i and 1 / mu_i in the pairs (q_i, p_i), built in the element type from the exact texts.
function _y5_map(::Type{T}, param::AbstractString) where {T}
    blocks = setprecision(BigFloat, 256) do
        [hyperbolic_block(T, log(exact_big(m))) for m in split(param, ";")]
    end
    return LinearSymplecticMap(length(blocks) == 1 ? only(blocks) : block_diagonal(blocks...))
end

"""
    systems_map(T, system, param[, integrator]; wrapped = false)

The map of a system kind of E44 in the element type `T`: `froeschle` (`nu;kappa;mu`), `chain` (`N;K;eps;boundary`), `linear` (the y5 control, `mu_1;...;mu_n`) or `henon_heiles`
(`param` is the energy, not used by the map; `integrator` is the canonical text of E45 and the result the one-step map of the integrator). A wrapped map exists for maps only.
"""
function systems_map(::Type{T}, system::AbstractString, param::AbstractString, integrator = nothing; wrapped::Bool = false) where {T}
    if system == "henon_heiles"
        wrapped && throw(ArgumentError("coordinate_mode wrapped is not defined for the flow of a henon_heiles cell"))
        integ = parse_integrator_text(integrator)
        return IntegratorMap(integrator_method(T, integ.method, integ.scheme), HenonHeilesFlow(), exact_text(T, integ.step))
    elseif system == "froeschle"
        nu, ka, mu = (exact_text(T, p) for p in split(param, ";"))
        return wrapped ? WrappedFroeschleMap(nu, ka, mu) : FroeschleMap(nu, ka, mu)
    elseif system == "chain"
        N, K, eps, bd = split(param, ";")
        n, Kt, et = parse(Int, N), exact_text(T, K), exact_text(T, eps)
        return wrapped ? WrappedStandardMapChain(n, Kt, et; boundary = Symbol(bd)) : StandardMapChain(n, Kt, et; boundary = Symbol(bd))
    elseif system == "linear"
        return _y5_map(T, param)
    end
    throw(ArgumentError("unknown system kind $(repr(system))"))
end

"The start of an item (the comma-joined decimal texts of the panel) as an `SVector` in the element type, each component the binary64 value of the text widened exactly (every precision widens the binary64 start, D125 spec)."
start_vector(::Type{T}, start::AbstractString) where {T} = (v = split(start, ","); SVector{length(v), T}(ntuple(i -> T(parse(Float64, v[i])), length(v))))

"State dimension `d` of a start text."
start_dimension(start::AbstractString) = count(==(','), start) + 1

"""
    seeded_frame(T, run_seed, orbit, label, Val(d), Val(k)) -> SMatrix{d, k, T}

The deviation frame of label `label` (E56): label `"a"` is `initial_deviations(run_seed, orbit)`, another label the same rule with the 64-bit identifier of the first 8 bytes,
big-endian, of SHA-256 over `chaoslab-frame-1|<orbit>|<label>`. The frame of `k` columns is the first `k` columns of the frame of any larger `k`.
"""
function seeded_frame(::Type{T}, run_seed::Integer, orbit::Integer, label::AbstractString, ::Val{d}, ::Val{k}) where {T, d, k}
    id = label == "a" ? UInt64(orbit) : _seed64("chaoslab-frame-1|$(orbit)|$(label)")
    return initial_deviations(run_seed, id, Val(d), Val(k), T)
end

"Whether an item is on a system kind of this amendment (its start is the list of `start`, not `x0` and `p0`)."
is_md_item(it) = hasproperty(it, :start)
