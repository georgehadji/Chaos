# Study moonless-obliquity-gyr: the orbit of the Earth from an archive of Zenodo record 4299102 (REBOUND 3.10.1). Included by the scripts of the study.
# Layout: 64 bytes of text, the first state as fields (type, size, data), then snapshots of equal length, each closed by an 8-byte block (index, back, forward).
# The stored time is a sum of 2e11 rounded steps and can drift by 1e-5 of its value (rounding at 3e10); the time here is the number of steps times the step.
# The stored Jacobi coordinates lack the last half drift of the integrator, which leaves k, h, q and p unchanged,
# and the inverse corrector, which changes them by less than 1e-7 (spin-precession-states.jl).
using Chaoslab, StaticArrays, LinearAlgebra, Mmap
const AR_T, AR_STEP, AR_JACOBI, AR_PARTICLES, AR_END = 0x00000000, 0x00000003, 0x00000068, 0x00000055, 0x0000270f      # field types 0, 3, 104, 85, 9999
const AR_COUNT = 453_036                          # steps between two snapshots
const AR_YEAR = 365.256898326 / 365.25            # 2 pi of the code units in years of 365.25 days

ar_get(::Type{T}, b, o) where {T} = only(reinterpret(T, b[(o + 1):(o + sizeof(T))]))
"Offsets of the data of every field from `o` on, and the offset behind the last one."
function ar_fields(b, o)
    d = Dict{UInt32, Int}()
    while true
        ty = ar_get(UInt32, b, o); d[ty] = o + 16; o += 16 + Int(ar_get(UInt64, b, o + 8))
        ty == AR_END && return d, o
    end
end

"""
    read_archive(path) -> (; dt, orbit, ecc, mass)

For every complete snapshot: the time is `i dt` in years; `orbit` = SVector(k, h, q, p) of the Earth, `ecc` the largest eccentricity of a planet. `mass` in solar masses.
An error for an unexpected layout, a gap, or a stored time that contradicts the number of steps.
"""
function read_archive(path)
    b = Mmap.mmap(path, Vector{UInt8}); b[1:14] == codeunits("REBOUND Binary") || error("$path is not a REBOUND file")
    head, stop = ar_fields(b, 64); first, next = ar_fields(b, stop + 8); stride = next - stop; n = (length(b) - stop - 8) ÷ stride
    mass = SVector{9}(ar_get(Float64, b, head[AR_PARTICLES] + 128 * (j - 1) + 72) for j in 1:9); mu = cumsum(mass)
    t = Vector{Float64}(undef, n); orbit = Vector{SVector{4, Float64}}(undef, n); ecc = similar(t); step = ar_get(Float64, b, head[AR_STEP])
    Threads.@threads for i in 1:n
        o = (i - 1) * stride; s = view(b, (o + 1):(o + stride + stop + 8)); w(at) = ar_get(Float64, s, at)
        ar_get(UInt32, s, first[AR_JACOBI] - 16) == AR_JACOBI && ar_get(Int32, s, stop + stride) == i || error("snapshot $i of $path is damaged")
        t[i] = w(first[AR_T]); e = 0.0
        for j in 2:9
            a = first[AR_JACOBI] + 128 * (j - 1)
            y = orbit_from_state(SVector(w(a), w(a + 8), w(a + 16)), SVector(w(a + 24), w(a + 32), w(a + 40)), mu[j])
            j == 4 && (orbit[i] = y); e = max(e, hypot(y[1], y[2]))
        end
        ecc[i] = e
    end
    all(i -> abs((t[i] - (i == 1 ? 0.0 : t[i - 1])) / step - AR_COUNT) < 10, 1:n) || error("the snapshots of $path are not $AR_COUNT steps apart")
    return (; dt = AR_COUNT * step / 2pi * AR_YEAR, orbit, ecc, mass)
end
"The orbit of `read_archive` as a table with ten knots per snapshot interval."
archive_orbit(a) = refined_orbit(a.dt, a.dt, a.orbit, 10)

"The panel: the first 32 of `shuffle(StableRNG(174), ids)`, ids in ascending order; a negative number is written m... in the file name."
const PANEL = (-1150, -1115, -915, -850, -785, -715, -615, -585, -515, -450, -385, -285, -215, -25, -15, 15,
               115, 250, 285, 315, 350, 415, 485, 585, 675, 685, 850, 985, 1015, 1075, 1085, 1150)
const SPINS = (1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4)
const START = 300_000.0                           # years; the refined table begins at 250 004
label(id) = (id < 0 ? "m" : "p") * string(abs(id))
archive_path(dir, id) = joinpath(dir, "solarsystem_$(label(id)).bin")
