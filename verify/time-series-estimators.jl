# Study time-series-estimators, stages 01 (calibration, dry run) and 03 (run): series, oracle and estimates.
#   julia -t 12 --project verify/time-series-estimators.jl selftest
#   julia -t 12 --project verify/time-series-estimators.jl <mode> <output directory> [<settings.json>]
# Modes: calibration (24 settings per estimator), calibration-regular, dry-run, dry-robustness, run, robustness; all but the first
# need the settings that verify/time-series-estimators-analysis.py selects. One table per part, <slug>-<part>.tsv, and a manifest.
# A chunk is one set, coupling and N. Finished chunks are kept beside the table, so a stopped run is started again with the
# same command. A failed chunk is named in the manifest and leaves its table unwritten; the analysis then refuses to decide.
# Definitions: the preregistration, sections "Panel", "Methods", "Metrics". It is the home of every number here.
using Chaoslab, StaticArrays, StableRNGs, Statistics, Random, Printf, SHA, Dates
import JSON

const SLUG = "time-series-estimators"
const ROOT = normpath(joinpath(@__DIR__, ".."))
const PREREG = joinpath(ROOT, "workspaces/study/stages/01-design/output/$SLUG-preregistration.md")
const LENGTHS = (512, 2048, 8192)
const NMAX = 8192
const NOISES = (0.0, 0.01, 0.03, 0.10)
const DISCARD, HORIZON, STEPS = 100, 10^5, 60
const CHAOTIC, REGULAR = 100.0, 20.0      # limits on G
const FIRST_BLOCK, MAX_DRAWS = 200, 2000
const SURROGATES, LABEL_NOISE = 39, 0.03
const METHODS = ("wolf", "rosenstein", "kantz", "eckmann-ruelle")

# The 24 settings of each estimator, in the order of the table of the preregistration (k first, so ties go to the smaller k).
# Rosenstein and Kantz have 24 more, numbers 25 to 48, with the slope over the whole range: only for robustness run R5.
const GRID = Dict(
    "wolf" => [(; k, evolve = v, dmax = d, dmin = f * d) for k in (3, 5) for v in (1, 2, 4) for d in (0.1, 0.3) for f in (0.0, 1 / 3)],
    "rosenstein" => [(; k, margin = c, whole) for (whole, cs) in ((false, (0.25, 0.5, 1.0, 1.5)), (true, (0.5, 1.0, 1.5, 2.0))) for k in 2:7 for c in cs],
    "kantz" => [(; k, radius = r, margin = c, whole) for (whole, cs) in ((false, (0.25, 0.5)), (true, (0.5, 1.0))) for k in (3, 4, 5) for r in (0.05, 0.1, 0.2, 0.4) for c in cs],
    "eckmann-ruelle" => [(; k, tau = t, neighbours = q) for (k, t) in ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1)) for q in (6, 10, 20, 40)])

"Random stream of one item, named by seed, set, cell and number."
stream(seed, set, cell, i, use) = StableRNG(UInt64(seed) * 10^12 + UInt64(set) * 10^10 + UInt64(cell) * 10^8 + UInt64(i) * 10^3 + UInt64(use))

# --- Series ----------------------------------------------------------------------------------------------------------
main_observable(x, p) = sin(x) + 0.6 * cos(x)
other_observable(x, p) = cos(p) + 0.4 * sin(x)

"Orbit of the standard map after the discarded steps: observable from sample `from`, sums of ln growth, largest growth G."
function orbit(K, z, observable = main_observable; from = 0)
    m = StandardMap(K); w = SVector(1.0, 0.0); total = 0.0; G = 0.0
    s = Vector{Float64}(undef, NMAX); growth = zeros(NMAX + 1)
    for n in 1:DISCARD
        w = tangent(m, z) * w; w /= hypot(w[1], w[2]); z = forward(m, z)
    end
    base = 0.0
    for n in 1:max(HORIZON, from + NMAX)
        n == from + 1 && (base = total)
        w = tangent(m, z) * w; a = hypot(w[1], w[2]); w /= a; z = forward(m, z); total += log(a)
        n <= HORIZON && (G = max(G, total))
        if from < n <= from + NMAX
            s[n-from] = observable(z[1], z[2]); growth[n-from+1] = total - base
        end
    end
    return (; s, lambda = [growth[N+1] / N for N in LENGTHS], G)
end

"""
The first `count` orbits of a class for one coupling, the typical exponent of its chaotic orbits, and the counts of the draws.
With `from` > 0 the choice is the same, made on the first samples, and the orbits returned hold the later stretch.
"""
function draw(K, class, count, seed, set, cell; observable = main_observable, from = 0)
    start(i) = (r = stream(seed, set, cell, i, 1); SVector(2pi * rand(r), 2pi * rand(r)))
    found, sticky, between, draws, typical = Any[], Any[], 0, 0, nothing
    while length(found) < count && draws < MAX_DRAWS
        block = collect(draws+1:draws+FIRST_BLOCK); out = Vector{Any}(undef, length(block))
        Threads.@threads for j in eachindex(block)
            out[j] = merge((; id = block[j]), orbit(K, start(block[j]), observable))
        end
        class == :chaotic && draws == 0 && (typical = median([o.G / HORIZON for o in out if o.G >= CHAOTIC]))
        draws = last(block)
        for o in out
            if REGULAR < o.G < CHAOTIC
                between += 1
            elseif class == :chaotic && o.G >= CHAOTIC
                push!(o.lambda[end] < typical / 2 ? sticky : found, o)
            elseif class == :regular && o.G <= REGULAR
                push!(found, o)
            end
        end
    end
    length(found) >= count || error("only $(length(found)) of $count $class orbits at K = $K after $draws draws")
    orbits = found[1:count]
    filter!(o -> o.id < last(orbits).id, sticky)          # only those that were replaced
    from > 0 && (orbits = [merge((; o.id), orbit(K, start(o.id), observable; from)) for o in orbits])
    return (; orbits, typical, sticky, between, draws)
end

"Diffusing phase with correlation time t_c (set N2)."
function phase_noise(tc, rng)
    theta = 2pi * rand(rng); step = sqrt(2 / tc); s = Vector{Float64}(undef, NMAX)
    for n in 1:DISCARD+NMAX
        theta += step * randn(rng); n > DISCARD && (s[n-DISCARD] = main_observable(theta, 0.0))
    end
    return s
end

"Standard map whose kick has a random phase (set N3)."
function random_kicks(K, rng)
    x, p = 2pi * rand(rng), 2pi * rand(rng); s = Vector{Float64}(undef, NMAX)
    for n in 1:DISCARD+NMAX
        p += K * sin(2pi * rand(rng)); x += p; n > DISCARD && (s[n-DISCARD] = main_observable(x, p))
    end
    return s
end

"Observed series: the first N samples, with noise in units of the deviation of the whole clean series. Nested in N and noise."
observed(clean, unit, N, noise) = clean[1:N] .+ (noise * std(clean)) .* unit[1:N]

# --- Surrogates (HeggerKantzSchreiber1999, Section VIII.B) -----------------------------------------------------------
"In-place Fourier transform for a power of two; `twiddle[j+1] = exp(-2 pi i j / n)`."
function fft!(a::Vector{ComplexF64}, twiddle)
    n = length(a); j = 1
    for i in 1:n-1
        i < j && ((a[i], a[j]) = (a[j], a[i]))
        m = n >> 1
        while m >= 1 && j > m; j -= m; m >>= 1; end
        j += m
    end
    len = 2
    while len <= n
        half, stride = len >> 1, n ÷ len
        for i in 1:len:n, k in 0:half-1
            u, v = a[i+k], a[i+k+half] * twiddle[k*stride+1]
            a[i+k], a[i+k+half] = u + v, u - v
        end
        len <<= 1
    end
    return a
end
twiddles(n) = [cispi(-2j / n) for j in 0:n÷2-1]

"A series with the values of `s` and nearly its spectrum: `(; series, error)`, error over the amplitudes without frequency 0."
function surrogate(s, rng)
    n = length(s); ispow2(n) || throw(ArgumentError("the length must be a power of two, got $n"))
    tw, sorted = twiddles(n), sort(s)
    amplitude = abs.(fft!(complex(s), tw)); order = zeros(Int, n); last_order = zeros(Int, n)
    r, buffer = shuffle(rng, s), Vector{ComplexF64}(undef, n)
    for _ in 1:200
        buffer .= r; fft!(buffer, tw)
        # Inverse transform through the conjugate; the factor 1/n does not change the order.
        for i in 1:n; a = abs(buffer[i]); buffer[i] = a > 0 ? conj(buffer[i]) * (amplitude[i] / a) : complex(amplitude[i]); end
        fft!(buffer, tw); sortperm!(order, real.(buffer))
        order == last_order && break
        r[order] .= sorted; last_order .= order
    end
    b = abs.(fft!(complex(r), tw))
    return (; series = r, error = sqrt(sum(abs2, @view(b[2:end]) .- @view(amplitude[2:end])) / sum(abs2, @view amplitude[2:end])))
end

# --- Estimators ------------------------------------------------------------------------------------------------------
"First lag with autocorrelation below 1/e, at least 10 and at most N / 10."
function window(s)
    n = length(s); d = s .- mean(s); c0 = sum(abs2, d); top = n ÷ 10
    for lag in 1:top
        sum(d[i] * d[i+lag] for i in 1:n-lag) < c0 / exp(1) && return clamp(lag, 10, top)
    end
    return top
end

"""
Largest slope over three consecutive steps of the curve S, between step `start` and the step before S first exceeds its
saturation minus `margin`; with `whole`, the slope over that whole range.
"""
function range_slope(S, start, margin, whole = false)
    all(isfinite, S) || return (NaN, "curve without values")
    top = mean(@view S[52:61]) - margin          # steps 51 to 60
    stop = start - 1
    while stop < STEPS && S[stop+2] <= top; stop += 1; end
    stop - start >= 2 || return (NaN, "no range")
    return (whole ? curve_slope(S, start:stop) : maximum(curve_slope(S, i:i+2) for i in start:stop-2), "")
end

"Estimates of one estimator for several settings, `(value, reason)`; a reason marks an abstention. Curves are shared."
function estimates(method, s, w, settings)
    sd, curves = std(s), Dict{Any, Any}()
    curve(f, key) = get!(curves, key) do
        try f() catch err; err isa ArgumentError ? err : rethrow() end
    end
    return map(settings) do c
        try
            if method == "wolf"
                r = wolf_exponent(s, c.k; tau = 1, evolve = c.evolve, w, dmin = c.dmin * sd, dmax = c.dmax * sd, theta = 0.3)
                return (Float64(r.exponent), "")
            elseif method == "rosenstein"
                r = curve(() -> rosenstein_curve(s, c.k; tau = 1, w, n = STEPS, ntasks = 1), c.k)
                r isa ArgumentError && throw(r)
                return range_slope(r.divergence, c.k, c.margin, c.whole)      # (k-1) tau + 1 with tau = 1
            elseif method == "kantz"
                r = curve(() -> kantz_curve(s, c.k; tau = 1, w, n = STEPS, radius = c.radius * sd, min_neighbours = 1, ntasks = 1), (c.k, c.radius))
                r isa ArgumentError && throw(r)
                count(>(0), r.neighbours) >= 50 || return (NaN, "fewer than 50 vectors with a neighbour")
                return range_slope(r.divergence, 1, c.margin, c.whole)
            else
                r = eckmann_ruelle_spectrum(s, c.k; tau = c.tau, w, neighbours = c.neighbours, ntasks = 1)
                return (Float64(maximum(r.exponents)), "")
            end
        catch err
            err isa ArgumentError || rethrow()
            return (NaN, replace(first(split(err.msg, r"[:,]")), r"\s+" => " "))
        end
    end
end

# --- Items and tables ------------------------------------------------------------------------------------------------
# An item is one clean series with its noise numbers: set, cell (coupling or correlation time), id, oracle per length.
function orbit_items(set, number, class, Ks, count, seed; kw...)
    items, log = Any[], Any[]
    for (cell, K) in enumerate(Ks)
        d = draw(K, class, count, seed, number, cell; kw...)
        for (kind, list) in ((set, d.orbits), (set * "-sticky", d.sticky)), o in list
            unit = randn(stream(seed, number, cell, o.id, 2), NMAX)
            push!(items, (; set = kind, cell = K, id = o.id, clean = o.s, unit, lambda = o.lambda, sticky = class == :chaotic ? o.lambda .< d.typical / 2 : falses(3)))
        end
        push!(log, (; set, K, draws = d.draws, between = d.between, sticky = length(d.sticky), typical = d.typical))
    end
    return items, log
end

function noise_items(set, number, cells, count, seed, make)
    return [(r = stream(seed, number, c, i, 1); clean = make(cells[c], r);
             (; set, cell = cells[c], id = i, clean, unit = randn(stream(seed, number, c, i, 2), NMAX), lambda = fill(NaN, 3), sticky = falses(3)))
            for c in eachindex(cells) for i in 1:count]
end

const HEADER = ("set", "cell", "orbit", "N", "noise", "window", "lambda_T", "sticky", "method", "setting", "estimate", "reason", "surrogates", "spectrum_errors")
number(x) = isnan(x) ? "NaN" : @sprintf("%.8g", x)

"Rows of one series. A value that is not finite and has no reason is an error, not an abstention."
function series_rows(it, i, N, noise, chosen, count, seed, widen)
    l = findfirst(==(N), LENGTHS)
    s = observed(it.clean, it.unit, N, noise); w = min(widen * window(s), N ÷ 5)
    sur = [surrogate(s, stream(seed, 90, l, i, 100 + b)) for b in 1:count]
    errors = join(((@sprintf "%.4g" x.error) for x in sur), ',')
    valid(m, c, (v, why)) = isfinite(v) || !isempty(why) ? (v, why) : error("$m, setting $c: the value $v is not finite")
    rows = String[]
    for m in METHODS
        settings = chosen(m, N); values = estimates(m, s, w, [GRID[m][c] for c in settings])
        for (c, result) in zip(settings, values)
            v, why = valid(m, c, result)
            b = join((number(valid(m, c, only(estimates(m, x.series, w, [GRID[m][c]])))[1]) for x in sur), ',')
            push!(rows, join((it.set, it.cell, it.id, N, noise, w, number(it.lambda[l]), Int(it.sticky[l]), m, c, number(v), why, b, errors), '\t'))
        end
    end
    return rows
end

"Checksum of the code, the package versions and the settings; finished chunks are used again only under the same one."
function code_key(settings)
    code = [joinpath(d, f) for (d, _, fs) in walkdir(joinpath(ROOT, "src")) for f in fs if endswith(f, ".jl")]
    files = vcat(sort!(code), joinpath(ROOT, "Project.toml"), joinpath(ROOT, "Manifest-v1.13.toml"), @__FILE__, isempty(settings) ? String[] : settings)
    return bytes2hex(sha256(join(sha.(files)) * string(VERSION)))[1:12]
end

"One table: every item at the given lengths and noises, for the settings `chosen(method, N)`; `count` surrogates per series."
function table(out, part, key, items, lengths, noises, chosen; count = 0, seed = 0, widen = 1)
    started = time(); name = "$SLUG-$part"; dir = mkpath(joinpath(out, "$name-chunks-$key"))
    chunk(j) = (items[j[1]].set, items[j[1]].cell, j[2])
    place(c) = joinpath(dir, join(c, '_') * ".tsv")
    jobs = [(i, N, noise) for i in eachindex(items) for N in lengths for noise in noises]
    sort!(jobs; by = j -> -j[2])                  # long series first, so that the threads finish together
    chunks = unique(chunk.(jobs)); left = Dict(c => Base.count(j -> chunk(j) == c, jobs) for c in chunks)
    todo = filter(j -> !isfile(place(chunk(j))), jobs)
    rows = Dict(c => Dict{Any, Vector{String}}() for c in chunks); failed = Dict{String, String}(); guard = ReentrantLock()
    Threads.@threads :greedy for j in todo
        i, N, noise = j; c = chunk(j); lines = String[]; why = ""
        try
            lines = series_rows(items[i], i, N, noise, chosen, count, seed, widen)
        catch err
            why = "orbit $(items[i].id), noise $noise: " * first(sprint(showerror, err), 300)
        end
        lock(guard) do
            isempty(why) || get!(failed, join(c, '_'), why)
            rows[c][j] = lines; left[c] -= 1
            if left[c] == 0 && !haskey(failed, join(c, '_'))
                write(place(c) * ".part", join(l * "\n" for k in sort!(collect(keys(rows[c]))) for l in rows[c][k]))
                mv(place(c) * ".part", place(c); force = true)
            end
            left[c] == 0 && delete!(rows, c)
        end
    end
    if isempty(failed)
        open(joinpath(out, name * ".tsv"), "w") do io
            println(io, join(HEADER, '\t')); foreach(c -> write(io, read(place(c))), chunks)
        end
    end
    entry = (; file = name * ".tsv", series = length(jobs), computed = length(todo), surrogates = count, chunks = [join(c, '_') for c in chunks], failed, seconds = round(time() - started; digits = 1))
    println(Base.structdiff(entry, (; chunks = 0))); flush(stdout)
    return entry
end

# --- Modes -----------------------------------------------------------------------------------------------------------
sha(path) = bytes2hex(open(sha256, path))
git(args...) = readchomp(Cmd(`git $args`; dir = ROOT))
all_settings(m, N) = eachindex(GRID[m])
from_file(set) = (m, N) -> [Int(set["settings"][m][string(N)])]

# Couplings and sizes per mode: M, S, R, N1 and N3 share the couplings of M.
const PANEL = (; seed = 5001, M = (1.6, 2.3, 3.5), S = (5.5, 8.0), R = (0.8, 1.6, 2.3), tc = (10.0, 100.0), n = 40, n2 = 60)
const DRY = (; seed = 6002, M = (1.3, 1.9, 2.9), S = (4.6, 9.3), R = (0.6, 1.3, 1.9), tc = (15.0, 60.0), n = 20, n2 = 30)

function control_items(c)
    source, log = orbit_items("N1", 4, :chaotic, c.M, c.n, c.seed)
    n1 = [merge(it, (; clean = surrogate(it.clean, stream(c.seed, 4, 1, i, 3)).series, lambda = fill(NaN, 3), sticky = falses(3)))
          for (i, it) in enumerate(filter(x -> x.set == "N1", source))]
    return vcat(n1, noise_items("N2", 5, c.tc, c.n2, c.seed, phase_noise), noise_items("N3", 6, c.M, c.n, c.seed, random_kicks)), log
end

"Series of the labels, from the items of set M; always in this order, because the surrogates are numbered by place."
function label_items(c, m)
    r, log1 = orbit_items("R", 3, :regular, c.R, c.n, c.seed); controls, log2 = control_items(c)
    kept = filter(x -> x.set == "M", m)
    order = [merge(it, (; set = "M-shuffled", clean = shuffle(stream(c.seed, 7, 1, i, 1), it.clean), lambda = fill(NaN, 3), sticky = falses(3)))
             for (i, it) in enumerate(kept[1:3:end])]
    return vcat(kept, r, controls, order), vcat(log1, log2)
end
labels(out, part, key, c, items, chosen) = table(out, "$part-labels", key, items, (2048, 8192), (LABEL_NOISE,), chosen; count = SURROGATES, c.seed)

"The tables behind H1 to H4 for a panel."
function decision_tables(out, part, key, c, set)
    m, log1 = orbit_items("M", 1, :chaotic, c.M, c.n, c.seed); s, log2 = orbit_items("S", 2, :chaotic, c.S, c.n, c.seed)
    items, log3 = label_items(c, m); chosen = from_file(set["all"])
    return [table(out, "$part-accuracy", key, vcat(m, s), LENGTHS, NOISES, chosen), labels(out, part, key, c, items, chosen)], vcat(log1, log2, log3)
end

function robustness_tables(out, part, key, c, set)
    files, log = Any[], Any[]
    both(; kw...) = (x = orbit_items("M", 1, :chaotic, c.M, c.n, c.seed; kw...); y = orbit_items("S", 2, :chaotic, c.S, c.n, c.seed; kw...); append!(log, x[2], y[2]); filter(q -> !endswith(q.set, "sticky"), vcat(x[1], y[1])))
    run(name, items, chosen; kw...) = push!(files, table(out, "$part-$name", key, items, LENGTHS, NOISES, chosen; kw...))
    items = both(); chosen = from_file(set["all"])
    run("observable", both(; observable = other_observable), chosen)
    run("window", items, chosen; widen = 2)
    run("later", both(; from = 10^5), chosen)
    for name in sort!(filter(!=("all"), collect(keys(set))))
        run(name, items, from_file(set[name]))
    end
    # Only the settings above 24: the rows of Wolf and Eckmann-Ruelle would equal those of the run, and the analysis takes them there.
    series, more = label_items(c, items); rule = from_file(set["whole-range"])
    push!(files, labels(out, "$part-whole-range", key, c, series, (m, N) -> filter(>(24), rule(m, N))))
    return files, vcat(log, more)
end

function main(mode, out, settings = "")
    verified = any(l -> occursin(r"^\| L16 .*\| verified( \([^|]*\))? \|$", l), eachline(joinpath(ROOT, "_config/catalogs/lyapunov.md")))
    verified || error("row L16 of the catalog is not verified: gate 3 of the preregistration")
    frozen = !any(startswith("**DRAFT"), Iterators.take(eachline(PREREG), 10))
    if mode in ("run", "robustness")
        frozen || error("the preregistration is a draft")
        isempty(git("status", "--porcelain", "--", "src", "verify/$SLUG.jl", "verify/$SLUG-analysis.py", "Project.toml", "Manifest-v1.13.toml", PREREG)) ||
            error("the source, the scripts or the preregistration have uncommitted changes")
        occursin(sha(settings), read(PREREG, String)) || error("the preregistration does not name the checksum of this settings file")
    end
    set = isempty(settings) ? nothing : JSON.parsefile(settings)
    mkpath(out); started, pre, key = now(), sha(PREREG), code_key(settings); log = Any[]
    if mode == "calibration"
        items, log = orbit_items("calibration", 1, :chaotic, (1.3, 1.9, 2.9, 4.6, 9.3), 24, 4001)
        files = [table(out, "calibration", key, filter(x -> x.set == "calibration", items), LENGTHS, NOISES, all_settings)]
    elseif mode == "calibration-regular"
        items, log = orbit_items("calibration-regular", 2, :regular, (0.6, 1.3, 1.9), 24, 4001)
        files = [table(out, "calibration-regular", key, items, LENGTHS, NOISES, (m, N) -> unique(vcat(from_file(set["all"])(m, N), from_file(set["whole-range"])(m, N))))]
    elseif mode == "dry-run"
        files, log = decision_tables(out, "dry-run", key, DRY, set)
    elseif mode == "run"
        files, log = decision_tables(out, "run", key, PANEL, set)
    elseif mode == "robustness"
        files, log = robustness_tables(out, mode, key, PANEL, set)
    elseif mode == "dry-robustness"
        files, log = robustness_tables(out, mode, key, DRY, set)
    else
        error("unknown mode $mode")
    end
    sha(PREREG) == pre || error("the preregistration changed during the run")
    complete = all(f -> isempty(f.failed), files)
    open(joinpath(out, "$SLUG-$mode-manifest.json"), "w") do io
        JSON.print(io, (; study = SLUG, mode, complete, started = string(started), ended = string(now()), git_sha = git("rev-parse", "HEAD"), frozen, preregistration_sha256 = pre,
                        settings_sha256 = isempty(settings) ? "" : sha(settings), julia = string(VERSION), chaoslab = string(pkgversion(Chaoslab)),
                        threads = Threads.nthreads(), precision = "Float64", draws = log, chunks = files, files = Dict(f.file => sha(joinpath(out, f.file)) for f in files if isempty(f.failed))), 1)
    end
    complete || error("failed chunks, see the manifest; a second start computes only them")
end

# --- Self-test: no standard-map coupling of the panel or of the calibration is touched. -------------------------------
function selftest()
    check(name, ok) = (println(rpad(name, 78), ok ? "PASS" : "FAIL"); ok || (global failed = true))
    global failed = false
    rng = StableRNG(999)
    check("24 settings per estimator, all different", all(length(unique(GRID[m][1:24])) == 24 && allunique(GRID[m]) for m in METHODS))
    check("numbers above 24 are the slopes over the whole range", all(all(c.whole == (i > 24) for (i, c) in enumerate(GRID[m])) && length(GRID[m]) == 48 for m in ("rosenstein", "kantz")))
    a = randn(rng, ComplexF64, 64); direct = [sum(a[j+1] * cispi(-2j * k / 64) for j in 0:63) for k in 0:63]
    check("Fourier transform against the sum", maximum(abs, fft!(copy(a), twiddles(64)) .- direct) < 1e-12)
    ar = zeros(8192); for i in 2:8192; ar[i] = 0.9 * ar[i-1] + randn(rng); end
    x = surrogate(ar, rng); y = surrogate(ar, rng)
    check("surrogate keeps the values", sort(x.series) == sort(ar) && x.series != ar && x.series != y.series)
    lag1(s) = (d = s .- mean(s); sum(d[1:end-1] .* d[2:end]) / sum(abs2, d))
    check(@sprintf("surrogate keeps the spectrum (error %.4f) and lag 1 (%.3f, %.3f)", x.error, lag1(ar), lag1(x.series)), x.error < 0.05 && abs(lag1(ar) - lag1(x.series)) < 0.01)
    # Oracle against the library, K = 2 and 10 (couplings of the module verifications), orbit after the discarded steps.
    for K in (2.0, 10.0)
        z = SVector(0.3, 0.2); o = orbit(K, z); m = StandardMap(K)
        for _ in 1:DISCARD; z = forward(m, z); end
        r = propagate(m, [z], NMAX; k = 1, tau = 1, seed = 1, reducers = (Benettin(),))
        l = r.finals[1][1].lambda[1]
        check(@sprintf("oracle against Benettin of the library, K = %g (%.5f, %.5f)", K, o.lambda[3], l), abs(o.lambda[3] - l) < 5 / NMAX)
    end
    line = [min(0.5i, 6.0) - 7 for i in 0:STEPS]            # slope 0.5 up to step 12
    bend = [i <= 5 ? 0.2i : i <= 9 ? 1 + 0.6(i - 5) : min(3.4 + 0.1(i - 9), 5.0) for i in 0:STEPS]   # steepest from 5 to 9
    check("range rule: slope of a line", range_slope(line, 1, 1.0)[1] ≈ 0.5 && range_slope(line, 1, 1.0, true)[1] ≈ 0.5)
    check("range rule: steepest three points of a bent curve", range_slope(bend, 1, 1.0)[1] ≈ 0.6 && 0.2 < range_slope(bend, 1, 1.0, true)[1] < 0.6)
    check("range rule: a steep part before the start or above the limit is not used", range_slope(bend, 9, 0.5)[1] ≈ 0.1 && range_slope(bend, 1, 4.2)[1] ≈ 0.2)
    check("range rule: abstains on a flat curve and on a short range", range_slope(fill(-1.0, 61), 1, 1.0)[2] == "no range" && range_slope(line, 9, 1.0)[2] == "no range")
    check("range rule: three points are enough", range_slope(line, 8, 1.0)[1] ≈ 0.5)
    check("window: white noise 10, slow noise more", window(randn(rng, 2048)) == 10 && window(phase_noise(100.0, rng)) > 30)
    p = [phase_noise(10.0, StableRNG(j)) for j in 1:20]; c = mean(lag1, p)
    check(@sprintf("N2: lag-1 correlation exp(-1/10) = 0.905 (%.3f)", c), abs(c - exp(-0.1)) < 0.01)
    k = mean(lag1(random_kicks(2.0, StableRNG(j))) for j in 1:20)
    check(@sprintf("N3: no linear correlation (%.3f)", k), abs(k) < 0.02)
    s = orbit(2.0, SVector(0.3, 0.2)).s
    for m in METHODS
        r = estimates(m, s[1:2048], window(s[1:2048]), GRID[m]); one = [only(estimates(m, s[1:2048], window(s[1:2048]), [g])) for g in GRID[m]]
        check("$m: shared curves give the same as single calls; abstentions $(count(q -> q[2] != "", r))", isequal(r, one))
        check("$m: runs at N = 512", length(estimates(m, s[1:512], 51, GRID[m])) == length(GRID[m]))
    end
    check("a constant series is an abstention everywhere", all(all(q -> q[2] != "", estimates(m, fill(1.0, 512), 10, GRID[m])) for m in METHODS))
    mktempdir() do out
        items = noise_items("N3", 1, (2.0,), 3, 999, random_kicks); go(chosen) = table(out, "test", "key", items, (512, 2048), (0.0, 0.03), chosen; count = 2)
        file = joinpath(out, "$SLUG-test.tsv")
        bad = go((m, N) -> N == 2048 ? [99] : [1]); check("a failed chunk is named and leaves no table", collect(keys(bad.failed)) == ["N3_2.0_2048"] && !isfile(file))
        good = go((m, N) -> [1]); first_time = read(file)
        check("a second start computes only the failed chunk", isempty(good.failed) && good.computed == 6 && length(readlines(file)) == 1 + 12 * 4)
        rm(joinpath(out, "$SLUG-test-chunks-key"); recursive = true)
        check("a resumed table equals one made at once", go((m, N) -> [1]).computed == 12 && read(file) == first_time)
    end
    d, e = draw(2.0, :chaotic, 2, 999, 1, 1), draw(2.0, :chaotic, 2, 999, 1, 1; from = 1000)
    check("later stretch: the same orbits, other samples", [o.id for o in d.orbits] == [o.id for o in e.orbits] && d.orbits[1].s[1001:2000] == e.orbits[1].s[1:1000])
    check("sticky orbits kept are those that were replaced", all(o -> o.id < d.orbits[end].id, d.sticky))
    c = (; seed = 999, M = (2.0,), R = (2.0,), tc = (10.0,), n = 4, n2 = 2); m = orbit_items("M", 1, :chaotic, c.M, c.n, c.seed)[1]
    extra = vcat(m[1:1], [merge(m[1], (; set = "M-sticky"))], m[2:end], [merge(m[1], (; set = "S"))]); a, b = label_items(c, m)[1], label_items(c, extra)[1]
    check("labels: run and robustness number the same series", [(x.set, x.cell, x.id, x.clean) for x in a] == [(x.set, x.cell, x.id, x.clean) for x in b] && [x.set for x in a] == vcat(fill("M", 4), fill("R", 4), fill("N1", 4), fill("N2", 2), fill("N3", 4), fill("M-shuffled", 2)))
    failed && exit(1)
end

ARGS[1] == "selftest" ? selftest() : main(ARGS...)
