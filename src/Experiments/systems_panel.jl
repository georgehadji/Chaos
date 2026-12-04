# Panel builder of the scheme `systems` (Amendment D125, R30 to R33): screening of seeded random starts by the Benettin estimator on the CPU, class bits,
# the cell quantile, the draw without replacement per cell and class, subset D, exact-exponent controls. One draw (no rounds); no screening value is kept
# except the cell quantile Lambda_q (I43).

"G(n) = the compensated total log growth of the deviation after `n` map steps (Benettin, k = 1): sum + compensation rounded once, never lambda times `n` (E48, D131 item 2)."
function _screen_G(sys, x, W, n::Integer, tau::Integer)
    r = Benettin()
    st = Tangent.propagate_orbit(sys, x, W, n, tau, (r,))[3]
    f = reducer_final(r, st[1])
    return Float64(only(f.sum) + only(f.comp))
end

# The exception of a point with the cell id and the point id in its message; the type of a programming error is kept (DimensionMismatch, ArgumentError).
_screen_error(::DimensionMismatch, msg) = DimensionMismatch(msg)
_screen_error(::ArgumentError, msg) = ArgumentError(msg)
_screen_error(::Any, msg) = ErrorException(msg)

# Screening of the points `lo:hi` of one cell with the state dimension `d` as a type parameter; failures are data (R30 item 3).
function _screen_points!(G, Gb, failed, c, sys, pts, seed, ::Val{d}, wrapped::Bool, nt) where {d}
    N, tau, Nb = c.scr_steps, c.scr_tau, c.scr_steps ÷ c.scr_back
    sc = screen_dev_seed(seed, c.id)
    function one(_, j)
        try
            z = SVector{d, Float64}(pts[j]...)
            x = wrapped ? torus_state(sys, z) : z
            W = initial_deviations(sc, j, Val(d), Val(1), Float64)
            G[j], Gb[j] = _screen_G(sys, x, W, N, tau), _screen_G(sys, x, W, Nb, tau)
            if !(isfinite(G[j]) && isfinite(Gb[j]))
                failed[j] = true
                G[j], Gb[j] = NaN, NaN
            end
        catch e
            e isa NumericalHealthError || throw(_screen_error(e, "screening of cell $(c.id), point $j failed: " * sprint(showerror, e)))     # R30 item 3: only a health error or a non-finite value is a failed point; the rest propagates (D128)
            failed[j] = true
            G[j], Gb[j] = NaN, NaN
        end
    end
    _par(one, () -> nothing, length(pts), nt)
    return nothing
end

"The screening of one cell: class bits, Lambda_q, counts (never the per-point values, I43)."
function screen_cell(inp, c, nt)
    M, seed = c.n_start, inp.seed
    flow = c.kind == "henon_heiles"
    pts, pairs = flow ? systems_flow_starts(seed, c.id, c.energy, c.window, M) : (systems_points(seed, c.id, c.d, M), 0)
    itext = flow ? integrator_text(c.integrator) : nothing
    sys = systems_map(Float64, c.kind, c.param_text, itext; wrapped = !flow)
    h = flow ? integrator_step(Float64, something(itext)) : 1.0
    G, Gb, failed = zeros(M), zeros(M), zeros(Bool, M)   # not a BitVector: its packed words lose parallel writes (D128)
    _screen_points!(G, Gb, failed, c, sys, pts, seed, Val(c.d), !flow, nt)
    t = setprecision(() -> flow ? BigFloat(c.scr_steps) * exact_big(c.integrator.step) : BigFloat(c.scr_steps), BigFloat, 256)
    phi = screen_floor(inp.rules.floor_abs, inp.rules.floor_log, t)
    lam = G ./ (c.scr_steps * h)
    r = [failed[j] ? nothing : screen_ratio(G[j], Gb[j]) for j in 1:M]
    rl = inp.rules
    chaotic = [lam[j] for j in 1:M if r[j] !== nothing && r[j] >= rl.ratio_chaotic_min && lam[j] >= phi]
    Lq = cell_quantile(chaotic, rl.weak_quantile)
    bits = UInt8[r[j] === nothing ? 0x00 : class_bits(lam[j], r[j], phi, rl, Lq) for j in 1:M]
    cnt(b) = count(x -> x & b != 0, bits)
    counts = (regular = cnt(SYS_BIT_REGULAR), chaotic = cnt(SYS_BIT_CHAOTIC), weak = cnt(SYS_BIT_WEAK), strong = cnt(SYS_BIT_STRONG),
              ambiguous = count(==(0x00), bits), no_ratio = count(isnothing, r), failed = count(failed))
    return (pts = pts, pairs = pairs, bits = bits, Lq = Lq, counts = counts)
end

# ---------------------------------------------------------------- draw and orbit records
const _SYS_POOL = ((:regular, SYS_BIT_REGULAR), (:weak, SYS_BIT_WEAK), (:strong, SYS_BIT_STRONG))

# E47, I49: the energy defect |H(z) - E| of a flow start at 256 bits, rounded once; above 16 eps_53 max(1, E) the build is refused naming the orbit.
function _energy_defect(c, id, pt)
    return setprecision(BigFloat, 256) do
        E = exact_big(c.energy)
        e = Float64(abs(hamiltonian(HenonHeilesFlow(), SVector{4, BigFloat}(BigFloat.(pt)...)) - E))
        e <= 16 * eps(1.0) * max(1.0, Float64(E)) ||
            throw(ArgumentError("orbit $id of cell $(c.id): the energy defect $e of the start exceeds 16 eps_53 max(1, E) (I49)"))
        e
    end
end

function _sys_orbit(inp, c, cid, j, t, id, din, pt)
    seed = inp.seed
    o = Dict{String, Any}("id" => id, "cell" => c.id, "class" => cid, "system" => c.kind, "param" => c.param_text, "start" => pt,
        "start_dec" => [string(BigFloat(x)) for x in pt], "control" => false, "control_kind" => "none", "point_id" => j, "draw_index" => t,
        "in_D" => t in din, "run_seed" => string(seed), "orbit_seed" => string(orbit_seed(seed, id)), "cell_seed" => string(systems_draw_seed(seed, c.id, cid)))
    c.kind == "henon_heiles" && (o["energy_defect"] = _energy_defect(c, id, pt))
    return o
end

function _sys_draw(inp, cells)
    orbs, status = Dict{String, Any}[], Dict{Tuple{String, String}, NamedTuple}()
    cls = inp.classes
    for (c, rc) in zip(inp.cells, cells), (name, bit) in _SYS_POOL
        cid = getproperty(cls, name)
        pool = [j for j in eachindex(rc.bits) if rc.bits[j] & bit != 0]
        size = c.quota[cid]
        drawn = systems_draw(inp.seed, c.id, cid, pool, size)
        din = systems_dsubset(inp.seed, c.id, cid, length(drawn), c.d_fraction[cid], c.d_min)
        status[(c.id, cid)] = (size = size, pool = length(pool), drawn = length(drawn), din = length(din),
                               status = size == 0 ? "not drawn" : length(drawn) == size ? "populated" : isempty(drawn) ? "empty" : "short")
        for (t, j) in enumerate(drawn)
            push!(orbs, _sys_orbit(inp, c, cid, j, t, length(orbs) + 1, din, rc.pts[j]))
        end
    end
    return orbs, status
end

function _sys_controls!(orbs, inp)
    for c in inp.controls
        id = length(orbs) + 1
        push!(orbs, Dict{String, Any}("id" => id, "cell" => "controls", "class" => "control", "system" => c.system, "param" => c.param_text,
            "start" => zeros(c.dimension), "start_dec" => fill("0", c.dimension), "control" => true, "control_kind" => c.kind, "dimension" => c.dimension,
            "exact_exponents" => c.exact, "in_D" => false, "run_seed" => string(inp.seed), "orbit_seed" => string(orbit_seed(inp.seed, id))))
    end
    return orbs
end

# R31 item 2 (the draws themselves are checked by their construction: the class bit is the pool, a point is drawn once from the draw of its class).
function _check_systems(inp, cells, orbs, status)
    for (c, rc) in zip(inp.cells, cells)
        ids = [o["point_id"] for o in orbs if o["cell"] == c.id]
        allunique(ids) || error("build_panel: a screening point of cell $(c.id) is drawn twice")
        for o in orbs
            o["cell"] == c.id || continue
            bit = o["class"] == inp.classes.regular ? SYS_BIT_REGULAR : o["class"] == inp.classes.weak ? SYS_BIT_WEAK : SYS_BIT_STRONG
            rc.bits[o["point_id"]] & bit == 0 && error("build_panel: a drawn point lacks the bit of its class")
        end
    end
    seen = Dict{Vector{Float64}, Int}()
    for o in orbs
        o["control"] && continue
        haskey(seen, o["start"]) && throw(ArgumentError("orbits $(seen[o["start"]]) and $(o["id"]) have the same start $(o["start"]) (I44)"))
        seen[o["start"]] = o["id"]
    end
    ids = [o["id"] for o in orbs]
    ids == collect(1:length(orbs)) || error("build_panel: orbit ids have a gap")
    for ((cell, cid), s) in status
        s.drawn <= s.size || error("build_panel: more orbits drawn than the size in cell $cell class $cid")
    end
    return nothing
end

# ---------------------------------------------------------------- sidecar and manifest
_sys_sidecar(inp, cells) = Dict{String, Any}("cell" => Dict{String, Any}(c.id => Dict{String, Any}("points" => length(rc.bits), "bits_sha256" => bytes2hex(sha256(rc.bits)),
    "regular" => _runs(rc.bits, SYS_BIT_REGULAR), "chaotic" => _runs(rc.bits, SYS_BIT_CHAOTIC), "weak" => _runs(rc.bits, SYS_BIT_WEAK),
    "strong" => _runs(rc.bits, SYS_BIT_STRONG)) for (c, rc) in zip(inp.cells, cells)))

function _sys_cell_manifest(inp, c, rc, status)
    m = Dict{String, Any}("kind" => c.kind, "param" => c.param_text, "d" => c.d, "n_start" => c.n_start, "scr_steps" => c.scr_steps, "scr_tau" => c.scr_tau,
        "scr_back" => c.scr_back, "d_min" => c.d_min, "failed" => rc.counts.failed, "regular" => rc.counts.regular, "chaotic" => rc.counts.chaotic,
        "weak" => rc.counts.weak, "strong" => rc.counts.strong, "ambiguous" => rc.counts.ambiguous, "no_ratio" => rc.counts.no_ratio)
    rc.Lq === nothing || (m["Lambda_q"] = repr(rc.Lq))
    c.integrator === nothing || (m["integrator"] = integrator_text(c.integrator))
    if c.kind == "henon_heiles"
        m["pairs_consumed"], m["pairs_rejected"] = rc.pairs, rc.pairs - c.n_start
    end
    m["class"] = Dict{String, Any}(cid => Dict{String, Any}("size" => c.quota[cid], "pool" => status[(c.id, cid)].pool, "drawn" => status[(c.id, cid)].drawn,
        "status" => status[(c.id, cid)].status, "in_D" => status[(c.id, cid)].din, "d_fraction" => c.d_fraction[cid],
        "reason" => status[(c.id, cid)].status in ("empty", "short") ? "no candidate of the class" : "") for cid in (inp.classes.regular, inp.classes.weak, inp.classes.strong))
    return m
end

function _systems_manifest(path, pr, cells, orbs, status)
    inp = pr.inputs
    g = git_state(_root())
    rl = inp.rules
    return Dict{String, Any}("format_version" => FORMAT_VERSION, "scheme" => "systems", "package_version" => string(package_version()), "git_sha" => g.sha, "git_dirty" => g.dirty,
        "stream_rule" => SYS_STREAM_RULE, "stablerngs_version" => string(pkgversion(StableRNGs)), "julia_version" => string(VERSION),
        "draw_order" => String[inp.classes.regular, inp.classes.weak, inp.classes.strong], "cell_order" => [c.id for c in inp.cells],
        "prereg" => Dict{String, Any}("path" => _repo_path(path, _root()), "header_sha256" => pr.header_sha256, "computed_sha256" => pr.computed_sha256, "amendments" => pr.amendments),
        "inputs" => Dict{String, Any}("seed" => inp.seed, "bigfloat_bits" => inp.bigfloat_bits, "tau" => inp.tau, "sources" => inp.sources,
            "classes" => Dict{String, Any}("regular" => inp.classes.regular, "weak" => inp.classes.weak, "strong" => inp.classes.strong),
            "rules" => Dict{String, Any}(string(k) => v for (k, v) in pairs(rl))),
        "cell" => Dict{String, Any}(c.id => _sys_cell_manifest(inp, c, rc, status) for (c, rc) in zip(inp.cells, cells)),
        "control" => [Dict{String, Any}("id" => c.id, "kind" => c.kind, "system" => c.system, "param" => c.param_text, "dimension" => c.dimension, "exact_exponents" => c.exact)
                      for c in inp.controls],
        "controls" => [o["id"] for o in orbs if o["control"]],
        "totals" => Dict{String, Any}("orbits" => length(orbs), "drawn" => count(o -> !o["control"], orbs), "controls" => count(o -> o["control"], orbs)))
end

"`_assemble` of the scheme `systems` (R30 to R33): everything computed at the working precision, nothing written."
function _assemble_systems(path, pr, nt, chunk)
    inp = pr.inputs
    cells = [screen_cell(inp, c, nt) for c in inp.cells]
    orbs, status = _sys_draw(inp, cells)
    _sys_controls!(orbs, inp)
    _check_systems(inp, cells, orbs, status)
    return Dict{String, Any}("manifest" => _systems_manifest(path, pr, cells, orbs, status), "orbit" => orbs, "pools_sidecar" => _sys_sidecar(inp, cells))
end
