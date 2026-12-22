# Study p3-higher-dimensions-2 (Amendment D136): one record per panel orbit of the run cells, its label (E92) and the quantities that follow from the label.

const HD_FAMILIES = ("Y3", "Y4", "F3")
const HD_SETS = (:R, :W, :S)
const HD_MEMBERS = ("L1", "L3", "L4", "L4b", "L5")
const HD_DISCRETE = ("L3", "L4", "L4b", "L5")                 # E95, Delta_QR
# I_X of the preregistration (H3, M5). LE has a rule in table V1 but is not a member: T9 reports its verdicts, no rule reads them.
const HD_INDICATORS = (:FLI, :MEGNO, :GALI_2, :GALI_3, :GALI_4)

_hd_family(cell) = uppercase(cell[1:2])
_hd_indicators(fam) = fam == "F3" ? (HD_INDICATORS..., :OFLI) : HD_INDICATORS      # maps have no vector field (E99)
_hd_has(o, keys) = all(k -> haskey(o.d, k), keys)

# The label (E92) comes from the est1 L5 item and the panel alone (I57); no indicator value is read for it.
function _hd_orbit(id, panel, D, p)
    o = panel.orbits[id]
    cell = String(o["cell"])
    d = _hd_dim(panel, id)
    label = nothing
    if haskey(D, (:l1, "L5"))
        x = D[(:l1, "L5")]
        label = hd_label(x.t, x.v, x.h, parse(Float64, string(panel.manifest["cell"][cell]["Lambda_q"])), p)
    end
    return (id = id, cell = cell, class = String(o["class"]), fam = _hd_family(cell), N = d ÷ 2, label = label, d = D)
end

# What needs the label or two items of one orbit: Delta_QR, Delta_B, the spread of est2 and the LE verdicts.
function _hd_derive!(o, p)
    D = o.d
    _hd_has(o, [(:end, m) for m in HD_DISCRETE]) && (D[:dqr] = hd_delta_qr([D[(:end, m)] for m in HD_DISCRETE]))
    _hd_has(o, ((:end, "L1"), (:end, "L5"))) && (D[:db] = abs(D[(:end, "L1")][1] - D[(:end, "L5")][1]))
    if haskey(D, (:l1, "L1"))
        x = D[(:l1, "L1")]
        D[(:verd, :LE)] = (t = x.t, v = hd_verdicts(:LE, x.t, x.t .* x.h .* x.v, p; h = x.h))
    end
    (o.label !== nothing && length(get(D, :members, ())) == length(HD_MEMBERS)) || return
    n, ref = D[:t2], D[(:end, "L5")]
    s = hd_sigma(D[:est2])
    D[:sigma_h2] = s[findfirst(==(p.n_h2), n)]
    D[:nagr] = hd_n_agr(n, s, ref[1], p)
    D[:nconv] = hd_n_conv(n, D[:est2], ref, p)
end

function _hd_orbits(panel, data, p)
    out = [_hd_orbit(id, panel, get(() -> Dict{Any, Any}(), data, id), p) for id in panel.ids]
    foreach(o -> _hd_derive!(o, p), out)
    return out
end

# The orbits of a family (or of any selection) in the sets `sets` that hold every key.
_hd_pick(os, sets, keys = ()) = [o for o in os if o.label !== nothing && o.label.set in sets && _hd_has(o, keys)]
_hd_chaotic_or_regular(os, keys) = [o for o in os if o.label !== nothing && o.label.rho in (:R, :C) && _hd_has(o, keys)]
_hd_fam(os, fam) = [o for o in os if o.fam == fam]

# Verdicts of the indicators of one orbit at budget b.
_hd_row(o, I, b) = Symbol[hd_at(o.d[(:verd, X)].t, o.d[(:verd, X)].v, b) for X in I]
_hd_vkeys(I) = [(:verd, X) for X in I]

# The two disjoint parts of W, reported without a rule for H1c, H2a and H3a (study Amendment A1, item 2).
const HD_W_PARTS = (("W1", o -> o.label.W1), ("W2", o -> o.label.W2))
