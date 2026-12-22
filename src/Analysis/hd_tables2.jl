# Study p3-higher-dimensions-2 (Amendment D136): T6 to T12.

function _hd_t6(R)
    lines = ["Spread R(n_H2) = sigma / lambda_ref (H2a); the absolute spread sigma on the regular set is reported.", ""]
    append!(lines, _hd_stat_table(R.S, ("M_W", "M_ratio", "sigma_median")))
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits)
        W, Sx, Rs = (_hd_pick(os, (x,), (:sigma_h2,)) for x in (:W, :S, :R))
        push!(rows, [g, length(W), _hd_median([_hd_R(o) for o in W]), length(Sx), _hd_median([_hd_R(o) for o in Sx]), length(Rs), _hd_median([o.d[:sigma_h2] for o in Rs])])
    end
    append!(lines, ["", "By group:", ""])
    append!(lines, _hd_table(["group", "W", "median R W", "S", "median R S", "R", "median sigma R"], rows))
    return lines
end

# Q_IE of the preregistration, reported: the largest |d| over the arms other than the reference over E_eff.
function _hd_qie(S, set)
    d = [abs(s.value) for s in S if s.item == "d" && s.set == set && s.value !== nothing]
    e = [s.value for s in S if s.item == "E_eff" && s.set == set && s.value !== nothing]
    return isempty(d) || isempty(e) || !(only(e) > 0) ? nothing : maximum(d) / only(e)
end

function _hd_t7(R)
    lines = ["Integrator effect against estimator effect on F3 at T_f (H2b). E_eff_order2 is reported.", ""]
    append!(lines, _hd_stat_table(R.S, ("m_a", "d", "d0", "E_eff", "E_eff_order2", "slope_dev")))
    append!(lines, ["", "Q_IE (reported): " * join(["$s = $(_hd_cell_text(_hd_qie(R.S, s)))" for s in ("W", "S")], ", "), ""])
    f3 = _hd_fam(R.orbits, "F3")
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(f3), set in (:W, :S), a in vcat(_hd_arms(f3), HD_REF_ARM)
        have = [o.d[(:int, a)] for o in _hd_pick(os, (set,), ((:int, a),))]
        (isempty(os) || isempty(have)) || push!(rows, [g, set, a, length(have), _hd_mean(have)])
    end
    append!(lines, _hd_table(["group", "set", "arm", "orbits", "m_a"], rows, "no F3 orbit of W or S with an integrator arm"))
    return lines
end

function _hd_t8(R)
    lines = ["Own-discretization bias of the continuous QR on F3 (H2c), decided on the pooled labelled starts, U included.", ""]
    append!(lines, _hd_stat_table(R.S, ("slope_2", "slope_4", "rho_int", "b_2", "b_4")))
    f3 = _hd_fam(R.orbits, "F3")
    rows = Vector{Any}[]
    for g in (HD_KL..., HD_PEFRL), q in HD_QS
        have = [o.d[(:orth, q, g)] for o in f3 if haskey(o.d, (:orth, q, g))]
        isempty(have) || push!(rows, [g, q, length(have), maximum(have)])
    end
    append!(lines, ["", "Largest frame defect per step and order:", ""])
    append!(lines, _hd_table(["integrator", "order", "orbits", "largest defect"], rows, "no hcqr item"))
    rows = Vector{Any}[]
    for c in sort!(unique(o.cell for o in f3)), q in HD_QS, g in HD_KL
        have = [_hd_b(o, q, g, :Tc) for o in f3 if o.cell == c && _hd_has(o, _hd_bkeys(q, (g,), :Tc))]
        isempty(have) || push!(rows, [c, "N=2", q, g, length(have), median_of(have)])
    end
    append!(lines, ["", "Median b_q at T_c by cell:", ""])
    append!(lines, _hd_table(["cell", "N", "order", "integrator", "orbits", "median b_q"], rows, "no F3 orbit with the continuous QR"))
    return lines
end

# Verdict shares, outcomes, agreement tables, U and A_min at every budget (D89 E30) for one group and set.
function _hd_t9_set!(shares, pairs_, unanim, g, set, os, p)
    I = _hd_indicators(all(o -> o.fam == "F3", os) ? "F3" : "")
    have = [o for o in os if _hd_has(o, _hd_vkeys(I))]
    isempty(have) && return
    for b in p.budgets
        V = Dict(X => [_hd_row(o, (X,), b)[1] for o in have] for X in I)
        for X in (I..., :LE)
            mine = _hd_pick(have, (set,), ((:verd, X),))
            v = [only(_hd_row(o, (X,), b)) for o in mine]
            n = length(v)
            n == 0 && continue
            want = [o.label.rho === :R ? :regular : :chaotic for o in mine]
            push!(shares, [g, set, X, b, n, count(==(:chaotic), v) / n, count(==(:regular), v) / n, count(==(:undecided), v) / n,
                           count(i -> v[i] === want[i], 1:n), count(i -> _decided(v[i]) && v[i] !== want[i], 1:n)])
        end
        u = p2_unanimity(V, collect(I))
        push!(unanim, [g, set, b, u.used, u.dropped, u.U, u.A_min])
        for i in eachindex(I), j in (i + 1):length(I)
            t = p2_contingency(V[I[i]], V[I[j]])
            push!(pairs_, [g, set, b, I[i], I[j], t.cc, t.cr, t.rc, t.rr, t.A, t.kappa])
        end
    end
end

function _hd_t9(R)
    shares, pairs_, unanim, g2 = Vector{Any}[], Vector{Any}[], Vector{Any}[], Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), set in (:R, :W, :S)
        _hd_t9_set!(shares, pairs_, unanim, g, set, _hd_pick(os, (set,)), R.p)
    end
    for (g, os) in _hd_groups(R.orbits)
        have = [o for o in os if _hd_has(o, ((:verd, :GALI_2), (:verd, :G2)))]
        isempty(have) || push!(g2, [g, length(have), count(o -> only(_hd_row(o, (:GALI_2,), R.p.b_primary)) !== only(_hd_row(o, (:G2,), R.p.b_primary)), have)])
    end
    lines = ["Verdicts of table V1. Correct and wrong are against rho. LE is not a member of I_X: its verdicts are reported here only.", ""]
    append!(lines, _hd_table(["group", "set", "indicator", "budget", "orbits", "chaotic", "regular", "undecided", "correct", "wrong"], shares))
    append!(lines, ["", "Agreement of all indicators (U over the orbits decided for all):", ""])
    append!(lines, _hd_table(["group", "set", "budget", "decided", "dropped", "U", "A_min"], unanim))
    append!(lines, ["", "Contingency tables (first letter: verdict of X) and kappa:", ""])
    append!(lines, _hd_table(["group", "set", "budget", "X", "Y", "cc", "cr", "rc", "rr", "A", "kappa"], pairs_))
    append!(lines, ["", "Orbits where the GALI_2 verdict of ind4 differs from the SALI verdict of ind2 at b_P (P149):", ""])
    append!(lines, _hd_table(["group", "orbits", "differ"], g2))
    return lines
end

# Point values of U, A_min at b_P on one set.
function _hd_t10_set(os, set, p)
    I = _hd_indicators(all(o -> o.fam == "F3", os) ? "F3" : "")
    rows = [r for r in (_hd_row(o, I, p.b_primary) for o in _hd_pick(os, (set,), _hd_vkeys(I))) if all(_decided, r)]
    isempty(rows) && return (0, nothing, nothing)
    return (length(rows), count(r -> !all(==(r[1]), r), rows) / length(rows), _hd_amin((rows,)))
end

function _hd_t10(R)
    lines = ["Classification divergence at b_P (H3a; U on S is the negative control) and the detection ratio Q (H3b).", ""]
    append!(lines, _hd_stat_table(R.S, ("U", "A_min", "Q_det")))
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), set in (:W, :S)
        n, u, a = _hd_t10_set(os, set, R.p)
        push!(rows, [g, set, n, u, a])
    end
    append!(lines, ["", "By group:", ""])
    append!(lines, _hd_table(["group", "set", "decided orbits", "U", "A_min"], rows))
    return lines
end

function _hd_t11(R)
    p = R.p
    rows = Vector{Any}[]
    for (g, os) in _hd_groups(R.orbits), set in (:S, :W)
        I = _hd_indicators(all(o -> o.fam == "F3", os) ? "F3" : "")
        cens = _hd_cens(I, p)
        T = [_hd_times(o, I, p) for o in _hd_pick(os, (set,), _hd_vkeys(I))]
        isempty(T) && continue
        for (j, X) in enumerate(I)
            v = [t[j] for t in T]
            c = count(o -> hd_t_det(o.d[(:verd, X)].t, o.d[(:verd, X)].v, o.label.rho, hd_n_c(X, p), p).censored, _hd_pick(os, (set,), _hd_vkeys(I)))
            push!(rows, [g, set, X, hd_n_c(X, p), length(v), median_of(v), length(v) - c, c, median_of(v) >= cens[X] ? "censored" : "uncensored"])
        end
    end
    lines = ["Median detection times M_X in steps. GALI_4 has its own horizon N_c.", ""]
    append!(lines, _hd_table(["group", "set", "indicator", "N_c(X)", "orbits", "M_X", "detected", "censored orbits", "median"], rows))
    return lines
end

function _hd_t12(R)
    lines = ["Slopes of ln GALI_k on ln n over the slope window on the regular set (H3c).", ""]
    append!(lines, _hd_stat_table(R.S, ("pattern",)))
    reg = _hd_pick(R.orbits, (:R,), (:slopes,))
    dim(o) = o.d[:slopes] === nothing ? "none" : something(hd_torus(o.d[:slopes], R.p), "none")
    err(o) = collect(Any, something(hd_gali_slope_errors(o.d[:gali].t, o.d[:gali].G, R.p), (nothing, nothing, nothing)))
    rows = [vcat(Any[o.id, o.cell, o.N], o.d[:slopes] === nothing ? Any[nothing, nothing, nothing] : collect(Any, o.d[:slopes]), err(o), Any[dim(o), _hd_passes(o, R.p)]) for o in reg]
    append!(lines, ["", "Orbits (an orbit with a non-finite or non-positive value in the window has no slopes and does not pass):", ""])
    append!(lines, _hd_table(["orbit", "cell", "N", "s_2", "s_3", "s_4", "se s_2", "se s_3", "se s_4", "torus dimension", "pattern"], rows, "no regular orbit with an ind4 item"))
    rows = [vcat(Any[g, length(os)], Any[count(o -> string(dim(o)) == s, os) for s in ("1", "2", "3", "4", "none")])
            for (g, os) in _hd_groups(reg) if !isempty(os)]
    append!(lines, ["", "Identified torus dimension by group:", ""])
    append!(lines, _hd_table(["group", "orbits", "1", "2", "3", "4", "none"], rows, "no regular orbit with an ind4 item"))
    return lines
end
