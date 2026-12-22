# Study p3-higher-dimensions-2 (Amendment D136): labels (E92), verdict combination (E93), rule types and intervals (E94). Pure functions.

"Recorded step of `n` nearest to `x`, a tie going to the larger step (D89 E26)."
function hd_nearest(n::AbstractVector, x::Real)
    i = firstindex(n)
    for j in eachindex(n)
        d, b = abs(n[j] - x), abs(n[i] - x)
        (d < b || (d == b && n[j] > n[i])) && (i = j)
    end
    return i
end

hd_phi(t::Real, p) = max(p.phi_min, p.phi_factor * log(t) / t)

"Label and set of one orbit (E92) from the recorded steps and lambda_1 of its `est1` L5 item; `Lambda` is the cell quantile of the panel manifest."
function hd_label(n::AbstractVector, lambda_1::AbstractVector, h::Real, Lambda::Real, p)
    i, j = findfirst(==(p.N_1), n), hd_nearest(n, p.N_1 / 10)
    s = findfirst(==(p.t_scr), n)
    (i === nothing || s === nothing) && _fail("N_1 = $(p.N_1) or t_scr = $(p.t_scr) is not a recorded step of an est1 L5 item")
    lref, t = lambda_1[i], p.N_1 * h
    g, g10 = t * lref, n[j] * h * lambda_1[j]
    phi = hd_phi(t, p)
    r = g10 > 0 ? g / g10 : NaN
    rho = !(g10 > 0) ? :U : r <= p.regular_ratio && lref < phi ? :R : r >= p.chaotic_ratio && lref >= phi ? :C : :U
    w1 = rho === :C && lambda_1[s] / lref <= p.weak_growth
    w2 = rho === :C && !w1 && lref <= p.weak_quantile_fraction * Lambda
    return (rho = rho, set = rho === :C ? (w1 || w2 ? :W : :S) : rho, W1 = w1, W2 = w2, r = r, phi = phi)
end

"Verdict of a sub-rule from the verdicts of its families (E93)."
function hd_combine(verdicts, p; min_families::Integer = p.min_families)
    d = [v for v in verdicts if v !== :not_decidable]
    length(d) < min_families && return :inconclusive
    :falsified in d && return :falsified
    return all(==(:supported), d) ? :supported : :inconclusive
end

hd_hypothesis(v) = all(==(:supported), v) ? :supported : :falsified in v ? :falsified : :inconclusive
hd_decidable(counts, p) = all(>=(p.min_set), counts)

# The rule types of "Decision conventions" (E94); an interval that does not exist makes the rule not decidable at the caller.
hd_single(lo, hi, t) = lo >= t ? :supported : hi < t ? :falsified : :inconclusive
hd_two(s, lo, hi, t) = s >= t[1] && lo >= t[2] ? :supported : hi < t[2] ? :falsified : :inconclusive
hd_upper(lo, hi, t) = hi <= t ? :supported : lo > t ? :falsified : :inconclusive
hd_band(lo, hi, b) = lo >= b[1] && hi <= b[2] ? :supported : hi < b[1] || lo > b[2] ? :falsified : :inconclusive

# P(Bin(m, q) <= x), by the recurrence of the terms in log space (no special function outside the standard library).
function _hd_cdf(x::Int, m::Int, q::Float64)
    x >= m && return 1.0
    l, lr, s = m * log1p(-q), log(q) - log1p(-q), 0.0
    for k in 0:x
        s += exp(l)
        l += log((m - k) / (k + 1)) + lr
    end
    return min(s, 1.0)
end

# The q in (0, 1) with f(q) = target for a decreasing f.
function _hd_solve(f, target)
    lo, hi = 0.0, 1.0
    for _ in 1:100
        mid = (lo + hi) / 2
        f(mid) > target ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"Exact (Clopper-Pearson) interval of `x` successes in `m` at level `1 - a` (E94)."
function hd_exact_interval(x::Integer, m::Integer, a::Real)
    lo = x == 0 ? 0.0 : _hd_solve(q -> _hd_cdf(Int(x) - 1, Int(m), q), 1 - a / 2)
    hi = x == m ? 1.0 : _hd_solve(q -> _hd_cdf(Int(x), Int(m), q), a / 2)
    return (lo, hi)
end

hd_stream_label(item, family, set, variant) = "p3hd2|$item|$family|$set|$variant"

"""
    hd_bootstrap(stat, sets, labels, p; m) -> (lo, hi, undefined)

Percentile bootstrap (D89 E34) at level `1 - 0.05 / m`: each set is resampled in the stream of its label, `stat` gets the tuple of resampled sets and
returns a number or `nothing`. No interval if a set is empty or `stat` is undefined on more than `undefined_max` of the replicates.
"""
function hd_bootstrap(stat, sets::Tuple, labels::Tuple, p; m::Integer)
    B = p.bootstrap_resamples
    any(isempty, sets) && return (lo = nothing, hi = nothing, undefined = B)
    ix = map((s, l) -> p2_resample(l, length(s), B; seed = p.bootstrap_seed), sets, labels)
    reps = Float64[]
    for r in 1:B
        v = stat(map((s, i) -> s[view(i, :, r)], sets, ix))
        v === nothing || push!(reps, v)
    end
    bad = B - length(reps)
    (bad > p.undefined_max * B || isempty(reps)) && return (lo = nothing, hi = nothing, undefined = bad)
    sort!(reps)
    a = 0.05 / m
    return (lo = _p2_percentile(reps, a / 2), hi = _p2_percentile(reps, 1 - a / 2), undefined = bad)
end
