# Amendment D136 (study p3-higher-dimensions-2): the rules on closed forms (O35, O36). Criteria D136d to D136j. Every expected value is written from E92 to E100, by hand or by a formula in the
# test. The parameter values are those of the table of the study (`hd_p()`); no fixture run is needed here.

@testset "D136d labels and sets (E92)" begin
    p = hd_p(); N = p.N_1
    n = [50_000, 100_000, 104_858, 500_000, N]                       # 104858 is the recorded step nearest to N_1 / 10
    lab(l; h = 1.0, Lambda = 0.1) = AN.hd_label(n, l, h, Lambda, p)
    kind(x) = (x.rho, x.set)
    r = lab(log.(n) ./ n)
    @test kind(r) == (:R, :R)
    @test r.r ≈ log(N) / log(104_858) rtol = 1e-12
    @test r.phi ≈ max(1e-4, 3 * log(N) / N) rtol = 1e-12
    @test kind(lab(fill(0.1, 5))) == (:C, :S)
    @test kind(lab(500.0 ./ n)) == (:U, :U)                          # r = 1 but lambda above phi
    @test kind(lab(1e-6 .* fill(1.0, 5))) == (:U, :U)                # r near 10 but lambda below phi
    @test kind(lab([0.1, 0.1, -1e-9, 0.1, 0.1])) == (:U, :U)         # non-positive denominator
    # W: criterion 1 at its limit, just above it, criterion 2 at its limit, both
    w1 = lab([0.02, 0.02, 0.02, 0.1, 0.1]);     @test kind(w1) == (:C, :W) && w1.W1 && !w1.W2
    s1 = lab([0.0201, 0.0201, 0.0201, 0.1, 0.1]); @test kind(s1) == (:C, :S) && !s1.W1 && !s1.W2
    w2 = lab(fill(0.025, 5));                    @test kind(w2) == (:C, :W) && !w2.W1 && w2.W2
    wb = lab([0.002, 0.002, 0.002, 0.02, 0.02]); @test kind(wb) == (:C, :W) && wb.W1 && !wb.W2   # both criteria: part 1
    # a flow: phi is taken at t = N_1 h. lambda = 3e-4 lies below phi(52428.8) and above phi(1048576)
    fl = (3e-4 * N) ./ n
    @test lab(fl; h = 0.05).phi ≈ 3 * log(0.05 * N) / (0.05 * N) rtol = 1e-12
    @test lab(fl; h = 0.05).rho === :R && lab(fl).rho === :U
end

@testset "D136e families and hypotheses (E93)" begin
    p = hd_p()
    c(v...; k...) = AN.hd_combine(collect(v), p; k...)
    @test c(:supported, :supported, :supported) === :supported
    @test c(:supported, :supported, :not_decidable) === :supported
    @test c(:supported, :falsified, :inconclusive) === :falsified
    @test c(:supported, :inconclusive, :supported) === :inconclusive
    @test c(:supported, :not_decidable, :not_decidable) === :inconclusive
    @test c(:falsified, :not_decidable, :not_decidable) === :inconclusive     # fewer than min_families
    @test c(:supported, :not_decidable; min_families = 1) === :supported      # H2b: the sets W and S of F3
    @test c(:not_decidable, :not_decidable; min_families = 1) === :inconclusive
    @test AN.hd_decidable([20, 20], p) && !AN.hd_decidable([19, 200], p)
    @test AN.hd_hypothesis([:supported, :supported]) === :supported
    @test AN.hd_hypothesis([:supported, :inconclusive, :falsified]) === :falsified
    @test AN.hd_hypothesis([:supported, :inconclusive]) === :inconclusive
end

@testset "D136f rule types and intervals (E94)" begin
    p = hd_p()
    @test AN.hd_single(0.95, 1.0, 0.95) === :supported && AN.hd_single(0.9, 0.949, 0.95) === :falsified && AN.hd_single(0.9, 0.95, 0.95) === :inconclusive
    @test AN.hd_two(10.0, 3.0, 20.0, [10.0, 3.0]) === :supported && AN.hd_two(9.9, 3.0, 20.0, [10.0, 3.0]) === :inconclusive
    @test AN.hd_two(2.0, 1.0, 2.9, [10.0, 3.0]) === :falsified && AN.hd_two(12.0, 2.9, 20.0, [10.0, 3.0]) === :inconclusive
    @test AN.hd_upper(0.1, 0.8, 0.8) === :supported && AN.hd_upper(0.81, 0.9, 0.8) === :falsified && AN.hd_upper(0.8, 0.9, 0.8) === :inconclusive
    @test AN.hd_band(0.5, 2.0, [0.5, 2.0]) === :supported && AN.hd_band(2.1, 3.0, [0.5, 2.0]) === :falsified && AN.hd_band(0.4, 1.0, [0.5, 2.0]) === :inconclusive
    # O36, the exact interval
    a = 0.05 / 9
    lo, hi = AN.hd_exact_interval(200, 200, a)
    @test lo ≈ 0.9710 atol = 5e-5
    @test lo ≈ (a / 2)^(1 / 200) atol = 1e-10
    @test hi == 1.0
    lo, hi = AN.hd_exact_interval(0, 40, a)
    @test lo == 0.0 && isapprox(hi, 1 - (a / 2)^(1 / 40); atol = 1e-10)
    pmf(m, q) = [binomial(big(m), k) * big(q)^k * (1 - big(q))^(m - k) for k in 0:m]
    lo, hi = AN.hd_exact_interval(13, 40, a)
    @test Float64(sum(pmf(40, lo)[14:end])) ≈ a / 2 rtol = 1e-7
    @test Float64(sum(pmf(40, hi)[1:14])) ≈ a / 2 rtol = 1e-7
    iv = [AN.hd_exact_interval(x, 20, a) for x in 0:20]
    for q in (0.05, 0.5, 0.95)                                       # coverage by enumeration
        @test sum(pmf(20, q)[x + 1] for x in 0:20 if iv[x + 1][1] <= q <= iv[x + 1][2]) >= 1 - a
    end
    # the bootstrap: label, stream rule and type 7 percentiles of D89
    @test AN.hd_stream_label("Q_agr", "Y3", "W", "all") == "p3hd2|Q_agr|Y3|W|all"
    q = hd_p(; bootstrap_resamples = 200)
    x, y = Float64[1, 2, 4, 8, 16, 32], Float64[3, 5, 7, 11]
    mean_(v) = sum(v) / length(v)
    f(s) = mean_(s[1]) / mean_(s[2])
    la, lb = AN.hd_stream_label("t", "Y3", "W", "all"), AN.hd_stream_label("t", "Y3", "S", "all")
    b = AN.hd_bootstrap(f, (x, y), (la, lb), q; m = 9)
    ia, ib = AN.p2_resample(la, 6, 200; seed = q.bootstrap_seed), AN.p2_resample(lb, 4, 200; seed = q.bootstrap_seed)
    reps = sort([f((x[ia[:, r]], y[ib[:, r]])) for r in 1:200])
    t7(u) = (h = 199u + 1; k = floor(Int, h); k == 200 ? reps[200] : reps[k] + (h - k) * (reps[k + 1] - reps[k]))
    @test b.lo ≈ t7(a / 2) rtol = 1e-12
    @test b.hi ≈ t7(1 - a / 2) rtol = 1e-12
    @test b == AN.hd_bootstrap(f, (x, y), (la, lb), q; m = 9)
    # paired values stay paired: a constant shift has no width (dyadic values, exact sums)
    pairs_ = [(k / 1024, k / 1024 + 0.25) for k in 1:16]
    w = AN.hd_bootstrap(s -> sum(last, s[1]) / 16 - sum(first, s[1]) / 16, (pairs_,), (la,), q; m = 11)
    @test w.lo == w.hi == 0.25
    # a statistic undefined on more than 5 percent of the replicates has no interval
    u = AN.hd_bootstrap(s -> 1.0 in s[1] ? nothing : 1.0, (x,), (la,), q; m = 9)
    @test u.lo === nothing && u.hi === nothing && u.undefined > 10
end

@testset "D136g H1 statistics (E95)" begin
    p = hd_p()
    base = [0.3, 0.0, -0.3]
    @test AN.hd_delta_qr([base, base .+ [0, 3e-9, 0], base .- [0, 0, 5e-9], base]) ≈ 5e-9 rtol = 1e-6
    # L1 has one column and enters for i = 1 only
    n = [10, 20, 40, 80, 100]
    m1 = [0.1 .+ 1.0 ./ n -0.1 .- 1.0 ./ n]; m2 = [fill(0.1, 5) fill(-0.1, 5)]; l1 = reshape(0.1 .- 1.0 ./ n, 5, 1)
    @test AN.hd_spread([m1, m2]) ≈ 1.0 ./ n rtol = 1e-9
    @test AN.hd_spread([m1, m2, l1]) ≈ 2.0 ./ n rtol = 1e-9
    agr(s; l = 0.4) = AN.hd_n_agr(n, s, l, p)                        # band 0.05 * 0.4 = 0.02
    @test agr(1.0 ./ n) == (n = 80, reached = true)
    @test agr([0.5, 0.01, 0.01, 0.01, 0.01]) == (n = 20, reached = true)
    @test agr([0.01, 0.01, 0.5, 0.01, 0.01]) == (n = 80, reached = true)     # leaves the band again
    @test agr(fill(0.01, 5)) == (n = 10, reached = true)
    @test agr(fill(0.5, 5)) == (n = p.N_1, reached = false)
    @test agr([0.01, 0.01, 0.01, 0.01, 0.5]) == (n = p.N_1, reached = false)
end

@testset "D136h H2 rules (E96, E97)" begin
    p = hd_p()
    h2b(d, d0, e; m = 0.1) = AN.hd_h2b(d, d0, e, m, p)
    ok = (-0.001, 0.001)
    @test h2b((-0.02, -0.006), ok, 0.002) === :supported             # the end nearer to 0 is 3 e_hi
    @test h2b((0.006, 0.02), ok, 0.002) === :supported
    @test h2b((-0.02, -0.006), (0.0001, 0.001), 0.002) === :inconclusive     # the null contrast excludes 0
    @test h2b((-0.02, -0.0059), ok, 0.002) === :inconclusive
    @test h2b((-0.005, 0.004), ok, 0.002) === :falsified             # contains 0, inside 0.05 m_ref
    @test h2b((-0.0051, 0.004), ok, 0.002) === :inconclusive
    h = [1 / 10, 1 / 20, 1 / 40]
    @test AN.hd_slope(log.(h), log.(3 .* h .^ 2)) ≈ 2 atol = 1e-10
    @test AN.hd_slope(log.(h), log.(0.7 .* h .^ 4)) ≈ 4 atol = 1e-10
    @test AN.hd_slope([0.0, 1.0, 2.0], [0.0, 1.0, 5.0]) ≈ 2.5 atol = 1e-12       # least squares, not end points of a fit through 0
end

@testset "D136i verdicts, detection, divergence, slope pattern (E98, E99)" begin
    p = hd_p(); up, dn = nextfloat, prevfloat
    v(X, n, a, b = NaN; h = 1.0) = AN.hd_verdict(X, n, a, b, p; h = h)
    # LE: value g(n), g(n'); r >= 5 and lambda >= phi(n), phi(1000) = 3 ln(1000) / 1000
    @test v(:LE, 1000, 30.0, 6.0) === :chaotic && v(:LE, 1000, 30.0, up(6.0)) === :regular
    @test v(:LE, 1000, 20.0, 1.0) === :regular && v(:LE, 1000, 21.0, 1.0) === :chaotic          # phi = 0.02072
    @test v(:LE, 1000, 1.5, 0.1; h = 0.05) === :regular && v(:LE, 1000, 12.0, 0.1; h = 0.05) === :chaotic   # t = 50, phi = 0.2347
    for X in (:FLI, :OFLI, :MEGNO)
        @test v(X, 1000, 10.0, 2.0) === :chaotic && v(X, 1000, 10.0, up(2.0)) === :regular
        @test v(X, 1000, 10.0, 0.0) === :undecided && v(X, 1000, 10.0, -1.0) === :undecided
        @test v(X, 1000, NaN, 2.0) === :undecided && v(X, 1000, 10.0, NaN) === :undecided
    end
    for (X, e) in ((:GALI_2, 0), (:GALI_3, 2), (:GALI_4, 4))
        z = 1e-3 * 100.0^(-e)
        @test v(X, 100, z * (1 - 1e-12)) === :chaotic && v(X, 100, z * (1 + 1e-12)) === :regular && v(X, 100, NaN) === :undecided
    end
    # floor 2 k eps: a value below it is undecided only beyond n_res(k)
    @test v(:GALI_4, 2000, 1e-17) === :chaotic && v(:GALI_4, 3000, 1e-17) === :undecided
    @test v(:GALI_2, 200_000, 0.0) === :chaotic
    @test AN.hd_n_res(4, p) ≈ (10 * 8 * eps())^(-1 / 4) rtol = 1e-12
    @test AN.hd_n_res(3, p) ≈ (10 * 6 * eps())^(-1 / 2) rtol = 1e-12
    @test AN.hd_n_c(:GALI_4, p) == 1600 && AN.hd_n_c(:GALI_3, p) == p.N_c && AN.hd_n_c(:GALI_2, p) == p.N_c && AN.hd_n_c(:FLI, p) == p.N_c

    n = [10, 50, 100, 200, 400, 800, 1600, 3200]
    td(vs; rho = :C, ncx = 1600) = AN.hd_t_det(n, vs, rho, ncx, p)
    from(k; a = :regular, b = :chaotic) = [m >= k ? b : a for m in n]
    @test td(from(0)) == (n = 50, censored = false)                  # start value 50
    @test td(from(100)) == (n = 100, censored = false)
    @test td(from(400)) == (n = 400, censored = false)               # at the limit N_c(X) / 4
    @test td(from(800)) == (n = 400, censored = true)
    @test td(from(0); rho = :R) == (n = 400, censored = true)        # stable but wrong
    x = from(0); x[7] = :undecided; @test td(x) == (n = 400, censored = true)
    x = from(0); x[4] = :regular;   @test td(x) == (n = 400, censored = false)       # leaves once
    x = from(0); x[8] = :regular;   @test td(x) == (n = 50, censored = false)        # beyond N_c(X) nothing counts

    cens = Dict(:A => 400.0, :B => 51200.0, :C => 51200.0)
    @test AN.hd_q_det(Dict(:A => 100.0, :B => 1500.0, :C => 300.0), cens) == 15.0
    @test AN.hd_q_det(Dict(:A => 400.0, :B => 1600.0, :C => 800.0), cens) == 2.0          # the censored median of A is no minimum
    @test AN.hd_q_det(Dict(:A => 100.0, :B => 51200.0, :C => 300.0), cens) == 512.0       # but a censored one can be the maximum
    @test AN.hd_q_det(cens, cens) === nothing && AN.hd_q_det(cens, cens; replicate = true) == 1.0

    m = [50, 100, 200, 400, 1000, 2000]; pat(s) = Tuple(k <= s ? 0.0 : -2.0 * (k - s) for k in 2:4)
    for s in 1:4
        G = hcat([m .^ e for e in pat(s)]...) .* [0.5 0.3 0.2]; G[1, :] .= 7.0; G[6, :] .= NaN       # outside [100, 1000]
        sl = AN.hd_gali_slopes(m, G, p)
        @test all(isapprox.(sl, pat(s); atol = 1e-10))
        @test AN.hd_torus(sl, p) == s && AN.hd_pattern(sl, p) == (s == 2)
    end
    @test AN.hd_pattern((0.5, -2.5, -3.5), p) && !AN.hd_pattern((0.51, -2.0, -4.0), p)
    @test AN.hd_torus((-1.0, -1.0, -1.0), p) === nothing
    G = ones(6, 3); G[3, 2] = 0.0; @test AN.hd_gali_slopes(m, G, p) === nothing
    G[3, 2] = Inf;                 @test AN.hd_gali_slopes(m, G, p) === nothing
end

@testset "D136j RP4 rate, pooled quantiles, clv chunks (E91, E100)" begin
    n = collect(1:200)
    @test AN.hd_rate(n, exp.(-0.35 .* n)) ≈ 0.35 atol = 1e-10
    g = exp.(-0.35 .* n); g[n .< 15] .= 1.0; g[n .> 85] .= 1e-13     # values outside [1e-12, 1e-3] do not enter
    @test AN.hd_rate(n, g) ≈ 0.35 atol = 1e-10
    @test AN.hd_rate([1, 2, 3], [1e-4, 1e-5, 1e-13]) === nothing     # two points

    e = Dict("probabilities" => ["1/2"], "thresholds" => [0.01], "hist_lo" => -6.0, "hist_hi" => 0.2, "hist_bins" => 62)
    rng = StableRNG(an_seed(19, 36)); th = [10.0^(-4 * rand(rng)) for _ in 1:4000]
    h = AX.clv_summary(th, e)[2]; s = sort(th)
    for q in (0.01, 0.1, 0.5, 0.9)
        @test abs(log10(AN.hd_hist_quantile(h, -6.0, 0.2, q)) - log10(s[ceil(Int, q * 4000)])) <= 0.1 + 1e-9
    end

    r(kind, o) = "numerical health error: NumericalHealthError: $kind = NaN (threshold 0.0) at step 0, orbit $o, backend cpu"
    @test AN.hd_clv_kept([r("pilot", 3)], [1, 2, 3]) == [1, 2]
    @test AN.hd_clv_kept([r("pilot", 3), r("pilot", 13)], [1, 3, 13, 33]) == [1, 33]
    @test AN.hd_clv_kept([r("unstable set", 3)], [1, 2, 3]) == [1, 2]                       # study Amendment A3
    @test AN.hd_clv_kept([r("pilot", 3), r("unstable set", 2)], [1, 2, 3]) == [1]
    @test AN.hd_clv_kept([r("pilot", 3), r("orthonormalisation breakdown", 2)], [1, 2, 3]) == Int[]
    @test AN.hd_clv_kept(["non-finite value in state of orbit 2"], [1, 2, 3]) == Int[]
end
