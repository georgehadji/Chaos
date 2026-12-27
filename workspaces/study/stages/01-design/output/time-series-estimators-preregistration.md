# Preregistration: time-series-estimators

FROZEN 2026-12-27 by the owner (decision D164). Design approved by the owner on 2026-12-26 (gate 1). At the freeze no estimate had been computed on a coupling of the panel. Later changes are amendments. The fields marked [cal] were filled on 2026-12-27 by the calibration of "Metrics".

## Header

| Field | Value |
|-------|-------|
| Study slug | time-series-estimators |
| Paper | P4 (`/_config/research-question.md`, "Paper sequence") |
| Research line | data-driven side of claim C2 (finite-time inequivalence) |
| Value types | FALSIFIES; NEGATIVE allowed; NOVEL only for H3, within the limits of gate 2 (`/_config/value-types.md`) |
| Decisions | D144 (control with the same correlations), D156 (not applicable, see "Analysis plan"), D164 (freeze) |
| Git SHA at freeze | 9457c907450d3e32a890aa3c5646a9d2d8c8f844 (parent commit of the freeze commit) |
| SHA-256 of this file | 32db0c0439f8ab9179327ad245ffaaa8bfd9fe6d4926d61a036cd7a16064b141 (rule as p2: the whole cell is replaced by the word SELF before hashing, UTF-8, LF) |
| Amendment log | none |

Gates before the freeze, in this order:

1. The owner approves this design. Done, 2026-12-26, with the proposed scope (Y1 only), tolerances, own script and literature topic.
2. Prior art, literature topic `estimator-comparison` (`/workspaces/literature-review/stages/04-synthesize/output/estimator-comparison-notes.md`). State on 2026-12-26: Lega2000 has been read. It compares a nearest-neighbour estimate and two others with the reference exponent on the standard map, for six single orbits of 1000 samples, and varies the noise. FrancaSavi2002 compares Wolf, Kantz, Rosenstein and a Jacobian method under noise on a damped pendulum. H1, H2 and H4a therefore test known claims and are not NOVEL. H3 can be NOVEL for the combined number A and its test, not for its clean distance scale: N^(-1/2) follows from the bound of EckmannRuelle1992 for dimension 2, and Ellner1991 gives a rate in N alone for a Jacobian method. H4b could be NOVEL only after Ikeguchi, Tanaka and Kugiumtzis had been read; they were not available at the freeze, so that label is dropped. The new keys named here are in `references.bib` since 2026-12-26. Yao2012, SauerYorke1999 and Kantz1994 are also unread. The owner decided on 2026-12-26, with these findings at hand, to continue the study with this narrower claim.
3. Module `lyap-eckmann-ruelle` has passed its stages 04 and 05, so row L16 is `verified`.
4. Script with its self-tests (written, they pass; reviewed against this file by an independent reviewer (Sonnet) on 2026-12-26, findings corrected; a second independent review (Sonnet) on 2026-12-27 of the new range rule, the extension of R5 and the whole decision path found no defect that changes a verdict, and its findings on tables, input checks and text are corrected); calibration, which the script refuses before gate 3; the [cal] fields are filled.
5. Dry run of every decision rule (K26) on couplings of the calibration with seeds of their own. The verdicts, the sizes of all sets and the share of abstentions are added here. A rule that the dry run shows to be undecidable, or decided by a window or a set size, goes back to the owner before the freeze. Tolerances are not moved to change a verdict. State on 2026-12-27: the first dry run returned the range rule of the two curves to the owner, who decided on the same day to change it, see "First dry run". Calibration and dry run were repeated with the new rule on the same day. H4b changed its verdict with the rule, so this returned to the owner too, who decided on the same day to extend robustness run R5 to H4a and H4b, see "Second dry run".
6. The owner approves the filled file; it is frozen and committed. Done, 2026-12-27, with the verdicts of both dry runs known.

What was known before the freeze:

- The module verifications ran all four estimators on Y1 at K = 2 and 10 with the observable g below and N up to 10^5, some with the exponent known when the range was chosen. These two couplings are used nowhere here. They showed a usable range at K = 2 for N of 10^4 or more, no constant slope at K = 10, a Wolf value that moves with the setting, and Eckmann-Ruelle outputs above the true exponent.
- Pilots for this draft: run times, and the oracle alone (class counts and typical exponents) for the couplings of "Panel", with pilot seed 999. No estimator output was printed or kept. After the approval the scripts were tested from end to end on a few orbits at K = 2 and 10 only.

- Published results on the same map (Lega2000, Table 1, one orbit each, 1000 samples): a nearest-neighbour estimate of 0.822 against 0.306 at coupling 1.5, and of 1.675 against 1.645 at coupling 10. They were read after the design was approved and changed nothing in it: hypotheses, tolerances and sets are as approved.

### First dry run

Calibration (seed 4001) and dry run (seed 6001) of 2026-12-26 and 27, no failed chunk, with the first range rule: the slope over the whole range of "Methods", with margins c = 0.5, 1, 1.5, 2 for Rosenstein and 0.5, 1 for Kantz. The settings file of this run (SHA-256 `e24d23aff58f...`) is not the frozen one.

| ID | Verdict of the dry run | What decides it |
|----|------------------------|-----------------|
| H1 | FALSIFIED | median e over the stand-in for M: Wolf 0.05, Rosenstein 0.50, Kantz 0.38, Eckmann-Ruelle 0.63. The curves have no constant slope, so the range rule averages over the bend; Kantz passes or fails with the rule |
| H2 | FALSIFIED | Wolf is better than Kantz by 0.34, Eckmann-Ruelle by 0.32 |
| H3 | FALSIFIED | Wolf and Eckmann-Ruelle do not follow A (balanced accuracy 0.71 and 0.65). Rosenstein and Kantz cannot be decided: 1 and 5 percent successes, below the limit of 10 |
| H4a | FALSIFIED | Wolf and Eckmann-Ruelle give a positive exponent above lambda_min on all of N1; Rosenstein and Kantz abstain on all of N1, by the range rule |
| H4b | SUPPORTED | Rosenstein passes, and its verdict rests on the range rule: all surrogates of M abstain |

No chaotic orbit was sticky at N = 8192 in the calibration. Surrogates with a spectrum error above 0.05: none in M, N1, N2 and N3, 10 percent in R.

Comparison of range rules, on calibration orbits only (12 per coupling, noise 0 and 0.03, best of the searched settings; mean of the cell medians of e at N = 8192): first rule 0.65 for Rosenstein and 0.49 for Kantz; steepest three points below the saturation 0.47 and 0.28; first three points 0.50 and 0.34; a fraction of the climb 0.54 and 0.39. Rosenstein stays above 0.25 at K = 2.9 under each of them.

Change of the rule. The owner chose the steepest three points on 2026-12-27, after seeing the verdicts above and this comparison. Hypotheses, tolerances, sets and the number of 24 settings are unchanged; the margins searched are smaller, because the best one was 0.25 for both estimators. The choice was made on calibration couplings only, and its effect on the noise sets was not known. The largest of several slopes is biased upwards when the curve is noisy; this is a property of the new rule and is not corrected. The first rule stays as robustness run R5.

### Second dry run

Calibration (seed 4001) and dry run (seed 6002) of 2026-12-27 with the rule as written in "Methods"; no failed chunk. Settings, limits and scores of the first rule came out as in the first calibration, and so did everything of Wolf and Eckmann-Ruelle.

| ID | Verdict of the dry run | What decides it |
|----|------------------------|-----------------|
| H1 | FALSIFIED | median e over the stand-in for M: Wolf 0.05 (passes), Kantz 0.10 (open, 0.33 at K = 1.3), Rosenstein 0.14 (fails, 0.31 at K = 2.9), Eckmann-Ruelle 0.59 (fails) |
| H2 | FALSIFIED | e of Kantz 0.24; Wolf is better by 0.14 and Eckmann-Ruelle by 0.12, Rosenstein is worse by 0.11 |
| H3 | FALSIFIED | Wolf and Eckmann-Ruelle do not follow A (balanced accuracy 0.70 and 0.65). Rosenstein (0.95) and Kantz (0.80) follow. All four can now be decided |
| H4a | FALSIFIED | share of N1 above lambda_min: Wolf and Eckmann-Ruelle 1.00, Kantz 0.10, Rosenstein 0. The low shares are abstentions by the range rule: 88 and 100 percent of N1 |
| H4b | FALSIFIED | all four fail on N2: detected in 0.33 (Wolf, Eckmann-Ruelle), 0.62 (Kantz) and 0.78 (Rosenstein). Wolf and Eckmann-Ruelle also fail on N3 with 0.37 and 0.38, Eckmann-Ruelle misses 0.33 of M |

What this says about the rules:

- H4b depends on the range rule. With the first rule Rosenstein passed, with 0.07 on N2. No other verdict changed. Robustness run R5 covered H1 to H3 only and would not have shown this, so the owner extended it to H4a and H4b on 2026-12-27; the result is below.
- H4a is falsified under both rules by the abstentions of Rosenstein and Kantz on N1, not by low estimates.
- The size of the test on N1 is not measured for Rosenstein and Kantz: 100 and 87 percent of the surrogates of N1 abstain. For Wolf it is 0 and for Eckmann-Ruelle 0.08, both compatible with 0.05. On M in random order Wolf rejects 4 of 20, against 1 of 20 in the first dry run.
- The best margin is again the smallest one searched, 0.25, for both estimators at every N. On stored calibration curves (12 orbits per coupling) margins of 0.05 to 0.15 lower the mean of e at N = 8192 from 0.470 to 0.446 for Rosenstein and from 0.275 to 0.274 for Kantz, and leave e at K = 1.3, 1.9 and 2.9 as it is. The grid is kept.

One stand-in orbit was sticky at N = 8192 and was replaced. Surrogates with a spectrum error above 0.05: none in M, N1, N2 and N3, 14 percent in R.

Robustness runs on the stand-ins (mode `dry-robustness`, 2026-12-27, no failed chunk). H1, H2 and H3 are FALSIFIED in the run and in all of R1 to R5. For R5 the same orbits, noise and surrogates were used as in the second dry run:

| ID | New rule | First rule (R5) |
|----|----------|-----------------|
| H4a | FALSIFIED | FALSIFIED; Rosenstein and Kantz abstain on all of N1 |
| H4b | FALSIFIED | INCONCLUSIVE: Rosenstein and Kantz are open, Wolf and Eckmann-Ruelle fail as before |
| Error on N2, Rosenstein | 0.78 | 0.08, that is 5 of 60, interval 0.03 to 0.22 |
| Error on N2, Kantz | 0.62 | 0.13, that is 8 of 60, interval 0.06 to 0.28 |

So H4b is not robust against the range rule. Under the first rule it is INCONCLUSIVE here and was SUPPORTED in the first dry run, with 0.07 on N2: with 60 series the rule passes only up to 4 errors. This is the half size of the stand-ins, not of the panel, where 13 of 120 pass. Under the first rule all surrogates of M, N1 and N3 abstain for both estimators, so a verdict from it rests on the range rule and not on the surrogates.

## Hypotheses

An observer has one scalar series and does not know the coupling, the class or the noise level. Every estimator runs with one frozen setting per series length. e is the relative error, capped at 1; an abstention has e = 1 ("Metrics"). M, S, R and N1 to N3 are the sets of "Panel".

Verdicts: SUPPORTED, FALSIFIED, INCONCLUSIVE. Intervals [lo, hi] are two-sided with level 98.75 percent for each estimator, that is 95 percent shared over four (Bonferroni). Shares use the Wilson interval; medians and balanced accuracies use percentile intervals from 10 000 bootstrap samples of whole orbits, stratified by coupling.

| ID | Statement | Metric and decision rule |
|----|-----------|--------------------------|
| H1 | Accuracy in clean data. In weak to moderate chaos and with 8192 clean samples all four estimators come within a quarter of the oracle, with settings found on other couplings | Median of e at N = 8192, noise 0, per estimator, over M and over each of its three couplings. An estimator passes if hi <= 0.25 over M and the median is <= 0.25 at every coupling; it fails if lo > 0.25 over M or at a coupling (there with level 99.58 percent, shared over 12). SUPPORTED if all four pass; FALSIFIED if at least one fails; otherwise INCONCLUSIVE. The verdict of each estimator is reported beside it |
| H2 | Noise. With 3 percent noise the average over a ball (Kantz) is more accurate than the methods that follow one neighbour (Wolf, Rosenstein) and than local linear fits (Eckmann-Ruelle) | Median over M of e_E - e_Kantz on the same series, N = 8192, noise 0.03, for E = each of the other three. SUPPORTED if the median is >= 0.05 and lo > 0 for all three; FALSIFIED if hi < 0.05 for at least one; otherwise INCONCLUSIVE |
| H3 | Range. Success depends on one number, the number of steps A = ln(1/delta) / lambda_T that a separation needs to grow from the resolution of the data, delta = sqrt(1/N + noise^2), to the size of the motion; not on the exponent or the resolution alone | Success is e <= 0.25. Points: M and S, all N and noise levels. B(A) is the balanced accuracy of "success if A > A_c"; the rivals are "lambda_T < l_c" and "delta < d_c"; the three limits come from the calibration. An estimator follows the rule if B(A) >= 0.80 with lo >= 0.75, and B(A) exceeds the better rival by >= 0.05 with lo > 0. It does not if hi < 0.80 for B(A) or hi < 0.05 for the gain. SUPPORTED if Wolf and Eckmann-Ruelle both follow and so does Rosenstein or Kantz; FALSIFIED if Wolf or Eckmann-Ruelle does not, or neither Rosenstein nor Kantz does; otherwise INCONCLUSIVE |
| H4a | A positive exponent is not evidence of chaos. A limit that keeps regular orbits out lets correlated noise in | Share of N1 with estimate above lambda_min (from regular orbits), N = 8192, noise 0.03. SUPPORTED if lo >= 0.50 for all four; FALSIFIED if hi < 0.50 for at least one; otherwise INCONCLUSIVE. An estimator with more than 20 percent of R above lambda_min is not decided, because its limit does not keep regular orbits out |
| H4b | With surrogates of the series itself, at least one estimator tells chaos from regular motion and from noise | Label "chaos detected" ("Metrics") at N = 8192, noise 0.03. Error rates: missed in M; detected in R, in N2 and in N3. An estimator passes if hi <= 0.20 for all four rates and fails if lo > 0.20 for at least one. SUPPORTED if at least one passes; FALSIFIED if all four fail; otherwise INCONCLUSIVE |

Reasons for the tolerances. 0.25 and 0.20 are demands on use, not fitted: an exponent within a quarter still orders the couplings of the panel, and one label in five may be wrong. With sets of 120 the 0.20 rule passes with at most 13 errors and fails with at least 35. A limit of 0.10 would allow only 3 errors of 120, too few for sets of this size.

Guards against rules that test themselves:

- H1. A constant answer can come near 0.25 over M: the typical calibration exponent, 0.65, has e of about 1.0, 0.27 and 0.16 at the three couplings. No constant is within 0.25 at all three, so the rule asks for each coupling.
- H3. The range rule of Rosenstein and Kantz abstains when the range is short, so part of H3 holds for them by construction. Wolf and Eckmann-Ruelle have no such rule, so both must follow.
- H3 is INCONCLUSIVE for an estimator with less than 10 percent successes or less than 10 percent failures, because balanced accuracy then rests on few orbits.
- H4b is not decided on N1. Surrogates of a surrogate obey the null hypothesis, so N1 only measures the size of the test. If the test alone (condition b) rejects on N1 with lo > 0.05, that is in at least 12 of 120, it is not valid for that estimator, whose H4b verdict is then INCONCLUSIVE. This holds also when the size is printed as not measured, see the next guard.
- H4b with abstentions. Surrogates of a series that forgets quickly may all abstain under the range rule. Then (b) says only that the series has a range of growth and linear noise with its spectrum has none. This is information, and the errors on R, N2 and N3 measure how far it can be trusted; but N1 then abstains too and does not measure the size. T5 gives the share of abstaining surrogates; above one half the size is printed as not measured and the verdict as resting on the range rule.
- H4a does not follow from H4b or the reverse: lambda_min uses no noise series of the kinds N1 to N3.
- H2 can hold while Kantz is itself useless; its median e is always printed beside the verdict.

## Panel

Stage 02 is skipped: the panel is drawn by seed in the script. System Y1 (`/_config/catalogs/systems.md`), starts uniform in x and p on [0, 2 pi).

Observable g(x) = sin x + 0.6 cos x. It is continuous on the circle, as section D of the catalog asks.

Classes, from the tangent map alone. G is the largest natural logarithm of the growth of a deviation within 10^5 steps. Chaotic: G >= 100. Regular: G <= 20. The pilot found almost nothing between (at most 2 of 600 starts for a coupling); such starts are dropped and counted. A chaotic orbit whose lambda_T over the observed samples is below half of the typical exponent of its coupling is sticky; the typical exponent is the median of G / 10^5 over the chaotic among the first 200 draws. Sticky at N = 8192: it goes to a set of its own and is replaced. Sticky only at N = 512 or 2048 (2 to 11 percent of M in the pilot): its series of that length is left out and counted. So lambda_T, the denominator of e and A, is never near 0.

| Set | Couplings K | Size | Used in |
|-----|-------------|------|---------|
| M, weak to moderate chaos | 1.6, 2.3, 3.5 | 40 each, 120 | H1 to H4 |
| S, strong chaos | 5.5, 8.0 | 40 each, 80 | H3 |
| R, regular orbits | 0.8, 1.6, 2.3 | 40 each, 120 | H4 |
| N1, noise with the spectrum and the values of chaotic orbits | 1.6, 2.3, 3.5 | 40 each, 120 | H4a, size of the test |
| N2, diffusing phase g(theta), theta' = theta + Gaussian step of variance 2 / t_c | t_c = 10, 100 | 60 each, 120 | H4b |
| N3, standard map with a random phase: p' = p + K sin(xi), x' = x + p', xi uniform and independent | 1.6, 2.3, 3.5 | 40 each, 120 | H4b |
| Calibration, chaotic | 1.3, 1.9, 2.9, 4.6, 9.3 | 24 each, 120 | settings, limits of H3 |
| Calibration, regular | 0.6, 1.3, 1.9 | 24 each, 72 | lambda_min |

N1 is one iterative surrogate each, of 8192 samples, of clean chaotic orbits that are not in M. In N2 and N3 two copies driven by the same noise do not separate exponentially (derived: a rigid shift, and the constant shear [[1, 1], [0, 1]], which grows linearly), so "chaos detected" is an error. Neither is a monotone function of a Gaussian linear process, so they are not in the null hypothesis by construction. N2 is the control with long correlations (times like the cases of D144). N3 has no linear correlation at all (derived: p is uniform and independent of x), only the nonlinear relation between three samples that the standard map has too; it controls for structure without chaos.

Counts. The pilot found among 600 starts: typical exponents 0.32, 0.51, 0.77 in M and 1.06, 1.40 in S; at least 434 chaotic starts for every coupling of M and S; at least 92 regular ones for every coupling of R; at most 7 percent of the chaotic starts of M sticky by the rule at N = 8192. So at most about 270 draws per cell fill every set. A cell not filled after 2000 draws stops the study.

Series: the first N = 512, 2048, 8192 samples of one orbit, after 100 discarded steps. Observational noise: s = g + noise x sd(g) x Gaussian numbers, sd(g) from the clean series; levels 0, 0.01, 0.03, 0.10. Lengths and noise levels of one orbit are nested (same samples, same random numbers), so they are compared in pairs and never counted as independent. sd(g) is taken over the 8192 samples. In N1 to N3 the noise is added after the control series is made; N2 and N3 start uniform on the circle and also discard 100 steps.

Seeds, `StableRNG`: calibration 4001, panel 5001, dry run 6002 (the first one 6001); pilots used 999. The robustness runs use the orbits of the panel. The bootstrap uses the default generator of numpy with seed 8001. A stream is named by seed, set, coupling and orbit.

## Methods

- Oracle: L1 (Benettin, tangent map) over the same samples as the series, clean orbit, deviation (1, 0) at the start of the 100 discarded steps. G is the largest value of the same sum of logarithms up to 10^5 steps, one deviation; the reducer of row I5 (FLI) takes the larger of two deviations and is not used.
- Estimators: L15 (`wolf_exponent`), L17 (`rosenstein_curve`), L18 (`kantz_curve`), L16 (`eckmann_ruelle_spectrum`; `verified` since 2026-12-26, gate 3). Float64. No key of `/_config/numerics-defaults.toml` is overridden.
- The same number of settings, 24, is searched for each estimator, on the same series. sd is the standard deviation of the observed series.

| Estimator | Fixed | Searched |
|-----------|-------|----------|
| Wolf | tau = 1, theta = 0.3 | k = 3, 5; evolve = 1, 2, 4; dmax = 0.1, 0.3 sd; dmin = 0, dmax / 3 |
| Rosenstein | tau = 1, n = 60 | k = 2 to 7; margin c = 0.25, 0.5, 1, 1.5 |
| Kantz | tau = 1, n = 60, min_neighbours = 1 | k = 3, 4, 5; radius = 0.05, 0.1, 0.2, 0.4 sd; margin c = 0.25, 0.5 |
| Eckmann-Ruelle | estimate = largest exponent returned | (k, tau) = (2,1), (2,2), (2,3), (3,1), (3,2), (4,1); neighbours = 6, 10, 20, 40 |

- tau = 1 for the first three, because one step of a map is the natural delay. Eckmann-Ruelle searches tau, because there it separates the size of the fitted matrix, k, from the dimension in which neighbours are sought, (k-1) tau + 1; the method has no other way to avoid spurious exponents.
- Temporal window w, from the series and the same for all: the first lag with autocorrelation below 1/e, but at least 10 and at most N / 10, rounded down. The surrogates of a series use its w.
- Range rule for the two curves S(i). S_sat is the mean of S over steps 51 to 60. The range starts at the first step free of the artefact of the search: (k-1) tau + 1 for Rosenstein, 1 for Kantz. It ends before the first step with S(i) > S_sat - c. The estimate is the largest `curve_slope` over three consecutive steps inside the range. A range of fewer than three points, a curve with a step without values, or for Kantz fewer than 50 vectors with a neighbour, is an abstention. The range adapts to the series, so it is not a window fixed in steps (K26).
- An input or run error of an estimator is an abstention, counted by its message. A Wolf walk that ends before the end of the series, because the kept partner reaches it, counts as an estimate: 2 of 360 calibration series with the chosen settings (12 orbits per coupling, noise 0 and 0.03).
- False nearest neighbours are not used: the module verification found that they give no dimension at K = 10.
- Surrogates: iterative Fourier method, HeggerKantzSchreiber1999, Section VIII.B, keeping the values of the series exactly and its spectrum approximately, stopped when the order no longer changes or after 200 iterations. The lengths are powers of two. The ends of the series are not matched; the source warns that this can cause false rejections. We expect them mostly for regular orbits, where condition (a) below has to catch them. Spectrum error: root of the sum of squared differences of the Fourier amplitudes over the sum of their squares in the series, without frequency 0.

Scripts: `/verify/time-series-estimators.jl` (series, estimates), `/verify/time-series-estimators-analysis.py` (tables, decisions), `/verify/time-series-estimators-figures.jl` (stage 04, not written yet). Self-tests: the surrogate keeps the values exactly; its spectrum error is printed; the oracle agrees with the library's Benettin run; the range rule on constructed curves; every decision rule on constructed tables, once with each outcome it must be able to give.

## Metrics

- lambda_T: exponent of the tangent map over the N samples of the series, per step, natural logarithm.
- e = min(1, |estimate - lambda_T| / lambda_T); e = 1 for an abstention. The share of abstentions and the signed error are reported with it.
- Setting: for each estimator and N the one of the 24 with the smallest mean of e over the calibration cells (coupling x noise level, median within a cell). Ties go to the smaller k, then to the first in the table. The noise level is not an input, because the observer does not know it.
- lambda_min(N): the 95th percentile of the estimate over the calibration's regular orbits, four noise levels pooled, abstentions as 0.
- A_c, l_c, d_c: the limit with the largest balanced accuracy on the calibration's chaotic points, per estimator; the candidates lie midway between neighbouring values, and at a tie the lowest value of A, or the highest of lambda_T or delta, is taken. The better rival is chosen again in every bootstrap sample.
- Label "chaos detected": (a) the estimate is above lambda_min(N), and (b) it lies outside the range of the estimates of 39 surrogates of the same series. (b) has size 2/40 = 5 percent, two-sided, because the direction differs between methods. An abstention counts as 0 in a surrogate, and as "not detected" in the series.

Reference without information: the constant answer "median lambda_T of the calibration". Its e is printed beside every e of H1 and its success beside H3.

| [cal], 2026-12-27 | Wolf | Rosenstein | Kantz | Eckmann-Ruelle |
|---|---|---|---|---|
| Setting at N = 512 | k = 3, evolve = 1, dmax = 0.1 sd, dmin = dmax / 3 | k = 3, c = 0.25 | k = 5, radius = 0.2 sd, c = 0.25 | (4,1), 6 neighbours |
| Setting at N = 2048 | k = 3, evolve = 1, dmax = 0.3 sd, dmin = 0 | k = 3, c = 0.25 | k = 5, radius = 0.1 sd, c = 0.25 | (4,1), 10 neighbours |
| Setting at N = 8192 | k = 5, evolve = 1, dmax = 0.1 sd, dmin = 0 | k = 3, c = 0.25 | k = 4, radius = 0.05 sd, c = 0.25 | (4,1), 10 neighbours |
| Mean of e at N = 8192 | 0.17 | 0.53 | 0.34 | 0.29 |
| lambda_min at N = 2048, 8192 | 0.109, 0.125 | 0, 0 | 0, 0 | 0.212, 0.367 |
| A_c, l_c, d_c | 3.05, 1.19, 0.0346 | 9.52, 0.443, 0.0407 | 5.38, 0.531, 0.0281 | 2.48, 1.19, 0.0407 |

SHA-256 of the settings file, `../references/time-series-estimators-settings.json`, which holds all digits: `86728b4684b6bd188141988a16ce0c2f5a785f5a76b2360310de4a5f882f20a2`. It differs from the file of the second dry run only by the lambda_min of R5, which is 0 for Rosenstein and Kantz at every N. The constant answer is 0.647. The script refuses the run with any other file.

## Budget

Measured on one thread at N = 8192: Wolf 0.45 s, Rosenstein 0.09 to 0.21 s, Kantz 0.21 s, Eckmann-Ruelle 0.35 to 0.72 s; together about 1.4 s. At N = 2048 about 0.1 s.

| Part | Series x settings at N = 8192 | CPU hours, all N |
|------|-------------------------------|------------------|
| Calibration of settings | 480 x 24 | 5 |
| lambda_min, with the settings of R5 | 288 x 1, two estimators x 2 | 0.2 |
| Dry run, half-size sets | 400 x 1; 300 x 40 | 5 |
| Panel, H1 to H3 | 800 x 1 | 0.4 |
| Panel, H4 (39 surrogates) | 600 x 40 | 10.5 |
| Robustness, H1 to H3 | 3 x 800, 6 x 800 | 3.5 |
| Robustness R5, H4 (39 surrogates, Rosenstein and Kantz) | 600 x 40 | 3.5 |
| Robustness runs on the stand-ins | half of the two rows above | 3.5 |

Dry run (gate 5), seed 6002, half of the sizes. The settings were chosen on these couplings, so it is easier than the panel: it checks the rules, not the hypotheses.

| Stands for | Couplings | Size |
|------------|-----------|------|
| M, N1, N3 | 1.3, 1.9, 2.9 | 20 each, 60 per set |
| S | 4.6, 9.3 | 20 each, 40 |
| R | 0.6, 1.3, 1.9 | 20 each, 60 |
| N2 | t_c = 15, 60 | 30 each, 60 |

About 32 CPU hours without the first calibration and dry run; from the measured parts about 4.5 hours with 12 of the 23 cores allowed by `/_config/environment.md`, 2.5 of them after the freeze. No GPU.

## Analysis plan

Tables: T1 decisions with point values and intervals; T2 median e, signed error and abstentions per estimator, coupling, N and noise; T3 pairs of H2 at every noise level; T4 balanced accuracies of H3 and the 2 x 2 counts; T5 labels per set and estimator at N = 2048 and 8192, by condition (a), (b) and both, with the share of abstaining surrogates, the size on N1 and on 40 series of M in random order, and without the series that are sticky at that length; T6 sensitivity, on the calibration series: the share of the 24 settings with a median e <= 0.25 per cell, which shows when a good value is one setting among many bad ones; T7 sticky orbits.

Figures: F1 estimate against lambda_T per estimator, clean and with noise; F2 e against A; F3 divergence curves of one orbit, its surrogate, N2 and N3 at each N; F4 labels per set.

Robustness, reported and not used for the decisions. A verdict is called robust when all runs that cover its hypothesis agree; for H4a and H4b these are the run and R5.

- R1: another observable, cos p + 0.4 sin x, same settings. H1 to H3.
- R2: window w doubled. H1 to H3.
- R3: a later stretch of the same orbits, starting at step 10^5, with lambda_T and the sticky rule on the new samples. An orbit that is sticky there at a length is left out at that length and not replaced. H1 to H3.
- R4: settings and limits from the calibration without one coupling, five times. H1 to H3.
- R5: the first range rule for Rosenstein and Kantz, the slope over the whole range, with settings and limits chosen for it on the same calibration series from its own 24 settings, and lambda_min computed with these settings. H1 to H4. Labels are computed again only for Rosenstein and Kantz, with the same series and surrogates; those of Wolf and Eckmann-Ruelle do not depend on the rule and are taken from the run.

D156 asks a study of a system on a given orbit to vary the epoch. It does not apply: Y1 is autonomous, there is no given orbit and the starts are random. R3 is the nearest equivalent.

Limits of the result. One system with two dimensions, one main observable, one sample per step. Nothing is claimed for flows, where sampling time and delay enter, or for higher dimensions. A dynamical noise that acts on the orbit is not studied. The settings are chosen with the exponents of the calibration couplings known, which an observer of an unknown system cannot do, so the errors are a lower bound for blind use.

Everything else is exploratory and labelled so.

## Stopping rules

No early stop and no look at a decision before all chunks are complete. A chunk is one set, coupling and N. An exception outside the listed abstentions, or a value that is not finite, marks the chunk as failed in the manifest; the analysis then stops without any decision. The runs are deterministic, so the cause is found and repaired by an amendment. Finished chunks are kept, so a stopped run continues under the same code and settings. If in any one of the sets M, N1, N2 and N3 more than 1 percent of the surrogate series do not reach a spectrum error of 0.05, H4b is not decided until the cause is known; for R, whose spectra are lines, the error is only reported. Changes after the freeze are amendments with a decision number, before the run.
