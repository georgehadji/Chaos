# Findings: study time-series-estimators

Source of every number: `time-series-estimators-tables.md`, T1 to T7 from the frozen plan, T8 to T10 exploratory and added after the run. What a setting number means is in the preregistration, "Methods", in the order of its table. Rules: `../../01-design/output/time-series-estimators-preregistration.md`, frozen in commit `e1ae4b1` (D164) before the run. Run: `../../03-run/output/time-series-estimators-manifest.json`, all chunks of the run and of the robustness runs complete, none failed.

Rebuild: `python verify/time-series-estimators-tables.py data/time-series-estimators <out>` (all decisions and T1 to T10, about 20 s), then `julia -t 8 --project=verify verify/time-series-estimators-figures.jl data/time-series-estimators <out>` (F1 to F4, about 1.5 minutes). The data directory is git-ignored; the manifest holds the checksums of its tables. T10 also reads the labels of the second dry run, which is not in the committed manifest.

## Confirmatory decisions

"Robust" has the meaning of the preregistration: all runs that cover the hypothesis give the same verdict.

| ID | Verdict | Robust | What decides it |
|----|---------|--------|-----------------|
| H1 accuracy in clean data | FALSIFIED | yes | median e over M: Kantz 0.047 and Wolf 0.056 pass. Rosenstein 0.183 fails at K = 3.5 with 0.386. Eckmann-Ruelle fails with 0.590 |
| H2 Kantz best at 3 percent noise | FALSIFIED | yes | e of Kantz is 0.238. Eckmann-Ruelle is better by 0.149 and Wolf by 0.116; Rosenstein is worse by 0.155 |
| H3 success depends on A | FALSIFIED | no | balanced accuracy of A: Wolf 0.620 and Eckmann-Ruelle 0.619 do not follow, Kantz 0.805 follows, Rosenstein 0.833 is open. SUPPORTED in R4 without coupling 4.6 |
| H4a a positive exponent also in noise | FALSIFIED | yes | share of N1 above lambda_min: Wolf and Eckmann-Ruelle 1.000, Kantz 0.008, Rosenstein 0.000 |
| H4b chaos told apart with surrogates | FALSIFIED | no | wrong "chaos" on N2: Rosenstein 0.833, Kantz 0.667, Wolf 0.525; on N3: Wolf 0.650, Eckmann-Ruelle 0.308 (its 0.283 on N2 would leave it open). SUPPORTED in R5 |

How to read them:

- **H1.** The failure is not general: two of four estimators are well inside the tolerance at every coupling. For Kantz this depends on the range rule: with the whole range (R5) its median e is 0.340 and it fails; Wolf then is the only one that passes (T8). The constant answer 0.647, which uses no data, has 0.235 over M and fails only through K = 1.6, so the value over M alone says little.
- **H4a.** The claim holds for the two estimators that always give a number. Rosenstein and Kantz are kept out of N1 by abstentions of the range rule (1.000 and 0.992 of the series), not by low estimates.
- **H4b and the surrogates.** In the run Rosenstein and Kantz fail through N2, where no surrogate abstains, so this failure comes from the comparison. What rests on the range rule is their success elsewhere: nearly all surrogates of M and all of N3 abstain (T5). Under R5 only Rosenstein passes, with 0.008 on N2. All its surrogates of M, N1 and N3 abstain and so does half of N2, so this verdict rests mainly on the range rule.
- **Size of the test.** On N1 it is 0.025 for Wolf and 0.033 for Eckmann-Ruelle, compatible with 0.05. For the other two it is not measured, because their surrogates abstain. No surrogate of M, N1, N2 or N3 has a spectrum error above 0.05; in R 0.129 of them do.

## Deviations from the plan

None in the decisions. The plan does not fix some details of the figures; they were chosen after the run: F1 shows N = 8192 with noise 0 and 0.03; F2 adds the median of every coupling, N and noise level; F3 uses the first orbit of M at K = 2.3, the first series of N2 at t_c = 10 and of N3 at K = 2.3, noise 0.03. The run stored no divergence curves, so F3 computes them again; the script stops unless the estimates at N = 2048 and 8192 equal those of the run and the surrogate has the stored spectrum error, and they do. T8 to T10 were added after the run. The run wrote its tables outside the repository; they were copied to the data directory unchanged.

## Exploratory

- **The side on which a series leaves its surrogates separates chaos from noise better than the label does** (T10). The preregistered test is two-sided. Every one of the 120 series of M leaves on the same side: below its surrogates for Wolf and Eckmann-Ruelle, above them for Rosenstein and Kantz. Of Rosenstein, Kantz and Eckmann-Ruelle no series of N2, and only one of N3, leaves on that side; their wrong detections there are on the other one. If only the side of the chaotic series counted, these three would have all error rates at or below 0.025. Wolf would still fail on N3 with 0.642. The second dry run (other couplings, other seed) shows the same sides, but there Eckmann-Ruelle misses 0.333 of the chaotic series through lambda_min, so it would not pass. The side was read off these data; a one-sided H4b is a new hypothesis that needs its own preregistration and series. For Rosenstein and Kantz it would still rest on abstaining surrogates in M.
- **False alarms on N2 grow with the length of the series** (T5). From N = 2048 to 8192 the detections in N2 rise from 0.292 to 0.833 (Rosenstein), 0.258 to 0.667 (Kantz), 0.100 to 0.525 (Wolf) and 0.017 to 0.283 (Eckmann-Ruelle). A likely reason is that N2 is not in the null hypothesis by construction and a longer series gives the test more power; this was not tested. For Wolf and Kantz the setting changes with N too, for the other two it does not. On N1, which obeys the null hypothesis, the share falls for Wolf (0.067 to 0.025) and Eckmann-Ruelle (0.092 to 0.033).
- **The false alarms depend on the kind of noise** (T9). Wolf detects "chaos" in 0.975 and 0.900 of N3 at K = 1.6 and 3.5 but in 0.075 at K = 2.3. We have no explanation.
- **Eckmann-Ruelle overestimates M in clean data and is better with a little noise** (T2). At N = 8192 its median signed error at K = 1.6, 2.3 and 3.5 is +0.90, +0.59 and +0.29 without noise, and +0.28, +0.07 and -0.01 with 3 percent. With 10 percent it is worse again (+0.56, +0.12, -0.06), and in S any noise from 3 percent on makes it worse. The chosen setting fits 4 x 4 matrices to a system of dimension 2, so two of the four exponents are spurious; that noise removes the surplus is an inference, not tested.
- **Its result depends on one choice of the calibration** (T8). Without coupling 2.9, 4.6 or 9.3 the calibration takes setting 17 (3 x 3 matrices, tau = 2, 6 neighbours) instead of 22, and its median e falls from 0.590 to 0.118. It still fails H1, with 0.284 at K = 1.6, and so does Rosenstein. On the calibration series at most 0.42 of its 24 settings are within 0.25 in any cell (T6).
- **Why H3 fails for the two** (F2, T4). For Rosenstein and Kantz e falls steadily with A. For Eckmann-Ruelle it falls until A is about 5 and rises again where the exponent is small, so no single limit on A can work. For Wolf the exponent alone predicts success better than A (0.680 against 0.620). Rosenstein misses the rule by little: A is better than its rival by 0.046, and 0.05 was asked.
- **Few successes for Rosenstein** (T4). Over all points of H3 it is within 0.25 in 0.105 of the series, against 0.334 for the constant answer; Kantz has 0.361, Eckmann-Ruelle 0.540 and Wolf 0.670.
- **Kantz loses its lead quickly with noise** (T3). Its median e is 0.047, 0.116, 0.238 and 0.440 at noise 0, 0.01, 0.03 and 0.1. At 0.01 Wolf is already better by 0.035.
- **Sticky orbits** (T7). Seven orbits of M were sticky at N = 8192 and were replaced. For the five at K = 2.3 the estimates of Wolf, Rosenstein, Kantz and Eckmann-Ruelle with noise 0.03 are 2.5 to 7.3 times lambda_T in the median. They are few, and lambda_T is small there by selection.

## Limits

One map of dimension 2, one main observable, one sample per step. Nothing follows for flows or higher dimensions. The settings were chosen with the exponents of the calibration couplings known, so the errors are a lower bound for blind use.
