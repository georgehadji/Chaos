# Results: study time-series-estimators

Four estimators of the largest Lyapunov exponent from one scalar series, against the exponent of the tangent map, on the standard map. Pointers: `[T1]` to `[T10]` are sections of `workspaces/study/stages/04-analyze/output/time-series-estimators-tables.md` (T8 to T10 exploratory, added after the run); `[F1]` to `[F4]` are the files `time-series-estimators-fig-F1.pdf` to `F4.pdf` beside it; `[manifest]` is `workspaces/study/stages/03-run/output/time-series-estimators-manifest.json`; `[decisions]` are the files `time-series-estimators-*-decisions.json` in the git-ignored `data/time-series-estimators/`, which `verify/time-series-estimators-tables.py` writes; `[prereg]` is the preregistration, whose SHA-256 is in [manifest].

## Answer

All five preregistered hypotheses are falsified [T1]. Three of these verdicts hold in every robustness run that covers them; H3 and H4b each change in one [T1]. Numbers are for the run with 8192 samples unless a length is given.

- **Clean data.** Kantz and Wolf come within a quarter of the true exponent in weak to moderate chaos, with a median error of 0.047 and 0.056. Rosenstein (0.183) fails at the strongest of the three couplings, Eckmann-Ruelle (0.590) overall [T1], [F1].
- **Noise of 3 percent.** Kantz is not the best. On the same series the error of Eckmann-Ruelle is lower by 0.149 in the median and that of Wolf by 0.116 [T1].
- **One number for the range.** The number of steps A that a separation has for its growth predicts success for Kantz, but not for Wolf and Eckmann-Ruelle; Rosenstein is undecided. This is over all lengths and noise levels [T4], [F2]. It depends on the calibration: without coupling 4.6 both Wolf and Eckmann-Ruelle follow the rule, without 2.9 Eckmann-Ruelle does [T8].
- **Evidence of chaos.** Wolf and Eckmann-Ruelle give every series of correlated noise (N1) an exponent above the limit that keeps regular orbits out [T1]. Surrogates of the series repair this for N1, where the detections fall to 0.025 and 0.033 [T5], but not for noise that is not linear: each of the four estimators calls N2 or N3 chaotic in more than 0.30 of the series [T1], [F4]. With the first range rule Rosenstein does not (0.008 and 0.000) [T8].

Exploratory: the two-sided comparison with surrogates loses information. For each estimator all 120 chaotic series leave their surrogates on the same side. For Rosenstein, Kantz and Eckmann-Ruelle at most one of the 240 series of N2 and N3 does so [T10]. For Rosenstein and Kantz this is partly the range rule again, because nearly all surrogates of the chaotic series abstain and count as 0 [T5]. The pattern was seen after the run and needs a study of its own.

## What was done

- System: standard map, observable sin x + 0.6 cos x, series of 512, 2048 and 8192 samples with noise of 0, 1, 3 and 10 percent of the standard deviation [prereg].
- Estimators: Wolf (Wolf1985), Rosenstein (Rosenstein1993), Kantz (Kantz1994) and the largest exponent of Eckmann-Ruelle (Eckmann1986). Each has one setting per length, the best of 24 on calibration orbits at other couplings, frozen before the run [prereg].
- Truth: the exponent of the tangent map over the same samples. An abstention counts as error 1 [prereg].
- Sets: chaotic orbits at K = 1.6, 2.3 and 3.5 (M, 120) and at 5.5 and 8.0 (S, 80), regular orbits (R, 120), and three kinds of noise, 120 each: surrogates of chaotic orbits (N1), a diffusing phase (N2) and the map with random kicks (N3) [prereg].
- Label "chaos detected": the estimate is above a limit from regular orbits and outside the range of 39 surrogates of the series, made with the iterative Fourier method of HeggerKantzSchreiber1999 [prereg].
- The run and all robustness runs are complete without a failed chunk [manifest].

## Results

| Hypothesis | Result | Verdict | Robust | Source |
|---|---|---|---|---|
| H1 all four within 0.25, clean, N = 8192 | median e: Kantz 0.047, Wolf 0.056, Rosenstein 0.183 (0.386 at K = 3.5), Eckmann-Ruelle 0.590 | FALSIFIED | yes | [T1] |
| H2 Kantz better than the others by 0.05, N = 8192, noise 0.03 | difference: Rosenstein 0.155, Wolf -0.116, Eckmann-Ruelle -0.149 | FALSIFIED | yes | [T1] |
| H3 success follows A | balanced accuracy: Kantz 0.805 follows, Rosenstein 0.833 open, Wolf 0.620 and Eckmann-Ruelle 0.619 do not | FALSIFIED | no, SUPPORTED without coupling 4.6 in the calibration | [T1], [T4] |
| H4a all four give at least half of the noise N1 an exponent above the limit, N = 8192, noise 0.03 | share: Wolf and Eckmann-Ruelle 1.000, Kantz 0.008, Rosenstein 0.000 | FALSIFIED | yes | [T1] |
| H4b at least one estimator labels M, R, N2 and N3 with error rates of at most 0.20, N = 8192, noise 0.03 | N2: Rosenstein 0.833, Kantz 0.667, Wolf 0.525, Eckmann-Ruelle 0.283; N3: Wolf 0.650, Eckmann-Ruelle 0.308 | FALSIFIED | no, SUPPORTED with the first range rule | [T1] |

## Reading the results

**On long clean series in weak to moderate chaos two estimators are within the tolerance, one of them conditionally.** Wolf passes H1 in every robustness run [decisions]. Kantz passes with the frozen range rule and fails when the slope is taken over the whole range, with 0.340 [T8]. Outside these conditions both can fail: at K = 8.0 the clean error is 0.29 for Wolf and 0.40 for Kantz, and with 512 samples it is 0.38 for Wolf at K = 1.6 and 0.37 for Kantz at K = 3.5 [T2]. The constant answer 0.647, which uses no data, has an error of 0.235 over M; it fails only at K = 1.6 [T1]. A median over several couplings can therefore look good without any skill.

**The error of Kantz grows quickly with noise.** Over M it is 0.047, 0.116, 0.238 and 0.440 at noise 0, 0.01, 0.03 and 0.1 [T3].

**Eckmann-Ruelle depends on its setting.** In clean data its median signed error in M is +0.90, +0.59 and +0.29 at K = 1.6, 2.3 and 3.5; with 3 percent noise it is +0.28, +0.07 and -0.01 [T2]. When coupling 2.9, 4.6 or 9.3 is left out of the calibration, another setting is chosen and the median error in clean data falls from 0.590 to 0.118; it still fails at K = 1.6 with 0.284 [T8], [decisions]. The errors reported here therefore describe this setting, not the method in general.

**Why A fails for two estimators.** For Rosenstein and Kantz the error falls with A. For Eckmann-Ruelle it falls and then rises again where the exponent is small [F2]. For Wolf the exponent alone predicts success better than A, 0.680 against 0.620 [T4]. For Rosenstein A beats its rival by 0.046 where 0.05 was asked [T4].

**Surrogates answer another question.** N2 and N3 are not in the null hypothesis by construction [prereg], so a rejection does not mean chaos. From N = 2048 to 8192 the detections in N2 rise for all four, for Rosenstein from 0.292 to 0.833 [T5]. More power of the test is the likely reason; it was not tested.

**Part of the good labels comes from abstentions.** Rosenstein and Kantz abstain on nearly all of R, N1 and N3 and on nearly all surrogates of M [T5]. Their few errors there show the range rule, not the surrogates. The one run in which H4b is SUPPORTED rests on this too [T5], [T8].

## Against published results

- Lega2000, on the same map with 1000 samples, finds an estimate from nearest neighbours far too high in weak chaos. Here Rosenstein, which fits a slope, is too low in the median at every coupling, length and noise level of M and S at which it gives estimates [T2]. On the few sticky orbits, which were kept out of M, it is far too high (five orbits at K = 2.3, median signed error +5.12 without noise) [T7]. The two procedures differ in the slope and in the range rule, so this is no contradiction; the cause was not isolated.
- FrancaSavi2002 finds Kantz and Rosenstein near the reference under noise on a dissipative pendulum, and a Jacobian method poor. Here the order at 3 percent noise is different: Eckmann-Ruelle and Wolf are better than Kantz, and Rosenstein is the worst [T1]. System, noise and settings differ.
- H1, H2 and H4a test claims already discussed in the literature and are not NOVEL [prereg]. For H3 only the combined number A and its test could be new, within the limits of the prior-art search [prereg]; its result is negative. No novelty is claimed for H4b, because three sources on surrogates were not available [prereg].

## Limits

- One map of dimension 2, one main observable, one sample per step. Nothing follows for flows or higher dimensions [prereg].
- Seven chaotic orbits of M with an exponent below half of the typical one were replaced, a choice that needs the true exponent. On the five at K = 2.3 every estimator is far off with 3 percent noise, at 2.5 to 7.3 times the exponent [T7]. The errors reported for M do not hold for such orbits.
- The settings were chosen with the exponents of the calibration couplings known. An observer of an unknown system cannot do this, so the errors are a lower bound for blind use [prereg].
- The range rule of Rosenstein and Kantz was changed after the first dry run, before the freeze, and the verdict of H4b depends on it [prereg], [T1].
- The surrogates match the values exactly and the spectrum nearly; in R 0.129 of them have a spectrum error above 0.05, in the other sets none [T5].
- Noise is added to the observation only. Noise that acts on the orbit was not studied [prereg].

## Next question

Does a one-sided label, fixed before the run, tell chaos from N2, N3 and other noise? In the data of this study Rosenstein, Kantz and Eckmann-Ruelle would have error rates of at most 0.025. In the second dry run, at other couplings, Eckmann-Ruelle would miss 0.333 of the chaotic series [T10]. For Rosenstein and Kantz the abstaining surrogates of chaotic series would have to be dealt with first [T5]. The test needs a new preregistration, new series, and noise of kinds not used here.
