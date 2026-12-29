# Results: study moon-obliquity-epochs

Which statements of LaskarJoutelRobutel1993 ("the letter") on the chaotic obliquity of the Earth hold whatever the epoch of the start? Pointers: `[T1]` to `[T8]` are sections of `workspaces/study/stages/04-analyze/output/moon-obliquity-epochs-tables.md` (T6 to T8 exploratory, added after the run); `[F1]`, `[F2]` are the files `moon-obliquity-epochs-fig-F1.pdf` and `-fig-F2.pdf` beside it; `[manifest]` is `workspaces/study/stages/03-run/output/moon-obliquity-epochs-manifest.json`; `[findings]` is `moon-obliquity-epochs-findings.md`; `[prereg]` is the preregistration, whose SHA-256 is in [manifest].

## Answer

The chaotic zones of the letter are there at all 60 epochs [T3], [F1]. Without the Moon the zone from near 0 to 80 or 85 deg (spin 1.22) and the upper end near 85 deg (spin 1.6) meet the rules of study `moon-obliquity` at every epoch [T1]. With the Moon the zone also exists at every epoch, but its lower edge moves around 55 deg, the limit of the rule, so the rule passes at only 36 of 60 epochs [T1], [T3]. The entry into the zone from a small obliquity (spin 1.6) is common: it is found at 27 of 60 epochs [T1].

The preregistered test of the cause failed: for a fixed initial angle the 172.8 kyr beat of the orbital lines s3 and s6 does not explain where the entry lies [T1], [F2]. Exploratory: the entry follows the angle between the start and these two lines, and the beat appears when the initial angle is left free [T7], [T8]. This needs a study of its own.

Of five preregistered decisions three pass and two fail [T1].

## What was done

- Model of study `moon-obliquity` (module `spin-precession`) on the orbit La2010a (Laskar2011), backward in time, 36 Myr per orbit. Four cases: with the Moon, and without it at 1.0, 1.22 and 1.6 times the present spin [prereg].
- 60 epochs drawn at random, one in each 60th of the interval from 0.4 to 14 Myr before J2000, four initial precession angles, 1701 initial obliquities from 0 to 170 deg: 1 632 960 orbits [prereg]. The decision rules are those of the parent study, for the initial angle 0. "Whatever the epoch" means at 54 of 60 epochs.
- Controls: the main run of the parent study repeated, and half the step at six epochs. All 988 chunks without a failed record [manifest].

## Results

| Question | Result | Verdict | Source |
|---|---|---|---|
| P1 with the Moon, zone about 60 to 90 deg | 36 of 60 epochs, needed 54 | FAIL (expected) | [T1] |
| P2 spin 1.22, zone near 0 to 80 or 85 deg | 60 of 60, needed 54 | PASS | [T1] |
| P3 spin 1.6, zone ends at about 85 deg | 60 of 60, needed 54 | PASS (FAIL expected) | [T1] |
| P4 spin 1.6, variation above 25 deg from at most 6 deg | 27 of 60, needed 15 | PASS | [T1] |
| P5 the entry follows the beat of s3 and s6 | R2 0.053, needed 0.5; p 0.17 | FAIL | [T1] |

P1 to P3 have the same verdict for each of the four initial angles, and with 48 or 57 epochs instead of 54 [T2]. P1 also fails with one degree more tolerance (50 epochs) [T2].

Edges of the main zone over all epochs and angles, with the Moon: lower 51.7 to 59.3 deg, upper 84.4 to 91.6 deg [T3]. The lower edge is thus below the "about 60" of the letter at every epoch, with a median near 55 deg. The rules fail for P2 and P3 only at other angles than 0, where the zone splits or ends early [T2], [findings].

P4 depends on its level: with 30 deg instead of 25 it holds at 3 epochs, and the rule H4c of the parent study at one [T1]. The failure of H4c there is therefore the normal case, not bad luck with J2000.

## The cause of the spread (exploratory)

These numbers were computed after P5 had failed and confirm nothing.

- P5 fits each initial angle separately. The lowest entry over the four angles of an epoch follows the beat with R2 0.78; five control periods give at most 0.04 [T7].
- The entry of all 240 runs follows the sum of the initial angle and the phases of s3 and s6 at the epoch: R2 0.91, and 0.90 to 0.91 on epochs left out of the fit. With the sign of the angle changed R2 is 0.02 [T8].
- The edges with the Moon follow the same angles in part (0.65 lower, 0.47 upper). The edges without the Moon do not (0.11 or less) [T8].

## What it means for study moon-obliquity

Its explanation of Fig. 4 by the epoch and the angle agrees with these epochs, and its suspicion of the beat was justified, but only for a free angle. Its limit on H4a is weaker than it looked: there the rule failed at 2 of 7 epochs near J2000, here at none of 60 for the angle 0 and at 3 of 240 runs over all angles [T2]. Its H1 depends on the epoch, as it says.

## Limits

- One orbital solution, and one interval of 13.6 Myr. The windows end within 50 Myr of J2000, the span for which the solution is reliable (Laskar2011).
- The starts of a grid share one orbit, and neighbouring windows of 36 Myr overlap. The 60 epochs are not independent samples, and the counts have no error bars.
- P1 measures the tolerance of the rule as much as the zone, because the median edge lies on the limit [T2], [T3].
- Half the step changes no verdict and no entry at the six epochs [T4]. It moves one lower edge at spin 1.6 from 24.0 to 48.8 deg, where a gap in the zone is just closed. Single lower edges at 1.6 should not be read [T4].
- The first start of the study was stopped by its own control run: a change of the library had altered the rounding. The library was repaired before any epoch was computed (D176) [prereg].
- The run tables (about 180 MB) are not in the repository. Their SHA-256 are in [manifest], and the zones of every run are committed.
- The owner accepted the findings on 2026-12-29 (D177). This report was written afterwards and holds no result that is not in them.
