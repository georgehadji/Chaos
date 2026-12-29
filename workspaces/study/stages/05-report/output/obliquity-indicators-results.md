# Results: study obliquity-indicators

Tangent growth (FLI, MEGNO) against frequency diffusion on the obliquity of the Earth, with and without the Moon. Pointers: `[T1]` to `[T15]` are sections of `workspaces/study/stages/04-analyze/output/obliquity-indicators-tables.md` (T8 to T15 exploratory, added after the run); `[F1]` to `[F4]` are the files `obliquity-indicators-fig-F1.pdf` to `F4.pdf` beside it; `[manifest]` is `workspaces/study/stages/03-run/output/obliquity-indicators-manifest.json`; `[findings]` is `obliquity-indicators-findings.md`; `[prereg]` is the preregistration, whose SHA-256 is in [manifest].

## Answer

Both methods find the same large chaotic zones. They disagree on 320 of 6804 starts, 5 percent [T3]. Where they disagree, a majority of three votes at 180 Myr decides, one of them FLI and one diffusion. It confirms 75 percent of the starts that only the tangent marks, and 37 percent of those that only the frequency marks [T1]. The order is the same with each vote alone [T14]. The frequency method needs a shorter orbit: it reaches a balanced accuracy of 0.90 in at most half the time in all four cases of run `base` [T1], [F2], and in at least three in every long run [T5]. For the same length it takes 1.2 to 1.35 times as long as FLI here [T15], so the gain in computing time is a little smaller.

Exploratory: after 36 Myr the tangent method is slightly more accurate with the limits of the plan, but without a limit the two are equal [T4]. For the goal 0.95 the advantage of the frequency method remains in one to three of the four cases, depending on the run [T12].

Suggested use, from the exploratory part: check with FLI the narrow retrograde zones that only the frequency method marks, and low obliquities where its largest line jumps. At the edges of the zones neither method is clearly better: at the present spin without the Moon the long run agrees with the tangent in 61 of 112 disagreements [T8].

Of seven preregistered decisions three pass and four fail [T1]. One failure (H1) was expected. Two of the others concern the proposed cause of the false alarms, which holds only in part.

## What was done

- Model of study `moon-obliquity` (module `spin-precession`) with its tangent dynamics (D158), on the orbit La2010a (Laskar2011), backward in time. Four cases: with the Moon, and without it at 1.0, 1.22 and 1.6 times the present spin. 1701 initial obliquities from 0 to 170 deg.
- Seven runs of 180 Myr: four initial precession angles from J2000 and three earlier epochs. Three control runs of 36 Myr: half the step, a thinned orbit table, and the series La2004 (Laskar2004a) with constant lines. 68 040 orbits, no failed record [manifest].
- Each start gets a label from both methods after 2.25 to 36 Myr. The limits were set on another interval before the freeze [prereg]. Where the labels at 36 Myr differ, three votes at 180 Myr decide: FLI, diffusion, and the widening of the range of the obliquity.

## Results

| Question | Result | Verdict | Source |
|---|---|---|---|
| H1 same zones, 95 percent of the grid in each case | 96.5 (Moon), 93.7 (1.0), 99.8 (1.22), 99.8 (1.6) | FAIL | [T1] |
| H2a tangent-only starts chaotic in the long run | 95 of 126 | PASS | [T1] |
| H2b frequency-only starts chaotic in the long run | 72 of 194 | FAIL | [T1] |
| H2c frequency-only starts without exponential growth | 157 of 194 | PASS | [T1] |
| H3 time to 0.90, tangent / frequency, Myr | 4.5 / 2.25, 18 / 9, 9 / 2.25, 9 / 2.25 | PASS | [T1] |
| H4 low obliquity, 1.0: the line belongs to the orbit | 104 of 156, needed 80 percent | FAIL | [T1] |
| H5 disagreements halve on constant lines | 97 to 11 (Moon), 52 to 46 (1.0) | FAIL | [T1] |

H2a, H2b, H2c and H3 have the same verdict in all seven long runs. H1 fails in nine of ten [T5].

## Where only the frequency method says chaotic (exploratory)

**With the Moon, retrograde starts.** The frequency marks narrow zones near 106 to 112, 122 to 125 and 137 to 144 deg in every run on La2010a [T2]. FLI after 180 Myr marks only 7 of the 97 frequency-only starts [T3]. On constant lines these zones are absent [T2]. The long run calls 22 of the 97 chaotic [T3]. The likely cause of the others is the slow change of the orbit of the Earth. This is not proved: the series also has other phases and amplitudes and was run for one angle and one epoch. Slow exponential growth is not excluded either: H2c depends on its limit [T6].

**Without the Moon at the present spin, low obliquity.** In two of seven runs the largest line switches between the precession of the axis and a line of the orbit [T9], [F4]. The method then compares two different lines. This happens only for starts that come within 1.5 deg of zero obliquity, a bound chosen after the run [T13]. Coming close is not enough: in run `psi180` 177 such starts show nothing of the kind [T13]. In five of the seven runs it does not happen at all, so H4 fails as a general statement.

## What it means for study moon-obliquity

Its main zones were found with the frequency method alone. In run `base` FLI gives 55.2 to 89.2 deg with the Moon, 0.0 to 83.1 at 1.22 and 12.5 to 85.7 at 1.6 [T2]. The frequency method with the limit of this study gives the same edges within 0.7 deg [T2]. Without the Moon at the present spin the lower edge differs, 30.0 against 37.8 deg [T2]. The decisions of that study were not tested again.

## Limits

- The starts of a grid are neighbours on one curve and share one orbit of the Earth. Counts have no error bars, and shares are not probabilities.
- The orbit solution is reliable for about 50 Myr (Laskar2011). The long runs use a possible orbit beyond that. "Confirmed" means confirmed by that orbit.
- The reference for H3 uses both methods at 180 Myr and leaves out the starts where they disagree. The accuracies are therefore too good for both.
- H2b and H2c depend on the limits: three of seven changes of one limit turn both, and one other turns H2a [T6]. With the widening as the only vote H2b would pass in two of the seven runs [T14]. The direction, a higher share for the tangent-only starts, holds in all seven.
- The first times lie on a grid with a factor of two, and 2.25 Myr is its shortest time. They measure the length of the orbit; the computing time was measured afterwards, on one computer and one case [T15].
- The control runs of the plan end at 36 Myr. A run with half the step up to 180 Myr was added afterwards: single starts change their label, but the verdicts of H2 stay the same (104 of 126, 71 of 194, 154 of 194) [T14], [findings].
- MEGNO was tested as the alternative to FLI in H3. SALI and lambda_1, named in idea 26, follow from the same growth and were not tested separately.
- The literature topic `obliquity-indicators` found no earlier comparison of this kind. The nearest is GurinaSalin2019, with the largest Lyapunov exponent and MEGNO for the Earth without the Moon and no frequency method. The search was not complete: of the papers that cite Laskar2004b 200 of 1155 were looked at, most of the selected papers were read as abstracts only, and one could not be opened.
- The owner accepted these results on 2026-12-29 (D173). The checkpoints were waived (D159), and the owner did not read the preregistration before the freeze.
