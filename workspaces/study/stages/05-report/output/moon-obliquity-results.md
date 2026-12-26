# Results: study moon-obliquity

A reproduction of LaskarJoutelRobutel1993 ("the letter") on a newer orbit. Pointers: `[T1]` to `[T8]` are sections of `workspaces/study/stages/04-analyze/output/moon-obliquity-tables.md`; `[F1]` to `[F5]` are the files `moon-obliquity-fig-F1.pdf` to `F5.pdf` beside it; `[manifest]` is `workspaces/study/stages/03-run/output/moon-obliquity-manifest.json`; `[findings]` is `moon-obliquity-findings.md`; `[prereg]` is the preregistration, whose SHA-256 is in [manifest].

## Answer

The main result of the letter is reproduced. With the Moon the present Earth lies far outside a chaotic zone that covers 56 to 89 deg. Without the Moon, at 1.22 times the present spin, that zone covers 0 to 83 deg [T1]. Of nine preregistered decisions seven pass and two fail [T1]. Not reproduced: the entry into the zone at small obliquity for the spin 1.6, and the passage above 85 deg within 250 Myr at both spin rates.

## What was done

- Model of the letter with its constants. Two printed errors are corrected against its own Hamiltonian: a sign, and a missing square root in the c2 term (module `spin-precession`). Precession averaged over the day, the year and the month; lunar torque about the orbit normal; no tides.
- Orbit La2010a (Laskar2011) instead of the orbit of the letter, which is published without the elements needed here. One number, the range over the next 1 Myr without the Moon, uses the series La2004 (Laskar2004a), forward in time.
- 40 824 orbits over 36 Myr and 1440 orbits over 249.9 Myr, backward from J2000, no failed record [manifest].
- Rules frozen before the run. Their threshold was calibrated on an interval that the decisions H1 to H6 do not use [prereg].

## Comparison with the letter

| Statement of the letter | Letter | Here | Verdict | Pointer |
|---|---|---|---|---|
| Chaotic zone with the Moon | about 60 to 90 deg | 56.3 to 89.1 | PASS, 5 of 6 runs | [T1], [F1] |
| Present Earth: obliquity | 23.3 +/- 1.3 deg | 21.95 to 24.48 | PASS | [T1] |
| Present Earth: mean precession | 50.4712 arcsec/yr | 50.4840 at eps0 = 23.4 deg | PASS | [T1] |
| No Moon, spin 1.22: zone | 0 to about 80 or 85 deg | 0.0 to 82.6 | PASS, 6 of 6 | [T1], [F2] |
| No Moon, 1.22: above 50 deg in a few Myr | possible | 294 of 404 starts within 5 Myr | PASS | [T1] |
| No Moon, spin 1.6: upper edge | about 85 deg | 85.7 | PASS, 6 of 6 | [T1], [F3] |
| No Moon, spin 1.6: lower edge | "nearly 0" (Fig. 4) | 12.3; 17.7 to 31.3 for the other initial angles | not reproduced; no frozen rule | [T2], [F3] |
| No Moon, 1.6: variation from 0 deg | about 10 deg | 8.4 | PASS | [T1] |
| No Moon, 1.6: variation above 30 deg | from 4 deg on | from 28.0 deg on | FAIL | [T1] |
| No Moon, present spin | 15.6 arcsec/yr; 15 to 32 deg in 1 Myr | 15.63; 15.40 to 32.42 | PASS | [T1] |
| Above 85 deg in the long term (tested: 250 Myr) | possible | 1.22: none of 360; 1.6: 9 of 360 | FAIL | [T1], [T5], [F5] |

The six runs hold only four initial precession angles; the other two repeat run `base`, one with half the step and one with a thinned orbit table.

## What was not reproduced

**Entry at small obliquity, 1.6.** The rule asked for a variation above 30 deg first reached between 2 and 6 deg; here it is reached at 28.0 deg. Exploratory: a jump above 25 deg starts between 7.5 and 12.3 deg, depending on the initial precession angle. After it the variation has a median of 19 to 28 deg up to 25 deg, and in three of four runs it never passes 29.8 [T7]. The lower edge of the zone is also higher than the letter prints [T2]. The present data do not tell whether the orbit solution or something else causes this.

**Above 85 deg.** The letter names no time, so this result rejects only the form "within 250 Myr, at both spin rates". At 1.6 the passage occurs, always from 23 deg or more [findings]. At 1.22 no start passes 64.6 deg [T5]. LiBatygin2014a finds two strongly chaotic parts joined by a bridge that takes about 2 Gyr to cross, and LissauerBarnesChambers2012 (abstract only) report narrower ranges over Gyr than frequency maps suggest. The result at 1.22 is not in conflict with either, but it does not test them: the former uses a periodic forcing and another precession constant, and 250 Myr is far shorter than both time scales. It says nothing about the age of the Earth, which is the time scale of the letter.

## Limits

- The orbit solution is reliable for about 50 Myr (Laskar2011). Run `long` beyond that uses a possible orbit, not the past of the Earth. All 360 starts of a case share this one orbit, so shares of starts are not probabilities.
- The decisions H2 and H5 were known before the freeze, and the calibration showed the zones on another interval, with a lower edge of 53.6 deg with the Moon [prereg]. The edge moves with the interval and with the initial angle [T2]; "about 60" is reproduced only within the tolerance of 5 deg.
- "Chaotic" means a change of frequency between two windows of 18 Myr above a threshold. The orbit of the Earth is itself chaotic, so a small change is no proof of regular motion.
- Bounds of two module criteria were widened after the first run (D150, D151). Neither enters the decisions.
- No person has reviewed the preregistration or these results yet: the owner waived the checkpoints (D149).
