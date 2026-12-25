# Notes: planetary-obliquity

Stage 04 (synthesize), 2026-12-26, for module `spin-precession` and study `moon-obliquity` (D146, D147). Keys are those of `../../03-verify/output/planetary-obliquity-verified.bib`. "The letter" is LaskarJoutelRobutel1993; "the companion" is LaskarRobutel1993. Angles are in degrees, rates in arcsec/yr unless stated. nu_p is the present spin rate.

How each source was read:

| Reading | Keys |
|---|---|
| Full text | LaskarJoutelRobutel1993, LaskarRobutel1993, NerondeSurgyLaskar1997 (dissipative part, pp. 979-982, only skimmed), LiBatygin2014a, LiBatygin2014b, Zeebe2022, SaillenfestLaskarBoue2019 (appendices beyond B.1 skipped) |
| Extracted text of the full paper, figures not read | Laskar2004a, Laskar2011 |
| In part (Sects. 1, 2.2, 6) | Vaillant2019 |
| Abstract and publisher's preview | BoueLaskar2006 |
| Abstract only | LissauerBarnesChambers2012 |

The other 13 verified sources are not annotated; no value below rests on them.

## Per-paper annotations

- **LaskarJoutelRobutel1993 (the letter).** Averaged precession model with small lunar terms, Eqs. (1) to (3), and a reduced Hamiltonian, Eq. (4), driven by the orbit La90 (Box 1, p. 615). The method is frequency analysis of the precession over 18 Myr for each initial obliquity (Box 2, Figs. 2 to 4, p. 616). With the Moon the present Earth is regular; without it a chaotic zone starts near 0. Eq. (2) as printed has the wrong sign on one term (see Conflicts).
- **LaskarRobutel1993 (the companion).** Gives the vector form, Eq. (2) of Box 1, p. 609, and the reduced Hamiltonian, Eq. (4), p. 609. Numerics: step about 200 years, span in general 18 Myr, initial obliquity by 0.1 deg (p. 608); integrator, psi0 and the spacing in alpha are not stated. Fig. 5 (p. 611) maps the chaos over obliquity and alpha from 36 Myr runs, by a shift proportional to the diffusion of the precession frequency; no formula and no threshold is given.
- **NerondeSurgyLaskar1997.** Same conservative model plus tides. The equations of motion on p. 978 have the sign that follows from the Hamiltonian, and Eq. (1), p. 978, gives alpha as a solar plus a lunar term; alpha is proportional to the spin rate. It uses chi = (1 - cos(eps)) exp(i psi) as variable, which is regular at eps = 0. No correction of the 1993 papers is announced.
- **BoueLaskar2006.** The averaged problem of planet, star and satellite in vector form, system (51): the spin axis turns about the orbit normal of the planet and about that of the satellite. Without the satellite term it is the equation of D147 with the same sign. The preview does not show the constants, Eq. (45).
- **Laskar2004a (La2004).** Same equations, Eqs. (6) to (8), Sect. 3. Table 5 with Eq. (26) gives zeta = sin(i/2) exp(i Omega) as 24 terms, and Table 4 with Eq. (25) gives z = e exp(i varpi) as 26 terms, both for the ecliptic and equinox J2000, fitted over -15 to +5 Myr (Sect. 8.1). This is the only source found that supplies p, q and e for the future.
- **Laskar2011 (La2010).** Orbit only; four variants a to d (Table 2), a is the nominal one. Valid over about 50 Myr, not usable beyond 60 Myr (Sects. 6, 10). The paper does not state the rotation from its reference plane to J2000, nor the columns of the files.
- **Zeebe2022.** Spin vector integration on an own orbital solution, Eq. (1) equal to the form of D147. Table 1 lists a full set of physical constants, and Sect. 2.1.3 gives the rotation to the invariable plane. The spin integrator, its step and the sampling of the orbit are not stated in the text.
- **SaillenfestLaskarBoue2019.** Analytic resonance widths for a spin axis under a quasiperiodic orbit, orders 1 to 3, and chaos by overlap. Eqs. (24) and (26) give the edges of a resonance island. First order alone underestimates the chaotic extent (Sect. 2.4).
- **LiBatygin2014a.** Explains the zone without the Moon with four modes: two strongly chaotic parts, 0 to 45 and 65 to 85, joined by a weak bridge at 45 to 65 (Sect. 2). Forcing is strictly periodic, so the chaos of the orbit is left out.
- **LiBatygin2014b.** With the Moon, 600 Myr: the obliquity stays nearly constant below 80 and varies strongly from 80 to 90 (Sect. 3, Fig. 3).
- **LissauerBarnesChambers2012.** Direct integrations of Earths without a Moon, up to 4 Gyr: the range is typically 20 to 25 wide over hundreds of Myr, and no run exceeds 65 % of the range suggested by frequency maps (abstract).
- **Vaillant2019.** Same secular equation, Eq. (21), for Ceres and Vesta. Diffusion measure sigma = |(f1 - f2)/f1|, with f1 on [-20, 0] and f2 on [-40, -20] Myr (Sect. 6). Where a resonance dominates the spectrum, the precession frequency is taken as the largest term that differs from the nodal frequencies by more than 0.005 (Sect. 6.3). Fig. 22 colours log10(sigma) from -6 to -1; no value separates regular from chaotic. The secular and the full solution agree on the zones of high sigma, though for Vesta the secular sigma is higher (Sect. 6.1, Fig. 19).

## Benchmark values

| Quantity | Value | System / parameters | Source key(s) | How confirmed |
|---|---|---|---|---|
| Obliquity range with the Moon | 23.3 +/- 1.3 deg | present Earth | LaskarJoutelRobutel1993 | Read, p. 615; repeated in LaskarRobutel1993, p. 612 |
| Mean precession rate with the Moon | 50.4712 arcsec/yr | present Earth, 18 Myr | LaskarJoutelRobutel1993 | Read, p. 617 |
| Mean precession rate with the Moon, second source | 50.467718 arcsec/yr (fit over the past); 50.475838 arcsec/yr (second fit) | La2004 | Laskar2004a | Read, Eqs. (35) and (40), extracted text |
| Chaotic zone of the obliquity with the Moon | about 60 to 90 deg | eps0 grid, 18 Myr | LaskarJoutelRobutel1993 | Read, Fig. 2, p. 616 |
| Obliquity of the s6 resonance with the Moon | about 60 deg | s6 = -26.3302 arcsec/yr | LaskarJoutelRobutel1993 | Read, p. 617 |
| Precession rate without the Moon | about 15.6 arcsec/yr | nu = nu_p (nu_p: present spin rate) | LaskarJoutelRobutel1993 | Read, p. 615 |
| Obliquity range without the Moon | 15 to 32 deg in 1 Myr | nu = nu_p (nu_p: present spin rate), start from the present state | LaskarJoutelRobutel1993 | Read, p. 615 |
| Chaotic zone of the obliquity without the Moon | near 0 to about 80 deg (text) or 85 deg (abstract, Fig. 3) | nu = 1.22 nu_p (nu_p: present spin rate), 18 Myr | LaskarJoutelRobutel1993 | Read, p. 615 and Fig. 3, p. 616 |
| Chaotic zone of the obliquity without the Moon | near 0 to about 85 deg | nu = 1.6 nu_p (nu_p: present spin rate), 18 Myr | LaskarJoutelRobutel1993 | Read, Fig. 4, p. 616 |
| Entry into the chaotic zone at small obliquity | eps0 = 4 deg; variation about 10 deg from eps0 = 0, more than 30 deg after entry | nu = 1.6 nu_p (nu_p: present spin rate), s6 island | LaskarJoutelRobutel1993 | Read, p. 615 |
| Long-term upper reach without the Moon | more than 85 deg | many primordial spin rates | LaskarJoutelRobutel1993 | Read, p. 617; a statement, no integration time given |
| Precession constant alpha of the Earth | 54.93 arcsec/yr | present Earth | NerondeSurgyLaskar1997 | Read, p. 976 |
| Obliquity of the Earth at J2000 | 23 deg 26' 21.448" | present Earth | NerondeSurgyLaskar1997, Laskar2004a | Read, p. 985; Table 1 |
| Strong and weak parts of the zone without the Moon | strong 0 to 45 deg and 65 to 85 deg, weak 45 to 65 deg | alpha = 1e-4 per year, four modes | LiBatygin2014a | Read, Sect. 2 |
| Crossing times of the chaotic zones without the Moon | 7.5 Myr (0 to 45 deg), 10 Myr (65 to 85 deg), about 2 Gyr (bridge, 45 to 65 deg) | alpha = 1e-4 per year, four modes | LiBatygin2014a | Read, Sect. 3 and Appendix; order of magnitude |
| Largest Lyapunov exponent in the strong parts, obliquity without the Moon | about 1e-6 per year | alpha = 1e-4 per year, four modes | LiBatygin2014a | Read, Sect. 3 |
| Zone of strong variation with the Moon | 80 to 90 deg | 600 Myr | LiBatygin2014b | Read, Sect. 3, Fig. 3 |
| Secular nodal frequency s6, Solar System | -26.347841 arcsec/yr (La2010a), -26.347855 arcsec/yr (La2004) | orbit | Laskar2011 | Read, Table 6, extracted text |
| Secular nodal frequencies s3, s4, Solar System | -18.848, -17.751 arcsec/yr | La2010a | Laskar2011 | Read, Table 6, extracted text |

Every row is a reproduction target or an input, never a test oracle of exact type.

## Our own checks of 2026-12-26 (not literature values)

- **The range of 15 to 32 is recovered.** Vector form of D147 without the small terms, solar alpha 17.42, orbit from La2004 Tables 4 and 5, start from the present state, +1 Myr: 15.30 to 32.43; steps of 1000 and 500 years agree to 1e-4. Over the past 1 Myr the same run gives 15.2 to 35.3, so the direction of time matters. The series has an error at t = 0 (inclination 0.27 instead of 0).
- With the Moon the same script gives 21.99 to 24.00 for +1 Myr, inside the range of the letter.
- The constants of Zeebe2022, Table 1, give a solar part of 17.38 and a total of 54.93, in agreement with the constants of the letter (17.42 and 54.94).
- The term 2 C(t) stays below 0.022 in absolute value over the past and future 1 Myr.
- The derivative of Table 5 at t = 0 gives an ecliptic pole rate of 0.454 and a node of 169.8. It carries the error of the series, so it does not replace a source for the pole rate.

## Open questions and conflicts

1. **Printed sign in the letter.** Eq. (2) disagrees with its own Hamiltonian; NerondeSurgyLaskar1997 (p. 978) and Laskar2004a (Eq. 6) print the other sign. The vector form is not affected. No published erratum was found.
2. **Reduced Hamiltonian.** Eq. (4) of the companion defines C(t) and does not use it. The test against Eq. (4) must drop the same term on both sides.
3. **Upper edge at 1.22 nu_p.** The letter gives 80 and 85. The preregistration needs a tolerance that covers both, or a choice.
4. **Long-term passage above 85.** The letter allows it; LiBatygin2014a (bridge about 2 Gyr) and LissauerBarnesChambers2012 (narrow ranges over Gyr) speak against a fast passage. With 250 Myr runs, few or no crossings from low obliquity are expected. A null result then cannot refute the letter, which states no time. The hypothesis needs a wording with a time, for example a share of crossings within 250 Myr.
5. **Alpha without the Moon.** 17.42 (constants of the letter), about 20 (NerondeSurgyLaskar1997, p. 988; SaillenfestLaskarBoue2019, Sect. 3.3), 1e-4 per year or 20.6 (LiBatygin2014a). The zone edges move with alpha, so the 45 and 65 of LiBatygin2014a do not carry over unchanged. D147 uses a border at 60, which lies inside the bridge.
6. **Diffusion threshold.** No source gives one. Vaillant2019 gives the normalised measure and the rule for picking the frequency near a nodal resonance, which matters for the s6 island at 1.6 nu_p.
7. **Eq. (10) of Zeebe2022** divides by (1 - e^2)^(3/2) although alpha, Eq. (3), already contains that factor in its solar part. Do not copy it as printed.
8. **Frame of La2010.** The rotation to J2000 must come from the documentation of the files. Zeebe2022, Sect. 2.1.3, gives an invariable plane (inclination 1.5787, node 107.5823), but nothing read says that La2010 uses the same angles. Test: the rotated inclination at t = 0 must vanish.
9. **Merged lunar term.** The model of the letter averages the lunar torque about the orbit normal of the Earth, while BoueLaskar2006 keeps the lunar orbit normal as a vector of its own. This is an assumption of the reproduction, to be stated.
10. **Ecliptic pole rate at J2000** has no annotated source yet. Candidates in the verified list: Simon1994, CapitaineWallaceChapront2003.
11. **Value of s6.** The letter has -26.3302, La2004 and La2010 about -26.348. The difference moves the resonance with the Moon by about 0.02 (our estimate), below the grid step of 0.1.

## Not used

Boue and Laskar 2009 (doi:10.1016/j.icarus.2009.02.001), supplied by the owner on 2026-12-26, passed the identifier check but would be source 26, above the hard stop of 25 in the search plan. It is not in the verified list and no value rests on it. It points to an erratum of BoueLaskar2006 about one proof, with unchanged results.

Farhat et al. 2022, "The resonant tidal evolution of the Earth-Moon distance" (doi:10.1051/0004-6361/202243445), supplied by the owner on the same day, passed the identifier check and would also exceed the stop. It is about tides, not about chaos of the obliquity. Its Fig. 5 (p. 5, read off) gives a day of about 17 h at 2.5 Ga and about 15 h at 3.2 Ga, that is about 1.4 and 1.6 times the present spin rate, for an Earth with the Moon. The letter attaches 1.22 to 2.5 Gyr ago and 1.6 to 4.5 Gyr ago. The reproduction depends on the spin ratio only, so the study labels its cases by the ratio and repeats no epoch as current knowledge. The paper is a candidate source for the later study over obliquity and precession constant.
