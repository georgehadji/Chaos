# Candidates: moonless-ensembles

Accepted by the owner at the checkpoint, 2026-12-29 ("Yes, approve"): the five sources as proposed. Plan: `../../01-scope/output/moonless-ensembles-search-plan.md`.

## Result

No source found gives a probability or a crossing time of 60 or 85 deg for a moonless Earth over an ensemble of orbits. The nearest are in the bibliography: LissauerBarnesChambers2012 (three orbital solutions, no probability) and LiBatygin2014a (diffusion estimate for a periodic forcing).

Only the REBOUND archives of Brown and Rein give full states. The files of ZB23 hold no node.

## Proposed for the bibliography

| identifier | authors | year | title | sub-question | include/exclude | reason |
|---|---|---|---|---|---|---|
| doi:10.3847/2515-5172/abd103 (arxiv:2012.05177) | Brown & Rein | 2020 | A Repository of Vanilla Long-term Integrations of the Solar System | MO-SQ1 | include | text read: 96 runs, 5 Gyr, full states; the forcing of the study, P1 |
| doi:10.5281/zenodo.4299102 | Brown & Rein | 2020 | 96 Long Term Solar System Integrations | MO-SQ1 | include | record read: the data, CC BY 4.0, P1 |
| doi:10.3847/1538-3881/ad32cf (arxiv:2403.09332) | Zeebe & Lantink | 2024 | A Secular Solar System Resonance that Disrupts the Dominant Cycle in Earth's Orbital Eccentricity (g2-g5): Implications for Astrochronology | MO-SQ1 | include | abstract and data description: ensemble over the past 3.5 Gyr, named in the design as not usable, P1 |
| doi:10.1093/mnras/stad719 | Brown & Rein | 2023 | General relativistic precession and the long-term stability of the Solar system | MO-SQ1 | include | abstract: 1280 further runs, 12.5 Gyr, relativity changed with time, P2 |
| doi:10.3847/psj/ab8198 | Kreyche et al. | 2020 | Retrograde-rotating exoplanets experience obliquity excitations | MO-SQ2 | include | abstract: a limit of the statement that retrograde rotation is stable, P2. Title shortened, full title at stage 03 |

## Excluded

| identifier | authors | year | reason |
|---|---|---|---|
| doi:10.1029/2024pa004861 | Zeebe & Lantink | 2024 | second paper of ZB23, abstract not read, the first one is enough |
| doi:10.5281/zenodo.7765188 | Brown & Rein | 2023 | data of stad719, not used |
| doi:10.5281/zenodo.291988 | Rein & Tamayo | 2017 | 144 runs over 10 Gyr; the record states neither relativity nor the set-up |
| doi:10.3847/1538-3881/ac87fd | Vervoort et al. | 2022 | rule MO-SQ2: hypothetical planetary systems |
| doi:10.3847/1538-3881/aaa301 | Deitrick et al. | 2018 | rule MO-SQ2: exoplanet test cases |
| doi:10.1007/s10569-022-10077-5 | Podvigina & Krasilnikov | 2022 | no abstract found; undecided before as well |

## LissauerBarnesChambers2012, full text

Read on the page of an author (barnesos.net). The NASA record 20140011208 holds only the abstract.

- The 65 percent stand in the abstract only: of the full range of the frequency map, 0 to 85 deg, for all integrations "in which planetary orbits behave in a typical manner". It is an extent, not a largest value.
- "Up to 4 Gyr" means from 2 Gyr in the past to 2 Gyr in the future. The first run has this length (Sect. 3); most others are shorter, for example -550 to +936 Myr.
- Three orbital solutions: the nominal one and two with Mars shifted by 1 m. One of them was cut at 800 Myr for atypical orbits.
- Modified integrator mercury, spin after Touma and Wisdom, tilts up to 90 deg and retrograde starts, several rotation periods.
- Conclusion (Sect. 8): a good part of the range is probably accessible, but over times that may exceed the life of a star like the Sun.

## Limits of the search

One reader, screening by word filter and then by title or abstract. OpenAlex refused five queries and all citation lookups (rate limit). Forward citations came from Semantic Scholar for three papers, not for LaskarJoutelRobutel1993. The web pages of other groups were not searched for data.
