# Search plan: planetary-obliquity

Approved by the owner at the literature-review/01 checkpoint, 2026-12-26 (M7, decisions D146 and D147).

## Question

Which verified sources give the equations, the constants, the orbital solution and the target numbers for reproducing the 1993 result that the Moon stabilises the Earth's obliquity, and has later work confirmed, corrected or limited that result?

## Already in the bibliography (not searched again)

Laskar1990 (origin of the solution La90, frequency analysis of the Solar System), LaskarFroeschleCelletti1992 and Laskar1993 (frequency map analysis), Laskar1989 (chaotic inner planets). They seed the citation chase in PO-SQ1 and PO-SQ3.

## Owner's items (each ends with a verified record or a stated failure)

Supplied as PDF files; titles and pages as printed there, still to be verified:

| Item | As printed |
|------|------------|
| O1 | Laskar, Joutel, Robutel, "Stabilization of the Earth's obliquity by the Moon", Nature 361, 615-617 (1993) |
| O2 | Laskar, Robutel, "The chaotic obliquity of the planets", Nature 361, 608-612 (1993) |
| O3 | Neron de Surgy, Laskar, "On the long term evolution of the spin of the Earth", Astron. Astrophys. 318, 975-989 (1997) |
| O4 | Laskar, "The Moon and the Origin of Life on Earth" (April 1993), French original and English translation: a popular article, read for context, not a candidate |

## Sub-questions, rules and queries

| SQ | Sub-question | Ties to | Include if | Queries |
|----|--------------|---------|------------|---------|
| PO-SQ1 | Averaged precession equations with planetary perturbations, in canonical and in vector form: Hamiltonian, signs, small terms, constants, dependence on the spin rate; the motion of the ecliptic pole at J2000; any erratum of O1 | F8, S8 | derives or states the averaged precession equations of the Earth or a planet under a moving ecliptic, or gives the rate and node of the ecliptic pole at J2000 | O1, O2, O3 by title; `Theory of the rotation of the rigid Earth Kinoshita`; `secular precession equations obliquity Hamiltonian planetary perturbations`; `precession of the ecliptic J2000 expressions`; the references of O1 and O3 for the equations |
| PO-SQ2 | Orbital solutions of the Earth: La90 and La93, La2004, La2010; variables, reference plane and its rotation to J2000, sampling, validity interval, conditions of use and citation of the data files; a solution with p and q for the future | F8, B2 | presents, or measures the validity of, a long-term orbital solution of the Earth that is available as data | `Orbital, precessional and insolation quantities for the Earth from -20 Myr to +10 Myr`; `A long-term numerical solution for the insolation quantities of the Earth`; `La2010: a new orbital solution for the long-term motion of the Earth`; `long-term orbital solution Earth inclination future data` |
| PO-SQ3 | Chaotic zones of the obliquity: later confirmations, corrections or limits of the 1993 result, with and without the Moon | F8, I12 | computes long-term obliquity variations of the Earth, or of an Earth-like planet with or without a moon, and reports ranges, chaotic zones, passage between zones or time scales | `obliquity variations of a moonless Earth`; `chaotic obliquity Earth without Moon`; `long-term obliquity evolution terrestrial planets secular resonance`; forward citations of O1 and O2 |
| PO-SQ4 | Frequency diffusion on spin precession: windows, thresholds, treatment of a forcing that is itself chaotic | F8, I12 | applies frequency analysis or frequency diffusion to a spin-axis or obliquity model | `frequency map analysis obliquity diffusion`; `frequency analysis spin axis precession secular` |

## Out of scope

Climate and insolation effects; tidal evolution of the Earth-Moon system and core-mantle friction, except where O3 states equations or numbers used here; origin of the Moon; obliquity of exoplanets without a result that transfers to the Earth; spin-orbit resonance; other chaos indicators on spin precession, which belong to the later study (idea 26).

## Sources

As in `chaos-indicators-search-plan.md`: Crossref, arXiv (astro-ph.EP, nlin.CD, math.DS), OpenAlex for abstracts and forward citations; ADS skipped without `ADS_API_TOKEN`; Unpaywall for open-access copies by DOI, skipped if it asks for a contact address. INSPIRE not used. No name or address of the owner is sent to any source.

## Common inclusion and exclusion

- Include only if all hold: (a) peer-reviewed article, book, chapter, or arXiv preprint; (b) a DOI, arXiv ID or ADS bibcode found in this run; (c) the sub-question rule answers yes on title plus abstract.
- Exclude: key or DOI already in `references.bib`; theses, slides, blogs, popular articles.
- Every row names the sub-question that found it; every exclusion names the failed rule.

## Stop rule

Per query and source: screen the top 30 hits by relevance. A sub-question is saturated when two consecutive queries add no new included candidate. Hard stop at 25 included candidates; above that the owner narrows the scope.

## Handed to stage 05

Target numbers of O1 to O3 go to `benchmarks.md` with page or figure, only as read in the verified source. Where the letter gives two values for one edge (about 80 deg in the text of p. 615, about 85 deg in the caption of Fig. 3), both are recorded.

The rate and node of the ecliptic pole at J2000 go there too: they are needed for the test of the precession rate at t = 0, and the check in D147 used values that have no source yet.

## Files

- The owner copies the supplied PDF files to `data/literature/planetary-obliquity/` (risk K25; the agent never writes into `data/`).
- Stage 03 records for the orbital data files: URL, date of access, size, conditions of use. The SHA-256 is recorded at the download, which needs the owner's approval.
