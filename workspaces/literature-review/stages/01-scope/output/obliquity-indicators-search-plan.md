# Search plan: obliquity-indicators

Approved by the owner at the literature-review/01 checkpoint, 2026-12-26 (M7, decision D157).

## Question

Has anyone compared an indicator of tangent growth (largest Lyapunov exponent, FLI, MEGNO, SALI, GALI) with frequency diffusion on the obliquity of a planet, and which sources fix how such a comparison is done on a driven system?

## Already in the bibliography (not searched again)

- Obliquity: the entries of topic `planetary-obliquity`. GurinaSalin2019 is the closest prior art: largest Lyapunov exponent and MEGNO without the Moon, four forcing terms, initial angle 0, no frequency method. LiBatygin2014a estimates the Lyapunov exponent analytically. Vaillant2019, Sect. 6, applies frequency diffusion to the spin axes of Ceres and Vesta on two windows of 20 Myr.
- Indicators: definitions and comparisons on maps and autonomous systems (Maffione2011a, Mestre2011 and the topic `chaos-indicators`).

## Owner's items (supplied as PDF files on 2026-12-26)

| Item | As printed | Proposal |
|------|------------|----------|
| O1 | Vaillant et al., A&A 2019 | in the bibliography; reread Sect. 6 for windows and threshold |
| O2 | The resonant tidal evolution of the Earth-Moon distance, A&A 2022 | not for this question: tides, no chaos indicator |
| O3 | Iye and Ito, Re-recognized universality of Kozai oscillation on three-body dynamics, Proc. Jpn. Acad. Ser. B 101 (2025) | out of scope; one reference of its list goes to OI-SQ1: "Evolution of planetary obliquity: The eccentric Kozai-Lidov mechanism coupled with tide" (2023) |
| O4 | Trongdee and Tamayo, Revisiting discrete mappings for the orbital evolution of closely spaced planets, arXiv:2611.41872 | out of scope; possible candidate for M8 (P6) |
| O5 | Ye et al., An adaptive symplectic integrator for gravitational dynamics, A&A 699, A170 (2025) | out of scope; possible candidate for the integrator catalog |
| O6 | Li and Liao, A review on periodic orbits of the general planar three-body problem, Sci. China-Phys. Mech. Astron. 68, 289501 (2025) | out of scope; possible candidate for M8 (P6) |

## Sub-questions, rules and queries

| SQ | Sub-question | Ties to | Include if (yes/no on title + abstract) | Queries |
|----|--------------|---------|------------------------------------------|---------|
| OI-SQ1 | Tangent indicators on obliquity or on the spin axis of a planet, moon or asteroid | C3, F8, idea 26 | computes a Lyapunov exponent or time, FLI, MEGNO, SALI or GALI for a spin-axis or obliquity model | `Lyapunov exponent obliquity`; `MEGNO spin axis`; `fast Lyapunov indicator obliquity`; `GALI rotation asteroid`; `Lyapunov time obliquity Mars`; forward citations of LaskarJoutelRobutel1993, LaskarRobutel1993, ToumaWisdom1993, LiBatygin2014a with an indicator name in the full text |
| OI-SQ2 | Tangent indicators against frequency analysis on the same orbits, any physical system | C3, I1, I5, I8, I12 | applies at least one tangent indicator and one frequency method to the same orbits and compares the labels or the cost | `comparison frequency map analysis Lyapunov indicator`; `frequency analysis MEGNO comparison`; `frequency diffusion SALI`; forward citations of the entries on indicator comparison |
| OI-SQ3 | Indicators under a given forcing that is quasiperiodic or itself chaotic | I1, I8, F8 | defines or tests a chaos indicator for a non-autonomous system with a quasiperiodic, irregular or tabulated forcing | `Lyapunov exponent quasiperiodically forced Hamiltonian`; `chaos indicator time-dependent potential`; `finite-time Lyapunov exponent aperiodic forcing Hamiltonian` |

## Out of scope

Spin-orbit resonance about a fixed axis, except where OI-SQ2 holds; tides; climate models; N-body integrators; periodic orbits of the three-body problem.

## Sources

As in the topic `planetary-obliquity`: Crossref, arXiv, OpenAlex (abstracts, full-text filter, forward citations). ADS is skipped without a token. No name or address of the owner is sent to any source.

## Common inclusion and exclusion

- Include only if all hold: a peer-reviewed article, book, chapter or arXiv preprint; a DOI, arXiv ID or ADS bibcode found in this run; the rule of the sub-question answers yes on title and abstract.
- Exclude: a key or DOI already in `references.bib`; slides, blogs, popular articles. A thesis is excluded unless it makes the comparison of the question.
- Every row names the sub-question that found it; every exclusion names the failed rule.

## Stop rule

Screen the top 30 hits per query and source. A sub-question is saturated when two consecutive queries add no new included candidate. Hard stop at 15 included candidates. A paper that makes the comparison of the question on obliquity stops the run at once, and the owner decides (D157).

## Amendment 1 (2026-12-26, owner during stage 02: "check who cited the papers so that we can find more useful sources")

- Forward citations are collected for the six supplied papers, for the main entries on obliquity (LaskarJoutelRobutel1993, LaskarRobutel1993, ToumaWisdom1993, LiBatygin2014a, LiBatygin2014b, LissauerBarnesChambers2012, SaillenfestLaskarBoue2019, GurinaSalin2019, Laskar2004b) and for three comparisons of indicators (Mestre2011, Maffione2011a, Racoveanu2014).
- New sub-question OI-SQ4: later work on chaotic obliquity among the citing papers. Ties to F8. Include if: it maps regular and chaotic obliquity of a planet over the initial angle or a parameter, or gives a numerical limit of such an integration. The hard stop of 15 includes these.
