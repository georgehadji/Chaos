# Search plan: regime-indicators

Approved by the owner at the literature-review/01 checkpoint, 2026-11-24 ("Approve, run search").

## Question

Which indicators published since 2016 give a graded answer (regular, weakly chaotic, sticky, stable-chaotic, diffusive) instead of a binary regular/chaotic one, and how were they tested at finite time?

## Already in the bibliography (not searched again)

LukesGerakopoulosVoglisEfthymiopoulos2008 (APLE, weak chaos), daSilva2015, Sideris2006, Zotos2011, Zotos2012, GiordanoCincotta2018 (Shannon-entropy diffusion), Sales2026b (recurrence time entropy), HaoXuZu2026, CaiKadoKawamura2026, Shevchenko2020, Laskar1993, and the recurrence, Lagrangian-descriptor and weighted-Birkhoff entries of `_config/bibliography/indicators.md`. No entry covers stable chaos.

## Sub-questions, rules and queries

| SQ | Sub-question | Ties to | Include if | Queries |
|----|--------------|---------|------------|---------|
| RG-SQ1 | Indicators with three or more output classes, or a continuous chaos-strength scale | C3, C2 | defines or tests an indicator that separates weak from strong chaos, or sticky from non-sticky chaotic orbits | `weak chaos indicator Hamiltonian`; `sticky orbits classification indicator` |
| RG-SQ2 | Stable chaos: short Lyapunov time with long macroscopic stability | C3, R2 | gives a criterion or indicator separating stable chaos from diffusive chaos in a Hamiltonian system | `stable chaos Lyapunov time asteroid`; `stable chaos indicator symplectic map`; `Lyapunov time event time relation` |
| RG-SQ3 | Per-orbit or grid diffusion estimators | R2, the catalog row citing GiordanoCincotta2018 | estimates a diffusion rate or action drift from finite orbits and compares it with a chaos indicator or with direct transport | `chaotic diffusion indicator Shannon entropy`; `diffusion coefficient estimate chaos indicator Arnold web` |
| RG-SQ4 | Head-to-head finite-time comparisons of the above | C2 | compares at least two such indicators on a symplectic map or Hamiltonian flow at stated orbit lengths | found through the queries of RG-SQ1 to RG-SQ3 |

## Out of scope

Dissipative-only systems; quantum chaos; measured time series without a model; binary machine-learning classifiers (covered by I-SQ6 of `chaos-indicators`); "stable chaos" in the coupled-map-lattice sense (irregular dynamics with a negative Lyapunov exponent); designing a new index (that is a `research-ideas.md` entry, not this run).

## Sources

As in `recurrence-indicators-search-plan.md`: Crossref, arXiv (nlin.CD, math.DS, astro-ph.EP), OpenAlex for abstracts; ADS skipped without `ADS_API_TOKEN`; INSPIRE not used.

## Common inclusion and exclusion

- Include only if all hold: (a) peer-reviewed article, book, chapter, or arXiv preprint; (b) a DOI, arXiv ID or ADS bibcode found in this run; (c) the sub-question rule answers yes on title plus abstract; (d) published 2016 or later, except for RG-SQ2, where the defining stable-chaos sources of any year are included.
- Exclude: not about Hamiltonian, symplectic or area-preserving dynamics; key or DOI already in `references.bib`; theses, slides, blogs.
- Every row names the sub-question that found it; every exclusion names the failed rule.

## Stop rule

Per query and source: screen the top 50 hits by relevance. A sub-question is saturated when two consecutive queries add no new included candidate. Hard stop at 40 included candidates; above that the owner narrows the scope.
