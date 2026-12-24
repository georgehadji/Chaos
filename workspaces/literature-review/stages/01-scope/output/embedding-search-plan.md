# Search plan: embedding

Approved by the owner at the literature-review/01 checkpoint, 2026-12-24 ("Εγκρίνω, αναζήτηση").

## Question

Which sources give the equations, the parameter choices and the known limits of delay embedding, so that module `embedding` (milestone M6, support for catalog rows L15 to L18) can be specified with a verified key and an equation number for each statement?

## Why this run

`_config/catalogs/lyapunov.md` names delay embedding (Takens, false nearest neighbours) as the supporting module of L15 to L18, without a source key. No entry of `_config/bibliography/` is about delay embedding itself. The "Sourced" audit of module-build/01 cannot pass without one.

## Already in the bibliography (not searched again)

Wolf1985, EckmannRuelle1985, Eckmann1986, Rosenstein1993, Kantz1994 (the methods of L15 to L18) and Lega2000 (time-series exponents of 2D symplectic and dissipative maps). No full text of them was found in `data/literature/`; see "Full texts".

## Sub-questions, rules and queries

| SQ | Sub-question | Ties to | Include if (yes/no on title + abstract) | Queries |
|----|--------------|---------|------------------------------------------|---------|
| EM-SQ1 | When does a delay map of a scalar observable embed the orbit's set, and in what dimension? | L15 to L18 | states or proves an embedding condition for delay coordinates | `delay coordinates embedding theorem`; `detecting strange attractors in turbulence`; `embedology` |
| EM-SQ2 | How is the embedding dimension chosen from data? | L15 to L18, L16 (spurious exponents) | defines or tests a criterion for the embedding dimension, false nearest neighbours included | `false nearest neighbors embedding dimension`; `minimum embedding dimension scalar time series` |
| EM-SQ3 | How is the delay chosen, and is delay 1 right for a map? | L15 to L18 | defines or tests a criterion for the delay (autocorrelation, mutual information or other) | `mutual information delay strange attractor`; `optimal delay time embedding reconstruction` |
| EM-SQ4 | How are neighbours that are close only in time excluded? | L17 (Theiler window), L15, L18 | defines or tests a temporal exclusion window for neighbour searches in a time series | `spurious dimension autocorrelated time series`; `Theiler window nearest neighbours` |
| EM-SQ5 | What changes for area-preserving maps and Hamiltonian flows (no attractor, invariant curves, sticky layers, angle observables)? | C2, L15 to L18, the Lega2000 caveat | applies delay embedding, or an exponent estimate based on it, to a conservative system | `delay embedding Hamiltonian system time series`; `Lyapunov exponent time series conservative map`; `phase space reconstruction area-preserving map` |
| EM-SQ6 | How does observational noise act on the reconstruction? | C2, L15 to L18 (paper P4, noisy settings) | states or measures the effect of additive noise on the reconstruction, on neighbours or on the exponent | `noise state space reconstruction delay coordinates`; `observational noise Lyapunov exponent time series` |

## Out of scope

Machine-learning reconstruction and forecasting; recurrence plots (run `recurrence-indicators`); multivariate and irregular sampling; surrogate-data tests; applications to measured data without a method; new estimators beyond L15 to L18.

## Sources

Crossref, arXiv (nlin.CD, math.DS, physics.data-an), OpenAlex for abstracts. ADS is skipped without `ADS_API_TOKEN`. Unpaywall is not used: it asks for an e-mail address. No request carries a name or an e-mail address.

## Common inclusion and exclusion

- Include only if all hold: (a) peer-reviewed article, book, chapter, or arXiv preprint; (b) a DOI, arXiv ID or ADS bibcode found in this run; (c) the rule of the sub-question answers yes on title plus abstract, or on the title alone when no abstract is available (marked).
- Any year. For each of EM-SQ1 to EM-SQ4 include the defining source, comparisons of criteria, and at most three reviews or books.
- Exclude: key or DOI already in `references.bib`; theses, slides, blogs.
- Every row names the sub-question that found it; every exclusion names the failed rule.

## Stop rule

Per query and source: screen the top 50 hits by relevance. A sub-question is saturated when two consecutive queries add no new included candidate; each sub-question gets at most two extra queries. Hard stop at 30 included candidates; above that the owner narrows the scope.

## Full texts

The spec needs equation numbers, so abstracts are not enough. After stage 03 the run lists which included papers have a free copy on arXiv and which do not. The owner places the others, and the method papers named above that the M6 specs need (Wolf1985, Eckmann1986, Rosenstein1993, Kantz1994, Lega2000), in `data/literature/embedding/`. The agent does not write into `data/`.
