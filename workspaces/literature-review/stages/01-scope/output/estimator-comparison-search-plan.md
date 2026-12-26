# Search plan: estimator-comparison

Approved by the owner at the literature-review/01 checkpoint, 2026-12-26 (M6, for study `time-series-estimators`, paper P4).

## Question

Has anyone compared estimators of the largest Lyapunov exponent from a scalar series (Wolf, Rosenstein, Kantz, Eckmann-Ruelle) with the exponent of the tangent map on a conservative system, with short or noisy series, and does any source state how many samples or how little noise such an estimate needs?

## Already in the bibliography (not searched again, to be read)

| Key | Why it is needed | State |
|-----|------------------|-------|
| Lega2000 | exponents from map series on two-dimensional symplectic maps, the nearest prior art | abstract only |
| Yao2012 | effect of noise on neighbour distances and on the largest exponent | abstract only |
| SauerYorke1999 | noise in fitted Jacobians, for L16 | abstract only |
| Kantz1994 | origin of L18 | not read |

HeggerKantzSchreiber1999, BradleyKantz2015, Rosenstein1993, Wolf1985, EckmannRuelle1985 and Eckmann1986 have full texts in `data/literature/embedding/`. The topic `embedding` found no other source on conservative systems (its EM-SQ5) and left surrogate tests out of scope.

## Sub-questions, rules and queries

| SQ | Sub-question | Ties to | Include if (yes/no on title + abstract) | Queries |
|----|--------------|---------|------------------------------------------|---------|
| EC-SQ1 | Estimators from series against the tangent map on a conservative system | C2, P4, L15 to L18 | estimates a Lyapunov exponent from a series of an area-preserving map or Hamiltonian flow and compares it with a value from the equations | `Lyapunov exponent time series symplectic map`; `Lyapunov exponent from time series standard map`; `largest Lyapunov exponent Hamiltonian system scalar time series`; forward citations of Lega2000 |
| EC-SQ2 | Two or more of the four estimators on the same series | P4, L15 to L18 | applies at least two of the four to the same series with a known exponent | `comparison Wolf Rosenstein Kantz Lyapunov exponent`; `comparison algorithms largest Lyapunov exponent short noisy time series`; `Eckmann Ruelle Rosenstein comparison Lyapunov` |
| EC-SQ3 | Samples needed and noise allowed | H3 of the study | states a bound or a scaling law for the length of the series or the noise level of an exponent estimate | `fundamental limitations estimating Lyapunov exponents data length`; `noise level Lyapunov exponent estimation scaling`; `data requirements Lyapunov exponent time series`; forward citations of Yao2012 |
| EC-SQ4 | Surrogates with an exponent as the test statistic | H4b of the study, D144 | uses a Lyapunov estimate from L15 to L18 as the statistic of a surrogate-data test, or shows false detections on correlated noise | `surrogate data test Lyapunov exponent`; `Lyapunov exponent correlated noise false positive chaos`; `surrogate time series nonlinearity test review` |

## Sources

Crossref, arXiv, OpenAlex (abstracts, forward citations). ADS is skipped without a token. No name or address of the owner is sent to any source. Nothing is downloaded without the owner's approval: the run ends stage 03 with a list of the open copies and their sizes, and the list of texts that only the owner can supply.

## Common inclusion and exclusion

- Include only if all hold: a peer-reviewed article, book, chapter or arXiv preprint; a DOI, arXiv ID or ADS bibcode found in this run; the rule of the sub-question answers yes on title and abstract.
- Exclude: a key or DOI already in `references.bib`; applications to measured data without a known exponent; machine-learning estimators; new estimators beyond L15 to L18, except under EC-SQ2 when they are compared with two of the four.
- Every row names the sub-question that found it; every exclusion names the failed rule.

## Stop rule

Screen the top 20 hits per query and source. A sub-question is saturated when two consecutive queries add no new included candidate. Hard stop at 12 included candidates. A paper that already makes the comparison of the question on a conservative system, with noise and series length varied, stops the run, and the owner decides whether the study changes.
