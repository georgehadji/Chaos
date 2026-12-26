# Candidates: estimator-comparison

Approved by the owner at the literature-review/02 checkpoint, 2026-12-26, with the download of the five open texts. Search plan: `/workspaces/literature-review/stages/01-scope/output/estimator-comparison-search-plan.md`. Correction after the checkpoint: Tarnopolski 2017 was listed as undecided, but it is already in the bibliography as Tarnopolski2015 (arXiv form, missed because the search compared DOIs); its row was removed.

## Result

- No source was found that compares the four estimators with the tangent map on a conservative system with noise and series length varied. The stop rule for such a paper did not apply.
- Lega2000 (already in the bibliography) comes close. Its abstract, read in this run, compares standard algorithms for short series with the Benettin and Galgani method on area-preserving maps. It reports good agreement in strong chaos and in dissipative maps, and disagreement for weak chaos and sometimes for regular orbits. The abstract does not mention noise and does not name the algorithms.
- Tarnopolski2015 (already in the bibliography; Sect. 4.1 read again) sets tangent-map exponents of the standard map against published ones from the Wolf algorithm: largest value 1.92 against 1.2, and a change by a factor of about 6 with the input parameters at some points of the line x0 = 0.
- For study `time-series-estimators` this means: the clean comparison (H1) and the false exponents on regular orbits (part of H4a) have a precedent. Its text, read after this list was approved, also varies the noise. The current assessment is in the notes of stage 04.

## How it was run

- Crossref, OpenAlex and arXiv, 12 planned queries each, top 20; forward citations of Lega2000 (5) and Yao2012 (20) from OpenAlex. In total 531 rows, 351 different titles, 11 of them already in the bibliography.
- arXiv timed out on one query of EC-SQ1; it was repeated in a shorter form (9 hits, none new).
- Three extra queries on OpenAlex for EC-SQ1 to EC-SQ3 (area-preserving maps with short series; conservative systems with noise; noise and length for Wolf, Rosenstein and Kantz) added no candidate that passes a rule.
- One script queried the sources and removed duplicates by title, in place of subagents and `scripts/litmerge.py`. Screening was done on titles first, then on the abstracts of about 45 records.
- OpenAlex has no abstract for several older papers. Where only the title could be judged, the reason says so.

## Included

| identifier | authors | year | title | sub-question | include/exclude | reason | sources |
|---|---|---|---|---|---|---|---|
| doi:10.1155/2003/437609 | Franca & Savi | 2002 | Evaluating noise sensitivity on the time series determination of Lyapunov exponents applied to the nonlinear pendulum | EC-SQ2 | include | abstract: common estimators on one simulated variable with added noise, against the exponent of the model, P1. Read later: the pendulum is damped and forced | openalex |
| doi:10.1007/s10439-011-0474-3 | Cignetti, Decker & Stergiou | 2011 | Sensitivity of the Wolf's and Rosenstein's algorithms to evaluate local dynamic stability from small gait data sets | EC-SQ2 | include | abstract: both on short series of the Lorenz attractor; Rosenstein closer but too low, Wolf too high, P1 | openalex |
| doi:10.3390/e20030175 | Awrejcewicz, Krysko, Erofeev, Dobriyan et al. | 2018 | Quantifying chaos by various computational methods. Part 1: Simple systems | EC-SQ2 | include | abstract: Wolf, Rosenstein and Kantz on dissipative maps and flows, P2 | openalex |
| doi:10.1016/0167-2789(92)90023-g | Eckmann & Ruelle | 1992 | Fundamental limitations for estimating dimensions and Lyapunov exponents in dynamical systems | EC-SQ3 | include | title only: limits of the estimate, P1 for H3 | crossref |
| doi:10.1016/0375-9601(91)90958-b | Ellner, Gallant, McCaffrey & Nychka | 1991 | Convergence rates and data requirements for Jacobian-based estimates of Lyapunov exponents from data | EC-SQ3 | include | title only: data requirements for the family of L16, P1 for H3 | openalex |
| doi:10.1103/physrevlett.66.3229 | Zeng, Eykholt & Pielke | 1991 | Estimating the Lyapunov-exponent spectrum from short time series of low precision | EC-SQ3 | include | abstract: number of points and precision that suffice for a spectrum, P2 | crossref |
| doi:10.1142/s0218127497001011 | Ikeguchi & Aihara | 1997 | Lyapunov spectral analysis on random data | EC-SQ4 | include | abstract: a Jacobian method gives a positive exponent on random data; surrogate test, P1 for H4b | openalex |
| doi:10.1016/s0167-2789(97)80004-8 | Tanaka, Aihara & Taki | 1998 | Analysis of positive Lyapunov exponents from random time series | EC-SQ4 | include | title only: positive exponents on random series, P1 for H4b | openalex |
| doi:10.1142/s0218127401003061 | Kugiumtzis | 2001 | On the reliability of the surrogate data test for nonlinearity in the analysis of noisy time series | EC-SQ4 | include | abstract: the largest exponent among the statistics of a surrogate test, with the same type of surrogates as the study, P1 for H4b | crossref, openalex |

## Undecided, the abstract does not answer the rule

| identifier | authors | year | title | sub-question | include/exclude | reason |
|---|---|---|---|---|---|---|
| doi:10.1023/a:1004668310653 | Celletti, Froeschle, Tetko & Villa | 1999 | Deterministic behaviour of short time series | EC-SQ1 | undecided | no abstract found; OpenAlex lists it among the papers that cite Lega2000. Worth reading with it |
| doi:10.1007/978-3-642-71001-8_12 | Wolf & Vastano | 1986 | Intermediate length scale effects in Lyapunov exponent estimation | EC-SQ3 | undecided | no abstract found |

## Excluded after reading the abstract (failed rule)

| identifier | authors | year | title | sub-question | include/exclude | reason |
|---|---|---|---|---|---|---|
| doi:10.59287/as-proceedings.697 | see record | 2023 | Comparison of Kantz and Rosenstein algorithms for calculating Lyapunov exponents | EC-SQ2 | exclude | the abstract names no system with a known exponent |
| doi:10.1016/j.chaos.2023.113916 | Lee, Park & Ahn | 2023 | Noise-robust estimation of the maximal Lyapunov exponent based on state space reconstruction with principal components | EC-SQ3 | exclude | new estimator, compared with one conventional method. First choice if a place becomes free: noise and length are both varied |
| doi:10.1101/381111 | Mehdizadeh | 2018 | A robust method to estimate the largest Lyapunov exponent of noisy signals: a revision to the Rosenstein's algorithm | EC-SQ2 | exclude | new estimator, compared with one of the four; preprint server outside the rule |
| doi:10.1142/s0218127413501034 | Yao, Liu, Xu & Li | 2013 | Lyapunov-exponent spectrum from noisy time series | EC-SQ3 | exclude | new estimator |
| doi:10.1111/j.1467-9892.2003.00330.x | Lai & Chen | 2003 | Distribution of the estimated Lyapunov exponents from noisy chaotic time series | EC-SQ3 | exclude | distribution of the estimate; the abstract states no bound for length or noise |
| doi:10.1080/10260220290013507 | Jimenez, Rey & Torres | 2002 | Effect of parameter calculation in direct estimation of the Lyapunov exponent in short time series | EC-SQ3 | exclude | choice of initial distance and evolution time on the logistic map; no bound for length or noise |
| doi:10.1063/5.0289352 (arxiv:2507.04868) | Velichko, Belyaev & Boriskov | 2025 | A novel approach for estimating largest Lyapunov exponents in one-dimensional chaotic time series using machine learning | EC-SQ2 | exclude | machine-learning estimator |
| doi:10.2139/ssrn.970074 | BenSaida | 2007 | Using the Lyapunov exponent as a practical test for noisy chaos | EC-SQ4 | exclude | working paper, and the abstract names none of the four estimators |
| doi:10.1090/fic/011/07 | Theiler & Prichard | 2006 | Using "surrogate surrogate data" to calibrate the actual rate of false positives in tests for nonlinearity in time series | EC-SQ4 | exclude | the abstract names no Lyapunov statistic. Method reference for the size guard on N1 |

## Texts needed at stage 03

| Text | Access |
|------|--------|
| Franca & Savi 2002; Awrejcewicz 2018 | open at the publisher; the sites refused an automated request, size unknown |
| Cignetti 2011 | open in the repository of the University of Nebraska at Omaha, size not checked |
| Eckmann & Ruelle 1992 | free to read at the publisher, size not checked |
| Lega2000, Yao2012, SauerYorke1999, Kantz1994 (in the bibliography, unread) | no open copy found; from the owner |
| Ellner 1991, Zeng 1991, Ikeguchi 1997, Tanaka 1998, Kugiumtzis 2001, Celletti 1999, Wolf & Vastano 1986 | no open copy found; from the owner |

Order of need for the freeze: Lega2000 first, then Celletti 1999, Franca & Savi 2002, Eckmann & Ruelle 1992.
