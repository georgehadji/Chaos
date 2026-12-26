# Promotion dry run: estimator-comparison

Approved by the owner at the literature-review/05 checkpoint, 2026-12-26 ("Ναι, γράψ' τες"), and applied. The approval also accepts the report of stage 03 and the notes of stage 04.

## Merge

- `_config/bibliography/references.bib`: +9 entries, copied from `../../03-verify/output/estimator-comparison-verified.bib`. `scripts/promote.py` finds no duplicate key or DOI.
- `unverified.md`, `benchmarks.md`: no change. The located values stay in the notes, because no test uses them.
- `_config/bibliography/lyapunov.md`: the subsection below, appended (128 lines now, limit 200).
- `_config/bibliography/lyapunov.md`, entry Lega2000, note: append "Read (author version): standard map and Henon map, six orbits of 1000 samples, nearest-neighbour estimate too high in weak chaos (Table 1), noise in Sect. 5."

## Subsection to append

### Comparisons, data requirements and surrogates for L15 to L18

From the literature run `estimator-comparison` (2026-12-26). Entries marked "Abstract only" or "Title only" have not been read.

- **FrancaSavi2002** L. F. P. Franca & M. A. Savi (2002). Evaluating noise sensitivity on the time series determination of Lyapunov exponents applied to the nonlinear pendulum. *Shock and Vibration* 10(1), 37-50. doi:10.1155/2003/437609 -- Wolf, Kantz, Rosenstein and Sano-Sawada on a damped, forced pendulum with noise: Kantz and Rosenstein stay near the reference, the other two do not.
- **CignettiDeckerStergiou2011** F. Cignetti, L. M. Decker & N. Stergiou (2011). Sensitivity of the Wolf's and Rosenstein's algorithms to evaluate local dynamic stability from small gait data sets. *Annals of Biomedical Engineering* 40(5), 1122-1130. doi:10.1007/s10439-011-0474-3 -- Lorenz series of 500 to 4000 samples: Wolf too high, Rosenstein too low, both better with length.
- **Awrejcewicz2018** J. Awrejcewicz et al. (2018). Quantifying chaos by various computational methods. Part 1: Simple systems. *Entropy* 20(3), 175. doi:10.3390/e20030175 -- Wolf, Rosenstein, Kantz and others against Benettin on dissipative maps and flows; no ranking holds for all systems.
- **EckmannRuelle1992** J.-P. Eckmann & D. Ruelle (1992). Fundamental limitations for estimating dimensions and Lyapunov exponents in dynamical systems. *Physica D: Nonlinear Phenomena* 56(2-3), 185-187. doi:10.1016/0167-2789(92)90023-g -- Lower bound for the length of a series: log N > d log(1/rho), rho the neighbour radius over the attractor diameter (p. 187).
- **Ellner1991** S. Ellner et al. (1991). Convergence rates and data requirements for Jacobian-based estimates of Lyapunov exponents from data. *Physics Letters A* 153(6-7), 357-363. doi:10.1016/0375-9601(91)90958-b -- Error of a Jacobian estimate falls as a power of N, at most 1/2, partly by a heuristic argument; measurement noise neglected.
- **ZengEykholtPielke1991** X. Zeng, R. Eykholt & R. A. Pielke (1991). Estimating the Lyapunov-exponent spectrum from short time series of low precision. *Physical Review Letters* 66(25), 3229-3232. doi:10.1103/physrevlett.66.3229 -- Spectrum from 5000 to 10 000 samples of low precision. Abstract only.
- **IkeguchiAihara1997** T. Ikeguchi & K. Aihara (1997). Lyapunov spectral analysis on random data. *International Journal of Bifurcation and Chaos* 7(6), 1267-1282. doi:10.1142/s0218127497001011 -- A Jacobian method gives a positive exponent on random data; surrogate test. Abstract only.
- **TanakaAiharaTaki1998** T. Tanaka, K. Aihara & M. Taki (1998). Analysis of positive Lyapunov exponents from random time series. *Physica D: Nonlinear Phenomena* 111(1-4), 42-50. doi:10.1016/s0167-2789(97)80004-8 -- Positive exponents on random series. Title only.
- **Kugiumtzis2001** D. Kugiumtzis (2001). On the reliability of the surrogate data test for nonlinearity in the analysis of noisy time series. *International Journal of Bifurcation and Chaos* 11(7), 1881-1896. doi:10.1142/s0218127401003061 -- The result of a surrogate test depends on the statistic, its parameters and the surrogate algorithm; the largest exponent is one of the statistics. Abstract only.
