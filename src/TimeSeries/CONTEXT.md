# TimeSeries

Methods that read one scalar series and no tangent map. Plain functions; imports Foundation only. Built by the runs embedding (support for catalog rows L15 to L18), lyap-wolf (L15), lyap-rosenstein (L17), lyap-kantz (L18) and lyap-eckmann-ruelle (L16).

Spec: `workspaces/module-build/stages/01-spec/output/embedding-spec.md` (EM-; E1 to E6 are its equations, I1 to I5 its invariants); `lyap-wolf-spec.md` beside it (LW-; A1 to A6 are its algorithm); `lyap-rosenstein-spec.md` (LR-; E1 to E4, A1 to A3); `lyap-kantz-spec.md` (LK-; E1 to E4, A1 to A3); `lyap-eckmann-ruelle-spec.md` (LE-; E1 to E8, A1 to A4).

## Files

| File | Holds |
|------|-------|
| `TimeSeries.jl` | module and exports |
| `embedding.jl` | delay vectors, exact neighbour search, share of false neighbours |
| `wolf.jl` | largest exponent, fixed evolution time program of Wolf1985 |
| `rosenstein.jl` | divergence curve of nearest neighbours of Rosenstein1993, slope of a curve |
| `kantz.jl` | divergence curve of all neighbours in a ball, Eq. (18) of HeggerKantzSchreiber1999 |
| `eckmann_ruelle.jl` | exponents from linear fits around each delay vector and a QR recursion, Eckmann1986 |

## Exports

| Name | What it does |
|------|--------------|
| `delay_vectors(s, k, tau)` | `k` by `N - (k-1)tau` matrix, one delay vector per column |
| `nearest_neighbours(s, k; tau, w, L, ntasks)` | exact Euclidean neighbour outside the window: `(; index, distance)` |
| `false_neighbours(s; tau, w, kmax, r_tol, a_tol, p, ntasks)` | shares per dimension and the selected dimension or `nothing` |
| `wolf_exponent(s, k; tau, evolve, w, dmin, dmax, theta)` | exponent per sample (natural logarithm), early-end flag and one record per step |
| `rosenstein_curve(s, k; tau, w, n, ntasks)` | mean log separation for steps 0 to `n`, pairs per step, neighbours: `(; divergence, count, index)` |
| `curve_slope(S, steps)` | least-squares slope over a range of steps counted from 0 |
| `kantz_curve(s, k; tau, w, n, radius, min_neighbours, ntasks)` | mean log of the mean separation in a ball, last coordinate only: `(; divergence, count, neighbours)` |
| `eckmann_ruelle_spectrum(s, k; tau, w, neighbours, ntasks)` | `k` exponents per sample with maps per exponent, and per fit: `(; exponents, count, radius, residual, rank)` |

## Invariants

| Rule | Source |
|------|--------|
| `abs(i - index[i]) > w`; ties give the smallest index, so results do not depend on `ntasks` | EM-I1, EM-AC10 |
| Delay, window and thresholds have no default | EM Algorithm |
| No dimension below the limit gives `nothing`, never `kmax` | EM Algorithm, EM-AC6 |
| Arguments are checked before any conversion to Int; an offset-indexed series is an `ArgumentError` | EM-D141d |
| Scaling the series by a power of two changes no index and no share | EM-I3, EM-AC8, EM-D141c |
| Replacement: smallest angle, then smallest distance, then smallest index; the distance limit is relaxed before the angle limit | LW-A4, LW-A6, LW-AC3, LW-D142a |
| A separation whose square loses digits counts as 0 | LW-D142d, LR Algorithm |
| A kept pair never reads past the data: the run stops and `early` is true | LW-A5, LW-AC1 |
| The curve follows one fixed set of pairs; a separation of 0 leaves the mean of that step only, and `count` says so | LR-R1, LR-R2, LR-AC2 |
| The range of the slope has no default: the module does not judge whether a curve is linear | LR-R3, LR-AC9 |
| A rise of the curve is not evidence of chaos: correlated noise rises too | LK-D144 |
| The ball is closed and uses the maximum norm; `radius` and `min_neighbours` have no default; `neighbours` also lists the vectors left out | LK-K3, LK-K4, LK-A2 |
| The ball of a fit holds the `neighbours` nearest vectors and all at the same distance, over all samples between the coordinates; vectors at distance 0 are left out | LE-E1, LE-E3, LE-J1, LE-J2 |
| A fit of low rank is solved with least norm and its rank reported; a diagonal entry of 0 up to rounding is left out and `count` says so | LE-A2, LE-D145, LE-J3, LE-J4 |
| All exponents are returned and none is marked as spurious; a positive one is not evidence of chaos, and its absence is not evidence against noise | LE-J7, LE-L1, LE-D163 |
| Rounded data are passed as integers: otherwise the last bit decides the ties of the ball | LE-D163 |
| Only `theta` has a default (0.3) | LW-W5, LW-AC9 |
| The observable must be continuous: an angle wrapped modulo 2 pi gives false neighbours at the cut | EM-G4 |

## Tests

`test/embedding/runtests.jl`; criteria 12 and 13: `verify/embedding.jl` and `verify/embedding-oracle.py`, report `stages/04-verify/output/embedding-verification.md`. `test/lyap-wolf/runtests.jl`; criteria 12 to 14: `verify/lyap-wolf.jl` and `verify/lyap-wolf-oracle.py`, report `lyap-wolf-verification.md` in the same folder. `test/lyap-rosenstein/runtests.jl`; criteria 12 to 14: `verify/lyap-rosenstein.jl` and `verify/lyap-rosenstein-oracle.py`, report `lyap-rosenstein-verification.md` in the same folder. `test/lyap-kantz/runtests.jl`; criteria 12 and 14: `verify/lyap-kantz.jl` and `verify/lyap-kantz-oracle.py`, report `lyap-kantz-verification.md` in the same folder. `test/lyap-eckmann-ruelle/runtests.jl`; criteria 12 and 14 to 16: `verify/lyap-eckmann-ruelle.jl` and `verify/lyap-eckmann-ruelle-oracle.py`, report `lyap-eckmann-ruelle-verification.md` in the same folder.
