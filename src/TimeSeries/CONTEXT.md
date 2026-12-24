# TimeSeries

Methods that read one scalar series and no tangent map. Plain functions; imports Foundation only. Built by the runs embedding (support for catalog rows L15 to L18) and lyap-wolf (L15).

Spec: `workspaces/module-build/stages/01-spec/output/embedding-spec.md` (EM-; E1 to E6 are its equations, I1 to I5 its invariants); `lyap-wolf-spec.md` beside it (LW-; A1 to A6 are its algorithm).

## Files

| File | Holds |
|------|-------|
| `TimeSeries.jl` | module and exports |
| `embedding.jl` | delay vectors, exact neighbour search, share of false neighbours |
| `wolf.jl` | largest exponent, fixed evolution time program of Wolf1985 |

## Exports

| Name | What it does |
|------|--------------|
| `delay_vectors(s, k, tau)` | `k` by `N - (k-1)tau` matrix, one delay vector per column |
| `nearest_neighbours(s, k; tau, w, L, ntasks)` | exact Euclidean neighbour outside the window: `(; index, distance)` |
| `false_neighbours(s; tau, w, kmax, r_tol, a_tol, p, ntasks)` | shares per dimension and the selected dimension or `nothing` |
| `wolf_exponent(s, k; tau, evolve, w, dmin, dmax, theta)` | exponent per sample (natural logarithm), early-end flag and one record per step |

## Invariants

| Rule | Source |
|------|--------|
| `abs(i - index[i]) > w`; ties give the smallest index, so results do not depend on `ntasks` | EM-I1, EM-AC10 |
| Delay, window and thresholds have no default | EM Algorithm |
| No dimension below the limit gives `nothing`, never `kmax` | EM Algorithm, EM-AC6 |
| Arguments are checked before any conversion to Int; an offset-indexed series is an `ArgumentError` | EM-D141d |
| Scaling the series by a power of two changes no index and no share | EM-I3, EM-AC8, EM-D141c |
| Replacement: smallest angle, then smallest distance, then smallest index; the distance limit is relaxed before the angle limit | LW-A4, LW-A6, LW-AC3, LW-D142a |
| A separation whose square loses digits counts as 0 | LW-D142d |
| A kept pair never reads past the data: the run stops and `early` is true | LW-A5, LW-AC1 |
| Only `theta` has a default (0.3) | LW-W5, LW-AC9 |
| The observable must be continuous: an angle wrapped modulo 2 pi gives false neighbours at the cut | EM-G4 |

## Tests

`test/embedding/runtests.jl`; criteria 12 and 13: `verify/embedding.jl` and `verify/embedding-oracle.py`, report `stages/04-verify/output/embedding-verification.md`. `test/lyap-wolf/runtests.jl`; criteria 12 to 14: `verify/lyap-wolf.jl` and `verify/lyap-wolf-oracle.py`, report `lyap-wolf-verification.md` in the same folder.
