# TimeSeries

Methods that read one scalar series and no tangent map. Plain functions; imports no other layer so far. Built by the embedding run (support for catalog rows L15 to L18).

Spec: `workspaces/module-build/stages/01-spec/output/embedding-spec.md` (EM-; E1 to E6 are its equations, I1 to I5 its invariants).

## Files

| File | Holds |
|------|-------|
| `TimeSeries.jl` | module and exports |
| `embedding.jl` | delay vectors, exact neighbour search, share of false neighbours |

## Exports

| Name | What it does |
|------|--------------|
| `delay_vectors(s, k, tau)` | `k` by `N - (k-1)tau` matrix, one delay vector per column |
| `nearest_neighbours(s, k; tau, w, L, ntasks)` | exact Euclidean neighbour outside the window: `(; index, distance)` |
| `false_neighbours(s; tau, w, kmax, r_tol, a_tol, p, ntasks)` | shares per dimension and the selected dimension or `nothing` |

## Invariants

| Rule | Source |
|------|--------|
| `abs(i - index[i]) > w`; ties give the smallest index, so results do not depend on `ntasks` | EM-I1, EM-AC10 |
| Delay, window and thresholds have no default | EM Algorithm |
| No dimension below the limit gives `nothing`, never `kmax` | EM Algorithm, EM-AC6 |
| Arguments are checked before any conversion to Int; an offset-indexed series is an `ArgumentError` | EM-D141d |
| Scaling the series by a power of two changes no index and no share | EM-I3, EM-AC8, EM-D141c |
| The observable must be continuous: an angle wrapped modulo 2 pi gives false neighbours at the cut | EM-G4 |

## Tests

`test/embedding/runtests.jl`; criteria 12 and 13: `verify/embedding.jl` and `verify/embedding-oracle.py`, report `stages/04-verify/output/embedding-verification.md`.
