# Systems

The standard map (lifted and wrapped coordinates) and linear symplectic maps, with their tangent maps and residuals (`tangent_forward` gives the tangent and the step together, equal bit for bit to the two calls); `PairMap`, the product of a map with itself for the RLI orbit pair (block-wise tangent). The Froeschle 4D map and the chain of N coupled standard maps (open or ring), with the banded chain tangent `ChainTangent`. Hamiltonian flows for the integrators: `HarmonicOscillator`, `Pendulum`, `Kepler`, `HenonHeilesFlow` (F3, separable, with the critical points, the D3 matrices and the energy-surface starts `energy_start`, `random_energy_start`, `energy_grid`; with `drift` and `kick`, their increments and Jacobians, exact flows where they exist), `TaoNonseparable`, and `CountingFlow`, which counts force evaluations.

`ForcedPendulum` is the pendulum with a periodically modulated strength, in autonomous form with state `(q, phi, p, I)`. `relative_energy` is the pendulum energy relative to the separatrix, `energy_start` gives a start at a chosen value. An orbit confined to one stochastic layer has bounded `I`, so the spread of `I` divided by time is not a diffusion coefficient there.

`SpinPrecession` is the averaged precession of the spin axis of the Earth on a given orbit (LaskarJoutelRobutel1993), with or without the Moon. The orbit comes from a table (`la2010_orbit`, `TabulatedOrbit`) or a series (`la2004_orbit`, `QuasiperiodicOrbit`). For forcing from an N-body run, `orbit_from_state` gives the elements of a state and `refined_orbit` makes a fine table from coarse samples. Keep the step at or below the spacing of the table: a step across a knot loses the order of the method. For the indicators, start from `spin_frame`: two deviations of the axis at fixed time. The default random deviations also contain a time and a radial part.

```@autodocs
Modules = [Chaoslab.Systems]
Private = false
```
