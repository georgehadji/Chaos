# Catalog: Lyapunov-Exponent Algorithms

Layer 3, canonical. `Status` is `planned` or `verified`; only module-build/05 writes it. One row per algorithm. `Phase` = milestone that builds it (see `_config/build-order.md`). `Source` keys resolve in `/_config/bibliography/references.bib`; a key marked `?` is pending verification and must not be cited until verified.

Every variational method below consumes the same tangent stream from `Tangent.propagate` (analytic tangent map for maps, variational equations integrated with the same symplectic scheme for flows). Methods differ only in how they turn that stream into exponents.

## A. Variational, maximal exponent

| ID | Method | Gives | Vectors | Main numerical issue | Source | Phase | Status |
|----|--------|-------|---------|----------------------|--------|-------|--------|
| L1 | Benettin single-vector renormalization (finite-time mLCE lambda_1(n)) | lambda_1(n) | 1 | slow O(ln n / n) convergence for regular orbits; threshold ambiguity in weak chaos | Benettin1980a, Skokos2010 | M2 | verified |
| L2 | Two-trajectory (shadow orbit) separation with periodic renormalization | approx. lambda_1 | 0 (second orbit) | perturbation too large: nonlinear saturation; too small: round-off; wrapped vs lifted coordinates | Benettin1976, Wolf1985 | M2 | verified |

## B. Variational, full spectrum by reorthonormalization (discrete QR family)

Shared step: propagate k tangent vectors, every `tau` steps factor W = Q R, accumulate ln|R_ii|, continue with Q. Strategies differ in the factorization.

| ID | Orthonormalizer | Cost (dim d, k vectors) | Stability notes | Source | Phase | Status |
|----|-----------------|-------------------------|-----------------|--------|-------|--------|
| L3 | Classical Gram-Schmidt (CGS) | O(d k^2) | loses orthogonality when vectors nearly align; kept as historical baseline | ShimadaNagashima1979, Benettin1980b | M2 | verified |
| L4 | Modified Gram-Schmidt (MGS) | O(d k^2) | orthogonality loss ~ eps * cond(W) | Skokos2010 | M2 | verified |
| L5 | Householder QR (LAPACK geqrf) | O(d k^2) | backward stable (assumption); default reference | Geist1990, Dieci1997 | M2 | verified |
| L6 | Givens rotations QR | O(d k^2) | stable; cheap for d = 2, 4 and banded tangent maps (assumption, counts derived in the lyap-householder-qr spec) | Householder1958, DanielGragg1976 | M2 | verified |
| L4b | Repeated (re-orthogonalized) Gram-Schmidt, RGS | O(d k^2), ~2x GS | restores orthogonality for nearly parallel columns | DanielGragg1976, Geist1990 | M2 | verified |
| L5b | Householder variants H1 (treppen iteration path) / H2 (diagonal iteration path); the augmented block [W, I] is bookkeeping that returns Q explicitly | O(d k^2) | as L5; H1 deferred, H2 built in M2 (D30) | Householder1958, Geist1990 | M2 | verified (H2; H1 deferred) |
| L7 | Reorthonormalization interval study, fixed `tau` | n/a | `tau` too long: overflow / alignment; too short: cost | Skokos2010 | M2 (parameter, not module) | verified |
| L7b | Adaptive reorthonormalization (trigger on measured orthogonality loss or local stretching) | n/a | research line R3; must not bias estimates | open | M5 | planned |
| L7c | Block / sparse QR exploiting banded tangent maps of coupled maps and lattices | O(d k b) for bandwidth b | research line R3 | open | M5 | planned |

## C. Variational, full spectrum, continuous and alternative formulations

| ID | Method | Gives | Main issue | Source | Phase | Status |
|----|--------|-------|-----------|--------|-------|--------|
| L8 | Continuous QR (ODE for Q, flows only): dQ/dt = Q S with S from Q^T A Q (A the Jacobian; complete form for k = d, the k < d form otherwise), rates (Q^T A Q)_ii / (q_i . q_i) | full spectrum or the first k exponents, per unit time | error set by the Q-scheme order (2 or 4), not the integrator: orbit R, h = 1/20, 5e-4 at t = 60 and 0.095 at t = 1000 against about 1e-12 for discrete QR; orthogonality drift held by -nu Q(Q^T Q - I) (guard E_max 1e-2); 0.36x the discrete QR time on F3 (Geist1990 reports ~40x slower on a 29-dim Toda chain, Table III p.886; not reproduced) | Skokos2010 (Sect. 6.4); Goldhirsch1987, Dieci1997, ChristiansenRugh1997 not on disk | M5 | verified (CPU only: no device kernel, criterion 22 device part not applicable) |
| L9 | Discrete SVD of the finite-time product, stabilized (product SVD / QR-accumulated SVD, no naive multiplication) | finite-time singular values sigma_i(n); spectrum as n grows | finite-time singular values are not term-by-term equal to QR diagonals | GreeneKim1987, Dieci1997, Stewart1997, OliveiraStewart2000 | M2 (d = 2); general d M3 (D32) | verified (d = 2) |
| L10 | Continuous SVD (Greene-Kim): ODEs for U and ln sigma_i | spectrum + singular vectors | singular when exponents are (nearly) degenerate, i.e. on tori and periodic orbits, which Hamiltonian systems always have (lambda_i = 0 pairs); costliest | GreeneKim1987, Dieci1997, DieciVanVleck2007 | catalog only (degeneracy makes it unsuitable for symplectic systems) | planned |
| L10b | Single large-time SVD of the full product | spectrum | overflow / loss of small singular values; kept only as a negative control | Geist1990 | catalog only | planned |
| L11 | Rangarajan-Habib-Ryne parametrization (no rescaling, no reorthonormalization) | full spectrum | parametrization singularities; derived ODEs per dimension | Rangarajan1998 | M5 (catalog only) | planned |
| L12 | Covariant Lyapunov vectors (Ginelli: the delivered discrete QR forward, storing R, then backward iteration of an upper-triangular C with column normalisation) | first k CLVs, local exponents, cosines and principal angles, forward exponents (bitwise the discrete QR spectrum) | memory for the stored R factors (d = k = 4, n_s = n_b = 1000: 288 kB per orbit in Float64), checkpoint blocks at 1.4 to 1.8x the store-all time; transients n_f = n_b = 120 / (g_min Dt) (D124): slow convergence on sticky orbits; near-tangencies of a symplectic pair (F3, |omega| 3.6e-6); angles below about sqrt(eps) read as 0 | Ginelli2007, Ginelli2013 (Sect. 4), KuptsovParlitz2012 (arXiv versions, session scratch copies); WolfeSamelson2007 not on disk | M5 | verified (CPU only: no device kernel) |
| L12b | Oseledets vectors via wedge-product SVD / dichotomy projectors (comparative study of CLV algorithms) | CLVs | cost, stability ranking per Froyland2013 | Froyland2013 | M5 (one variant as cross-check of L12) | planned |
| L13 | Finite-time LE distributions / stretching numbers / local exponents | variability of local stretching | window length dependence (tau sets the window; the mean of the stretching numbers is the L1 value for every tau, spectrum width grows as tau shrinks) | Voglis1994 (not read), PikovskyPoliti2016 (not read) | M4 | verified (distribution, mean and second moment of one orbit's stretching numbers, from the stretching-numbers reducer; no FTLE field, L14) |
| L14 | FTLE fields (grid of finite-time lambda_1) | phase-space maps, transport barriers | horizon choice | Haller2001, Shadden2005 | M4 | planned |

## D. Data-driven (time series only, no tangent map)

| ID | Method | Gives | Main issue | Source | Phase | Status |
|----|--------|-------|-----------|--------|-------|--------|
| L15 | Wolf et al. (fiducial trajectory, replacement of neighbours) | lambda_1 (and more) | parameter sensitivity, neighbour replacement | Wolf1985 | M6 | verified (lambda_1 only) |
| L16 | Eckmann-Ruelle / Eckmann-Kamphorst-Ruelle-Ciliberto (local Jacobian fits + QR) | spectrum | spurious exponents, embedding dimension | EckmannRuelle1985, Eckmann1986 | M6 | verified |
| L17 | Rosenstein (mean log divergence of nearest neighbours) | lambda_1 | Theiler window, linear-region choice | Rosenstein1993 | M6 | verified |
| L18 | Kantz (averaged neighbourhood divergence) | lambda_1 | neighbourhood size, linear-region choice | Kantz1994, HeggerKantzSchreiber1999 | M6 | verified (not checked against Kantz1994) |

Delay embedding is a supporting module for L15-L18: embedding theorem (Takens1981, SauerYorkeCasdagli1991), false nearest neighbours (KennelBrownAbarbanel1992), delay by mutual information (FraserSwinney1986), temporal exclusion of neighbours (Theiler1986). Status of module `embedding`: verified (delay by mutual information not included; not yet checked against the original papers). Known caveat to test: short series of conservative maps in weak chaos give unreliable estimates (Lega2000).

## D2. Tangent-map sources (apply to every variational row)

Analytic Jacobian (default, ground truth); automatic differentiation (forward mode, ForwardDiff.jl) for maps without hand-written Jacobians, validated against the analytic one; complex-step derivative for tests. AD tangents are part of research line R3. Oracles: ChaosTools `lyapunov` / `lyapunovspectrum` (no SALI, MEGNO, FLI there), TaylorIntegration `lyap_taylorinteg` at BigFloat.

Status: verified (M2 Batch A, tangent-core: analytic Jacobians checked against ForwardDiff and complex step; integration commit abef540, decision D22).

Status of rows L1 to L6 and L9: M2 Batch B (lyap-benettin, lyap-gram-schmidt, lyap-householder-qr, lyap-svd-stabilized, lyap-two-trajectory), decision D43; L2 criterion 13 re-specified in wrapped mode and verified (D46).

## D3. Benchmark values (pointer)

Geist1990, damped-driven Toda chain: relative CPU times and the finite-time lambda_1 and lambda_28 values were checked against the paper (Tables II and III, pp.885-886, decision D30, O12) and live in _config/bibliography/benchmarks.md, rows with source key Geist1990. A reproduction target only, never a test oracle.

## E. Precision variants (apply to every row)

Float64 (default); Double64 (DoubleFloats.jl) or MultiFloats; BigFloat for short oracle runs. Precision is a run parameter recorded in the manifest, never a code fork.

Status: verified (M2 Batch A, precision: Float64, Double64, BigFloat; integration commit abef540, decision D22).

## F. Built-in checks every estimator reports

symplectic pairing residual eps_pair(n); eps_det(n) for maps; orthogonality loss ||Q^T Q - I||; sum of exponents (zero for Hamiltonian); agreement of SALI decay with lambda_1 - lambda_2 (when both are run).

Status: verified (M2 Batch A, diagnostics: pairing, det, orthogonality and sum residuals; integration commit abef540, decision D22).
