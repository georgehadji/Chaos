# Promotion dry run: embedding

Approved by the owner at the literature-review/05 checkpoint, 2026-12-24 ("Εγκρίνω"), and applied. The merge was tried on a copy: every key unique, `lyapunov.md` stays under 200 lines.

## Merge

- `_config/bibliography/references.bib`: +30 entries, copied from `../03-verify/output/embedding-verified.bib`.
- `unverified.md`: no change. `benchmarks.md`: no change. Catalog keys marked `?`: none resolved.
- `_config/bibliography/lyapunov.md`: the section "Delay embedding" below, appended.
- `_config/catalogs/lyapunov.md`, section D, one sentence:
  - old: Delay embedding (Takens, false nearest neighbours) is a supporting module for L15-L18.
  - new: Delay embedding is a supporting module for L15-L18: embedding theorem (Takens1981, SauerYorkeCasdagli1991), false nearest neighbours (KennelBrownAbarbanel1992), delay by mutual information (FraserSwinney1986), temporal exclusion of neighbours (Theiler1986).

## Section to append

## Delay embedding (support for L15 to L18)

From the literature run `embedding` (2026-12-24). No full text has been read: each note rests on the abstract, or on the title where it says so. Equations are cited only after the text is read.

### Embedding theorems

- **Takens1981** F. Takens (1981). Detecting strange attractors in turbulence. *Dynamical Systems and Turbulence, Warwick 1980 (Lecture Notes in Mathematics)*, 366-381. doi:10.1007/bfb0091924 -- Defining source of the delay-embedding theorem. Title only.
- **SauerYorkeCasdagli1991** T. Sauer, J. A. Yorke & M. Casdagli (1991). Embedology. *Journal of Statistical Physics* 65(3-4), 579-616. doi:10.1007/bf01053745 -- Expected to hold the general embedding conditions for delay coordinates. Title only.
- **BaranskiGutmanSpiewak2020** K. Barański, Y. Gutman & A. Śpiewak (2020). A probabilistic Takens theorem. *Nonlinearity* 33(9), 4940-4966. doi:10.1088/1361-6544/ab8fb8 -- Probabilistic Takens theorem: k delay coordinates suffice almost surely when k exceeds the Hausdorff dimension, for injective Lipschitz maps. Preprint arXiv:1811.05959.
- **BaranskiGutmanSpiewak2022** K. Barański, Y. Gutman & A. Śpiewak (2022). On the Shroer-Sauer-Ott-Yorke Predictability Conjecture for Time-Delay Embeddings. *Communications in Mathematical Physics* 391(2), 609-641. doi:10.1007/s00220-022-04323-y -- The Shroer-Sauer-Ott-Yorke conjecture: k above the information dimension for almost sure reconstruction. Preprint arXiv:2107.07847.

### Embedding dimension

- **KennelBrownAbarbanel1992** M. B. Kennel, R. Brown & H. D. I. Abarbanel (1992). Determining embedding dimension for phase-space reconstruction using a geometrical construction. *Physical Review A* 45(6), 3403-3411. doi:10.1103/physreva.45.3403 -- Defining source of false nearest neighbours: minimum dimension from the behaviour of near neighbours as the dimension grows.
- **AbarbanelKennel1993** H. D. I. Abarbanel & M. B. Kennel (1993). Local false nearest neighbors and dynamical dimensions from observed chaotic data. *Physical Review E* 47(5), 3057-3068. doi:10.1103/physreve.47.3057 -- Local false nearest neighbours: integer dimension of the dynamics, which can be below the global embedding dimension.
- **FredkinRice1995** D. R. Fredkin & J. A. Rice (1995). Method of false nearest neighbors: A cautionary note. *Physical Review E* 51(4), 2950-2954. doi:10.1103/physreve.51.2950 -- False nearest neighbours can call a stationary random process deterministic; remedies proposed.
- **Cao1997** L. Cao (1997). Practical method for determining the minimum embedding dimension of a scalar time series. *Physica D: Nonlinear Phenomena* 110(1-2), 43-50. doi:10.1016/s0167-2789(97)00118-8 -- A criterion for the minimum embedding dimension of a scalar series. Title only.
- **RhodesMorari1997** C. Rhodes & M. Morari (1997). False-nearest-neighbors algorithm and noise-corrupted time series. *Physical Review E* 55(5), 6162-6170. doi:10.1103/physreve.55.6162 -- Small noise in a long series gives a wrong false-nearest-neighbour dimension; analysis of noise and of the threshold.
- **HeggerKantz1999** R. Hegger & H. Kantz (1999). Improved false nearest neighbor method to detect determinism in time series data. *Physical Review E* 60(4), 4970-4973. doi:10.1103/physreve.60.4970 -- Modified false nearest neighbours to separate determinism from noise; limits for correlated noise.
- **KennelAbarbanel2002** M. B. Kennel & H. D. I. Abarbanel (2002). False neighbors and false strands: A reliable minimum embedding dimension algorithm. *Physical Review E* 66(2). doi:10.1103/physreve.66.026209 -- False neighbours and false strands: corrected estimate of the minimum embedding dimension.
- **CellucciAlbanoRapp2003** C. J. Cellucci, A. M. Albano & P. E. Rapp (2003). Comparative study of embedding methods. *Physical Review E* 67(6). doi:10.1103/physreve.67.066210 -- Compares criteria for dimension and lag on systems with known equations.
- **Spiewak2026** A. Śpiewak (2026). On the convergence of the False Nearest Neighbours algorithm. arXiv:2611.18087 -- False nearest neighbours for long series: the false share tends to zero for k above dim M, and to one for k below the Hausdorff dimension when correlations decay fast enough.
- **Parlitz1992** U. Parlitz (1992). Identification of true and spurious Lyapunov exponents from time series. *International Journal of Bifurcation and Chaos* 2(1), 155-165. doi:10.1142/s0218127492000148 -- True exponents change sign under time reversal, spurious ones do not; examples include the Henon map and a quasiperiodic series (for L16).

### Delay

- **FraserSwinney1986** A. M. Fraser & H. L. Swinney (1986). Independent coordinates for strange attractors from mutual information. *Physical Review A* 33(2), 1134-1140. doi:10.1103/physreva.33.1134 -- Defining source of the mutual-information criterion: a minimum of the mutual information as the delay, reported better than a zero of the autocorrelation.
- **BuzugPfister1992** T. Buzug & G. Pfister (1992). Comparison of algorithms calculating optimal embedding parameters for delay time coordinates. *Physica D: Nonlinear Phenomena* 58(1-4), 127-137. doi:10.1016/0167-2789(92)90104-u -- Comparison of algorithms for the embedding parameters. Title only.
- **RosensteinCollinsDeLuca1994** M. T. Rosenstein, J. J. Collins & C. J. De Luca (1994). Reconstruction expansion as a geometry-based framework for choosing proper delay times. *Physica D: Nonlinear Phenomena* 73(1-2), 82-98. doi:10.1016/0167-2789(94)90226-7 -- Geometric criterion for the delay: expansion of the reconstruction from the diagonal.
- **Kugiumtzis1996** D. Kugiumtzis (1996). State space reconstruction parameters in the analysis of chaotic time series: the role of the time window length. *Physica D: Nonlinear Phenomena* 95(1), 13-28. doi:10.1016/0167-2789(96)00054-1 -- Role of the time window length (dimension and delay together). Title only; preprint arXiv:comp-gas/9602002.
- **KimEykholtSalas1999** H. S. Kim, R. Eykholt & J. D. Salas (1999). Nonlinear dynamics, delay times, and embedding windows. *Physica D: Nonlinear Phenomena* 127(1-2), 48-60. doi:10.1016/s0167-2789(98)00240-1 -- Delay time and embedding window. Title only.
- **SmallTse2004** M. Small & C. K. Tse (2004). Optimal embedding parameters: a modelling paradigm. *Physica D: Nonlinear Phenomena* 194(3-4), 283-296. doi:10.1016/j.physd.2004.03.006 -- Argues that the product of dimension and delay is what matters. Preprint arXiv:physics/0308114.
- **Pecora2007** L. M. Pecora et al. (2007). A unified approach to attractor reconstruction. *Chaos: An Interdisciplinary Journal of Nonlinear Science* 17(1). doi:10.1063/1.2430294 -- One criterion for delay and dimension; limits of the standard heuristics. Preprint arXiv:nlin/0602048.
- **Tan2023** E. Tan et al. (2023). Selecting embedding delays: An overview of embedding techniques and a new method using persistent homology. *Chaos: An Interdisciplinary Journal of Nonlinear Science* 33(3). doi:10.1063/5.0137223 -- Overview of embedding theory and comparison of delay-selection methods. Preprint arXiv:2302.03447.

### Temporal exclusion, conservative systems, noise

- **Theiler1986** J. Theiler (1986). Spurious dimension from correlation algorithms applied to limited time-series data. *Physical Review A* 34(3), 2427-2432. doi:10.1103/physreva.34.2427 -- Autocorrelation gives spurious dimension estimates for a finite series; a slight modification of the algorithm removes it. Candidate source of the temporal exclusion window; the window formula is to be read in the text.
- **Das2019** S. Das et al. (2019). Solving the Babylonian problem of quasiperiodic rotation rates. *Discrete and Continuous Dynamical Systems - S* 12(8), 2279-2305. doi:10.3934/dcdss.2019145 -- Rotation rates of quasiperiodic trajectories from the Takens embedding theorem and the Birkhoff ergodic theorem. Preprint arXiv:1706.02595.
- **TsiganisAnastasiadisVarvoglis2000** K. Tsiganis, A. Anastasiadis & H. Varvoglis (2000). Dimensionality differences between sticky and non-sticky chaotic trajectory segments in a 3D Hamiltonian system. *Chaos, Solitons & Fractals* 11(14), 2281-2292. doi:10.1016/s0960-0779(99)00147-2 -- Sticky against non-sticky chaotic segments of a 3D Hamiltonian system. Title only; whether it uses delay embedding is not checked.
- **Casdagli1991** M. Casdagli et al. (1991). State space reconstruction in the presence of noise. *Physica D: Nonlinear Phenomena* 51(1-3), 52-98. doi:10.1016/0167-2789(91)90222-u -- State space reconstruction with noise. Title only.
- **SauerYorke1999** T. D. Sauer & J. A. Yorke (1999). Reconstructing the Jacobian from Data with Observational Noise. *Physical Review Letters* 83(7), 1331-1334. doi:10.1103/physrevlett.83.1331 -- Artifacts of observational noise in a Jacobian reconstructed from data (for L16).
- **UzalGrinblatVerdes2011** L. C. Uzal, G. L. Grinblat & P. F. Verdes (2011). Optimal reconstruction of dynamical systems: A noise amplification approach. *Physical Review E* 84(1). doi:10.1103/physreve.84.016223 -- Noise amplification as the measure that compares reconstructions and picks parameters. Preprint arXiv:1205.3196.
- **Yao2012** T. Yao et al. (2012). Estimating the largest Lyapunov exponent and noise level from chaotic time series. *Chaos: An Interdisciplinary Journal of Nonlinear Science* 22(3). doi:10.1063/1.4731800 -- Effect of noise on neighbour distances and on the largest exponent in embedding space.
- **BradleyKantz2015** E. Bradley & H. Kantz (2015). Nonlinear time-series analysis revisited. *Chaos: An Interdisciplinary Journal of Nonlinear Science* 25(9). doi:10.1063/1.4917289 -- Review of nonlinear time-series analysis: reconstruction and Lyapunov exponents. Preprint arXiv:1503.07493.
