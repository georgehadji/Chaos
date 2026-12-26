# Notes: estimator-comparison

**Accepted by the owner on 2026-12-26, with the promotion of stage 05.** Covers the seven texts read so far. Lega2000 is the author version dated 21 January 2000 (24 pages), cited by its page numbers; the published pages may differ. CignettiDeckerStergiou2011 is the manuscript of the repository. The other entries of the topic, and Yao2012, SauerYorke1999 and Kantz1994, are not read.

## Per-paper annotations

- **Lega2000: the nearest prior art, on the same map as the study.** Six orbits, one each: standard map with coupling 0.3 (torus), 1.3 (island), 0.9 and 1.5 (weak chaos), 10 (strong chaos), and the Henon map (p.3, Fig. 1). Series of 1000 samples of one coordinate, embedding dimension 2, growth over 2 steps (pp.6, 7). Reference: two nearby orbits with renormalisation. Estimators: mean growth of all pairs closer than a threshold, mean growth of nearest neighbours (the idea of Rosenstein without the fitted slope), and a mixed method of the authors. Wolf, Kantz and Eckmann-Ruelle are described or cited, not run. Result: nearest neighbours are good for strong chaos and regular orbits, and far too high in weak chaos (Table 1). The authors explain it by the angle between the distance vector and the tangent vector (pp.8, 9). Noise is varied for every method (Sect. 5, Fig. 5), but the error shown is the difference from the estimate on the clean series, not from the reference. Series length, starting point and settings are not varied systematically; there are no error rates and no surrogates.
- **FrancaSavi2002: three of the four estimators under noise, on a dissipative system.** Pendulum with viscous damping and harmonic forcing (Eq. 1), one periodic and one chaotic signal, noise of 5 and 10 percent of the largest amplitude. Methods: Wolf, Kantz, Rosenstein, and Sano-Sawada, which belongs to the Jacobian family of L16. Kantz and Rosenstein stay near the reference with noise. Wolf calls the noisy periodic signal chaotic at the first setting, is too high on the chaotic one, and improves only with settings chosen by the known answer. Sano-Sawada is ten times too low without noise and turns negative with noise. The authors note that the choice of parameters is hard without a reference value (Sect. 5).
- **CignettiDeckerStergiou2011: series length for Wolf and Rosenstein, on a dissipative system.** Lorenz series of 500, 1000, 2000 and 4000 samples, no noise. Wolf comes out too high and Rosenstein too low; both improve with length, to an error of about 1 percent at 4000 samples and a proper reconstruction. The size of the error on small sets is about equal.
- **Awrejcewicz2018: four methods against Benettin, on dissipative systems.** See the report of stage 03. No ranking holds for all systems.
- **Tarnopolski2015: Wolf on the standard map depends strongly on its input parameters** (Sect. 4.1). See the report of stage 03.
- **EckmannRuelle1992: a lower bound for the length of a series, without noise.** To follow the divergence of orbits one needs neighbours within a radius r much smaller than the attractor diameter D. With dimension d and ratio rho = r/D this asks for log N > d log(1/rho) (Eq. 4' and the line after it, p.187), about the square of the number needed for the correlation dimension. The bound contains neither the exponent nor the noise level; the text only says that long series of high quality are needed (p.187). No numerical test. The paper also recalls the check on a series in random order, there for the dimension (p.186), as the study does for M.
- **Ellner1991: rates of convergence for a Jacobian estimate, with noise in the dynamics.** The Jacobians come from nonparametric regression in place of the linear fit of Eckmann and Ruelle, and the exponent from blocks of the series. The error falls as a power of N with an exponent between 0 and 0.5 (p.358; Eq. 4.6, p.361). Part of this is a heuristic argument, which the authors call a conjecture (p.359). Measurement noise is assumed small enough to neglect (p.358), so the paper says nothing on the noise of the study. The rate contains no Lyapunov exponent. Tested on the Henon map and a discrete Mackey-Glass map, both dissipative.

## Located values

| Quantity | Value | Conditions | Source |
|----------|-------|------------|--------|
| Exponent, reference and nearest neighbours | 0.306 and 0.822 | standard map, coupling 1.5, one orbit, 1000 samples, delay vectors | Lega2000, Table 1, p.9 |
| Same | 0.143 and 0.516 | coupling 0.9, weak chaos | Lega2000, Table 1, p.9 |
| Same | 1.645 and 1.675 | coupling 10 | Lega2000, Table 1, p.9 |
| Same, mixed method of the authors | 0.306 and 0.350 | coupling 1.5 | Lega2000, Table 2, p.11 |
| Pair average on a torus | about 0.2, expected 0.005 | coupling 0.3 | Lega2000, p.8, Fig. 3a |
| Reference; Kantz; Rosenstein | 0.16; 0.184; 0.201 | chaotic pendulum, clean | FrancaSavi2002, Sect. 4.2, Fig. 10 |
| Kantz; Rosenstein | 0.202; 0.185 | same, with noise of 5 and 10 percent | FrancaSavi2002, Sect. 4.2, Fig. 11 |
| Wolf | 0.39 | same, clean, 30 000 samples, first setting | FrancaSavi2002, Sect. 4.1, Fig. 8 |
| Sano-Sawada | 0.016 | same, clean, 70 100 samples | FrancaSavi2002, Sect. 4.3, Fig. 14 |
| Jacobian estimate, mean and standard deviation over 20 trials | 0.416 and 0.0148 at N = 500; 0.420 and 0.0102 at N = 1000; correct value 0.418 | Henon map, no noise, local splines | Ellner1991, Sect. 5, p.362 |

## What this means for study `time-series-estimators`

| Hypothesis | Precedent | What is left |
|------------|-----------|--------------|
| H1, clean accuracy | Lega2000 for one of the four ideas on six orbits; Awrejcewicz2018 on dissipative systems | a test of a known claim with a sample of orbits, all four estimators and settings fixed on other couplings |
| H2, Kantz best under noise | FrancaSavi2002: Kantz and Rosenstein robust, Wolf and the Jacobian family not | the same claim on a conservative map, against the true exponent |
| H3, range number | in part. In dimension 2 the bound of EckmannRuelle1992 gives the clean distance scale N^(-1/2), which is the clean part of delta. Neither text combines length, measurement noise and exponent in one number or tests such a number as a predictor | the combination and its test on orbits. Ellner1991 gives a rate without the exponent, which is close to the rival rule "delta alone" of H3; so the Jacobian method may well not follow A |
| H4a, false exponents | Lega2000 (torus, pair average); FrancaSavi2002 (noisy periodic signal, Wolf) | error rates on regular orbits and on surrogates |
| H4b, label with surrogates | none in the texts read. Ikeguchi, Tanaka and Kugiumtzis are unread | possibly new on a conservative map, open until those three are read |

The stop rule of the search plan asks for one paper that varies noise and series length on a conservative system. Lega2000 varies noise only, so the rule is not met in the letter, but it is close and the owner decides.

## Open questions

1. Why nearest neighbours fail in weak chaos: Lega2000 blames the direction of the distance vectors over the first 2 steps. The range rule of the study starts after the overlap of the delay vectors and fits a slope, so it may avoid part of this error. The study can test it, it does not assume it.
2. The three sources on H4b, above.
