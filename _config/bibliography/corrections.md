# Bibliography: Corrections to the seed list

Layer 3, canonical. Annotated entries; records in `references.bib`.

- Panichi, Gozdziewski & Turchetti 2017: MNRAS 468, 469 (not CNSNS).
- Lega et al. 2000 LCE paper: authors are Lega, Penna, Froeschle, Celletti (IJBC 10, 2791), not Lega-Guzzo-Froeschle.
- 'Maffione 2011' is three distinct papers: CeMDA 111, 285 (comparison on maps; = arXiv:1108.2196); IJNLM 46, 23 (MEGNO tests); and the 'variational chaos indicators vs ODE integrators' paper is Darriba, Maffione, Cincotta, Giordano, IJBC 22 (2012) 1230033.
- Fouchard et al. 2002 (CeMDA 83, 205) is FLI vs periodic orbits (introduces OFLI), not FLI vs MEGNO; the FLI-MEGNO analytic paper is Mestre, Cincotta & Giordano 2011, MNRAS 414, L100.
- Mogavero & Laskar 'A&A 2022' long-term inner-planet paper is 2021 (A&A 655, A1); the 2022 A&A item is L3 (origin of chaos).
- Barrio 2005 OFLI2 is 'Sensitivity tools vs. Poincare sections', Chaos Solitons Fractals 25, 711.
- Pihajoki: CeMDA 121 (online 2014, vol 2015); Tao 2016: PRE 94, 043303; Rein & Spiegel IAS15: MNRAS 446 (online Nov 2014, vol Jan 2015).
- Skokos 2010 LCE review is Lect. Notes Phys. 790, 63-135 (arXiv:0811.0882).
- Rein, Dey & Tamayo 2025 arXiv:2507.04987 is actually Rein, Brown & Kanda 2025, OJAp 8 (ReinBrownKanda2025).
- Batygin & Laughlin 2008 abstract has no '~1%' figure (that figure is Laskar & Gastineau 2009, quoted by Zeebe 2015).
- Greene & Kim 1989 (Physica D 36, 83) is a metric-tensor paper, not obviously SVD.
- Kovacs arXiv:2607.13629 = Universe 12(7), 203; Hernandez arXiv:2603.24456 = ApJ 1005, 25; Bazzani et al. arXiv:2304.08340 = PRE 107, 064209.
- Crossref record doi:10.1017/s0252921100072572 spells the first author 'Efthymioulos'; corrected to Efthymiopoulos (EfthymiopoulosContopoulosVoglis1999), matching the same author's 1997 record (literature-review run standard-map-stickiness, 2026-10-12).
- DatserisDiakonosSchmelcher2015 Eqs. (7), (8) p.15: the printed eigenvector components of the fixed point (0, 0) are in (p, theta) order, not (theta, p); the printed stable formula agrees with the derived one only at k = 1. Benchmarks row "Eigenvectors of the fixed point (0,0)" corrected (module-build standard-map spec, 2026-10-13).
- ContopoulosHarsoula2008 pp.4-5: island centre O1 at K = 5 is a period-2 point and the 4/9 orbit point P1 has period 18; benchmarks row "Island centre and unstable 4/9 orbit point" now says so (checked numerically, standard-map spec, 2026-10-13).
- Catalog lyapunov.md L5b: Geist1990 Eqs. (17), (18) p.6 name H1 and H2 as the treppen and diagonal iteration paths of the same Householder reduction; the augmented form (A-4), (A-5) p.18 returns Q explicitly, so "H2 avoids forming Q" was wrong (lyap-householder-qr spec, 2026-10-13).
- Catalog lyapunov.md L6: Geist1990 has no Givens method; Givens rotations are in Householder1958 p.2 and DanielGragg1976 Sect. 3 (lyap-householder-qr spec, 2026-10-13).
- Catalog lyapunov.md L8: the Toda chain in Geist1990 p.10 is 29-dimensional, not 31 (Batch B spec review, 2026-10-13).
- Daquin & Kovacs arXiv:2510.19042 (DaquinKovacs2025) = Eur. Phys. J. Spec. Top. (online 2026-02-14), doi:10.1140/epjs/s11734-026-02183-4; Crossref has no volume or pages yet; the key keeps its arXiv year (owner, 2026-10-22).
- Simo2014: the published version is Discrete Contin. Dyn. Syst. 34(12), 5135-5164 (2014), doi:10.3934/dcds.2014.34.5135; the entry was grey literature (verified-secondary, no DOI) and also listed in unverified.md. Now verified; removed from unverified.md (literature-review run indicators-addenda, 2026-10-30).
- LopezGarrido2024 renamed JimenezLopezGarciaGarrido2025: the arXiv entry (2407.18831) stored the family names cut ('Lopez, Javier Jimenez', 'Garrido, Victor Jose Garcia'), so the key broke the key format; replaced by the journal record Chaos Solitons Fractals 191, 115876 (2025), doi:10.1016/j.chaos.2024.115876, arXiv ID kept as eprint. Earlier literature-review logs keep the old key (indicators-addenda, 2026-10-30).
- benchmarks.md, Cubrovic2004 5:3 row: the analytic T_L is 1.9 to 2.2 kyr (Table 1, p.5), not 1.9 to 2.9; misread from the page image. The other Table 1 values in the per-paper notes were checked against the PDF text layer and agree (2026-12-29).
