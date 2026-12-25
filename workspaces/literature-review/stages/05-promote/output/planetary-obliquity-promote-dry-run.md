# Dry run: planetary-obliquity

Stage 05 (promote), 2026-12-26. Proposed writes into `/_config/`; nothing is applied before approval.

- `_config/bibliography/references.bib`: +25 entries from `../../03-verify/output/planetary-obliquity-verified.bib` (`promote.py`, no duplicate key or DOI).
- `_config/bibliography/benchmarks.md`: +19 rows, the table of `../../04-synthesize/output/planetary-obliquity-notes.md` (`promote.py`).
- `_config/bibliography/unverified.md`: no change.
- `_config/bibliography/solar-system.md`: the section below, appended.
- `_config/catalogs/systems.md`, row F8, reference column:
  - old: pending (topic planetary-obliquity)
  - new: LaskarJoutelRobutel1993, LaskarRobutel1993, NerondeSurgyLaskar1997, Laskar2004a, Laskar2011

## Section to append

## Obliquity and precession of the Earth

From the literature run `planetary-obliquity` (2026-12-26), for module `spin-precession` and study `moon-obliquity` (D146, D147). Each note says how far the source was read.

### Model and constants

- **LaskarJoutelRobutel1993** J. Laskar, F. Joutel & P. Robutel (1993). Stabilization of the Earth's obliquity by the Moon. *Nature* 361(6413), 615-617. doi:10.1038/361615a0 -- Averaged precession model of the Earth with the lunar terms, Eqs. (1) to (4), and frequency analysis over 18 Myr: chaotic zone from about 60 to 90 deg with the Moon, from near 0 to 80 or 85 deg without it at faster spin. The sign in the printed Eq. (2) disagrees with the Hamiltonian, Eq. (3). Full text read.
- **LaskarRobutel1993** J. Laskar & P. Robutel (1993). The chaotic obliquity of the planets. *Nature* 361(6413), 608-612. doi:10.1038/361608a0 -- Companion paper for all planets: vector form, Eq. (2) of Box 1, p. 609, numerical settings, p. 608, and the map of chaos over obliquity and precession constant, Fig. 5, p. 611. No formula or threshold for the diffusion. Full text read.
- **NerondeSurgyLaskar1997** O. Néron de Surgy & J. Laskar (1997). On the long term evolution of the spin of the Earth. *Astronomy & Astrophysics* 318, 975-989. No DOI; ADS bibcode 1997A&A...318..975N [verified-secondary] -- Same conservative model plus tides; equations of motion with the correct sign, p. 978, and the precession constant as a solar plus a lunar term, Eq. (1), p. 978. Full text read, tidal equations only skimmed.
- **BoueLaskar2006** G. Boué & J. Laskar (2006). Precession of a planet with a satellite. *Icarus* 185(2), 312-330. doi:10.1016/j.icarus.2006.07.019 -- Averaged problem of a star, a planet and a satellite in vector form, system (51); integrable. The satellite acts through its own orbit normal. Abstract and publisher preview only.
- **Kinoshita1977** H. Kinoshita (1977). Theory of the rotation of the rigid earth. *Celestial Mechanics* 15(3), 277-326. doi:10.1007/bf01228425 -- Expected to hold the rigid-Earth theory behind the precession terms of the 1993 model. Title only.
- **Williams1994** J. G. Williams (1994). Contributions to the Earth's obliquity rate, precession, and nutation. *The Astronomical Journal* 108, 711. doi:10.1086/117108 -- Expected to hold contributions to the rates of obliquity and precession. Title only.
- **CapitaineWallaceChapront2003** N. Capitaine, P. T. Wallace & J. Chapront (2003). Expressions for IAU 2000 precession quantities. *Astronomy & Astrophysics* 412(2), 567-586. doi:10.1051/0004-6361:20031539 -- Expressions consistent with the IAU 2000 precession, model P03; candidate source for the motion of the ecliptic pole at J2000. Abstract only.
- **Simon1994** J. L. Simon et al. (1994). Numerical expressions for precession formulae and mean elements for the Moon and the planets. *Astronomy & Astrophysics* 282, 663-683. No DOI; ADS bibcode 1994A&A...282..663S [verified-secondary] -- Candidate source for the motion of the ecliptic at J2000. Not read.

### Orbital solutions used as forcing

- **Laskar2004a** J. Laskar et al. (2004). A long-term numerical solution for the insolation quantities of the Earth. *Astronomy & Astrophysics* 428(1), 261-285. doi:10.1051/0004-6361:20041335 -- La2004. Quasiperiodic series for z (Eq. 25, Table 4) and zeta (Eq. 26, Table 5), ecliptic and equinox J2000, fitted over -15 to +5 Myr: gives p, q and e for the future. Extracted text read, figures not.
- **Laskar2011** J. Laskar, A. Fienga, M. Gastineau & H. Manche (2011). La2010: a new orbital solution for the long-term motion of the Earth. *Astronomy & Astrophysics* 532, A89. doi:10.1051/0004-6361/201116836 -- La2010, variants a to d; valid over about 50 Myr. The paper does not state the rotation from its reference plane to J2000. Extracted text read, figures not.
- **Zeebe2022** R. E. Zeebe (2022). Reduced Variations in Earth’s and Mars’ Orbital Inclination and Earth’s Obliquity from 58 to 48 Myr ago due to Solar System Chaos. *The Astronomical Journal* 164(3), 107. doi:10.3847/1538-3881/ac80f8 -- Solution ZB18a and an integration of the spin vector, Eq. (1), with a full table of constants, Table 1. Eq. (10) as printed repeats the eccentricity factor of Eq. (3). Full text read.
- **ZeebeKocken2025** R. E. Zeebe & I. J. Kocken (2025). Applying astronomical solutions and Milanković forcing in the Earth sciences. *Earth-Science Reviews* 261, 104959. doi:10.1016/j.earscirev.2024.104959 -- Review of current and outdated astronomical solutions with their valid time spans. Abstract only.
- **QuinnTremaineDuncan1991** T. R. Quinn, S. Tremaine & M. Duncan (1991). A three million year integration of the earth's orbit. *The Astronomical Journal* 101, 2287. doi:10.1086/115850 -- Integration of the nine planets and of the spin axis of the Earth over 3.05 Myr into the past. Abstract only.
- **LaskarJoutelBoudin1993** J. Laskar, F. Joutel & F. Boudin (1993). Orbital, precessional, and insolation quantities for the Earth from -20 Myr to +10 Myr. *Astronomy & Astrophysics* 270, 522-533. No DOI; ADS bibcode 1993A&A...270..522L [verified-secondary] -- Insolation quantities of the Earth from -20 to +10 Myr, the published form of the orbit behind the 1993 papers. Not read.

### Chaotic zones and frequency diffusion

- **LissauerBarnesChambers2012** J. J. Lissauer, J. W. Barnes & J. E. Chambers (2012). Obliquity variations of a moonless Earth. *Icarus* 217(1), 77-87. doi:10.1016/j.icarus.2011.10.013 -- Earths without a Moon for up to 4 Gyr: ranges typically 20 to 25 deg wide over hundreds of Myr, none above 65 % of the range suggested by frequency maps. Abstract only.
- **LiBatygin2014a** G. Li & K. Batygin (2014). On the spin-axis dynamics of a moonless Earth. *The Astrophysical Journal* 790(1), 69. doi:10.1088/0004-637x/790/1/69 -- Without the Moon: two strongly chaotic parts, 0 to 45 and 65 to 85 deg, joined by a weak bridge crossed in about 2 Gyr (order of magnitude). Forcing strictly periodic. Full text read.
- **LiBatygin2014b** G. Li & K. Batygin (2014). Pre-Late Heavy Bombardment evolution of the Earth's obliquity. *The Astrophysical Journal* 795(1), 67. doi:10.1088/0004-637x/795/1/67 -- With the Moon over 600 Myr: obliquity nearly constant below 80 deg, strong variation from 80 to 90 deg. Full text read.
- **SaillenfestLaskarBoue2019** M. Saillenfest, J. Laskar & G. Boué (2019). Secular spin-axis dynamics of exoplanets. *Astronomy & Astrophysics* 623, A4. doi:10.1051/0004-6361/201834344 -- Analytic widths of secular spin-orbit resonances to order 3 and chaos by overlap; Eqs. (24) and (26) give the edges of an island. Full text read, later appendices skipped.
- **Vaillant2019** T. Vaillant, J. Laskar, N. Rambaux & M. Gastineau (2019). Long-term orbital and rotational motions of Ceres and Vesta. *Astronomy & Astrophysics* 622, A95. doi:10.1051/0004-6361/201833342 -- Ceres and Vesta: frequency diffusion sigma = |(f1 - f2)/f1| over two windows of 20 Myr on a chaotic orbit, and a rule for picking the precession frequency near a nodal resonance, Sect. 6. No threshold. Sects. 1, 2.2 and 6 read.
- **Laskar2004b** J. Laskar et al. (2004). Long term evolution and chaotic diffusion of the insolation quantities of Mars. *Icarus* 170(2), 343-364. doi:10.1016/j.icarus.2004.04.005 -- Expected to hold the chaotic diffusion of the obliquity of Mars on a chaotic orbit. Title only.
- **ToumaWisdom1993** J. Touma & J. Wisdom (1993). The Chaotic Obliquity of Mars. *Science* 259(5099), 1294-1297. doi:10.1126/science.259.5099.1294 -- Independent integration of the chaotic obliquity of Mars. Abstract only.
- **Ward1982** W. R. Ward (1982). Comments on the long-term stability of the Earth's obliquity. *Icarus* 50(2-3), 444-448. doi:10.1016/0019-1035(82)90134-8 -- Expected to hold early comments on the long-term stability of the obliquity of the Earth. Title only.
- **EdvardssonKarlssonEngholm2002** S. Edvardsson, K. G. Karlsson & M. Engholm (2002). Accurate spin axes and solar system dynamics: Climatic variations for the Earth and Mars. *Astronomy & Astrophysics* 384(2), 689-701. doi:10.1051/0004-6361:20020029 -- Integration over 2 Myr with the Moon, which stabilises the obliquity. Abstract only.
- **TomasellaMarzariVanzani1996** L. Tomasella, F. Marzari & V. Vanzani (1996). Evolution of the Earth obliquity after the tidal expansion of the Moon orbit. *Planetary and Space Science* 44(5), 427-430. doi:10.1016/0032-0633(95)00157-3 -- Obliquity of the Earth after the tidal expansion of the lunar orbit. Title only.
- **GurinaSalin2019** T. Gurina & V. Salin (2019). Climate Vibrations and Chaotic Behavior of Earth’s Inclination in the Laskar’s Model of a Moonless Earth. *EPJ Web of Conferences* 224, 03009. doi:10.1051/epjconf/201922403009 -- The moonless 1993 model with four Fourier terms. Abstract only.
