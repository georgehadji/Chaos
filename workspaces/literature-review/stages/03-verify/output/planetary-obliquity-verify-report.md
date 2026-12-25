# Verification report: planetary-obliquity

Stage 03, 2026-12-26; accepted by the owner at the checkpoint, 2026-12-26 ("Αποδέχομαι"). Input: the 25 included rows of `../02-search/output/planetary-obliquity-candidates.md`. Tools: `scripts/litmerge.py`, `scripts/bibcheck.py`, `scripts/verify_report.py`, run on a working copy in the session scratch folder because the agent does not write into `data/`.

## Summary

- Fetch failures: 0.
- In `planetary-obliquity-verified.bib`: 25 entries. 22 are class verified (Crossref record by DOI), 3 are class verified-secondary (no DOI).
- Keys follow `conventions.md`; no key and no title clashes with `references.bib`.
- "Verified" covers the bibliographic record. The text behind a claim was read only where the section Texts says so.

## Entries without a DOI

Each was confirmed by its OpenAlex record, its ADS record (now shown on the SciX site) and the reference list of at least one other paper in Crossref.

| Key | Reference list that names it (volume, first page, year) |
|---|---|
| NerondeSurgyLaskar1997 | Laskar2004a, Laskar2004b, SaillenfestLaskarBoue2019 |
| LaskarJoutelBoudin1993 | Laskar2004a, Laskar2011, Laskar2004b, SaillenfestLaskarBoue2019 |
| Simon1994 | CapitaineWallaceChapront2003 |

NerondeSurgyLaskar1997: OpenAlex gives 1995 and volume 27; ADS and the reference lists give 1997 and volume 318, which are used.

## Fixes and notes

- LiBatygin2014a, LiBatygin2014b: ALL-CAPS titles lowered. HTML entity in the journal name of the Astronomy & Astrophysics entries replaced.
- ZeebeKocken2025: journal year 2025; the candidate list has 2024.
- Laskar2004a is La2004 for the Earth, Laskar2004b the paper on Mars.
- Quinn, Williams and Zeebe entries: the record gives the first page or the article number only.
- NerondeSurgyLaskar1997 and other entries keep the capital letters and accents of their record in the names; keys are ASCII.

## Texts

- Read: LaskarJoutelRobutel1993 in full; LaskarRobutel1993 and NerondeSurgyLaskar1997 in part (owner's copies); Laskar2004a in part (sections on the quasiperiodic approximation).
- Vaillant2019: read in part (Sects. 1, 2.2 and 6). BoueLaskar2006: abstract and publisher's preview, supplied by the owner.
- Abstract only: QuinnTremaineDuncan1991, Simon1994, CapitaineWallaceChapront2003, SaillenfestLaskarBoue2019, LaskarJoutelBoudin1993, Laskar2011, Zeebe2022, ZeebeKocken2025, LissauerBarnesChambers2012, LiBatygin2014a, LiBatygin2014b, EdvardssonKarlssonEngholm2002, ToumaWisdom1993, GurinaSalin2019.
- Title only, no abstract found: Kinoshita1977, Williams1994, Ward1982, TomasellaMarzariVanzani1996, Laskar2004b. What the candidate list expects from them is not confirmed. SciX and the journal site answered direct requests with a human verification page; no further attempt was made there. The ADS records of the three entries without a DOI and the text of Laskar2004a had been read through a page-reading service in the same step.

## Findings for the study

1. **Forcing for the future exists.** Laskar2004a, Eq. (26) and Table 5: the inclination variable sin(i/2) exp(i Omega) of the Earth, relative to the fixed ecliptic and equinox J2000, as 24 quasiperiodic terms, fitted from -15 to +5 Myr; Eq. (25) and Table 4: the eccentricity variable as 26 terms. This gives p, q and e for the first 1 Myr of the future, so the range of 15 to 32 deg in 1 Myr can be a numeric target. D147 made it qualitative because no such source was known. The accuracy of the truncated series is still to be checked against La2010 on the past.
2. **The La2004 data files do not give p and q.** The README on the IMCCE site lists time, eccentricity, obliquity and the longitude of perihelion.
3. **La2010 files.** The README defines q = sin(i/2) cos(Omega), p = sin(i/2) sin(Omega) in the invariant reference frame, step 1000 years in the files ending in `3L`. The series of Laskar2004a are in the J2000 ecliptic frame, so a comparison needs the rotation between the two frames.
4. **Two sources limit the 1993 result** (abstracts only): LissauerBarnesChambers2012 and LiBatygin2014a, see the candidate list.
5. Vaillant2019 (added by the owner after the checkpoint, 2026-12-26) defines the frequency diffusion of a spin axis on a chaotic orbit; no source found gives a numeric threshold.

## Data files

Nothing was downloaded. Source of the La2010 files: https://ssp.imcce.fr/insola/earth/online/earth/La2010/index.html, revision 08 March 2011, opened 2026-12-26; `La2010a_alkhqp3L.dat` is 22250000 bytes. The page names Laskar2011 as the reference; no condition of use was seen on the pages read. The SHA-256 is recorded at the download.

## Dropped at verification

- None.

## UNVERIFIED

None: every included candidate resolved to a fetched or secondary record.

## Full texts needed for the spec

- Supplied by the owner: LaskarJoutelRobutel1993, LaskarRobutel1993, NerondeSurgyLaskar1997, Vaillant2019.
- Free copy listed, not downloaded: Laskar2011 (arXiv:1103.1084), LiBatygin2014a (arXiv:1404.7505), Zeebe2022 (arXiv:2207.04006), SaillenfestLaskarBoue2019 (arXiv:1901.02831), Laskar2004b (hal.science, hal-00000860), Laskar2004a and CapitaineWallaceChapront2003 (journal site).
- P1 without a free copy found: Kinoshita1977, BoueLaskar2006, LissauerBarnesChambers2012, QuinnTremaineDuncan1991. Simon1994 and LaskarJoutelBoudin1993: ADS may have a scan, not checked.
