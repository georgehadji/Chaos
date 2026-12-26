# Verification report: estimator-comparison

**Accepted by the owner on 2026-12-26, with the promotion of stage 05.** Input: the 9 included rows of `../02-search/output/estimator-comparison-candidates.md`. Tools: `scripts/litmerge.py`, `scripts/bibcheck.py`, `scripts/verify_report.py`, run on a working copy in the session scratch folder because the agent does not write into `data/`.

## Summary

- Fetch failures: 0.
- In `estimator-comparison-verified.bib`: 9 entries, all class verified (Crossref record by DOI).
- Keys follow `conventions.md`; no key clashes with `references.bib`.
- "Verified" covers the bibliographic record. The text behind a claim was read only where the section Texts says so.

## Fixes and notes

- Kugiumtzis2001: ALL-CAPS title lowered. CignettiDeckerStergiou2011: typographic apostrophes replaced.
- FrancaSavi2002 and CignettiDeckerStergiou2011 carry the year of the online version; the DOI of the first names the volume of 2003, and PubMed gives May 2012 for the second.

## Texts

Downloads approved by the owner on 2026-12-26 for five texts. Kept in the session scratch folder.

| Text | Result |
|------|--------|
| Tarnopolski2015 | arXiv version, Sect. 2.1 and 4.1 read. Already in the bibliography |
| Awrejcewicz2018 | PubMed Central version, Sect. 5 and 6 read |
| FrancaSavi2002, CignettiDeckerStergiou2011 | the server refused the automated request (403). Supplied by the owner on 2026-12-26 and read |
| Lega2000 | author version, supplied by the owner on 2026-12-26 and read in full. Already in the bibliography |
| EckmannRuelle1992, Ellner1991 | supplied by the owner on 2026-12-26 and read in full. An automated download of the first was refused by the publisher (403) and stopped at the University of Geneva, whose certificate did not match its address |
| All others | abstract or title only |

What the first two texts say about the study (the others: notes of stage 04):

- Awrejcewicz2018 takes the Benettin method as the reference on the logistic map, two Henon maps, the Roessler and the Lorenz system, all dissipative. Wolf is poorest on the logistic map (0.997 against 0.693) while Rosenstein and Kantz are close there; Kantz is poorest on the Roessler and Lorenz systems. So no ranking holds for all systems. The sections read do not vary added noise.
- Tarnopolski2015 finds that the Wolf estimate on the standard map depends strongly on its input parameters. This supports a rule for the settings that is fixed on other couplings.

## Dropped at verification

- Tarnopolski 2017: the same paper as Tarnopolski2015 in `references.bib`.

## UNVERIFIED

None among the 9. Two undecided papers (Celletti 1999, Wolf and Vastano 1986) are not candidates until their text is read.
