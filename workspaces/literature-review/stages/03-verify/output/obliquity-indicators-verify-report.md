# Verification report: obliquity-indicators

Stage 03, 2026-12-26; accepted by the owner at the checkpoint, 2026-12-26 ("Εγκρίνω"). Input: the 15 included rows of `../02-search/output/obliquity-indicators-candidates.md`. Tools: `scripts/litmerge.py`, `scripts/bibcheck.py`, `scripts/verify_report.py`, run on a working copy in the session scratch folder because the agent does not write into `data/`.

## Summary

- Fetch failures: 0.
- In `obliquity-indicators-verified.bib`: 15 entries, all class verified (Crossref record by DOI).
- Keys follow `conventions.md`; no key clashes with `references.bib`.
- "Verified" covers the bibliographic record. The text behind a claim was read only where the section Texts says so.

## Fixes and notes

- Breiter2005, WoudenbergHelmi2025: HTML entity in the journal name replaced.
- EdvardssonKarlsson2008: ALL-CAPS title lowered.
- LopezPina2016: article number 244309 added from the same record.
- WoudenbergHelmi2025: the published title has no "On" at the start; the candidate list has the title of the arXiv version.
- PriceWhelan2015 and DeSaedeleerCrucifixWieczorek2012 carry the year of the online version; the printed issues are of January 2016 and January 2013.

## Texts

- Read in part: StorchAndersonLai2014 (arXiv version, the passages on the Lyapunov time and the nearby trajectory).
- Abstract only: all others.

## Dropped at verification

- None.

## UNVERIFIED

- None among the 15. doi:10.1007/s10569-022-10077-5 (Podvigina and Krasilnikov 2022) is not a candidate: the record exists, has no abstract, and the page of the publisher returned an error on two tries.
