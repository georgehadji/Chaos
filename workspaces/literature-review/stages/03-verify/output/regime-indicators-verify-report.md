# Verification report: regime-indicators

Stage 03. Input: included rows of `../02-search/output/regime-indicators-candidates.md`, one identifier per paper (DOI preferred, else arXiv ID). Tool: `scripts/bibcheck.py` (Crossref, DataCite and arXiv records); every BibTeX field comes from the fetched record (ALL-CAPS names title-cased).

## Summary

- Fetch failures: 0.
- In `regime-indicators-verified.bib`: 31 entries, all class verified (31 by DOI record, 0 by arXiv record).
- Keys follow `conventions.md` (clashes suffixed a, b); none clashes with `references.bib`.

## Fixes and notes

- Zotos2017b: Key suffixed b by hand: references.bib already holds Zotos2017 for a different paper.
- CincottaGiordano2025: Key and author field rebuilt by hand: the Crossref record gives the names unsplit (given name first).
- MilaniNobiliKnezevic1997: Trailing footnote mark removed from the Crossref title.
- FranklinSoper2014: arXiv API returned HTTP 403; record fetched from DataCite as doi:10.48550/arxiv.1403.5138 (arXiv:1403.5138).
- Doucette2026a: Zenodo record (DataCite), not peer reviewed; included by the owner at the stage 02 checkpoint, 2026-11-24.
- Doucette2026b: Zenodo record (DataCite), not peer reviewed; included by the owner at the stage 02 checkpoint, 2026-11-24.
- Cubrovic2004: Record year 2004 (IAU proceedings); the arXiv preprint astro-ph/0501004 is dated 2005.

## Dropped at verification

- GoudaTsuchiyaKonishi2006 (doi:10.1007/bfb0058095): kept as UNVERIFIED by the owner at the checkpoint, 2026-12-02 ("Keep as UNVERIFIED"); see UNVERIFIED below

## UNVERIFIED

- Gouda, Tsuchiya & Konishi, "Lyapunov analysis of stable chaos in self-gravitating many body systems", doi:10.1007/bfb0058095, chapter of Ergodic Concepts in Stellar Dynamics (Lecture Notes in Physics, ISBN 354057929X), pp. 100-104. What failed: the Crossref record gives no publication date (`issued` is empty; 2006 is the deposit date), so the year is not confirmed; the sense of "stable chaos" was not checked. Not in the .bib; must not be cited. Kept as UNVERIFIED by the owner, 2026-12-02 ("Keep as UNVERIFIED"); stage 05 lists it in `unverified.md`.
