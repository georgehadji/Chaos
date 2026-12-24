# Verification report: embedding

Stage 03. Input: included rows of `../02-search/output/embedding-candidates.md`, one identifier per paper (DOI preferred, else arXiv ID). Tool: `scripts/bibcheck.py` (Crossref, DataCite and arXiv records); every BibTeX field comes from the fetched record (ALL-CAPS names title-cased).

## Summary

- Fetch failures: 0.
- In `embedding-verified.bib`: 30 entries, all class verified (29 by DOI record, 1 by arXiv record).
- Keys follow `conventions.md` (clashes suffixed a, b); none clashes with `references.bib`.

## Fixes and notes

- Takens1981: Entry type and book title set by hand from the same Crossref record (type book-chapter, container titles Lecture Notes in Mathematics and Dynamical Systems and Turbulence, Warwick 1980); the record gives no volume number.
- Parlitz1992: ALL-CAPS title of the record lowered. Accepted by the owner as an exception to the rules at the stage 02 checkpoint, 2026-12-24.
- TsiganisAnastasiadisVarvoglis2000: HTML entity in the journal name removed. Accepted by the owner as an exception at the stage 02 checkpoint, 2026-12-24; whether the text uses delay embedding is still not checked.
- Casdagli1991: Space added in an author's initials.
- Spiewak2026: arXiv preprint; no journal record is linked.
- BaranskiGutmanSpiewak2020: Journal year 2020; the candidate list has the preprint year 2018.
- BaranskiGutmanSpiewak2022: Journal year 2022; the candidate list has the preprint year 2021.
- SmallTse2004: Journal year 2004; the candidate list has the preprint year 2003.
- Pecora2007: Journal year 2007; the candidate list has the preprint year 2006.
- UzalGrinblatVerdes2011: Journal year 2011; the candidate list has 2012, the preprint year.
- Das2019: The candidate list has the preprint arXiv:1706.02595 (2017); the journal record was found on Crossref at stage 03 (same title and authors) and replaces it.

## Dropped at verification

- None.

## UNVERIFIED

None: every included candidate resolved to a fetched record.

## Full texts

The spec of module `embedding` needs equation numbers, so it needs the text of the P1 papers. Nothing was downloaded in this run. Free copies come from the arXiv identifier of the candidate list or from the open-access locations of the OpenAlex record.

Free copy on arXiv: BaranskiGutmanSpiewak2020 (1811.05959, P1), BaranskiGutmanSpiewak2022 (2107.07847), Spiewak2026 (2611.18087, P1), Pecora2007 (nlin/0602048, P1), Tan2023 (2302.03447, P1), Kugiumtzis1996 (comp-gas/9602002), SmallTse2004 (physics/0308114), Das2019 (1706.02595), UzalGrinblatVerdes2011 (1205.3196), BradleyKantz2015 (1503.07493).

Free copy elsewhere, as listed by OpenAlex, not opened: CellucciAlbanoRapp2003 (repository.brynmawr.edu), RosensteinCollinsDeLuca1994 (publisher page).

No free copy found, needed for the spec (P1): Takens1981, SauerYorkeCasdagli1991, KennelBrownAbarbanel1992, Cao1997, RhodesMorari1997, FraserSwinney1986, BuzugPfister1992, Theiler1986, Casdagli1991.

No free copy found, useful (P2): Parlitz1992, AbarbanelKennel1993, FredkinRice1995, HeggerKantz1999, KennelAbarbanel2002, KimEykholtSalas1999, TsiganisAnastasiadisVarvoglis2000, SauerYorke1999, Yao2012.

Method papers of L15 to L18, already in `references.bib`, needed by the later M6 specs: Wolf1985 (free copy listed at hal.science, hal-01654059, not opened); Eckmann1986, Rosenstein1993, Kantz1994 and Lega2000 have no open location in OpenAlex; the arXiv title search for these five was refused twice (HTTP 429), so an arXiv copy is not excluded.
