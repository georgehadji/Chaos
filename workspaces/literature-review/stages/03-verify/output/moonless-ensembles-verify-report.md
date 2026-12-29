# Verification report: moonless-ensembles

Stage 03, 2026-12-29. Input: the 5 included rows of `../02-search/output/moonless-ensembles-candidates.md`, approved by the owner on 2026-12-29 ("Yes, approve"). Tools: `scripts/bibcheck.py` and `scripts/verify_report.py`, run on a working copy in the session scratch folder. The identifier list was written by hand: `scripts/litmerge.py` expects a column "sources" that the candidate table does not have.

## Summary

- Fetch failures: 0.
- In `moonless-ensembles-verified.bib`: 5 entries, all class verified (4 Crossref records, 1 DataCite record).
- Keys follow `conventions.md`; none clashes with `references.bib`.

## Fixes and notes

- ZeebeLantink2024: markup in the title replaced by "g2 - g5".
- BrownRein2020b: the DataCite record holds the family names only in a form that the script read as "Brown, Brown and Rein, Rein". The first names come from BrownRein2020a, the paper that the data set belongs to according to the same record.

## Texts

Read by one subagent per task in the arXiv version, not in the journal version. The main numbers below were then searched again in the same pages.

- **BrownRein2020a**: read for the design (stage 02).
- **BrownRein2020b**: record read. No file of the panel was opened.
- **ZeebeLantink2024** (arXiv v1, full text): 64 solutions to -3.5 Gyr that differ in the initial position of the Earth by at most about 1e-12 au (Sect. II.2). In about 40 percent of them g2 - g5 becomes unstable during a resonance of (g1 - g2) + (s1 - s2), on time scales of 1e8 to 1e9 years (Sect. III.1). No solution has an eccentricity of Mercury above about 0.4 (Sect. III.3). No result on the obliquity and no case without the Moon. The text does not say which quantities the files hold; that comes from the data page of the author.
- **BrownRein2023** (arXiv v1, full text): 1280 runs of up to 12.5 Gyr from the same initial state, with relativity falling linearly to zero over 0.1 to 12.5 Gyr (Sect. 3). 1072 become unstable, all by an encounter or collision of Mercury and Venus; 175 of them while some relativity is left (Sect. 3.3). The solar oblateness, moons and tides are neglected (Sect. 3.1). Relativity lowers the share of instability within 5 Gyr by a factor of 60 (abstract); the value is taken from earlier work, and no run of the paper keeps relativity constant.
- **Kreyche2020** (arXiv v2, full text): an invented system of the Sun, Jupiter and a moonless planet with the mass of the Earth and the Moon, 100 Myr, obliquities from 90 to 180 deg. On a circular orbit every case stays within about 6 deg. At an initial eccentricity of 0.1, 0.3 and 0.5 the shares are 99.2, 94.7 and 75.9 percent (Sect. IV.2). The largest change is 35.24 deg, at 0.5 (Sect. IV.3). The Earth itself is not treated.

## Consequences for study moonless-obliquity-gyr

- No source changes the question or a decision rule. None gives a probability or a crossing time of the obliquity over an ensemble of orbits.
- The spread of the secular frequencies between solutions is real over Gyr: in ZeebeLantink2024 a line that was held to be stable breaks up in about 40 percent of the solutions. This supports the use of an ensemble.
- The runs of the panel keep relativity constant, so the instabilities of BrownRein2023 do not apply to them.

## Dropped at verification

- None.

## UNVERIFIED

None.
