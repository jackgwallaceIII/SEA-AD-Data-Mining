# validation.csv

- **Source:** `s3://sea-ad-single-cell-profiling/DREAM/validation.csv`
- **Size:** 100 B (100 bytes)
- **Format (from the bytes):** text (extension .csv)
- **SHA-256:** `8900876291d6f8ed72969cdb5c48f94f90b3e7c778aec9e648c0a70ca6bbfa1d`
- **Integrity:** DIFFERS from the ledger
- **Status:** inspected
- **WARNING:** SHA-256 differs from the one recorded at download: the file was changed after it was verified. Re-download with --force.

## Shape: 0 rows × 11 columns

**Donor-level levels withheld:** this file holds 0 donor(s) (column `Donor ID`), fewer than 5, so a column with that few values could be a person's own data (sex, APOE, Braak …). Levels hidden in 9 column(s); columns that vary between cells (cell types) are still shown. Use the pooled region table for levels across donors.

**10 column(s) with values withheld:** `Donor ID`, `Thal`, `Braak`, `CERAD`, `ADNC`, `LATE`, `Highest Lewy Body Disease`, `Cognitive Status`, `percent 6e10 positiv`, `Unnamed: 0`

| column | type | missing | distinct | levels |
|---|---|---:|---:|---|
|  | empty | 0 | 0 |  |
| Donor ID | text | 0 | 0 | *withheld: identifier-like column name* |
| Thal | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| Braak | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| CERAD | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| ADNC | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| LATE | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| Highest Lewy Body Disease | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| Cognitive Status | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| percent 6e10 positiv | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |
| Unnamed: 0 | text | 0 | 0 | *withheld: only 0 donor(s) in this file: levels would be personal values* |

### How to read this
- *distinct* is the number of different values in the column; levels are listed only for text/category columns with ≤ 30 of them.
- Levels are the possible values only — how many rows carry each is not shown.
- *missing* counts rows (cells), not donors: one donor with no value for a field adds all of their cells.
- Identifier columns (donor, barcode, sample, library …) never show values, even when they have few.
- *type* is inferred from the text (CSV stores no types); 'text' may hide numbers written inconsistently.
