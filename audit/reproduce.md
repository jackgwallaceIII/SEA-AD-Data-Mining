# Reproducing the 19 defects

Companion to `audit/sea-ad-audit.pdf`. Audited at commit `0bb8315`, 24 Dec 2026.
**No source file was modified by the audit.** Every command below is read-only
unless it says otherwise.

## Setup

The repo's own deps are needed (the ambient Python in a fresh container has no
`botocore`, which makes 9 tests error for reasons unrelated to any defect here):

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements-lock.txt
```

Baseline — this should pass before you start:

```bash
.venv/bin/python -m unittest discover -s tests -t tests
```

Expected: `Ran 419 tests ... OK (skipped=19)`, about 1 second. All 19 defects
below slip past this suite.

Throughout, `PY=.venv/bin/python`.

---

## HIGH

### A1 — a donor ID is printed as a column name (`scripts/xlsx.py`, `read_sheet`)

**FIXED** — see "Fix for A1" below. To see the original failure, stash the fix
first (`git stash`), run the recipe, then `git stash pop`.

Build a workbook whose real header row has blank cells (an unnamed index column
and a spacer — both common in the SEA-AD website workbooks). The repo's own test
helper writes one, so nothing extra needs installing (`openpyxl` is not in the
lock file):

```bash
.venv/bin/python - <<'EOF'
import sys, pathlib
sys.path.insert(0, "tests")
from test_external import workbook
rows = [[None, "Donor ID", None, "Sex", "Braak"]] + [
    [i, f"H20.33.{i:03d}", None, ["Female", "Male"][i % 2], "Braak III"]
    for i in range(1, 9)]
pathlib.Path("/tmp/header_trap.xlsx").write_bytes(
    workbook([("Donors", False, rows)]))
EOF
.venv/bin/python scripts/index.py inspect /tmp/header_trap.xlsx
```

Before the fix, the printed table's `column` entries read `1`, `H20.33.001`,
`(column 3)`, `Male`, `Braak III` — real donor IDs printed verbatim as *column
names*, directly beside a note saying that column's **values** are withheld for
looking like donor IDs. The sheet also reported **7** rows, not 8: the first data
row was consumed as the header.

Cause: the header was guessed as "the first of the first 10 rows filling ≥80% of
the widest". The widest row is a *data* row, so a header with >20% blanks was
measured against a bar it could not clear and lost to the data row beneath it.
Header strings were never passed through `describe_column`'s ID / free-text
rules. All four `.xlsx` tests in `tests/test_external.py` used fully populated
headers.

### Fix for A1

Two changes, kept separate on purpose — a heuristic can be wrong, a privacy
guarantee cannot:

1. **Selection** (`xlsx._header_index`). A row is a candidate header only if
   every cell it fills is text and none looks like a donor ID or barcode. The
   80% fill rule is now measured against the fullest **candidate**, not the
   fullest row, so a sparse header is no longer outbid by the data beneath it.
2. **Guarantee** (`xlsx.read_sheet`). Any chosen header cell matching the donor
   ID or barcode pattern is replaced with `(column N)` before it can reach a
   report. This runs regardless of what the heuristic picked, and reuses
   `inspect_data.looks_like_ids`, so a value and a column name are judged by one
   rule.

The sheet now also carries `header_confidence` — `named`, `sparse` or `guessed`
— and the report prints a caution for the last two instead of presenting a guess
as fact.

After the fix the same recipe gives names `(column 1)`, `Donor ID`,
`(column 3)`, `Sex`, `Braak`; 8 rows; a "Check the column names" caution; and no
donor ID anywhere in the `.md` or `.json`.

Four regression tests were added to `tests/test_external.py`
(`test_sparse_header_is_not_overrun_by_the_first_data_row`,
`test_a_donor_id_is_never_printed_as_a_column_name`,
`test_a_barcode_is_never_printed_as_a_column_name`,
`test_a_full_header_is_still_trusted`). Suite: **423 tests, `OK (skipped=19)`**.

## MEDIUM

### A2 — an empty `--match` bypasses the whole-catalog guard (`scripts/plan.py`, `select`)

```bash
.venv/bin/python scripts/index.py get --match "" --dry-run | wc -l   # 46143
.venv/bin/python scripts/index.py get --match "" --dry-run | tail -3
```

The refusal only fires on `match is None`, so `--match ""` becomes the glob `**`
and plans all 45,711 units / 9.24 TB. `--max-gb` stops it afterwards (exit 2),
but the guard that is supposed to refuse outright never runs. Same door:

```bash
.venv/bin/python scripts/index.py peek --match ""
```

### A3 — wrong column count for every pandas-written CSV (`scripts/inspect_data.py`, `inspect_csv`)

```bash
.venv/bin/python scripts/index.py get --match "DREAM/validation.csv" --yes
head -1 data_cache/sea-ad-single-cell-profiling/DREAM/validation.csv | tr ',' '\n' | wc -l   # 15
.venv/bin/python scripts/index.py inspect --downloaded | grep -i "columns"                    # says 16
```

Names are seeded from the raw header (which contributes an empty-string name for
the blank leading field), then `pd.read_csv` renames that field `Unnamed: 0` and
`cols.setdefault` adds it as a second column. Both survive: the report shows a
phantom nameless column first and the real index last.

### A4 — the release pin can drift and the suite stays green

```bash
grep -n 'MANIFEST' scripts/seaad.py scripts/step0b_fetch.py
```

`scripts/seaad.py:62` and `scripts/step0b_fetch.py:97` each declare
`MANIFEST = "releases/20261101/manifest.json"` independently. To show the guard
does not catch drift (**this edits a file — revert it**):

```bash
sed -i 's|releases/20261101/manifest.json|releases/20991231/manifest.json|' scripts/step0b_fetch.py
.venv/bin/python -m unittest discover -s tests -t tests     # still OK (419 tests)
git checkout scripts/step0b_fetch.py                        # revert
```

`TestPinIsSingleSourced` (`tests/test_seaad.py:268-288`) only checks that
`step0_discover.py`, `step1_inventory.py`, `step2_qc_metrics.py` and
`step3_annotation.py` contain no redeclaration — `step0b_fetch.py` is not in its
list, and the two literals are never compared.

### A5 — CSR layout assumed, never asserted (`scripts/step2_qc_metrics.py`)

```bash
grep -n 'indptr\|encoding-type' scripts/step2_qc_metrics.py
```

`X["indptr"]` is read and the resulting sums are labelled per-nucleus with no
check of the `encoding-type` attribute. A CSC `.h5ad` yields per-*gene* sums
labelled per-nucleus, or an opaque broadcast error — neither names the cause.

### A6 — `pct_ribo` over-counts (`scripts/step2_qc_metrics.py`, `ribo_mask`)

```bash
.venv/bin/python - <<'PY'
import pandas as pd
s = pd.Series(["RPS6","RPL13A","RPLP0","RPSA","RPS6KA1","RPS6KA2","RPS6KA3",
               "RPS6KA4","RPS6KA5","RPS6KA6","RPS6KB1","RPS6KB2","RPS6KC1",
               "RPS6KL1","RPL22L1","RPS4Y1"])
cur = s.str.startswith("RPS") | s.str.startswith("RPL")      # as shipped
fix = s.str.match(r"^RP[SL]\d+[A-Z]*$")                      # anchored
print("shipped:", list(s[cur]))
print("anchored:", list(s[fix]))
PY
```

The shipped pattern pulls in the whole RPS6K kinase family (RPS6KA1–A6,
RPS6KB1/2, RPS6KC1, RPS6KL1) plus RPL22L1 and RPS4Y1 — signalling genes, not
ribosomal proteins — so the contamination proxy is inflated. The anchored
pattern drops all ten kinases while keeping RPS6, RPL13A, RPLP0 and RPSA.
(Note `^RP[SL]\d` alone is *not* enough — it still matches `RPS6KA1`.)

### A7 — `get --external` dies on a traceback (`scripts/external.py`, `run_get`)

With the network blocked (or the host unreachable):

```bash
.venv/bin/python scripts/index.py get --external web-donor-metadata --dry-run
```

A ~20-line `urllib.error.URLError` traceback — *under `--dry-run`, which
promises to transfer nothing*. `check()`, one function away in the same file,
wraps the identical `head()` call and prints a single line:

```bash
.venv/bin/python scripts/index.py sources --check        # 7/7 fail, one line each
git diff --stat catalog/external_status.csv              # empty: nothing clobbered
```

### A8 — row-count integrity guards are `assert`s (`scripts/step3_annotation.py`)

```bash
grep -n '^\s*assert' scripts/step3_annotation.py          # 7 hits
```

These are the only thing standing between a duplicated join and a silently wrong
per-nucleus table, and all seven vanish under `python -O`.

## LOW

### L1 — `inspect` abandons the remaining paths on a non-Zarr folder

```bash
mkdir -p /tmp/notzarr && printf 'a,b\n1,2\n' > /tmp/t3.csv && printf 'a|b\n1|2\n' > /tmp/pipe.csv
.venv/bin/python scripts/index.py inspect /tmp/t3.csv /tmp/notzarr /tmp/pipe.csv
```

`t3.csv` is inspected, the directory raises `SystemExit`, which escapes
`cmd_inspect`'s `except Exception`, and `pipe.csv` is never reached — against
the tool's own "one bad file must not stop the rest".

### L2 — empty CSV raises a bare `StopIteration`

```bash
: > /tmp/empty.csv && .venv/bin/python scripts/index.py inspect /tmp/empty.csv
```

`StopIteration:` with no message — `next(csv.reader(...))` on an empty file.

### L3 — an unescaped `|` corrupts the Markdown table

```bash
printf 'label,text\nA|B,x\nC,y\n' > /tmp/pipe2.csv
.venv/bin/python scripts/index.py inspect /tmp/pipe2.csv | grep 'A|B'
```

The level `A|B` is emitted raw into a Markdown table cell, splitting the row.

### L4 — over-withholding on a 44-character clinical level

`FREE_TEXT_LENGTH = 40` in `scripts/inspect_data.py`. `Highest Lewy Body
Disease` has 3 clinical levels, one of which runs to 44 characters, so the whole
column is withheld as "free text" and the user never sees the three levels.

### L5 — `occipital` resolves silently to ESOC

```bash
.venv/bin/python scripts/regions.py occipital
```

Resolves to ESOC with no warning — a region with zero region-only data.

### L6 — the two region alias tables have drifted

```bash
.venv/bin/python - <<'PY'
import sys; sys.path.insert(0, "scripts")
import regions, seaad
a = set(k.lower() for k in regions.ALIASES); b = set(k.lower() for k in seaad.ALIASES)
print("catalog only:", sorted(a - b))
print("pipeline only:", sorted(b - a))
PY
```

Catalog-only: `a9`, `caudate nucleus`, `extrastriate`. Pipeline-only:
`hippocampus`. So `--region A9` works in one tool and fails in the other.
`TestAgreesWithSeaadPy` (`tests/test_regions.py:223-305`) checks one direction
only.

### L7 — the guided first download is the least informative file

```bash
.venv/bin/python scripts/index.py start
```

`_example()` in `scripts/start.py` picks `min(pool, key=lambda r: r["size"])`,
which lands on the smallest per-donor object — the one file where the <5-donor
floor withholds nearly every level, so the first report a new user sees is
almost empty.

### L8 — `--confirm-gb` defaults disagree

```bash
grep -n 'confirm-gb' scripts/index.py scripts/step0b_fetch.py
```

`index.py get` defaults to `0.0` (always confirm); `step0b_fetch.py` defaults to
`1.0`, so anything under 1 GB fetches without asking — against the README's
"nothing downloads without a preview and your yes".

### L9 — a controlled-access link is plain `http://`

```bash
grep -rn 'http://' catalog/ scripts/ | grep syn26223298
```

`syn26223298` is linked over `http://` while open files are forced to `https`.

### L10 — `get --limit N` is accepted and ignored

```bash
.venv/bin/python scripts/index.py get --match "DREAM/" --limit 1 --dry-run | wc -l
```

More than one unit is planned. `_filter_flags(p, 0)` in `scripts/index.py` adds
`--limit` to the `get` parser, but `plan.select` is never given it.

### L11 — O(n²) membership test in `scripts/descriptors.py`

```bash
grep -n 'r not in units' scripts/descriptors.py
```

`[r for r in rows if r not in units]` compares dicts by equality across the whole
list — noticeably slow on a broad `--match`.

---

## Operational note (not a defect)

The committed catalog is a 2026-11-22 snapshot. 90 of 90 randomly sampled data
objects (30 per bucket) still matched live S3 on 24 Dec 2026, but
`Multiregion_2026/README.md` has changed upstream (5,383 → 5,841 bytes):

```bash
.venv/bin/python scripts/index.py get --match "Multiregion_2026/README.md" --yes
```

The verification guard correctly refuses it and downloads nothing. The only
remedy is a whole-bucket `refresh` (~1.9M keys; up to ~36 min for the
neuropathology bucket).

## What was verified working

Run, not assumed:

```bash
.venv/bin/python -m unittest discover -s tests -t tests   # 419 pass, OK (skipped=19)
.venv/bin/python scripts/index.py reclassify --dry-run    # idempotent, 0 relabelled
.venv/bin/python scripts/index.py review                  # 5 of 45,711 unclassified
.venv/bin/python scripts/index.py issues                  # all 10 known-issue patterns resolve
```

Catalog unit sums equal the summary totals to the byte (45,711 units;
9,238,172,232,382 bytes). A live fetch matched its md5 ETag and wrote a SHA-256
ledger entry; truncating a cached file to 100 bytes was caught as "DIFFERS from
the ledger" and re-flagged `partial`; a file changed upstream was refused before
a byte moved. Privacy withholding was correct on both CSV and `.h5ad` fixtures
(donor IDs, barcodes, free text, the <5-donor floor). Every documented README
example ran as written. `pyflakes` reports no undefined names.

## Audit artifacts left in the working tree

Running the commands above creates untracked files. To clean up:

```bash
rm -rf results/inspect/local data_cache
```

`results/reports/` is legitimate workflow output that `inspect_data.shown_path`
documents as meant to be committed — decide separately whether to keep it.
