# Where the data goes

By default, downloads go to `data_cache/` inside this repository, which is
gitignored. **If that works for you, you can stop reading** — nothing here
needs setting up.

Read on if you are short of disk space, work from an external or shared
drive, or work on a cluster.

## How much room do you actually need?

You do not need room for all of SEA-AD. You need room for the files you
choose. The whole catalog is **9.24 TB** in 45,711 units, and nobody
downloads that.

| If you want | Size |
|---|---|
| one region's cell metadata table (LEC) | 206 MB |
| one region's full RNA-seq object (LEC, `final-nuclei` h5ad) | 4.24 GB |
| the smallest per-donor object | 34.8 MB |
| **everything for the smallest region (LEC)** | **14.93 GB** |
| everything for the largest region (MTG) | 4,294 GB |
| the RNA-seq pipeline's MTG preset (`abc_cache/`, see below) | 17.1 GB |

Region totals vary by nearly 300-fold. Smallest to largest: LEC 14.93 GB,
HIP 17.4, AnG 18.6, FI 18.7, ITG 48.6, V1C 53.1, STG 67.4, MEC 82.2,
CaH 878, DFC 1,158, MTG 4,294.

**LEC is the cheapest place to learn the tool**, which is why `start`
suggests it.

Every `get` previews the size and asks before transferring, and refuses
more than 50 GB unless you raise `--max-gb` on purpose. You will not fill
a disk by accident.

```bash
python scripts/index.py storage        # where data goes, what is there, free space
python scripts/index.py show LEC       # what a region holds, before downloading
```

## Putting data somewhere else

```bash
python scripts/index.py storage set /Volumes/BrainData/sea-ad
```

That folder must be **outside this repository** (see below). The command
creates it if needed, writes a small marker file inside it, and records
the choice in `.seaad/storage.json`, which is gitignored because a drive
letter or mount point means nothing on anyone else's machine.

To go back:

```bash
python scripts/index.py storage unset
```

`unset` changes where *new* downloads go. It does not move, copy or delete
anything you already have.

### Already downloaded data, then moved the folder?

Point `storage set` at the folder's new home and it **adopts** what is
there — no re-downloading:

```bash
python scripts/index.py storage set /Volumes/BrainData/data_cache
```

It says `Adopted the data already in ...` and the file count it found.
This works because `_ledger.csv` records paths relative to the cache
folder, so a moved cache still knows which bytes each file holds. Run
`python scripts/index.py inspect --downloaded` afterwards if you want the
checksums re-verified.

## The unplugged-drive problem

This is the one piece of design worth understanding, because it will save
you an afternoon.

On macOS, `/Volumes/BrainData` **still exists when the drive is
unplugged** — the mount point is left behind. A tool that only checks
"does the folder exist?" is therefore happy, and writes several GB to your
internal disk under a path that looks exactly like the external one. You
find out when the internal disk fills, or when the numbers disagree.

So this tool does not check the folder. It checks for a marker file
**inside** it, `.seaad-storage`:

| | `/Volumes/BrainData` | `.seaad-storage` | result |
|---|---|---|---|
| drive plugged in | exists | present | ✓ proceed |
| **drive unplugged** | **still exists** | **absent** | ✗ refuse |
| cluster scratch purged | may exist | absent | ✗ refuse |
| typo in the path | no | absent | ✗ refuse |

The marker is on the volume, so it is missing exactly when the volume is
not really there.

Three deliberate consequences:

- **Only `storage set` ever writes a marker.** If an ordinary command
  could create one, then a download run with the drive unplugged would
  write the marker to the internal disk and every later check would pass
  — the check would hide the accident it exists to catch.
- **A missing marker refuses; it does not fall back to `data_cache/`.**
  Falling back would be friendlier and much worse: data would quietly
  land inside the repository, which is what configuring a location was
  for.
- **Only the existence of the marker is tested, never its contents.** A
  shared drive mounts at a different path on every machine —
  `/Volumes/BrainData` here, `/Volumes/BrainData-1` there, `T:\` on
  Windows, `/mnt/lab` on Linux. Comparing a saved path would reject the
  shared-drive case, which is one of the cases this is for.

If you see `STORAGE NOT AVAILABLE`, plug the drive in or mount the share
and run the command again. Nothing was read or written. Commands that do
not touch downloaded data — `show`, `search`, `sources` and `issues` —
keep working either way. `storage` also still runs and prints the
diagnosis, though it exits non-zero (2) so a script can tell.

If you delete the marker by mistake, re-run `storage set` on the same
path. It will adopt the data that is there.

## A folder inside the repository is refused

`storage set ./my_data` is refused, not warned about. `.gitignore` covers
`data_cache/`, `abc_cache/`, `*.h5ad`, `*.h5`, `*.zarr/`, `*.parquet` and
`results/*.csv` — but **not** `.csv`, `.xlsx` or `.svs` anywhere else, and
those are most of what this tool downloads. A custom folder in the
repository ends with donor metadata staged for your next commit.

Use a folder outside the repository, or the default `data_cache/`.

## On a cluster

Home directories usually have a small quota; scratch does not. If the path
changes per job, set the environment variable instead of a config file —
it overrides `.seaad/storage.json`:

```bash
export SEAAD_DATA_DIR="$SLURM_TMPDIR/sea-ad"
```

The marker is still required, so create it once per scratch location:

```bash
python scripts/index.py storage set "$SLURM_TMPDIR/sea-ad"
```

Scratch that is purged between jobs will fail the marker check on the next
run, which is correct: the data is gone, and you want to be told rather
than to analyse an empty folder.

## On a shared drive

Point each person's clone at the same folder. The first person's
`storage set` creates the marker; everyone else's `storage set` adopts it.
Mount paths may differ per machine and that is fine — nothing compares
them.

Two things to know:

- `_ledger.csv` is shared, and downloads append to it. Two people
  downloading at the same moment can interleave rows. The SHA-256 of each
  file is still correct; only the row order is not meaningful.
- Reading the same large file from a network share is much slower than
  from a local disk. For repeated passes over one file, copy it local
  first.

## `abc_cache/` stays in the repository

None of this applies to `abc_cache/`, the RNA-seq pipeline's own download
folder (**17.1 GB** for the MTG preset, 2.05 GB for LEC). It is a separate
cache, verified against a pinned release manifest, and it always stays in
the repository, where `.gitignore` already covers it. `storage set` does
not move it.

If `abc_cache/` is what will not fit, use a smaller preset or a smaller
region:

```bash
python scripts/step0b_fetch.py preset mtg-metadata     # 1.9 GB, tables only
python scripts/step0b_fetch.py get SEA-AD-Multiregion-10X LEC-10X/raw
```

## Quick reference

| | |
|---|---|
| Default | `data_cache/` in the repository, gitignored, no setup |
| Change it | `python scripts/index.py storage set <path>` |
| Check it | `python scripts/index.py storage` |
| Undo it | `python scripts/index.py storage unset` |
| Per-job override | `export SEAAD_DATA_DIR=<path>` |
| Marker file | `<path>/.seaad-storage` — do not delete |
| Config file | `.seaad/storage.json` — gitignored, per machine |
| Not covered | `abc_cache/`, which stays in the repository |
