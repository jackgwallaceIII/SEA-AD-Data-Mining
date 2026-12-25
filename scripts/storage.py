"""Where downloaded data lives.

Not a step. Used by index.py, and through it by plan, download, peek,
descriptors, inspect_data and start:

    python scripts/index.py storage              # where data goes now
    python scripts/index.py storage set <path>   # put it somewhere else
    python scripts/index.py storage unset        # back to data_cache/

The default is data_cache/ inside the repository, and a plain clone needs
nothing from this module: no configuration, no marker file, no new way to
fail. Everything below exists for the three people who cannot use the
default -- a bench scientist whose laptop has 200 GB free and a 4 TB
external drive, a student on a cluster with a 20 GB home quota and a
scratch filesystem, and a labmate working from a shared network drive.

Decisions made here, and why:

1. ONE RESOLVER, BECAUSE THERE WERE FOUR DEFINITIONS.
   'data_cache' was spelled out in plan.py, in inspect_data.py, again in
   start.py and passed around from index.py. Four copies of a constant is
   three chances to configure one and miss another. location() is now the
   only thing that decides, and index.py calls it once per command and
   passes the answer down. The modules keep a DATA_DIR default so they
   still work when imported directly and so the tests can point them at a
   temporary folder, but that default now comes from here too.

2. A MARKER FILE, BECAUSE A FOLDER PATH PROVES NOTHING.
   /Volumes/BrainData exists on a Mac whether or not the drive is
   plugged in: macOS keeps the mount point. Checking that the configured
   folder exists therefore passes with the drive unplugged, and the next
   download writes several GB to the internal disk under a path that
   looks like the external one. The marker is a file INSIDE the chosen
   folder, so it is on the volume, and it is absent exactly when the
   volume is not mounted. The same check catches a purged cluster scratch
   directory and a mistyped path.

3. THE MARKER IS TESTED FOR EXISTENCE, AND NOTHING ELSE.
   It would be easy to write the configured path into the marker and
   compare. That would be wrong: a shared drive mounts at a different
   path on every machine that mounts it -- /Volumes/BrainData on one Mac,
   /Volumes/BrainData-1 on the next, T:\\ on Windows, /mnt/lab on Linux --
   and comparing paths would reject the very case this feature is for.
   Existence catches everything a comparison would, and nothing else.

4. THE MARKER IS NEVER CREATED AUTOMATICALLY.
   Only `storage set` writes one. If a command could create it, then a
   download run with the drive unplugged would create the marker on the
   internal disk and the check would pass forever after -- the check
   would have papered over the exact accident it exists to catch. So a
   missing marker is refused, with instructions, and never repaired in
   passing.

5. A MISSING MARKER REFUSES; IT DOES NOT FALL BACK.
   Falling back to data_cache/ would be friendlier and much worse: data
   would quietly land inside the repository, which is the outcome the
   configuration was set up to avoid. Fail closed, name the path, and say
   which two commands fix it.

6. A CUSTOM FOLDER INSIDE THE REPOSITORY IS REFUSED, NOT WARNED.
   .gitignore covers data_cache/, abc_cache/, *.h5ad, *.h5, *.zarr/,
   *.parquet and results/*.csv. It does NOT cover .csv, .xlsx or .svs
   anywhere else, and those are most of what this tool downloads. A
   custom folder in the repository therefore ends with donor metadata
   staged for commit. A warning is something to scroll past; this is a
   refusal. data_cache/ itself stays allowed, because it is the default
   and it is gitignored.

7. SET ADOPTS AN EXISTING CACHE INSTEAD OF STARTING A NEW ONE.
   Someone who already downloaded 200 GB and then moved data_cache/ to a
   drive should not download it again. `storage set` looks at the folder:
   a cache already there (a ledger, or bucket folders) is adopted as it
   stands, and the command says so. This needs no migration step, because
   the ledger has always stored paths relative to the cache root.

8. THE ENVIRONMENT VARIABLE WINS, FOR CLUSTER JOBS.
   SEAAD_DATA_DIR overrides the config file. On a cluster the path is
   often per-job ($SLURM_TMPDIR), and editing a config file from inside a
   job script is the wrong shape. It is checked for its marker like any
   other configured path.

9. abc_cache/ IS NOT COVERED BY ANY OF THIS.
   The RNA-seq pipeline's cache stays in the repository (17.1 GB for the
   MTG preset). It is a separate pinned-release cache with its own
   verification, and moving it is not part of this.
"""

import json
import os
import pathlib
import shutil

ROOT = pathlib.Path(__file__).resolve().parent.parent

MARKER = ".seaad-storage"           # written in the chosen folder by `storage set`
CONFIG = ".seaad/storage.json"      # written in the repository, gitignored
ENV_VAR = "SEAAD_DATA_DIR"

# A folder with any of these in it already holds downloaded data.
CACHE_SIGNS = ("_ledger.csv", "_peek_log.csv")
BUCKETS = ("sea-ad-single-cell-profiling", "sea-ad-spatial-transcriptomics",
           "sea-ad-quantitative-neuropathology", "web")


def default_dir(root=None):
    """data_cache/ in the repository: the default, and the only unmarked one."""
    return pathlib.Path(root or ROOT) / "data_cache"


def config_file(root=None):
    return pathlib.Path(root or ROOT) / CONFIG


def marker_file(path):
    return pathlib.Path(path) / MARKER


def read_config(root=None):
    """The configured path, or None. A damaged config is None, not a crash."""
    p = config_file(root)
    if not p.is_file():
        return None
    try:
        raw = json.loads(p.read_text())
        got = raw.get("data_dir")
        return pathlib.Path(got).expanduser() if got else None
    except (ValueError, OSError, AttributeError):
        return None


def looks_like_cache(path):
    """Does this folder already hold downloaded data?"""
    path = pathlib.Path(path)
    if not path.is_dir():
        return False
    if any((path / name).is_file() for name in CACHE_SIGNS):
        return True
    return any((path / name).is_dir() for name in BUCKETS)


def inside_repo(path, root=None):
    root = pathlib.Path(root or ROOT).resolve()
    try:
        pathlib.Path(path).resolve().relative_to(root)
        return True
    except ValueError:
        return False


def location(root=None, env=None):
    """Where data goes: (path, source, problem).

    source is 'default', 'environment' or 'config'. problem is None when
    the location is usable, and otherwise the whole message to print --
    the caller does not have to know why.
    """
    root = pathlib.Path(root or ROOT)
    env = os.environ if env is None else env

    from_env = env.get(ENV_VAR)
    if from_env:
        path, source = pathlib.Path(from_env).expanduser(), "environment"
    else:
        path, source = read_config(root), "config"
        if path is None:
            return default_dir(root), "default", None

    if not marker_file(path).is_file():
        return path, source, _not_mounted(path, source)
    return path, source, None


def _not_mounted(path, source):
    where = (f"the {ENV_VAR} environment variable" if source == "environment"
             else f"{CONFIG} in this repository")
    exists = pathlib.Path(path).is_dir()
    return (
        f"\n{'=' * 78}\nSTORAGE NOT AVAILABLE\n{'=' * 78}\n"
        f"  configured location: {path}\n"
        f"  set by:              {where}\n"
        f"  {MARKER} is not there"
        + (", though the folder is" if exists else ", and neither is the folder") + ".\n\n"
        f"  Nothing was read or written. The marker file is written inside the\n"
        f"  folder, so it is missing exactly when the folder is not really there:\n"
        f"    - an external drive that is not plugged in (the mount point stays\n"
        f"      behind on macOS, so the path alone still looks fine)\n"
        f"    - a network or shared drive that is not mounted\n"
        f"    - cluster scratch that has been purged\n"
        f"    - a typo in the configured path\n\n"
        f"  This tool will not fall back to data_cache/ on its own: that would put\n"
        f"  downloaded data inside the repository, which is what configuring a\n"
        f"  location was for.\n\n"
        f"  Plug the drive in, or mount it, and run the command again. Otherwise:\n"
        f"    python scripts/index.py storage set <path>   point somewhere else\n"
        f"    python scripts/index.py storage unset        back to data_cache/\n\n"
        f"  Commands that do not touch downloaded data -- show, search, sources,\n"
        f"  issues -- work regardless.")


def require(root=None, env=None):
    """The data directory, or exit with the reason. For CLI commands."""
    path, _, problem = location(root, env)
    if problem:
        raise SystemExit(problem)
    return path


def free_gb(path):
    """Free space where this folder is, or would be. None if unknowable."""
    p = pathlib.Path(path)
    while not p.exists() and p != p.parent:
        p = p.parent
    try:
        return shutil.disk_usage(p).free / 1e9
    except OSError:
        return None


def set_dir(target, root=None, out=print):
    """Point storage at a folder: validate, create or adopt, write the marker.

    The only thing in this tool that writes a marker file.
    """
    root = pathlib.Path(root or ROOT)
    path = pathlib.Path(target).expanduser()
    try:
        path = path.resolve()
    except OSError as exc:
        raise SystemExit(f"\nCannot use {target}: {exc}") from None

    if path == default_dir(root).resolve():
        raise SystemExit(
            f"\n{path} is the default, which needs no configuration.\n"
            f"If you configured something else and want to go back:\n"
            f"  python scripts/index.py storage unset")

    if inside_repo(path, root):
        raise SystemExit(
            f"\n{'=' * 78}\nREFUSED: that folder is inside the repository\n{'=' * 78}\n"
            f"  {path}\n\n"
            f"  .gitignore covers data_cache/, abc_cache/, *.h5ad, *.h5, *.zarr/,\n"
            f"  *.parquet and results/*.csv. It does NOT cover .csv, .xlsx or .svs\n"
            f"  anywhere else, and those are most of what this tool downloads -- so\n"
            f"  a folder here ends with donor metadata staged for your next commit.\n\n"
            f"  Use a folder outside the repository, or the default data_cache/,\n"
            f"  which is gitignored:\n"
            f"    python scripts/index.py storage unset")

    if path.exists() and not path.is_dir():
        raise SystemExit(f"\nNot a folder: {path}")

    adopting = looks_like_cache(path)
    # Counted before the marker is written, so the number is what was
    # already there and not partly this command's own doing.
    already = (sum(1 for q in path.rglob("*") if q.is_file() and q.name != MARKER)
               if adopting else 0)
    created = not path.exists()
    if created:
        try:
            path.mkdir(parents=True)
        except OSError as exc:
            raise SystemExit(
                f"\nCannot create {path}: {exc}\n"
                f"  If this is an external or network drive, check it is mounted.") from None

    try:
        marker_file(path).write_text(
            "This file marks a SEA-AD download location.\n"
            "python scripts/index.py checks that it is here before reading or\n"
            "writing data, so that an unmounted drive is caught rather than\n"
            "silently replaced by a folder of the same name on the local disk.\n"
            "Do not delete it. Its contents are not read.\n")
    except OSError as exc:
        raise SystemExit(f"\nCannot write {marker_file(path)}: {exc}") from None

    cfg = config_file(root)
    cfg.parent.mkdir(parents=True, exist_ok=True)
    cfg.write_text(json.dumps({"data_dir": str(path)}, indent=2) + "\n")

    out(f"\n{'=' * 78}\nSTORAGE SET\n{'=' * 78}")
    if adopting:
        out(f"  Adopted the data already in {path}")
        out(f"  ({already:,} file(s)). Nothing was moved, copied or re-downloaded:")
        out(f"  the ledger records paths relative to this folder, so it still")
        out(f"  knows which bytes each file holds.")
    elif created:
        out(f"  Created {path}")
    else:
        out(f"  Using {path} (it was empty)")
    free = free_gb(path)
    if free is not None:
        out(f"  free space:  {free:,.1f} GB")
    out(f"  marker:      {marker_file(path)}")
    out(f"  recorded in: {cfg}")
    out(f"\n  Downloads now go here. Check any time with:\n"
        f"    python scripts/index.py storage")
    if not adopting:
        out(f"\n  Anything already in data_cache/ stays where it is. To use that\n"
            f"  instead, move the folder and run `storage set` on its new path.")
    return 0


def unset(root=None, out=print):
    """Back to data_cache/. Leaves the marker and the data alone."""
    root = pathlib.Path(root or ROOT)
    cfg = config_file(root)
    had = read_config(root)
    if not cfg.is_file():
        out(f"\n  Storage is already the default: {default_dir(root)}")
        return 0
    cfg.unlink()
    try:                                     # tidy up, only if it is now empty
        cfg.parent.rmdir()
    except OSError:
        pass
    out(f"\n  Storage is back to the default: {default_dir(root)}")
    if had:
        out(f"  {had} was left exactly as it is, marker and all. To use it again:\n"
            f"    python scripts/index.py storage set {had}")
    return 0


def report(root=None, env=None, out=print):
    """`storage`: where data goes, what is there, how much room is left."""
    root = pathlib.Path(root or ROOT)
    env = os.environ if env is None else env
    path, source, problem = location(root, env)
    said = {"default": "the default",
            "environment": f"the {ENV_VAR} environment variable",
            "config": f"{CONFIG}"}[source]

    out(f"\n{'=' * 78}\nSTORAGE\n{'=' * 78}")
    out(f"  location:  {path}")
    out(f"  set by:    {said}")
    if problem:
        out(f"  state:     NOT AVAILABLE — {MARKER} is not there")
        out(problem)
        return 2

    if path.is_dir():
        files = [p for p in path.rglob("*") if p.is_file() and p.name != MARKER]
        total = sum(p.stat().st_size for p in files)
        out(f"  here now:  {len(files):,} file(s), {total / 1e9:,.2f} GB")
    else:
        out(f"  here now:  nothing yet (the folder is made on first download)")
    free = free_gb(path)
    if free is not None:
        out(f"  free:      {free:,.1f} GB")

    if source == "default":
        out(f"\n  data_cache/ is gitignored, so nothing downloaded can be committed.")
        out(f"  To put data on another drive, a shared drive or cluster scratch:")
        out(f"    python scripts/index.py storage set /path/to/folder")
        out(f"  See docs/storage.md for how much room each kind of file needs.")
    else:
        out(f"\n  To go back to data_cache/ in the repository:")
        out(f"    python scripts/index.py storage unset")
    out(f"\n  abc_cache/ (the RNA-seq pipeline's own cache, 17.1 GB for the MTG")
    out(f"  preset) is separate and always stays in the repository.")
    return 0
