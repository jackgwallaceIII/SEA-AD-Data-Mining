# Installing

There are two installs. Most people want the first one.

| | What it gives you | Packages | Needs `git`? |
|---|---|---|---|
| **Minimal** — `requirements.txt` | every `python scripts/index.py` command: find, preview, download and describe SEA-AD data | 5 | no |
| **Full** — `requirements-lock.txt` | the above, plus the RNA-seq QC and annotation pipeline (`scripts/step*.py`), plus the whole test suite | 44 | **yes** |

The minimal set is not a guess: it is exactly what the tool's modules
import, and `tests/test_requirements.py` fails if that stops being true.

Pick the full install only if you want the ABC Atlas pipeline. It
includes `abc_atlas_access`, which pip builds from a GitHub URL, so it
needs `git` on your PATH and outbound access to `github.com`. On a
locked-down network or a machine without git, that step fails — and it
is the only part of the full install that can.

## Minimal install

Works the same on macOS, Windows and Linux. Nothing here needs conda.

**macOS / Linux**

```bash
git clone https://github.com/jackgwallaceIII/SEA-AD-Data-Mining.git
cd SEA-AD-Data-Mining
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python scripts/index.py start
```

**Windows (PowerShell)**

```powershell
git clone https://github.com/jackgwallaceIII/SEA-AD-Data-Mining.git
cd SEA-AD-Data-Mining
py -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python scripts\index.py start
```

A virtual environment is a private folder of packages for one project, so
installing here cannot disturb anything else on your machine. You have to
activate it (the `source` or `Activate.ps1` line) in **every new terminal**
before running a command; you will know it worked because your prompt
gains a `(.venv)` prefix.

If PowerShell refuses to run `Activate.ps1`, Windows is blocking scripts.
Either run `Set-ExecutionPolicy -Scope Process RemoteSigned` in that same
window first, or use `.venv\Scripts\activate.bat` from `cmd.exe` instead.

## Full install (adds the RNA-seq pipeline)

Same as above, but the last install line becomes:

```bash
pip install -r requirements-lock.txt
```

and you need `git` installed first (`git --version` should print a
version). If that line fails on `abc_atlas_access`, see below.

## With conda, if you prefer it

```bash
conda create -n seaad python=3.12
conda activate seaad
pip install -r requirements.txt      # or requirements-lock.txt
```

**If you already have an environment called `seaad`,** `conda create`
will ask *"Remove existing environment?"*. Answer **n** — replacing it
deletes everything in it. Skip `conda create` and run only the last two
lines.

Conda is not required, and nothing in this repository depends on it.

## Checking it worked

```bash
python scripts/index.py start
```

The setup check should show `ok` beside Python, boto3, pandas, numpy and
h5py. On the minimal install it will also show `--` beside `anndata`,
`scipy`, `PIL` and `pyarrow`: that is correct and not a problem. They are
optional, no `index.py` command uses them, and `start` says so.

Then confirm the catalog loads and a preview runs. Neither downloads
anything:

```bash
python scripts/index.py show LEC
python scripts/index.py get LEC --product "cell metadata table" --dry-run
```

## Running the tests

```bash
python -m unittest discover -s tests -t tests
```

The tests need no data and no network. **Run them from inside the
`SEA-AD-Data-Mining` folder** — elsewhere they stop with *"Start
directory is not importable: 'tests'"*.

What to expect in a fresh clone:

| install | result |
|---|---|
| full (`requirements-lock.txt`) | `Ran 426 tests` … `OK (skipped=19)` |
| minimal (`requirements.txt`) | `Ran 361 tests` … `OK (skipped=23)` |

The minimal install runs fewer because whole modules that need
`abc_atlas_access` are skipped in one go, and a few others need
`anndata`, `scipy` or `PIL`. Skips are expected and fine. **An `ERROR` is
not** — that means something is wrong, not that a package is missing, so
report it rather than working around it.

## When something fails

**`ModuleNotFoundError: No module named 'boto3'`** — the environment is
not active in this terminal. Run the `source .venv/bin/activate`,
`.venv\Scripts\Activate.ps1` or `conda activate seaad` line again. With
conda, this usually means you are in `base`; `start` detects that and
says so.

**`pip install` fails on `abc_atlas_access`** — this only affects the
full install. Check `git --version` works. If your network blocks
`github.com`, install the minimal set instead: everything except the
RNA-seq pipeline will work.

**`python: command not found`** — try `python3` (macOS, Linux) or `py`
(Windows).

**Nothing works outside the repo folder** — run every command from inside
`SEA-AD-Data-Mining`.

## What has actually been tested

Stated plainly, because "should work" and "was run" are different things:

- **Tested:** Linux, Python 3.13, `venv` + `pip`, minimal install — the
  five packages, then `index.py start`, `show LEC` and a `get --dry-run`,
  all working.
- **Tested:** Linux, Python 3.13, `venv` + `pip`, full install — the whole
  test suite, `OK (skipped=19)`.
- **Not tested, reasoned about only:** macOS, Windows, and any conda
  install. The tool itself contains no platform-specific code — free
  space is checked through `shutil.disk_usage`, which works everywhere,
  and there are no shell-outs — so the risk is in the install steps
  above, not in the tool. If a step here fails on your machine, that is
  worth reporting: it has not been run there yet.
