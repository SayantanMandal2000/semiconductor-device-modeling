# Installing and releasing `pmmd`

How someone uses the simulator **without cloning the repository**, with or without a virtual
environment, and how a release reaches GitHub Releases and PyPI.

- [1. The short version](#1-the-short-version)
- [2. What gets installed](#2-what-gets-installed)
- [3. Install options](#3-install-options)
- [4. Example decks after a pip install](#4-example-decks-after-a-pip-install)
- [5. Upgrade, pin, uninstall](#5-upgrade-pin-uninstall)
- [6. Making a release](#6-making-a-release)
- [7. Switching on PyPI](#7-switching-on-pypi)
- [8. Troubleshooting](#8-troubleshooting)
- [9. Old command name `pmmd-sim`](#9-old-command-name-pmmd-sim)

---

## 1. The short version

```bash
pipx install pmmd                # from PyPI (mosfet-v0.4.0 and later); or: pip install pmmd
pmmd --version
pmmd extract --L 60nm
pmmd compare --types baseline,punch_stop -j 2
```

No clone, no venv to create or activate. `pipx` keeps the tool in its own private environment
and puts the `pmmd` command on your PATH. The newest code on the branch, before it is released:
`pipx install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"`.
With conda, see [3.6](#36-conda).

---

## 2. What gets installed

```mermaid
flowchart LR
    SRC["mosfet branch<br/>or tag mosfet-vX.Y.Z"] --> WHL["wheel<br/>pmmd-X.Y.Z-py3-none-any.whl"]
    WHL --> PKG["package pmmd<br/>models, solvers, CLI"]
    WHL --> DECKS["pmmd/decks/<br/>doping_types.yaml<br/>doping_variants.yaml<br/>grid_check.yaml<br/>profiles/*.csv"]
    WHL --> STYLE["pmmd/plotting/<br/>origin.mplstyle"]
    WHL --> CMD["commands<br/>pmmd, pmmd-sim (old name)"]
    WHL --> DEPS["needs: numpy, scipy,<br/>matplotlib, pyyaml"]
```

| Part | Where it ends up | Notes |
|---|---|---|
| Python package `pmmd` | `site-packages/pmmd/` | the course models and the simulator |
| Example decks | `site-packages/pmmd/decks/` | found by name from any folder (section 4) |
| Plot style | `site-packages/pmmd/plotting/origin.mplstyle`, `ieee.mplstyle` | figures that look like Origin graphs (default), or IEEE style |
| Commands | `pmmd`, `pmmd-sim` | `pmmd-sim` prints a notice, then runs `pmmd` |
| Dependencies | installed by pip | numpy, scipy, matplotlib, pyyaml |

Not installed: tests, testbench (`tb/`), notebooks, the book, CI files. Those stay in the
repository.

Your results and logs go to the folder you run `pmmd` from (`sim-results/`, `logs/pmmd/`),
never into the installation.

---

## 3. Install options

| Way | Command | Venv you manage? | Best for |
|---|---|---|---|
| **pipx** (recommended) | `pipx install "git+https://github.com/...git@mosfet"` | no | using the command |
| **uv** | `uv tool install "git+https://github.com/...git@mosfet"` | no | same, faster |
| **release wheel** | `pipx install https://github.com/.../releases/download/mosfet-vX.Y.Z/pmmd-X.Y.Z-py3-none-any.whl` | no | a fixed, tested version |
| **PyPI** | `pipx install pmmd` or `pip install pmmd` | no (pipx) | the usual Python way |
| **conda** | `pip install pmmd` in a conda env; later `conda install -c conda-forge pmmd` | yes | conda users |
| **pip --user** | `pip install --user "git+https://...git@mosfet"` | no | Windows / macOS without pipx |
| **venv + pip** | `pip install "git+https://...git@mosfet"` inside a venv | yes | using the Python API in your own scripts |
| **clone + editable** | `pip install -e ".[dev]"` | yes | developing pmmd itself |

The full URL is `https://github.com/SayantanMandal2000/semiconductor-device-modeling.git`.

### 3.1 pipx: no venv to manage

`pipx` creates one hidden environment per tool, installs the package there, and links only the
command (`pmmd`) into `~/.local/bin`. You never activate anything.

```bash
# Ubuntu / WSL (once)
sudo apt install pipx
pipx ensurepath                 # adds ~/.local/bin to PATH; open a new terminal after it

# Windows (PowerShell or Git Bash, once)
py -m pip install --user pipx
py -m pipx ensurepath

# macOS (once)
brew install pipx && pipx ensurepath

# then, everywhere
pipx install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"
pmmd --version
```

### 3.2 uv

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh      # once (Windows: see docs.astral.sh/uv)
uv tool install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"
```

### 3.3 A fixed release (wheel)

Each tag `mosfet-vX.Y.Z` has a GitHub Release with two files: the wheel (`.whl`, ready to
install) and the source package (`.tar.gz`). Installing the wheel needs no git:

```bash
pipx install https://github.com/SayantanMandal2000/semiconductor-device-modeling/releases/download/mosfet-vX.Y.Z/pmmd-X.Y.Z-py3-none-any.whl
```

Or download the `.whl` from the Releases page and run `pipx install ./pmmd-X.Y.Z-py3-none-any.whl`
(useful on a machine without internet access to GitHub, as long as PyPI is reachable for numpy
and friends).

### 3.4 pip without a venv

```bash
pip install --user "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"
```

- **Windows, macOS:** works. If `pmmd` is "not recognized", add the folder pip prints in its
  warning (the user `Scripts` folder) to PATH, or use pipx.
- **Ubuntu 23.04+, Debian 12+ (and new WSL):** pip stops with *externally-managed-environment*.
  The system Python is protected on purpose. Use pipx (3.1). Do not use
  `--break-system-packages`: it can break tools of the operating system.

### 3.5 In a venv, for the Python API

```bash
python -m venv venv && source venv/bin/activate      # Windows: venv\Scripts\activate
pip install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"
python -c "from pmmd.solvers import DD2D; d = DD2D(L=100e-7); d.solve_dd(1.0, 1.0); print(d.drain_current()*100, 'uA/um')"
```

---

### 3.6 conda

`pmmd` is on PyPI; inside a conda environment, take the dependencies from conda and pmmd from pip:

```bash
conda create -n pmmd -c conda-forge python=3.12 numpy scipy matplotlib pyyaml
conda activate pmmd
pip install pmmd
```

A conda-forge package (`conda install -c conda-forge pmmd`) needs the recipe in
[`conda/recipe/meta.yaml`](../conda/recipe/meta.yaml) accepted by conda-forge once; the steps are
in [`conda/README.md`](../conda/README.md).

## 4. Example decks after a pip install

The doping-type library and the batch decks are inside the package, so these work from any
folder, with nothing else to download:

```bash
pmmd decks                                    # list the shipped decks and where they are
pmmd compare --list                           # doping types in the library
pmmd extract --doping-type punch_stop
pmmd doping --doping-type sims_punch_stop     # uses the shipped profiles/sims_boron_punch_stop.csv
pmmd batch decks/doping_variants.yaml -j 2    # "decks/..." is found inside the package
```

### Where pmmd looks for the doping-type library

```mermaid
flowchart TD
    A["--doping-lib FILE"] -->|not given| B["$PMMD_DOPING_LIB"]
    B -->|not set| C["./decks/doping_types.yaml<br/>(your own copy)"]
    C -->|not there| D["shipped library<br/>pmmd/decks/doping_types.yaml"]
```

The first one that exists wins. A batch deck path (`pmmd batch PATH`) is used as given if the
file exists; otherwise the deck of that name shipped in the package is used, so both
`decks/doping_variants.yaml` and `doping_variants.yaml` work.

### Editing the decks

```bash
pmmd decks --copy decks          # copies all decks and profiles/ into ./decks/
#   edit decks/doping_types.yaml: add your own types
pmmd compare --list              # now lists ./decks/doping_types.yaml
pmmd decks --copy decks --force  # copy again over your files (overwrites!)
```

A copy elsewhere is used with `--doping-lib DIR/doping_types.yaml` or
`export PMMD_DOPING_LIB=DIR/doping_types.yaml`. A relative `file:` profile path inside a
library is read from the library's own folder, so a copied library keeps working.

In the repository the decks are in `src/pmmd/decks/`.

---

## 5. Upgrade, pin, uninstall

| Task | pipx | pip |
|---|---|---|
| newest `mosfet` | `pipx upgrade pmmd` | `pip install -U "git+https://...git@mosfet"` |
| a fixed tag | `pipx install --force "git+https://...git@mosfet-vX.Y.Z"` | `pip install "git+https://...git@mosfet-vX.Y.Z"` |
| which version | `pmmd --version` | `pmmd --version` |
| remove | `pipx uninstall pmmd` | `pip uninstall pmmd` |

`pipx upgrade` reinstalls from the same source it was installed from (the branch, the tag, or
the wheel URL).

---

## 6. Making a release

Only when you decide to release. Nothing is published by ordinary pushes.

```mermaid
flowchart LR
    V["set __version__<br/>in src/pmmd/__init__.py"] --> C["CHANGELOG:<br/>[Unreleased] -> [X.Y.Z]"]
    C --> P["commit, push,<br/>review, submit"]
    P --> T["git tag mosfet-vX.Y.Z<br/>git push origin mosfet-vX.Y.Z"]
    T --> W["release.yml"]
    W --> B["build wheel + sdist<br/>twine check"]
    B --> I["install on Linux, Windows, macOS<br/>run pmmd from an empty folder"]
    I --> R["GitHub Release:<br/>.whl + .tar.gz attached"]
    I --> Y["PyPI<br/>(only if PUBLISH_PYPI = true)"]
```

### Steps

1. **Version.** In `src/pmmd/__init__.py` set `__version__ = "X.Y.Z"`. The wheel takes its
   version from there, and the workflow stops if the tag `mosfet-vX.Y.Z` and the version
   differ. (mosfet-v0.4.0 has `__version__ = "0.4.0"`; the next release sets e.g. "0.5.0"
   and tags `mosfet-v0.5.0`.)
2. **Changelog.** Move the `[Unreleased]` notes under a `[X.Y.Z]` heading with the date.
3. **Check.** `bash scripts/premerge.sh`, then push and get the change merged on `mosfet`.
4. **Optional dry run.** GitHub, *Actions > release > Run workflow* on `mosfet`: builds and
   tests the wheel on all three systems, publishes nothing. The built files are under the
   run's *Artifacts* (`dist`).
5. **Tag.**
   ```bash
   git checkout mosfet && git pull
   git tag -a mosfet-vX.Y.Z -m "mosfet-vX.Y.Z"
   git push origin mosfet-vX.Y.Z
   ```
6. **Watch** *Actions > release*. When it is green, the Release page of the tag has the
   `.whl` and `.tar.gz`. If you made the Release by hand first (with your own notes), the
   files are added to it; otherwise the workflow creates it with install instructions.

### What the workflow checks before publishing

| Job | What it does | Fails when |
|---|---|---|
| `build` | `python -m build`, `twine check --strict`, looks inside the wheel | tag ≠ version, metadata broken, decks or style file missing, pyyaml not a dependency |
| `install-check` | on Ubuntu (Python 3.10, 3.12, 3.13), Windows and macOS (3.12): install the wheel, then from an empty folder run `pmmd --version`, `pmmd-sim --version`, `pmmd decks`, `compare --list`, a library doping type with a file profile, `batch decks/doping_variants.yaml --check`, a short `idvg` solve, `decks --copy` | anything does not run on any of the five |
| `github-release` | attach files to the Release (tags only) | no permission, tag missing |
| `pypi` | upload with trusted publishing (tags only, and only if switched on) | name taken, publisher not set up |

The GitHub Release and PyPI jobs run only after **all** install checks pass.

### If a release goes wrong

- **Tag pushed with the wrong version:** delete the tag (`git push origin :refs/tags/mosfet-vX.Y.Z`
  and `git tag -d mosfet-vX.Y.Z`), fix, tag again. Nothing was published, because the build job
  stopped.
- **A bad wheel reached the GitHub Release:** fix, then re-run the workflow for the tag; the
  files are replaced (`--clobber`).
- **A bad version reached PyPI:** PyPI never lets you upload the same version twice. Yank it on
  pypi.org and release X.Y.Z+1.

---

## 7. Switching on PyPI

Off by default. When you want `pip install pmmd` to work:

1. **Name.** `pmmd` was free on PyPI on 2026-12-28. If it is taken by then, change only
   `name = "..."` in `pyproject.toml` (for example `pmmd-sim` or `pmmd-device`); the import
   (`import pmmd`) and the command (`pmmd`) stay the same. Update the `url:` in the `pypi` job of
   `release.yml` too.
2. **Trusted publisher on PyPI** (no password or token is stored in GitHub): create an account on
   pypi.org (with two-factor authentication), then *Your account > Publishing > Add a new pending
   publisher*: PyPI project name `pmmd`, owner `SayantanMandal2000`, repository
   `semiconductor-device-modeling`, workflow `release.yml`, environment `pypi`. A pending
   publisher reserves nothing; the project is created by the first upload.
3. **GitHub environment:** repository *Settings > Environments > New environment* named `pypi`
   (optionally add yourself as required reviewer, so every upload waits for your click).
4. **Switch:** *Settings > Secrets and variables > Actions > Variables > New variable*
   `PUBLISH_PYPI` = `true`.
5. The next tag publishes. Test first on TestPyPI if you like, with the same steps on
   test.pypi.org and `repository-url: https://test.pypi.org/legacy/` in the publish step.
6. **Check:** https://pypi.org/project/pmmd/ shows the version and the page from `docs/PYPI.md`;
   then `pipx install pmmd` (or `pip install pmmd`) and `pmmd --version`.
7. **conda-forge** (optional, after the first PyPI upload): [`conda/README.md`](../conda/README.md).

---

## 8. Troubleshooting

| What you see | Why | Fix |
|---|---|---|
| `pmmd --version` prints **nothing** | a shell **alias** or function named `pmmd` runs first | `type -a pmmd`; rename the alias in `~/.bashrc` (e.g. `alias pmmdenv=...`), `unalias pmmd` |
| `pmmd: command not found` | `~/.local/bin` (pipx, pip --user) not on PATH | `pipx ensurepath`, open a new terminal |
| `error: externally-managed-environment` | pip outside a venv on new Ubuntu/Debian | use pipx (3.1) |
| `doping-type library not found` | very old install, or `--doping-lib` / `$PMMD_DOPING_LIB` points to a missing file | `pmmd decks` shows the shipped one; unset `PMMD_DOPING_LIB`; upgrade |
| `deck decks/x.yaml not found` | not a shipped deck and not in this folder | `pmmd decks` lists the shipped ones |
| `ModuleNotFoundError: yaml` | install from before pyyaml became a dependency | upgrade (`pipx upgrade pmmd`) |
| `pmmd-sim: this command is now called 'pmmd'` | the old name | use `pmmd` |
| plots open windows on a server | `--show` or `PMMD_SHOW=1` | `--no-show`, or `export PMMD_SHOW=0` |
| push *rejected (non-fast-forward)*, or premerge: *your branch has split from origin/mosfet* | a commit that was already pushed was amended or rebased, so both sides have commits the other lacks (force pushes are blocked on `mosfet`) | `git sync` (alias below), or `git fetch origin && git rebase origin/mosfet`; if it conflicts: `git rebase --abort`, `git reset --soft origin/mosfet`, commit once, push |
| release job: *tag ... but the package version is ...* | tag and `__version__` differ | section 6, step 1; re-tag |
| git install asks for a password | typo in the URL, or the repository is private | check the URL; a private repository needs your GitHub login or a token |

---

### Git settings that prevent the split (once per machine)

```bash
git config --global pull.rebase true          # pull puts your commits on top, no merge commits
git config --global rebase.autoStash true
git config --global fetch.prune true
git config --global rerere.enabled true       # remember conflict fixes
git config --global alias.sync '!git fetch origin && git rebase origin/$(git branch --show-current)'
git config --global alias.amend '!f() { if git merge-base --is-ancestor HEAD @{u} 2>/dev/null; then echo "amend refused: this commit is already pushed. Make a new commit instead."; exit 1; fi; git commit --amend "$@"; }; f'
```

Routine: `git sync` before work; apply, premerge, commit, push at once; fix an unpushed commit
with `git amend`, a pushed one with a new commit.

---

## 9. Old command name `pmmd-sim`

The command was called `pmmd-sim` up to mosfet-v0.2.0. It is now `pmmd`. `pmmd-sim` still
works for one more release: it prints a one-line notice to stderr and runs `pmmd` with the same
arguments, so old scripts keep working. Replace `pmmd-sim` with `pmmd` in your scripts; the
options and results are the same. Run logs moved from `logs/pmmd-sim/` to `logs/pmmd/`.
