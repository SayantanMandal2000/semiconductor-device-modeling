# Patches

Changes that move, rename or delete files come as `git format-patch` files instead of zips,
because `git am` applies renames and deletions exactly and keeps the commit message and author.
They are kept here as a record, in the order they were applied on `mosfet`.

Each patch is already a commit on `mosfet`: do **not** apply one again on a branch that has it.
Use them to rebuild the history on a fresh checkout, or to read what changed.

| # | File | Commit | What it does | Docs |
|---|---|---|---|---|
| 1 | [0001-rename-command-pmmd.patch](0001-rename-command-pmmd.patch) | Rename simulator command pmmd-sim to pmmd (pmmd-sim kept as deprecated alias) | Command `pmmd-sim` → `pmmd`; `pmmd-sim` stays one release as an alias with a notice; logs in `logs/pmmd/`; `run_pmmd_demo.sh` → `run_demo.sh`; testbench, premerge, CI, docs and decks use the new name | [INSTALL_AND_RELEASE §9](../docs/INSTALL_AND_RELEASE.md#9-old-command-name-pmmd-sim) |
| 2 | [0002-install-without-clone.patch](0002-install-without-clone.patch) | Ship example decks in the package, add pmmd decks, pyyaml runtime dep, release workflow | `decks/` → `src/pmmd/decks/` (shipped in the wheel, found from any folder); `pmmd decks [--copy DIR]`; `pyyaml` a runtime dependency; `.github/workflows/release.yml` (wheel and sdist to the GitHub Release, PyPI when switched on); `tests/test_shipped_decks.py`; 2 testbench cases | [INSTALL_AND_RELEASE](../docs/INSTALL_AND_RELEASE.md) |
| 3 | [0003-fix-ioff-below-floor.patch](0003-fix-ioff-below-floor.patch) | Fix I_off of devices whose off-current is below the numerical floor | I_off was the current at the lowest V_GS kept (e.g. 1.7e-6 instead of 2.8e-10 uA/um); now extrapolated along the subthreshold slope, row `ioff_extrap_from`; tests in `test_extract.py` | [guide, messages table](../SIMULATOR_GUIDE.md) |
| 4 | [0004-fix-solver-noise-floor.patch](0004-fix-solver-noise-floor.patch) | Fix solver stalls in the deep off state | A bias point with I_D below the noise floor (1e-10 A/cm) is accepted once the potential has converged, instead of 300 Gummel iterations and nested splits (L = 970 nm TiN: > 25 min -> 27 s); `below_floor`; tests in `test_dd2d.py` | [guide, messages table](../SIMULATOR_GUIDE.md) |
| 5 | [0005-release-mosfet-v0.3.0.patch](0005-release-mosfet-v0.3.0.patch) | Prepare release mosfet-v0.3.0 | `__version__ = "0.3.0"`, read by `pyproject.toml` (one place for the version); CHANGELOG section `[mosfet-v0.3.0] - 2026-12-22` with highlights; install guide and sample log updated | [INSTALL_AND_RELEASE §6](../docs/INSTALL_AND_RELEASE.md#6-making-a-release) |
| 6 | [0006-add-pmos.patch](0006-add-pmos.patch) | Add p-MOSFET: --type p | p-MOSFET solved as the mirror image of the n-MOSFET (`src/pmmd/polarity.py`, `polarity=` in MOS2D/DD2D); hole mobility, v_sat, beta, E_c defaults; source-referenced V_SG, V_SD, I_SD in tables, CSV and plots; `--vt-target` for p; maps/bands/profile refuse p for now; `tests/test_pmos.py` | [guide §3, p-MOSFET](../SIMULATOR_GUIDE.md#p-mosfet---type-p) |
| 7 | [0007-plot-nmos-pmos-together.patch](0007-plot-nmos-pmos-together.patch) | pmmd plot: overlay n- and p-MOSFET runs on the same axes | p columns (VSG_V, ISD_..., minusQG_..., gm_over_ISD) share the panels of the n columns; mixed axes "VGS (n) / VSG (p)", "ID (n) / ISD (p)"; design overlay reads p runs; test in `test_pmos.py` | [guide §3, p-MOSFET](../SIMULATOR_GUIDE.md#p-mosfet---type-p) |
| 8 | [0008-pmos-testbench-hole-mobility.patch](0008-pmos-testbench-hole-mobility.patch) | pMOS testbench cases and hole mobility check | testbench `pmos` category (7 cases); hole mu0 125, E_c 0.85 MV/cm fitted to the Lombardi hole curve (within 5 %, 0.3-1.2 MV/cm); mueff note Q_inv/3 for holes; regression test in `test_pmos.py` | [guide §3, p-MOSFET](../SIMULATOR_GUIDE.md#p-mosfet---type-p), [tb/README.md](../tb/README.md) |

## Applying

```bash
git checkout mosfet && git pull
git am --3way patches/0001-rename-command-pmmd.patch      # one at a time, in order
git log --oneline -1                                       # the patch's commit message
pip install -e .                                           # after a patch that changes pyproject.toml
bash scripts/premerge.sh
git push origin HEAD:refs/for/mosfet
```

Check a patch without applying it: `git apply --stat FILE` (what it touches) and
`git apply --check FILE` (whether it applies here).

If `git am` stops ("patch does not apply"): `git am --abort` puts everything back. The usual
reason is that the patch is already in (look for its message in `git log`) or the earlier
patch is missing.

## Adding a patch

```bash
git format-patch -1 HEAD -o patches/                       # the last commit
mv patches/0001-*.patch patches/000N-short-name.patch      # next number, short name
```

Add a row to the table above. Patch files are stored byte for byte (`*.patch -text` in
`.gitattributes`), so line endings are never changed on Windows.
