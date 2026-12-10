# Changelog
All notable changes follow [Keep a Changelog](https://keepachangelog.com/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]
- Migrate notebooks to `import pmmd` instead of redefining models inline.

## [mosfet-v0.2.0] - 2026-12-10
Branch `mosfet`.

### Added
- `pmmd-sim` command-line tool for the 2D drift-diffusion simulator:
  `idvg` (transfer), `idvd` (output), `extract` (figures of merit), `sweep`
  (figures of merit versus L, t_ox, x_j, N_a, mu0 or v_sat) and `maps` (2D potential
  and electron density, surface potential and barrier). Each command prints a table
  and writes CSV, PNG and `run.log` to `sim-results/<command>_<time>/` (ignored by git).
  Lengths accept units (`100nm`, `0.1um`); voltages accept lists or `start:stop:step`.
- `pmmd.extract`: parameter extraction for any I-V data: constant-current and
  max-g_m threshold voltage, subthreshold swing, DIBL, I_on, I_off, g_m, g_ds, r_o,
  intrinsic gain, and `figures_of_merit` for all of them at once.
- Regression testbench `tb/` for `pmmd-sim`: 51 cases and 290 checks in five
  categories (cli, device, physics, numerics, consistency); golden figures of merit
  for a device matrix (L = 400-40 nm, t_ox, N_a, x_j, mu0); physical invariants and
  trends, including cross-case comparisons; SS >= 59.5 mV/dec on every extraction.
  Runner with tag/case selection, parallel jobs, `tb.log`, JUnit XML and a Markdown
  report in `tb-results/` (ignored by git). `make tb`, `make tb-regression`.
- CI workflow `testbench`: smoke cases on every push to `mosfet` and on pull
  requests; all cases weekly, on `mosfet-v*` tags and on demand.
- Unit tests for the CLI and for extraction on synthetic curves with known answers.

### Fixed
- Subthreshold swing extraction used the steepest local slope and could be thrown off
  by kinks; it is now a least-squares fit over a window clear of the numerical noise
  floor (between I_crit/1000 and I_crit/10 for figures of merit) and ignores
  non-positive currents. Found by the testbench, which reported a non-physical
  48 mV/dec for t_ox = 3 nm (correct value 77 mV/dec).
- `pmmd-sim` rejected voltage values starting with `-` (for example
  `--vgs -0.2:1.2:0.05`); they are now accepted. Found by the testbench.

### Changed
- `MOS2D` / `DD2D`: no change in results; the CLI selects the channel grid
  (`--grid fast|normal|fine` = 2, 1, 0.5 nm). The regression shows the fast and
  normal grids agree to 0.01 % in SS and I_on.

## [mosfet-v0.1.0] - 2026-12-02
Branch `mosfet`: extended MOSFET physics and modeling, developed separately from the
course repository on `main`.

### Added
- 2D drift-diffusion simulator `pmmd.solvers.DD2D` for planar bulk n-MOSFETs:
  Poisson and electron continuity on the MOS2D cross-section, Scharfetter-Gummel
  edge currents, Gummel iteration with bias ramping, constant mobility or velocity
  saturation; `sweep_vgs`, `sweep_vds`, `drain_current`, `inversion_charge`.
- Validation tests for DD2D: Bernoulli-function identities, zero current in
  equilibrium, source current = drain current (1e-6), long-channel linear-region
  current within 5 % of mu q Q_inv V_DS / L, long-channel SS within 5 % of
  m V_T ln 10, saturation and the velocity-saturation limit.
- Test reporting: `check`, `check_range` and `plot` fixtures; numerical validation
  report; `test-results/` with timestamped logs, JUnit XML, plots, `metrics.json`,
  `summary.md` and a one-page `report.html` (ignored by git).
- CI on the `mosfet` branch: live log, validation table in the job summary, inline
  plots (via the `ci-plots` branch), JUnit test report, and logs and plots as
  artifacts.
- Example figure `figures/dd2d_iv_L100nm.png`.

### Changed
- Notebooks reorganised around the MOSFET: `1_mos_gate` (10-13),
  `2_long_channel_mosfet` (14-17), `3_short_channel_mosfet` (18-21),
  `4_multigate_mosfet` (22), each with a README; chapter numbers unchanged.
- Part IV notebooks (19-22) import their models and solvers from `pmmd`.
- `MOS2D` takes an optional channel grid spacing `hc`.

### Removed (on this branch only; unchanged on `main`)
- Semiconductor fundamentals, junctions, solved exams, errata register, course
  book and website.

## [1.0.0] - 2026-12-01
### Added
- LaTeX book sources (26 chapters, appendices A–I) and path-independent build tools.
- 192 IEEE-style figures.
- CI: tests on Python 3.10–3.12, weekly notebook execution, book PDF on tags, Jupyter Book on Pages.
- README, CITATION.cff, CONTRIBUTING, issue and PR templates.

## [0.2.0] - 2026-12-01
### Added
- 26 lecture and examination notebooks, numbered by book chapter, outputs stripped.
- Errata register with 17 corrections to official exam solutions; 7 are verified by tests.

## [0.1.0] - 2026-12-01
### Added
- `pmmd` package: constants, materials, statistics, transport, junctions, MOS, MOSFET, scaling.
- Solvers: 1D Newton Poisson, 2D bulk-MOSFET Poisson, 2D double-gate Poisson.
- Test suite: limiting cases, book values, O(h²) convergence.
