# Changelog
All notable changes follow [Keep a Changelog](https://keepachangelog.com/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]
- Migrate notebooks to `import pmmd` instead of redefining models inline.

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
