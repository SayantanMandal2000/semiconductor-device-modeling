# Changelog
All notable changes follow [Keep a Changelog](https://keepachangelog.com/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]
- Migrate notebooks to `import pmmd` instead of redefining models inline.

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
