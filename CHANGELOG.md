# Changelog
All notable changes follow [Keep a Changelog](https://keepachangelog.com/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]
- Migrate notebooks to `import pmmd` instead of redefining models inline.

Towards mosfet-v0.4.0 (not released yet: the heading `## [mosfet-v0.4.0] - <date>` is set on
release day).

First release on PyPI: `pip install pmmd` (and `pipx install pmmd`); conda through pip in a conda
environment, conda-forge recipe in `conda/recipe/`.

Highlights: p-MOSFETs (`--type p`, hole mobility fitted to the universal curve), the CMOS
inverter (`pmmd inverter`: VTC, V_M, noise margins, gain, short-circuit current, W_p/W_n
sizing), C-V of the gate with calibration to measured data (`pmmd cv`), n and p runs overlaid
by `pmmd plot`.

### Added: quantum confinement and poly depletion in 2D
- `--quantum` and `--poly-doping N` in every device command, n- and p-MOSFET: density gradient along
  the vertical grid lines, coupled in the Gummel loop; exact 1D poly charge as the gate boundary.
  Off by default: results without the options do not change. Inversion charge within 2 mV of the
  1D solver of `pmmd cv`.
- `pmmd quantum`: every characteristic and spec with and without (and with poly depletion), side by
  side: table with changes, characteristics.png, channel.png, quantum_compare.csv.
- `cv --variant` figure: solid = QS and dashed = HF in every panel; "quantum" is listed as a common
  setting only when all variants use it. Accumulation also checked against Schroedinger-Poisson.

### Added: local variation (mismatch) and chapter 32
- `pmmd mismatch`: sigma of V_t from random dopants, metal grains and line-edge roughness, A_VT, shares, Pelgrom's
  law. The grains are weighted by dV_t/dphi_m along the gate (adjoint 2D solution); `--direct N` checks it.
- `variation --local [rdf,grains,ler]`: the local sources in the Monte Carlo, with global and local sigma; `--vary` is
  now optional with it. `inverter --sigma-vt`: spread of V_M, noise margins and delay.
- `DD2D.gate_dphi`: work function that varies along the gate.
- Notebook chapter 32, process variation: error propagation, Pelgrom's law, grains, edges, the inverter, yield.

### Added: notebook chapters 30 and 31
- 30 channel mobility and the p-MOSFET (scattering, effective field, universal curve, mirror image,
  n against p with gate length); 31 CMOS inverter (new part `7_circuits`: transfer curve, noise
  margins, gain, supply scaling, delay and energy, W_p/W_n, aged p-MOSFET).
- `scripts/regen_guide.sh` now makes every figure of the simulator guide; all redrawn in Origin style.

### Changed: figures look like Origin graphs
- Every figure of `pmmd` and of the notebooks: Arial, black frame with ticks outwards and minor ticks, Origin's colours, a
  symbol per curve, and room for the legend. `--plot-style ieee` or `PMMD_STYLE=ieee` gives the former IEEE look.
- Notebook part 6, chapter 29: how the simulator works (finite volumes, Scharfetter-Gummel, Newton, Gummel loop, checks).

### Added: notebook chapters 25-28
- 25 quantum confinement and poly depletion, 26 gate leakage, 27 GIDL and SRH, 28 self-heating: derivations, checks
  against exact or independent results, figures. Chapter 24: worked example, a p-MOSFET that lasts 10 years.

### Added: aging by BTI and hot carriers
- `pmmd aging`: interface traps along the channel after years of operation, V_t shift and loss of current against
  time, fresh and aged I_D-V_GS, lifetime against the supply voltage and the highest V_DD for `--years`.
  `--stress-vds 0` for BTI alone, `--duty`, criteria `--dvt-max` and `--loss-max`, calibration `--bti-scale`,
  `--hci-scale`, `--alpha-it`. n- and p-MOSFET; default temperature 398 K.
- BTI: oxide field, temperature and t^(1/6) (reaction-diffusion). Hot carriers: energy from the field averaged over
  65 nm, one hot or many colder carriers per bond, t^(1/2). Traps act as charge and scattering in the 2D solver.
- Notebook chapter 24, transistor aging, with the derivations.

### Added: random dopant fluctuation
- `pmmd rdf`: sigma of V_t (lin / sat), I_on and I_off because the dopants are atoms at random places; map of the
  V_t shift per atom, A_VT, random devices, scaling with the gate area (`--W`, `--lengths`), comparison with the
  long-channel formula and with a fit to 3D simulations. `--direct N` solves N random devices in full.
- Impedance field method on the linearized 2D equations (one adjoint solve per bias), with every model of the
  device in it: quantum correction, poly depletion, traps, field-dependent mobility, n- and p-MOSFET.
- Notebook part 5, "Real-device effects", chapter 23: random dopant fluctuation, with the derivation.

### Added: self-heating
- `--self-heating` in every command that solves the 2D device: heat equation in the silicon with the Joule
  heat of the solution, iterated with the current until steady. Local mobility and v_sat; V_T, n_i, E_g at
  the source end of the channel. `extract` lists power, channel and peak temperature. Off by default.
- Outside the simulated silicon: spreading into a bulk wafer (`--heat-width`), a buried oxide (`--box`) or
  a measured thermal resistance (`--rth`); `--k-si` sets the conductivity of the silicon.
- `pmmd heat`: I_D-V_DS with and without, temperature against power, temperature map, R_th.

### Added: GIDL and SRH leakage at the drain
- `pmmd leakage`: the off-state drain current split into subthreshold, gate leakage, GIDL and SRH
  against V_GS, the V_GS of least leakage, the body current and a map of the generation.
- `--gidl` in `idvg`, `extract`, `design` and `quantum`: GIDL, SRH, body current and total off current.
  Calibration: `--gidl-a`, `--gidl-b`, `--srh-tau`, `--no-tat`. Off by default.
- Band-to-band tunnelling with the field averaged along the tunnelling path (Kane), so nothing flows
  at zero bias or where the bands bend by less than the gap; SRH with trap-assisted tunnelling (Hurkx).

### Added: gate leakage by tunnelling
- `pmmd ig`: I_G-V_GS with the source-overlap, channel and drain-overlap parts, off-state leakage,
  several oxide thicknesses (`--eot-list`) and a high-k stack against SiO2 of the same EOT
  (`--vs-sio2`). Tsu-Esaki supply with WKB transmission through every layer of the stack; discrete
  levels with `--quantum`; n- and p-MOSFET, metal and poly gates.
- `--gate-leakage` in `idvg`, `idvd`, `extract`, `design` and `quantum`: I_G on / off and the total
  off current. `--ig-layer` sets a barrier and mass, `--ig-scale` calibrates. Off by default.
- Without fitting, SiO2 at V_G = 1 V is within 15 % (classical) and a factor 3 (quantum) of the BSIM4
  formula from 1.2 to 3 nm.

### Fixed: zigzag of density and velocity near the drain
- In saturation the electron density and velocity alternated from node to node in the last nm before
  the drain (velocity up to 35 % above v_sat with `--quantum`, 3 % without). The driving force of the
  velocity saturation is now a second-order upstream average. Currents change by less than 0.15 %
  at 100 nm and up to 1 % at 30 nm (1-2 nm grid), and converge to the same values on finer grids.

### Added: C-V of the MOS gate (`pmmd cv`)
- Quantum correction: `--quantum` (density gradient, electrons and holes, oxide penetration); off by
  default. On 2 nm SiO2 at 1e18: T_inv +0.24 nm, V_t +87 mV, charge centred 1.3 nm deep. Checked
  against self-consistent Schroedinger-Poisson (T_inv within 0.01 nm electrons, 0.05 nm holes).
  Works with poly gates, variants, batch and `--fit`; new cv_quantum.csv (carriers against depth).
- Poly-gate depletion: `--poly-doping N` for an n+ / p+ poly gate (the default gates); the 1D
  solver also solves the poly, so C drops in inversion with V_FB unchanged. Metal gates (TiN, W,
  Al, numeric phi_m) stay ideal and are the default behaviour: without the option nothing changes;
  a metal gate with the option is refused. New T_inv (inversion CET at V_t + 1 V) in
  cv_extract.csv, the comparison (T_inv, dT_inv) and batch summaries; poly-aware V_FB and V_t
  extraction; `--fit poly`. 1e20 on 2 nm SiO2 adds 0.40 nm to T_inv; checked against the
  depletion approximation and the p+/n mirror.
- 1D MOS-capacitor solver (`pmmd.cv`) on the vertical cut at the channel centre: the device's
  gate stack, doping (implants, anneals, SIMS files), phi_m, Q_f, D_it, T, n or p body; Poisson
  with Boltzmann carriers, Newton on a graded grid to 4 depletion widths; ~1 s per curve.
- Quasi-static and high-frequency C = dQ_G/dV_G from the linearized equations (HF: minority
  carriers and traps frozen). Checked against theory: V_FB = phi_ms, QS back to C_ox, HF plateau,
  V_FB shift -q Q_f / C_ox, n body the exact mirror of p.
- Standard extraction for simulated and measured curves: CET, Mott-Schottky N and the profile
  N(W) (Savitzky-Golay slope, not within 2 Debye lengths), V_FB by the flat-band capacitance,
  Q_f, V_t, D_it by the high-low method with the Berglund surface potential. Recovers N within
  1 %, V_FB within 2 mV, Q_f within 1 %, D_it within 2 % of the device.
- Calibration: `--measured FILE` (fF/um2, uF/cm2, F/cm2, F or pF with `--area`; HF or QS;
  `--measured-qs` for high-low on data) and `--fit eot,phi_m,qf,na,dit`: least squares, seconds;
  recovers EOT, phi_m and doping of a synthetic wafer from 0.3-0.5 % noise.
- Files: cv.csv, cv_extract.csv (model / simulated / measured), cv_doping_profile.csv,
  cv_dit.csv, cv_fit.csv, cv_fit_curve.csv, cv.png (C-V, Mott-Schottky, profile, D_it).
- Real V_G for `--type p` (no source-referenced relabelling); `--vg` takes negative ranges.
- Many variants in one run: `--variant "LABEL: OPTIONS"` (repeatable) and `--sweep NAME=V1,V2,...`;
  common options apply to all; one overlay figure (cv_compare.png, one colour per variant), one
  table (cv_compare.csv), each curve in variant_NN/. Eight variants in about 3 s.
- With `--show` only the C-V figure opens (the doping plot is saved, not shown).
- Comparison table: changes against the first variant (dCET, dV_FB, dV_t, to 1 mV / 1 pm), and a `*`
  on Q_f values that are not a fixed charge (non-uniform doping, traps) with the reason
  (`Q_f_note` in cv_compare.csv); V_FB and V_t marked on each curve in cv_compare.png.
- `--unit uF/cm2` (default fF/um2) for every C in tables, CSV files and plots.
- Comparison figure: the first variant is the reference (thick, on top), each variant has a colour
  and a line style, panel (d) is the change of C/C_ox against the reference (small shifts visible),
  the title lists the common settings; without `--vg` the range is V_FB - 1 V .. V_t + 1 V of all
  variants; the table shows the key columns (`--wide`: all).
- CET of a simulated curve is read at V_FB -/+ 2 V (accumulation), so it no longer depends on the
  `--vg` range (a measured curve still uses its C_max).
- Batch decks take `command: cv`: C-V values in the summary, the curves overlaid in cv_compare.png.
- Every command: a figure opened by `--show` is scaled for the screen (about 1250 px wide, text and
  lines scaled together; `PMMD_SHOW_WIDTH`), so it stays readable in a large or maximized window;
  the saved files keep their paper size.
- `tests/test_cv.py` (13 tests); testbench `cv` category (5 cases); guide section 5.13.

### Added: PyPI and conda packaging
- `pyproject.toml`: simulator description, PyPI page from `docs/PYPI.md` (absolute links: the
  relative links of README.md do not work on pypi.org), maintainer, keywords, classifiers, project
  URLs (guide, changelog, source, issues).
- `conda/recipe/meta.yaml`: conda-forge recipe (noarch python, built from the PyPI sdist; tests
  `pmmd --version`, `pmmd decks`, `import pmmd`), and the steps to submit it.
- docs/INSTALL_AND_RELEASE.md: `pip install pmmd`, conda (pip inside a conda environment now,
  `conda install -c conda-forge pmmd` once the recipe is accepted), switching on PyPI.

### Added: p-MOSFET (`--type p`)
- `--type p`: n-type body, p+ source/drain, holes in the channel, p+ poly gate (5.17 eV) by default.
  Works in idvg, idvd, extract, design, sweep, compare, batch, variation, ac, rsd, vsfit, mueff
  and ade; maps, bands and profile stop with a message (not yet).
- Solved as the mirror image of the n-MOSFET (`pmmd.polarity`, MOS2D/DD2D `polarity="p"`): doping
  species swapped, phi_m' = 2 chi + E_g - phi_m, Q_f' = -Q_f, D_it unchanged; the n-channel solver
  runs unchanged. With the same transport model the two agree to 1e-11.
- Hole parameters by default: mu0 125 cm^2/Vs, v_sat 8e6 cm/s, beta 1, E_c 0.85 MV/cm,
  Caughey-Thomas for holes, E_eff with Q_inv/3. `--mu0`, `--vsat`, `--ecrit` now default to the
  value of the device type (given values win); `--body-type` defaults to the type's body.
- A p run takes and reports source-referenced values, V_SG, V_SD, V_SB, I_SD (positive when on),
  in tables, CSV headers and plot labels; V_t is |V_t,p|; gate charge -Q_G.
- `--vt-target` and the low-overdrive hint use dV_t/dphi_m = -1 for a p-MOSFET.
- Doping output (doping.csv, doping.png) shows the real device; panel (b) shows the donors.
- Default device, L = 100 nm: I_on 292 uA/um (p) against 671 uA/um (n), |V_t,lin| 0.165 V.
- `tests/test_pmos.py`: mirror of the device description, exact mirror of the currents, hole
  parameters, labels, defaults, end-to-end run, refused field commands. Guide section 3
  "p-MOSFET".
- `pmmd plot` overlays n and p runs on the same axes: the p columns (VSG_V, ISD_..., minusQG_...,
  gm_over_ISD) share the panels of the n columns, a mixed plot names both ("VGS (n) / VSG (p)");
  `--what design` reads p runs too.
- Hole mobility checked against the universal curve: with `--mobility field`, mueff --type p
  (L = 1 um, N_d = 1e17) follows the Lombardi hole model (TCAD default hole parameters) within 5 %
  from 0.3 to 1.2 MV/cm, after fitting mu0 120 -> 125 cm^2/Vs and E_c 1.2 -> 0.85 MV/cm.
  The mueff note shows Q_inv/3 for holes. Electron defaults unchanged.
- Testbench: new `pmos` category, 7 cases (2 smoke): labels and CSV names, bands refused, golden
  L = 100 nm figures of merit, exact mirror of the n-MOSFET, --vt-target 0.3, hole mu_eff.

### Added: CMOS inverter (`pmmd inverter`)
- New command: an n- and a p-MOSFET of the same geometry, V_t matched (`--vt-target`, default
  0.3 V for both; `--default-gates` for n+/p+ poly), simulated once on I-V tables over
  [0, V_DD] (21 x 11 points by default; one device per table in a zig-zag; both tables at once
  with `-j 2`), then the VTC from W_n I_n = W_p I_p at the output (`pmmd.inverter`: monotone
  cubic interpolation, log I along V_G).
- Reports V_M, V_IL, V_IH, V_OH, V_OL, NM_L, NM_H, peak gain and the short-circuit current
  (inverter_summary.csv, inverter.csv, inverter.png); `--wp-wn` takes values, lists and `auto`
  (W_p/W_n for V_M = V_DD/2); `--tables DIR` reuses saved tables for new ratios in seconds.
- L = 100 nm, V_DD = 1 V: W_p/W_n = 1.69 for V_M = 0.5 V, NM_L 0.420 V, NM_H 0.424 V, gain 36.
- With `--show` only inverter.png opens; the doping plots of the two devices are saved in
  nmos/ and pmos/ but not shown.
- `tests/test_inverter.py` (square-law tables: symmetry, sizing, errors, CLI with --tables; a
  slow real run); testbench `inverter` category (2 cases); guide section 3 "CMOS inverter".

## [mosfet-v0.3.0] - 2026-12-22
Branch `mosfet`. Package version 0.3.0 (the package version now follows the mosfet release
tags; it was 1.0.0 on this branch, as on `main`, where the course package stays 1.0.0).
`pyproject.toml` takes the version from `src/pmmd/__init__.py` (`__version__`), so the wheel,
`pmmd --version` and the release tag check all read the same number.

Highlights:
- The simulator command is `pmmd` (was `pmmd-sim`, kept one more release as an alias); it
  installs without cloning (`pipx install "git+https://...@mosfet"`, or the wheel attached to
  this release), with the example decks shipped in the package and `pmmd decks`.
- Device physics: high-k gate stacks and EOT (`--gate-stack SiO2:0.5nm,HfO2:2nm`, `--eot`),
  gate stack charges (work function, fixed charge, interface traps), doping stages 0-4
  (boxes, Gaussian and Pearson implants, diffusion, anneals, delta layers, profiles from files),
  mobility models, temperature, body bias, oxide capacitance fix.
- Analysis: fair comparison (equal V_t / equal I_off), I_on-I_off trade-off, leakage depth,
  compact-model extraction, AC small-signal, an ADE-style session, batch decks and doping-type
  comparison.
- Process variation: `pmmd variation` / `pmmd mc` (Monte Carlo statistics and sensitivities).
- Plotting: band diagrams (`pmmd bands`), field maps with cutlines, GIF animations, `pmmd plot`
  to redraw or overlay saved runs, PDF/SVG/EPS/TIFF export.
- Robustness: I_off below the numerical floor extrapolated along the subthreshold slope; the
  solver no longer stalls in the deep off state (L = 970 nm TiN: > 25 min -> 27 s).
- Tooling: run logs, plot windows, testbench (81 CI cases), premerge (with the split-branch check),
  release workflow (wheel built and install-checked on Linux, Windows and macOS).

### Fixed: solver stalls in the deep off state
- A bias point whose drain current is below the numerical floor (1e-10 A/cm = 1e-8 uA/um) could
  not converge: most of the body holds almost no electrons (n << 1e-20 cm^-3, down to the 1e-30
  clamp, under a reverse-biased drain or an accumulated surface), where phi_n jumps by volts
  each iteration, so the phi_n test never passed; the point ran 300 Gummel iterations and was
  split up to 4 times. The potential had converged after ~2 iterations (to ~1e-14 V).
- DD2D now accepts such a point once psi has stopped changing (< 1e-9 V) and |I_D| has stayed
  below the floor for 5 iterations (`below_floor`, log event `gummel_noise_floor`). Extraction
  already leaves these points out (continuity error far above 1 %).
- TiN gate, V_DS = 1 V: L = 970 nm, 13 points from -0.3 V: over 25 min (8 points not
  converged) -> 27 s, all converged; L = 1 um, 10 points: 78 s -> 32 s. Currents above the floor
  unchanged (0.06-0.1 %, within the solver tolerance); every testbench reference unchanged.
- `tests/test_dd2d.py`: the stalling point is accepted below the floor without splitting; points
  above the floor are not affected.

### Fixed: I_off of devices whose off-current is below the numerical floor
- When the deep-off points (below ~1e-9 uA/um) were left out of the extraction, the curve
  started above V_GS = 0 and I_off silently became the current at the lowest point kept (e.g.
  I(0.25 V) = 1.7e-6 instead of 2.8e-10 uA/um for TiN on HfO2, L = 100 nm). It also made I_off
  appear to rise with phi_m in `variation`. I_off is now extrapolated along the subthreshold
  slope (log-linear fit of the lowest points below I_crit), marked by the row `ioff_extrap_from`
  (the V_GS it was extrapolated from) and a note; nan if no subthreshold slope is available.
  Affects I_off and I_on/I_off in extract, sweep, compare, batch and variation for such devices.

### Added: process variation
- `pmmd variation` (alias `mc`): Monte Carlo over device parameters. `--vary L=3%,tox=2%,Na=5%,phi_m=20mV`
  (relative or absolute 1-sigma; L, tox, eot, xj, Na, phi_m, mu0, qf, dit, T), Gaussian cut at
  +-3 sigma, `--seed` for repeatable samples, `-n` samples run as `pmmd extract` `-j` at a time.
- Statistics of V_t,lin, V_t,sat, SS, DIBL, I_on, I_off (nominal, mean, sigma, sigma/mean,
  min, max; currents also in decades): `variation_summary.csv`, `samples.csv`.
- Sensitivity: nominal and +-1 sigma runs per parameter give the change per sigma, the share of
  the variance and the linear RSS next to the Monte Carlo sigma (`sensitivity.csv`;
  `--no-sensitivity` to skip); the dominant parameter of V_t,sat is printed.
- Plots: `variation.png` (histograms), `ion_ioff_cloud.png`, `sensitivity.png`.
- The nominal device runs first and sets a per-run timeout (5x its time, at least 60 s;
  `--timeout`); a stalled or failed sample is left out and listed, a failed +-1 sigma run only
  drops that parameter's sensitivity. The uncertainty of sigma from n samples is printed.
- All `extract` options apply to the samples (`--vg-step`, `--von`, `--icrit`, ...).
- batch: `_run_one(..., timeout=)`; a run stopped by its timeout has status "timed out" (exit 124).
- `tests/test_variation.py` (statistics and sensitivities checked against a linear device model;
  a real run in the slow tests), testbench case `variation_bad_sigma`, guide section 5.12.

### Added: plotting
- `pmmd bands`: band diagrams at several biases: (a) the gate stack zoomed, each dielectric with
  its own bands from its band gap and conduction-band offset (Robertson 2000), gate Fermi
  level; (b) the vertical cut into the body; (c) along the channel at `--cut-depth`. E_c, E_v,
  E_Fn, E_Fp from the source Fermi level. Prints E_c - E_Fn at the surface, the barrier top and
  the field in each dielectric layer; `bands_vertical.csv`, `bands_lateral.csv`.
- `maps --fields psi,n,p,E,J,phin,Ec,doping`: any of 8 maps, with dielectric layers, Si surface
  and junction outlines; `J` with flow lines of the conventional current. Without `--fields` the
  figure is as before. `fields.npz` also holds p, E_x, E_y, J_x, J_y and the net doping.
- `maps --cut x=POS|y=DEPTH` (repeatable): every field along the line in `cut_*.csv`, chosen
  fields plotted in `cuts.png`, the lines marked on the maps.
- `--animate` (`bands`, `maps`): a GIF stepping through a V_GS list or range, fixed axes / colour
  scale; `--fps`. With `--show` the animation plays in a loop in its own window; without a
  window the GIF opens in the system viewer.
- `pmmd plot RUN...`: redraw or overlay saved runs from their CSV files without simulating:
  any results CSV (panels per quantity, colour = run, style = bias, automatic log axis),
  `design` (8 panels) and `fom` (bars); `--what`, `--list`, `--labels`, `--log`, `--title`.
- `--format png,pdf,svg,eps,tiff` and `--dpi` on every command that draws (PNG always written;
  copies next to it); `$PMMD_FORMAT`, `$PMMD_DPI` for all runs, inherited by batch/compare runs.
- DD2D `current_density()` (node J_x, J_y from the Scharfetter-Gummel edge currents; integrates to
  the drain current) and `hole_density()`.
- `tests/test_plotting.py` (28), testbench cases `bands_stack`, `maps_fields_cut`,
  `figure_format_bad`; guide sections 5.5, 5.5b, "Figure formats", "pmmd plot".

### Added: high-k gate stacks and EOT
- `--gate-stack LAYERS`: layered gate dielectric from the silicon up, `MATERIAL:THICKNESS,...`
  (e.g. `SiO2:0.5nm,HfO2:2nm`). Materials SiO2, Si3N4, Al2O3, HfSiO, Y2O3, HfO2, ZrO2, La2O3,
  TiO2, or `k22` for any k. `--eot`: alone = SiO2 of that thickness; with a stack the top layer is
  sized to reach it. `--tox` (plain SiO2) cannot be combined with either.
- MOS2D/DD2D `stack=[(k, t), ...]`: each layer meshed with its own permittivity (at least two
  cells per layer, nodes on every boundary, height-weighted permittivity on boundary rows);
  attributes `layers`, `eot`, `cox`. One SiO2 layer is meshed exactly as before: no result changes.
- C_ox from the series stack everywhere it is used: body-effect theory (gamma), Q_f and D_it
  shifts; Gauss's law in `mueff` uses the k of the layer on the silicon.
- `eot` row in `figures_of_merit.csv` for stack / `--eot` runs, `EOT (nm)` batch column, `eot`
  sweepable, ADE design variables `gate_stack` and `eot` (they replace `tox`); runs print the stack.
- Checked: same EOT gives the same V_t and SS at L = 1 um (0.096 V, 66.2 mV/dec for 1 nm SiO2 and
  0.5 nm SiO2 + 2.82 nm HfO2); at L = 50 nm the thicker high-k adds 0.7 mV/V of DIBL (fringing).
  `tests/test_high_k.py`, testbench cases `high_k_stack`, `high_k_tox_conflict`.
- Guide: "High-k gate stack and EOT" (physics, dielectric table, rules, checks, limits).

### Fixed
- `sweep` of a length (`L`, `tox`, `eot`, `xj`, ...): a bare number takes the unit of the last
  value, as in `--L` lists (`--values 0.7,1.0,1.4nm`); before, `0.7` was read as 0.7 cm.
- `design` overlay: no empty-legend warning when the runs have no g_m data.

### Added: premerge stops on a split branch
- Locally, premerge first fetches `origin/<branch>`. If the branch has split from it (commits on
  both sides, e.g. after amending a pushed commit) it fails the repository check in about a
  second with the fix (`git sync`), instead of after the 20-minute test run and a rejected push.
  `--no-fetch` skips the fetch; a failed fetch is only a warning. Being only behind stays a warning.
- `docs/INSTALL_AND_RELEASE.md`: the split in troubleshooting, and the git settings that prevent it.

### Added: install and use without cloning the repository
- The example decks (`doping_types.yaml`, `doping_variants.yaml`, `grid_check.yaml`,
  `profiles/`) moved from `decks/` to `src/pmmd/decks/` and are shipped in the package. They are
  found from any folder: `--doping-type NAME`, `compare --types`, and `pmmd batch
  decks/doping_variants.yaml` work after `pip install` alone. A `./decks/` folder still wins.
- `pmmd decks` lists the shipped decks; `pmmd decks --copy DIR [--force]` copies them to edit.
- `pyyaml` is a runtime dependency (was only in `dev`, so `compare`, `batch` and `ade` failed
  after a plain install).
- Release workflow `.github/workflows/release.yml`: on a tag `mosfet-vX.Y.Z` it builds the
  wheel and sdist, installs the wheel on Linux, Windows and macOS (Python 3.10-3.13) and runs
  `pmmd` from an empty folder, attaches both to the GitHub Release, and publishes to PyPI once
  switched on (`PUBLISH_PYPI`, trusted publishing). The tag must match `__version__`. Run it by
  hand for a dry run.
- Guide section 1 and the README: `pipx` / `uv tool` (no venv to manage), the release wheel,
  `pip --user`, PyPI.
- `docs/INSTALL_AND_RELEASE.md`: installing without cloning (pipx, uv, release wheel, PyPI,
  pip --user, venv), the shipped decks and their lookup order, upgrading, the release steps,
  switching on PyPI, troubleshooting, the old `pmmd-sim` name.
- `patches/`: the `git format-patch` files of the rename and packaging changes, with an index.

### Changed: the simulator command is `pmmd`
- The command is now `pmmd` (`pmmd idvg ...`, `pmmd extract ...`); same commands, options and
  results. `pmmd-sim` still runs, prints a notice, and will be removed in a later release.
- Logs go to `logs/pmmd/`; the demo script is `run_demo.sh`. Testbench, premerge, CI, docs and
  decks use the new name. Run `pip install -e .` once after updating to get the command.

### Added: fair comparison in one table
- `compare --fair` (or `--set iso_ioff=auto`): against the reference (`--relative-to`, else
  baseline) the I_on change raw, at equal V_t,lin, at equal V_t,sat and at the reference's own
  I_off (`fair.csv`), read from each variant's trade-off curve; `--span-up V` extends that curve
  above V_on (set to 0.4 by --fair; figures of merit unchanged).
- `--vt-at lin|sat`: which V_t `--vt-target` sets. `--snap-gate`: use the nearest listed
  material and print the V_t it gives.
- The I-V comparison legend shows each variant's φ_m when they differ.

### Added: tuning V_t with the gate, and tidier outputs
- `--vt-target V` (extract, design, sweep; `compare --set vt_target=V`): the gate work function
  is tuned so that V_t,lin = V (one extra run; the shift is one-for-one); the φ_m found and the
  nearest gate material are printed and in the results (`phi_m`). Equal-V_t comparison next to
  `--iso-ioff`. Not with a sweep of phi_m.
- Warning when V_t,lin > V_on / 2 (little overdrive), with the φ_m that would give V_t = 0.3 V.
- Gate materials Ti 4.33, Mo 4.60, HfN 4.60, Au 5.10, Ni 5.15 eV.
- The gate stack is in the results (`phi_m`, and `qf`, `dit` when set), in `summary.csv` and
  in the extract plot title.
- `compare`/`batch` print the key columns of the summary and what fits the terminal
  (`--wide`: all; `summary.csv` always has all).
- Fixed: I-V plots clipped currents at 1e-9 uA/um, which drew a false plateau in the off
  state; values below that numerical floor are now left out and the floor is marked.

### Added: gate stack (work function, fixed oxide charge, interface traps)
- `--gate MATERIAL`: n+poly, p+poly, midgap, Al, TaN, W, TiN, Pt (typical work functions) or
  a number with eV, instead of `--phi-m` (both together is an error).
- `--qf Q`: fixed oxide charge at the Si/SiO2 interface (cm^-2), a sheet charge in the
  Poisson equation: V_t shifts by -q Q_f / C_ox (simulated -92.5 mV for 1e12, theory -92.8).
- `--dit D`: interface traps (cm^-2 eV^-1), uniform over the gap, neutral at midgap,
  Q_it = -q D_it (psi - phi_n) at each interface node, in the Poisson equation and its
  Jacobian: SS rises by 59.6 mV x q D_it / C_ox (simulated +5.57 mV/dec for 1e12, theory
  +5.53) and V_t by about q D_it phi_F / C_ox.
- `qf`, `dit` sweepable; `gate`, `qf`, `dit` are ADE design variables.

### Fixed: oxide capacitance (all results move)
- The permittivity of the mesh edges was the average of the two node values, so the last
  oxide cell above the Si/SiO2 interface used about (eps_ox + eps_Si)/2: C_ox came out ~7 %
  too large (t_ox,eff 1.87 nm instead of 2 nm). Each edge now uses the material it lies in
  (horizontal interface edges: weighted by the half-cell heights). A fixed interface charge
  now shifts V_t by exactly -q Q / C_ox (-92.8 mV for 1e12 cm^-2; before -86.6).
  Implant V_t shifts now match q D (1 - y/W)/C_ox within 1-3 % (before 6-7 % low).
- Every result moves: at L = 100 nm V_t,lin 0.117 -> 0.133 V, DIBL 22.8 -> 23.9 mV/V,
  I_on 738 -> 671 uA/um, I_off 4.7e-3 -> 3.0e-3, C_gg 1.697 -> 1.586 fF/um, g_m 1332 -> 1238;
  at 60 nm V_t +12 mV, I_on 1034 -> 956, DIBL 75.6 -> 80.2. Trends and rankings are unchanged.
- Testbench references (83 values), test references, the guide's tables and figures and the
  README are regenerated. The Ward-Dutton C_gs range is now centred on the true 2/3 C_ox W L
  (the simulation is ~9 % below it: finite inversion capacitance and pinch-off).
- Fixed: `wf_3_extract` expected 18 rows of figures of merit (20 since the leakage depth).
- Fixed: the subthreshold-swing fits of `vsfit` and a body-bias test failed with "fewer than
  two points" on a coarse V_GS step; they fall back to a wider window like `extract`.
- `scripts/regen_guide.sh` re-runs the simulations behind the guide and copies the figures;
  `tb/update_refs.py` updates the expected values of failing numeric testbench checks from a
  report (only csv_value/fom, within a size limit; everything else is listed for review).

### Added: physics and models
- Mobility models in the drift-diffusion simulator, `DD2D(mobility=...)` and
  `pmmd-sim --mobility`:
  - `constant`: mu0 (default; unchanged results)
  - `doping`: Caughey-Thomas mu(N_D + N_A) on every edge, giving realistic
    source/drain series resistance
  - `field`: surface-scattering degradation by the vertical gate field,
    mu = mu_low / [1 + (E_perp / E_c)^nu], E_c = 1.5 MV/cm, nu = 1.5
  - `full`: Caughey-Thomas and vertical-field degradation together
  Velocity saturation (`vsat`) still applies on top of every model.
  `DD2D.perpendicular_field()` gives |E_y| on the silicon nodes.
- Temperature: `MOS2D` / `DD2D(T=...)`, `pmmd-sim --T`. V_T, n_i(T) (Varshni band gap),
  E_g(T); low-field mobility ~ (T/300)^-1.5; v_sat(T) = 2.4e7 / (1 + 0.8 e^(T/600))
  normalised to the 300 K value. Nothing changes at 300 K.
- Gate work function: `phi_m=` / `pmmd-sim --phi-m` (default n+ poly, 4.05 eV); the
  threshold voltage shifts one-for-one with phi_m (metal-gate V_t tuning).
- Body (substrate) bias: `solve_dd(..., VBS=)` or the `vb` attribute, `pmmd-sim --vbs`
  on every command, sweepable (`sweep --param vbs`). The substrate row is the body
  contact and holes follow phi_p = V_B. A `vbs` sweep fits the body-effect coefficient,
  V_t = V_t0 + gamma (sqrt(2 phi_F + V_SB) - sqrt(2 phi_F)), and compares it with the
  long-channel theory sqrt(2 q eps_Si N_a)/C_ox (`body_effect.csv`).

### Added: doping (stage 0 and 1)
- Doping is now a list of profiles, each one type (`n` donor or `p` acceptor), summed
  per species: N_D = sum of n profiles, N_A = sum of p profiles, net = N_D - N_A.
  The body (`--Na`) and the n+ source/drain are the first two entries; results with no
  extra profile are bit-identical to before (`pmmd.doping`).
- Uniform profiles on a region: `--dope uniform:TYPE:CONC[:REGION]` (repeatable), region
  `body`, `surface:15nm`, `layer:30nm-60nm` or `box:X1,X2,Y1,Y2`; lengths in nm/um/cm/m,
  a bare number is cm. `--body-doping` is an alias of `--Na`; `--body-type {p,n}`;
  `--depth` sets the simulated silicon depth (default 120 nm, sweepable).
- Every run writes `doping.csv` (vertical cut at the channel centre, lateral cut at the
  surface: N_D, N_A, net) and `doping.png` (net-doping map with the junction line and the
  two cuts); with `--show` the doping figure opens in its own matplotlib window.
- `pmmd-sim doping`: the doping profile only, no bias solve (about 2 s), with
  `--show` to open it.
- Warnings: an n-type body, and a maximum depletion width close to the simulated depth
  (with the `--depth` to use).
- Tests: `tests/test_doping.py` (regions, species sums, parser, legacy S/D formula,
  long-channel V_t at 1e17 and 1e18 within 30 mV of theory, surface layer raises V_t);
  testbench tag `doping`.

### Added: doping (stage 2: graded boxes, source/drain geometry)
- `Box` profile: a rectangle with error-function edges of width sigma (product of one
  edge function per side: conc inside, conc/2 on an edge, conc/4 at a corner, dose =
  conc x area); open edges at +-inf; sigma = 0 gives sharp edges.
  `--dope box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]`, e.g. source/drain extensions
  `box:n:2e19:-inf,48nm,0,10nm:2nm`.
- Source/drain geometry on the command line, the ADE state and `sweep`: `--lsd` (S/D
  length, default 40 nm), `--ov` (gate overlap of each S/D edge, default 3 nm; negative =
  underlap) and `--sd-sigma` (S/D edge width, default 3 nm). The defaults are the old
  fixed values: results are bit-identical. Invalid geometry is rejected.
- `MOS2D.gate_length` (L + 2 ov) and `MOS2D.metallurgical_length()` (distance between the
  junctions at the surface); `pmmd-sim doping` prints both, the run log records them and
  `doping.png` shades the gate and shows both in panel (c).
- `sweep` prints all length parameters (`depth`, `lsd`, `ov`, `sd_sigma`) in nm.
- Results (L = 100 nm): S/D sigma 1 / 3 / 6 nm gives L_met 96 / 89 / 80 nm, V_t,lin
  0.121 / 0.117 / 0.105 V and DIBL 21.5 / 22.8 / 26.3 mV/V; a 6 nm underlap lowers I_on by
  2.6 %, while overlap beyond 0 nm changes nothing in DC (it does change the gate
  capacitances, C_gd and C_gg, in `ac` and the ADE session).
- ADE design variables `lsd`, `ov`, `sd_sigma` and `dope` (several profiles separated by
  `;`, e.g. `pmmd-sim ade set "dope=uniform:p:5e17:surface:15nm; box:n:2e19:-inf,48nm,0,10nm:2nm"`).
- Tests: box values, dose, sharp box = uniform box, parser and errors, metallurgical length
  against L - 2 sigma erfcinv(2 N_A / N_sd), geometry validation and defaults, I_lin trends;
  testbench cases for box profiles, the geometry options, the sigma sweep and underlap.

### Added: batch runs from a YAML deck (`pmmd-sim batch`)
- `pmmd-sim batch DECK.yaml [-j N] [--check] [--show]`: runs one device command (`doping`,
  `idvg`, `idvd`, `extract`, `profile`, `maps`, `mueff`, `ac`) over named variants, each
  with its own options merged over shared `common` options; `dope` takes one profile or a
  list and adds to the common profiles. Every variant is parsed before anything runs;
  `--check` only validates. Values are passed exactly as written (no YAML number
  conversion, so `vgs: 0:1:0.5` works unquoted).
- Output: one results folder per variant, `summary.csv` (status, time, gate and
  metallurgical length, figures of merit or end-point currents), `doping_compare.png`
  (vertical and lateral cuts of all variants), `idvg_compare.png` / `idvd_compare.png`,
  `batch.log`. A failed variant is reported and the batch exits with 1.
- Example deck `decks/doping_variants.yaml`: baseline, V_t implant, buried punch-through
  stopper, graded S/D, underlap, S/D extensions, light body.
- Tests (`tests/test_batch.py`) and testbench cases `batch_doping_deck`, `batch_bad_deck`.

### Added: doping-type library and comparison (`--doping-type`, `pmmd-sim compare`)
- `decks/doping_types.yaml`: a library of named doping types (description, profiles,
  device options): baseline, vt_implant, punch_stop, retrograde_step, light_body,
  heavy_body, sd_extensions, halo_box, abrupt_sd, graded_sd, underlap, shallow_junction,
  punch_stop_underlap (combination: low DIBL and low C_gg). Later doping stages add their
  types here.
- `--doping-type NAME` on every device command, the ADE state (`doping_type`) and batch
  decks: the type's profiles and options are applied; options given on the command line
  win, and `--dope` profiles are added on top (custom input over a library recipe).
  `--doping-lib FILE` / `$PMMD_DOPING_LIB` choose another library.
- Box x positions relative to the source/drain edges: `xs+8nm`, `xd-15nm`, so a type keeps
  its meaning when L or lsd change (e.g. in a sweep of L).
- `pmmd-sim compare --types all|a,b,c`: runs `extract` (or `--command doping|idvg|...`)
  for each type and compares every figure of merit (V_t lin/sat/max-g_m, SS lin/sat, DIBL,
  I_on, I_off, I_on/I_off, g_m, g_m/I_D, C_gg, f_T) in `summary.csv` and
  `fom_compare.png`; `--sweep PARAM --values ...` runs a sweep for each type instead and
  overlays every figure of merit against the parameter (`sweep_compare.csv/png`).
  `--set KEY=VALUE` adds options or custom `dope` profiles to every run; `--list` lists
  the library.
- `pmmd-sim batch`: also runs `sweep` decks; the summary has every figure of merit.
- Tests (`tests/test_doping_lib.py`), testbench cases `doping_type_cli`,
  `compare_types_doping`, `compare_bad_type` (smoke), `compare_types_extract`,
  `compare_types_sweep` (regression).

### Added: design curves (`pmmd-sim design`, `compare --command design`)
- `pmmd-sim design`: every curve used in design for one device in one run, with the
  figures of merit (now also g_ds, r_o, intrinsic gain g_m/g_ds and C_gd): I_D-V_GS
  (log and linear, linear and saturation V_DS), the I_D-V_DS output family (`--vgs-out`),
  g_m-V_GS, g_m/I_D-I_D (sizing chart), g_ds-V_DS, C_gg-V_GS and f_T-g_m/I_D, in
  `design.png` (eight panels) and the CSV files (idvg, small_signal, idvd, gds,
  figures_of_merit).
- `pmmd-sim compare --command design` (and `batch` decks with `command: design`) overlay
  all eight panels for every doping type in `design_compare.png`, with `idvd_compare.png`,
  `idvg_compare.png` and `fom_compare.png` (now also g_m/I_D, C_gg, g_ds and gain).
- Testbench case `compare_types_design` (regression): the punch-through stopper lowers
  g_ds and raises the intrinsic gain from 25 to 33 V/V.

### Added: doping (stage 3: Gaussian implants)
- `Gaussian` profile: N = DOSE / (sqrt(2 pi) DRP) exp(-(y - RP)^2 / (2 DRP^2)), optionally
  through a mask window X1..X2 with lateral straggle (xs/xd positions allowed);
  `--dope gauss:TYPE:DOSE:RP:DRP[:X1,X2[:SIGX]]`, dose in cm^-2. The part above the silicon
  surface is dropped (`Gaussian.dose_in_silicon()`).
- Library types `gauss_vt_implant`, `gauss_punch_stop` (same dose as the box versions),
  `gauss_halo` and `gauss_retrograde`.
- `doping.png` has a fourth panel, the acceptor map N_A on its own colour scale, so
  implants and halo pockets are visible (panels: net, N_A, vertical cut, lateral cut).
- Validation: peak, peak depth and integral of the profile; the V_t shift of a shallow
  implant in a long channel against dV_t = q D (1 - y_mean/W_dep) / C_ox (within 12 %,
  simulated 23.8 mV against 25.6 mV for 3e11 cm^-2).
- Result (L = 100 nm): at the same dose the box and the Gaussian versions agree within
  7 mV in V_t and 0.2 mV/V in DIBL; what matters is the dose and its depth, not the shape.
- Tests in `tests/test_doping.py`; testbench cases `dope_gauss_cli`,
  `dope_gauss_halo_type`, `dope_gauss_bad_spec` (smoke).

### Added: implant modelling (process-style implants, Pearson IV, implant sweeps)
- `implant:SPECIES:ENERGY:DOSE[:screen=D][:tilt=DEG][:window=X1,X2][:lateral=D][:gamma=G][:beta=B]`:
  B, BF2, P or As at 5-200 keV; R_p and dR_p from an LSS range table (log-log interpolated;
  BF2 gives boron 11/49 of the energy), so implants are given the way a process engineer
  writes them. `screen`: a screen oxide the ions pass first (profile moves up, the part
  that stops in the oxide is lost). `tilt`: angle from the normal, positive towards the
  drain: depth R_p cos(t), the window shifts by R_p sin(t) - how a halo reaches under the
  gate edge. `lateral`: straggle under the mask edge (default dR_p).
- Pearson IV (skewed) profiles: `pearson:TYPE:DOSE:RP:DRP:GAMMA[:BETA][:X1,X2[:SIGX]]` or
  `gamma=` on an implant; the kurtosis defaults to just inside the Pearson IV region. The
  profile has exactly the requested dose, mean, straggle and skewness.
- Sweep an implant parameter: a `--dope` spec with `{v}` and `sweep --param dope --values ...`
  (also `compare --sweep dope --set dope=...`), e.g. V_t against dose
  (`gauss:p:{v}:10nm:4nm`) or DIBL against depth (`gauss:p:9e12:{v}:10nm`); writes
  `sweep_doping.png/csv` with the profile of every value.
- Library types `implant_vt_bf2`, `implant_punch_stop_b` (Pearson), `implant_halo_tilt`,
  `implant_counter_doping`.
- Results: V_t rises linearly with the dose of a 10 nm implant, 64 mV per 1e12 cm^-2
  against 66 mV from q (1 - y/W_dep) / C_ox (L = 100 nm); a 9e12 cm^-2 punch-through
  stopper at L = 60 nm gives DIBL 38 / 47 / 57 / 68 / 75 mV/V at R_p = 25 / 35 / 45 / 60 /
  80 nm (baseline 76): it only helps just below the junctions.
- Tests and testbench cases `dope_implant_process`, `dope_pearson_cli`,
  `dope_template_needs_sweep` (smoke), `sweep_implant_dose` (regression).

### Added: doping (stage 4: diffusion and anneals)
- Diffusivities of B, P and As, D = D0 exp(-Ea / kT) (Plummer, intrinsic), 600-1700 K
  (`pmmd.doping.diffusivity`); a diffusion length L_D = sqrt(D t) is given as a length
  (`8nm`) or as a process step `TEMP/TIME` (`1000C/30s`, `1273K/2min`, ms/s/min/h).
- `--dope erfc:TYPE:NS:LD[:window=X1,X2][:species=S]`: constant-source diffusion,
  N = NS erfc(y / 2 L_D), dose 2 NS L_D / sqrt(pi), x_j = 2 L_D erfcinv(N_B / NS).
- `--dope drive:TYPE:DOSE:LD[...]`: limited-source drive-in, a half Gaussian of fixed
  dose with surface concentration DOSE / (sqrt(pi) L_D), x_j = 2 L_D sqrt(ln(NS / N_B)).
- A mask window on either gives a lateral erfc edge of the same diffusion length.
- `anneal=LD` on `gauss:`, `pearson:` and `implant:`: the profile spreads by
  dR_p^2 + 2 L_D^2 (and the lateral straggle of a window likewise); R_p and the dose stay;
  a Pearson profile keeps its third and fourth cumulants (skewness and excess kurtosis
  shrink as the straggle grows). The species for D defaults to B (p) or P (n);
  `species=As` overrides it.
- Sweep an anneal: `sweep --param dope --dope "implant:B:15keV:9e12:anneal=1000C/{v}"
  --values 0s,10s,60s` (the x axis is in s; temperatures in C).
- Library types `annealed_punch_stop`, `annealed_halo`, `diffused_sd`, `diffused_well`.
- The "depletion width close to the simulated depth" warning uses the lightest acceptor
  doping under the channel, not `--Na`, so a light substrate with a driven-in well is
  judged right.

### Added: I_on at equal I_off, the I_on-I_off trade-off, leakage depth
- `--iso-ioff I` (extract, design, sweep; `compare --set iso_ioff=I`): I_on at a fixed I_off,
  as if V_t were tuned by a work-function shift: dV = V_GS where I_D,sat = I, I_on,iso =
  I_D,sat(V_on + dV). The saturation sweep is extended above V_on (up to 1 V) or below
  --vg-min when needed. New figures of merit `i_on_iso`, `dv_iso`, `iso_ioff`.
- `ion_ioff.csv` per run (the transfer curve shifted along V_GS) and `ion_ioff.png` in
  `compare`/`batch` (one trade-off line per variant, dot as simulated, star at the target)
  and in `sweep` (the sweep points in the I_on-I_off plane).
- Leakage depth: `DD2D.current_depth()` splits the current at mid-channel by depth; at V_GS = 0
  its mean depth is `y_leak` (`leakage_depth.csv`). `MOS2D.metallurgical_length_profile()`
  gives L_met at every depth (`lmet_depth.csv`, with every doping); `lmet_leak` = L_met at
  y_leak. Both in `summary.csv` and `sweep.csv`.

### Added: delta layers, profiles from a file, combined types, devices without an off-state
- `--dope delta:TYPE:DOSE:DEPTH[:width=1nm][:window=X1,X2][:anneal=LD]`: delta (sheet) doping,
  a Gaussian of width 1 nm; the grid refines around it and keeps the dose.
- `--dope file:TYPE:PATH[...]`: a depth profile from a CSV/text file (SIMS, TCAD); options
  `col`, `depth` (nm/um/cm/a), `scale`, `background` (subtract the SIMS floor), `shift`,
  `window`/`lateral`, `anneal` (numerical diffusion, Gaussian kernel of variance 2 L_D^2,
  reflecting surface). Log-linear interpolation; relative paths in the library are taken from
  the library's folder; a missing file is a clean error.
- Example profile `decks/profiles/sims_boron_punch_stop.csv` (synthetic, labelled as such).
- Library types `delta_ground_plane`, `delta_vt_adjust`, `sims_punch_stop`, and the group
  `combo`: `combo_short_channel`, `combo_process`, `combo_rf` (at 60 nm: DIBL 76 -> 36 mV/V).
- A device still on at `--vg-min`: the V_GS sweep is extended down (0.1 V steps) to
  `--vg-floor` (default -1.5 V). If it never turns off (or never turns on), the results are
  written with V_t, SS and DIBL `nan`, a warning, exit code 3 and the status `no off-state` in
  `compare`/`batch` (before: an error and no results). `light_body` at 60 nm now extracts.
- Punch-through warning when DIBL > 300 mV/V or I_on/I_off < 100.
- Fixed: `--von` at or below `--vg-min` crashed (empty V_GS sweep); now a clean error.
- Fixed: runs in parallel sharing a log folder could fail with "cannot read ...log" when one
  run pruned old logs while another listed them (`compare -j 2`, `batch -j 2`).
- Fixed: the doping comparison legend now sits inside the figure, so plot windows show it.

### Added: doping comparison plots (`compare`, `batch`)
- `pmmd.doping_plots`: `doping_compare.png` now has three panels: vertical cut, lateral cut
  at the surface and a lateral cut at `--cut-depth` (default x_j). The net doping is drawn
  signed (n up, p down) from one decade below the lightest channel doping; junctions are
  dots; `--abs` keeps the |net| log view.
- 10 colours × 4 line styles (40 distinct variants), legend outside the panels with L_met.
- Depth axis limited to the usual device depth (`--ymax`).
- `--relative-to NAME` (net − net(NAME); the type is added to `compare` if missing),
  `--highlight NAME`.
- `doping_maps.png`: 2D net-doping map of each variant (8 or fewer), junction contour,
  separate scales for n and p.
- `compare --group`: one figure per library group (`group:` key in the library: reference,
  body, vt, punch, sd, halo).
- Every device command writes `doping_map.npz` (2D N_D, N_A) and logs x_j and the doses at
  the channel centre; `summary.csv` has `extra p dose` and `n dose` (cm^-2).

### Added: doping-aware grid and graded long-channel grid
- Doping-aware grid (`MOS2D(refine=True)`, default; `--no-refine` for the old behaviour),
  for the extra doping profiles only: step profiles (uniform regions, boxes with sigma = 0,
  sharp mask windows) are averaged over each node's finite-volume cell, so their dose is
  exact on any grid, with a grid line at a step where no node is close; smooth profiles
  are refined by bisection (down to 0.25 nm) wherever log10 of their doping is not linear
  within 0.05 decades between nodes; neighbouring spacings stay within 4.5:1. The body and
  source/drain never drive it, so the default device is unchanged and a device with and
  without extra profiles is meshed alike elsewhere. Dose as the solver sees it: a 2 nm
  layer at 60 nm -100 % -> 0.0 % (it fell between nodes), a 0.3 nm-wide implant +73 % ->
  +0.1 %, a 4 nm box +12 % -> -0.4 %, uniform layers +3-4 % -> -0.1 %. A profile narrower
  than 0.25 nm gives a warning. (A first version put pairs of lines 0.25 nm apart at each
  step; the tiny cells next to 4 nm ones stopped the Gummel iteration converging for
  punch_stop, so steps are now cell-averaged instead.)
- Long channels (L > 400 nm): the grid keeps the fine spacing within 60 nm of each junction
  and grows smoothly (x1.3) to at most 10 nm in between: 1.5x faster at 500 nm, 3x at
  1-2 um, I_D within 0.04 % and Q_G within 0.01 % of the uniform grid. 400 nm and shorter
  are unchanged.
- `pmmd-sim doping` prints the grid size and the lines added; the run log has a
  `grid_refined` event.
- Effect on earlier results: the Gaussian and implant types are already resolved (no
  change); the uniform types (vt_implant, punch_stop, retrograde_step) are now cell-averaged
  and the graded boxes (sd_extensions, halo_box) get a few lines, so their numbers move
  slightly.

### Fixed (unreleased features)
- An error raised before a run log was open printed a stray log line; it is now only
  recorded when a log is open.
- `sweep_compare.png`: the x-axis labels no longer overlap the panel titles of the next row.
- A missing input file (a batch deck, ...) gave a Python traceback; it is now a one-line
  error (exit code 2). New deck `decks/grid_check.yaml` compares the refined grid with
  `--no-refine`.
- Gummel convergence: a bias point whose phi_n update stalls at a small amplitude (< 5 mV)
  while the drain current stays constant to 1e-7 over 20 iterations is now accepted
  (`gummel_stalled` log event, `stalled` in `bias_point`). This happens where the electron
  density is tiny (~1e3 cm^-3 in a reverse-biased junction next to heavy p doping, e.g. the
  punch-through stopper at V_DS = 0.85-0.9 V); before, such points ran 300 iterations,
  split the bias step and still printed "not converged" although the current was correct.
  Points that converge normally are bit-identical.

### Added: analysis outputs
- Gate charge and capacitance: `DD2D.gate_charge()` (Gauss's law on the finite-volume
  flux at the gate electrode, overlaps included), `extract.gate_capacitance`,
  `extract.transit_frequency`; `pmmd-sim extract` reports C_gg at V_on, f_T at V_on,
  f_T,max and, with `--output`, C_gd in saturation.
- Transconductance efficiency g_m/I_D (`extract.gm_over_id`, `gm_id_max` in `extract`).
- `idvg` writes `small_signal_VDS_<V>.csv` (g_m, g_m/I_D, Q_G, C_gg, f_T versus V_GS),
  `idvd` writes `gds.csv`, `extract` writes `small_signal.csv`.
- Channel profile, `DD2D.channel_profile()` and `pmmd-sim profile`: along the channel
  the conduction-band edge, surface potential, lateral field, electron sheet density,
  average velocity I_D/qN, surface mobility and charge centroid; the barrier height and
  position, the injection velocity at the barrier top, the peak lateral field and its
  position (`profile.csv`, `profile_summary.csv`, four-panel `profile.png`).
- Effective mobility, `DD2D.effective_mobility()` and `pmmd-sim mueff`:
  mu_eff = I_D L / (q N_inv V_DS) and E_eff = (Q_dep + Q_inv/2)/eps_Si at mid-channel,
  with the surface field from the oxide field (Gauss), so Q_dep includes body bias
  (`mueff.csv`, `mueff.png`).
- Current-continuity check, `DD2D.continuity_error()` = |I_S - I_D| / I_D: ~1e-11 in
  strong inversion; above 1 % it marks points below the numerical current floor of the
  solver (deep off-state, e.g. V_GS < -0.3 V on the default device). Logged on every
  bias point; such points are WARNINGs and are left out of the `extract` fits.
  `drain_current(at="body")` gives the substrate electron current.

### Added: solver
- Bias extrapolation: each sweep point starts from a linear extrapolation of the last
  two solutions (14 % fewer Gummel iterations, identical results); `extrapolate=False`
  turns it off.
- Adaptive bias stepping: a point that does not converge is reached through
  recursively halved bias steps (`max_split`, default 4), body bias included.

### Added: run logs and plots
- Run logs in a dedicated folder `logs/` (ignored by git), in the style of production
  tools. Every run gets an 8-character run ID and writes
  `logs/pmmd-sim/<command>_<time>_<run id>.log` with three parts: a header (ISO 8601
  start time with UTC offset, exact command, working directory, user and host,
  platform, Python and package versions, git branch / commit / uncommitted changes),
  structured `key=value` events (`device`; one `bias_point` per bias with V_GS, V_DS,
  V_BS, I_D, gate charge, Gummel iterations, convergence, splits, continuity error and
  time; WARNING for split or below-floor points, ERROR for failed ones; `gummel_iter`
  with `--log-level DEBUG`), and a summary (status, exit code, wall time, bias points
  converged/failed, splits, Gummel total/mean/max, solver time, worst continuity error,
  warnings, errors, peak memory, artifacts). A JSON-lines twin (`.jsonl`) holds the same
  events for scripts. `history.log` (aligned table, rotated at 5 MB) and
  `history.jsonl` get one record per run, failed runs included; each results folder
  gets a `run.json` manifest. Only the newest 200 run logs are kept. `--log-dir` or
  `PMMD_LOG_DIR` move the folder; `pmmd.logs.enable("name")` / `pmmd.logs.finish()`
  give the same logs from Python or notebooks.
- `--show` on every plotting command (or `PMMD_SHOW=1`; `--no-show` overrides): after
  the run the plots open in interactive matplotlib windows (QtAgg, TkAgg, GTK or macOS;
  `PMMD_BACKEND` forces one). Without a display or GUI toolkit it opens the saved PNGs
  in the system image viewer (Windows Photos from Windows and WSL, `open`, `xdg-open`)
  and says why. New module `pmmd.plotting.show`.

### Added: compact-model extraction and AC analysis
- Series resistance by the L-array method (`pmmd-sim rsd`, `compact.l_array_rsd`): R_tot =
  V_DS/I_D versus L at fixed gate overdrives (V_t by maximum g_m for each L); the lines'
  common point gives R_SD and dL (`rsd.csv`, `rsd_fit.csv`, `rsd.png`). Default device:
  6.6 ohm um with constant mobility (n+ sheet-resistance estimate 8.3), 52.7 ohm um with
  doping-dependent mobility; R_tot is linear in L to r^2 > 0.9999.
- MIT virtual-source (MVS) compact model (`compact.mvs_current`, Khakifirooz et al. 2009)
  and its fit to the simulated transfer and output curves (`pmmd-sim vsfit`,
  `compact.fit_mvs`): V_T0, n0, delta, v_x0, mu, beta and R_s (or R_s fixed with `--rs`,
  e.g. half the L-array R_SD); C_inv from the solver's dQ_inv/dV_GS. Prints each
  parameter next to its device reference (SS-derived n, DIBL, v_sat, mu0) and the fit
  error by region (`mvs_params.csv`, `vsfit.csv`, `vsfit.png`). On the default device:
  n0 = 1.12 (SS gives 1.21), v_x0 = 5.9e6 cm/s, about 8 % rms; the constant-v_x0 model
  misses the super-linear growth of the saturation current with overdrive.
- Quasi-static AC small-signal analysis: `DD2D.drain_charge()` (Ward-Dutton partition),
  `DD2D.small_signal()` (g_m, g_ds, g_mb and the capacitance matrix C_gg, C_gs, C_gd,
  C_gb, C_dg, C_dd, C_db by finite differences), `pmmd.ac` (Y-parameters, h21, f_T at
  |h21| = 1) and `pmmd-sim ac` (C-V curves `cv.csv`, `y_params.csv`, `ac.png`). Long
  channel (L = 400 nm): linear C_gs = C_gd = C_dg = C_ox W L/2; saturation C_gs = 0.651
  (2/3) and C_dg = 0.263 (Ward-Dutton 4/15) of C_ox W L.
- ADE session: `ac` analysis with the waveforms `H21`, `Y11`, `Y21` versus frequency
  (f_T with `cross(H21, 1)`), and the operating point gains `gmb`, `cgs`, `cgd`, `cgb`,
  `cdg`, `cdd` and `ft_h21`.
- `tests/test_compact_ac.py` (9 tests); testbench categories `compact` and `ac`, workflow
  cases `wf_9_rsd` and `wf_10_ac`. The premerge check (locally and in CI on every push and
  PR) runs every pytest test, slow ones included, and the testbench `smoke`, `workflow`,
  `compact` and `ac` cases, with their CSV tables in the report and job summary.
- `ci/common.cfg`: one configuration for the premerge script and the CI workflows
  (testbench tags per level, parallel jobs, lint paths, quick pytest marker, Python
  version and matrix, branch rules, generated folders); `ci/load_config.sh` exports it in
  GitHub Actions; `premerge.sh --config FILE`. `tb.yml` now runs the same cases as the
  premerge check on a push (it ran `smoke,workflow` only).

### Added: ADE-style session (`pmmd-sim ade`)
- A light flavour of Cadence ADE L for the MOS solver: one state file
  (`ade_state.yaml`, like a saved ADE state) with design variables (device and bias),
  analyses (`op` operating point, `dc` sweep of V_GS or V_DS, `param` parametric sweep of
  any design variable) and outputs written as calculator expressions with specs.
  `pmmd-sim ade init | set NAME=VALUE ... | show | run`.
- Operating point like a Spectre OP: I_D, g_m, g_ds, g_m/I_D, gain, V_th, V_ov, Q_G, C_gg,
  f_T and region (subthreshold, triode, saturation).
- Calculator: `value`, `ymax`, `ymin`, `xmax`, `cross`, `deriv` on the DC waveforms `ID`,
  `GM`/`GDS`, `GMID`; specs `> x`, `< x`, `range a b` with pass/fail; outputs that need a
  disabled analysis are reported as not evaluated.
- `run` prints the Outputs table (or the parametric results table), writes `outputs.csv`
  (or `outputs_param.csv`), `op.csv`, `dc.csv` and `waveforms.png`, logs every output
  (`ade_output` events) and supports `--show`.
- `tests/test_ade.py`; testbench category `ade` and workflow case `wf_8_ade` (the `{root}`
  placeholder in case arguments points to the repository).

### Added: CLI
- New commands `profile` and `mueff`; options `--mobility`, `--ecrit`, `--T`,
  `--phi-m`, `--vbs`, `--show`, `--log-dir`, `--log-level`; `ecrit`, `T`, `phi_m` and `vbs`
  can be swept; no traceback when the output is piped into a command that closes early
  (e.g. `head`).

### Added: tests
- `tests/test_mobility.py`, `tests/test_solver_features.py`, `tests/test_small_signal.py`,
  `tests/test_body_bias.py`, `tests/test_show.py` (with plots of mobility, temperature,
  C_gg, g_m/I_D, channel profile, body effect and mu_eff with substrate bias).
- Testbench: new categories `mobility`, `solver`, `smallsignal`, `body` and `workflow`
  (the seven everyday commands exactly as a user runs them, with golden values and
  cross-checks between commands), the `file_contains` check kind and log checks;
  83 cases and 481 checks.
- CI (`tb.yml`): every push runs the `smoke` and `workflow` cases and shows the CSV
  results as tables (`tb/outputs_summary.py`) and the plots in the job summary.
- `scripts/premerge.sh`: runs locally what CI runs (repository checks, ruff, pytest,
  testbench) with a pass/fail table and a report; `--quick`, `--full`, and
  `--install-hook` to run it before every `git push`. The same script runs in CI
  (`premerge.yml`, every push to `mosfet` and every PR) with annotations and the
  report in the job summary.

### Validation
- Universal mobility: mu_eff versus E_eff for N_a = 5e17, 1e18 and 2e18 cm^-3
  collapses onto one curve within 3.2 % (191 cm^2/Vs at 1.1 MV/cm), and for
  V_BS = 0, -1, -2 V within 6.3 %.
- Body effect (L = 400 nm): V_t is linear in sqrt(2 phi_F + V_SB) (residual 0.1 mV);
  gamma = 0.297 V^1/2 against 0.334 from long-channel theory. At L = 100 nm gamma =
  0.251 (charge sharing); reverse body bias improves SS (72.2 to 68.2 mV/dec at -2 V)
  and raises DIBL. The solver's depletion charge matches
  sqrt(2 q eps_Si N_a (2 phi_F + V_SB)) within 2-5 %.
- C_gg/C_ox(L + 2 L_ov) is 0.3 in depletion and 1.04 in strong inversion; in
  long-channel saturation it falls to the textbook 2/3 L plus overlaps.
- g_m/I_D,max equals ln10/SS (32.2 /V for SS = 71.5 mV/dec at L = 100 nm).
- Channel profile at L = 100 nm, V_GS = 1 V: the velocity saturates at 1.0e7 cm/s at the
  drain end, the peak lateral field sits at the drain junction and the injection
  velocity rises with V_DS; in subthreshold the drain lowers the source barrier (DIBL).
- With the full mobility model g_m peaks just above threshold and falls to 45 % of its
  maximum at V_GS = 1.6 V; at L = 100 nm I_on drops to 78 % and g_m,max to 77 %
  of the constant-mobility values. SS and DIBL are unchanged by the mobility model.
- A +0.2 eV gate work function shifts V_t by +0.200 V with SS unchanged.
- Temperature (L = 400 nm): SS = 59, 72, 86, 101 mV/dec at 250, 300, 350, 400 K;
  dV_t/dT = -0.96 mV/K.

### Fixed
- Side-wall boundary: only the n+ part of each side wall is now a source/drain contact;
  the p-type wall below the junctions is a zero-flux boundary and the substrate row is
  the only body contact. Before, the p-type wall below the drain was held at V_DS,
  which acted like an extra drain contact reaching into the body.
  Linear-region currents change by less than 0.5 %; at V_DS = 1 V I_on by -0.2 % and
  I_off by -1 % (L = 100 nm) to -3 % (L = 45 nm). All testbench golden values hold
  within their tolerances except one, corrected below.
- SS of the N_a = 2e18 device (`dev_Na2e18`) is 76.5 mV/dec, not 70.7: the old fit
  included a point below the numerical current floor. SS now rises with body doping as
  it should (72.2 mV/dec at 1e18).
- Terminal currents now count every edge leaving a contact (also vertical edges along
  the wall), so source and drain currents agree to ~1e-11.
- `extract` leaves points below the numerical current floor out of its fits; before, a
  coarse V_GS step with reverse body bias could give an SS below 60 mV/dec.
- Plots no longer print "findfont: Font family 'TeX Gyre Termes' not found"
  when that font is not installed; the IEEE style keeps only installed fonts.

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
