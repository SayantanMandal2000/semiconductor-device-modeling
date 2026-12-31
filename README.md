# MOSFET Physics and Modeling

[![tests](https://github.com/SayantanMandal2000/semiconductor-device-modeling/actions/workflows/tests.yml/badge.svg?branch=mosfet)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/actions/workflows/tests.yml)
[![branch](https://img.shields.io/badge/branch-mosfet-blue)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/tree/mosfet)
[![guide](https://img.shields.io/badge/guide-pmmd-orange)](SIMULATOR_GUIDE.md)
[![license](https://img.shields.io/badge/code-MIT-green)](LICENSE)
[![PyPI](https://img.shields.io/pypi/v/pmmd)](https://pypi.org/project/pmmd/)

> **This is the `mosfet` branch:** an extended study of MOSFET physics and modeling,
> developed separately from the course material. The complete MEL G631 course repository
> (all 26 chapters, solved exams, the 339-page book and the website) is on
> [`main`](https://github.com/SayantanMandal2000/semiconductor-device-modeling/tree/main).

From the gate stack to the multi-gate transistor: derivations, tested analytical models and
2D numerical solvers for the MOSFET, each model checked against a limit with a known answer
or against an independent numerical solution.

| | |
|---|---|
| **23 chapters** | MOS gate → long-channel MOSFET → short-channel MOSFET → FinFET → real-device effects → the simulator → CMOS inverter → process variation |
| **`pmmd` package** | tested analytical models and 1D / 2D Poisson solvers |
| **`pmmd` simulator** | 2D drift-diffusion device simulator: [user guide](SIMULATOR_GUIDE.md) with diagrams and sample output |
| **Derivation pages** | every chapter as a GitHub page with full derivation and plots |
| **128 figures** | in the style of Origin graphs |

## The MOSFET story

| Part | Chapters | Question it answers |
|---|---|---|
| [1 The MOS gate](notebooks/1_mos_gate/) | 10–13 | How does the gate control charge in the silicon? |
| [2 Long-channel MOSFET](notebooks/2_long_channel_mosfet/) | 14–17 | How much current flows, and how fast can the device switch? |
| [3 Short-channel MOSFET](notebooks/3_short_channel_mosfet/) | 18–21 | What breaks when the channel gets short? |
| [4 Multi-gate MOSFETs](notebooks/4_multigate_mosfet/) | 22 | How do more gates restore control? |
| [5 Real-device effects](notebooks/5_real_device_effects/) | 23–28, 30 | What does a real transistor do that the ideal one does not: spread, aging, confinement, leakage, heat? |
| [6 The simulator](notebooks/6_simulator/) | 29 | How does a computer solve a transistor? |
| [7 Circuits](notebooks/7_circuits/) | 31–32 | How do two transistors make a logic gate, and what if they are not equal? |

## Device simulator: `pmmd`

A TCAD-style 2D drift-diffusion simulator for planar bulk n-MOSFETs (Scharfetter-Gummel,
Gummel iteration with Newton Poisson). One command builds the device, solves every bias
point and writes tables, plots and a run log.

```bash
pmmd idvg --L 100nm --vgs 0:1:0.25 --vds 0.05,1.0     # transfer curves
pmmd extract --show                                    # V_t, SS, DIBL, I_on, I_off, g_m, f_T
pmmd sweep --param L --values 200nm,100nm,60nm         # short-channel effects
pmmd doping --dope uniform:p:5e17:surface:15nm --show  # doping profile, no solve
pmmd ade run                                           # ADE-style session with specs
pmmd compare --types all -j 2                          # compare the library's doping types
pmmd compare --types baseline,punch_stop --command design   # every design curve, overlaid
pmmd batch decks/doping_variants.yaml -j 2             # compare your own variants
```

| Command | Gives |
|---|---|
| `idvg`, `idvd` | transfer and output characteristics, small-signal per bias point |
| `design` | every design curve in one run: I_D–V_GS (lin/log), I_D–V_DS family, g_m, g_m/I_D, g_ds, C_gg, f_T, with gain and r_o |
| `extract`, `sweep` | figures of merit, alone or versus L, t_ox, x_j, N_a, depth, μ0, v_sat, T, φ_m, V_BS |
| `maps`, `profile` | 2D maps (ψ, n, p, field, current with flow lines, φ_n, E_c, doping) and cutlines; band edge, charge, velocity and field along the channel |
| `bands` | band diagrams through the gate stack (high-k layers with their band offsets) and along the channel |
| `plot` | redraw or overlay saved runs from their CSV files, no simulation |
| `aging` | BTI and hot carriers: V_t shift and current loss over the years, aged curves, lifetime against V_DD |
| `rdf` | random dopant fluctuation: σ of V_t, I_on, I_off, which dopants matter, A_VT, scaling with the gate area |
| `mismatch` | local variation of V_t: random dopants, metal grains, rough gate edges; A_VT, which source matters, Pelgrom's law |
| `variation` (`mc`) | process variation: Monte Carlo over L, t_ox/EOT, N_A, φ_m, ...; σ of V_t, I_on, I_off and which parameter matters; `--local` adds the local sources |
| `cv` | C-V of the MOS gate (QS and HF), CET, V_FB, Q_f, doping profile, D_it; calibration to measured C-V |
| `inverter` | CMOS inverter from an n- and a p-MOSFET: VTC, V_M, gain, noise margins, short-circuit current, W_p/W_n sizing, spread with random V_t |
| `mueff` | effective mobility versus effective field |
| `ac` | capacitance matrix, Y-parameters, \|h21\|, f_T |
| `rsd`, `vsfit` | series resistance (L-array) and MIT virtual-source compact-model fit |
| `doping` | 2D net doping map and cuts; `--dope uniform:TYPE:CONC[:REGION]` on every command |
| `ade` | design variables, op / dc / ac / param analyses, calculator outputs with pass/fail specs |
| `compare` | compare the doping types of [`decks/doping_types.yaml`](src/pmmd/decks/doping_types.yaml) (`--doping-type NAME` on any command): every figure of merit, single runs or sweeps |
| `batch` | one command over the variants of a YAML deck (e.g. [`decks/doping_variants.yaml`](src/pmmd/decks/doping_variants.yaml)), with comparison table and plots |
| `decks` | list the example decks shipped with the package; `--copy DIR` to edit your own |

Models: mobility `constant`, `doping` (Caughey-Thomas), `field` (vertical field) or `full`,
with velocity saturation; temperature; gate work function, oxide charge, interface traps and
high-k gate stacks (`--gate-stack SiO2:0.5nm,HfO2:2nm`, `--eot`); body bias.
Figures as PNG plus PDF/SVG/EPS (`--format pdf,svg`, `--dpi`), and GIF animations over a gate
sweep (`bands` and `maps --animate`).

**[Read the simulator guide →](SIMULATOR_GUIDE.md)**: how it works, every option, every
command with real output and plots, workflows and troubleshooting.

## Roadmap

| Stage | Content | Status |
|---|---|---|
| Structure | MOSFET-centred layout and documentation | ✔ mosfet-v0.1.0 |
| Simulator | 2D drift-diffusion solver: full I_D–V_GS and I_D–V_DS, extraction of V_t, SS, DIBL, g_m, r_o; `pmmd` CLI and regression testbench | ✔ mosfet-v0.2.0 |
| Real-device effects | mobility models, temperature, work function, body bias, series resistance (L-array), virtual-source fit, AC small-signal, ADE-style session | ✔ on `mosfet`, towards v0.3.0 |
| Doping profiles | uniform layers ✔; graded boxes and source/drain geometry ✔; Gaussian implants ✔; process-style implants (species/energy, Pearson IV, tilt, screen oxide) ✔; erfc / drive-in diffusion and anneals ✔; delta layer ✔; profile from file ✔ | done |
| Quantum effects | 1D Schrödinger–Poisson: subbands, charge centroid, V_t shift | planned |
| Gate stack | high-k / metal gate: EOT, gate leakage, work-function engineering | planned |
| Advanced devices | GAA nanosheet; ballistic and quasi-ballistic transport | planned |

Every new model is validated against the 2D simulator.

## Install without cloning

```bash
pip install pmmd                 # from PyPI (mosfet-v0.4.0 and later)
pipx install pmmd                # or: the command in its own environment, no venv to manage
pmmd --version
pmmd extract --L 60nm
```

The newest code on the branch: `pipx install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"`.
conda: `pip install pmmd` inside a conda environment now; `conda install -c conda-forge pmmd`
once the recipe in [conda/](conda/README.md) is accepted. Fixed wheels, `uv`, making a release
and troubleshooting: [docs/INSTALL_AND_RELEASE.md](docs/INSTALL_AND_RELEASE.md).

## Quick start (development)

```bash
git clone -b mosfet https://github.com/SayantanMandal2000/semiconductor-device-modeling.git
cd semiconductor-device-modeling
python -m venv .venv && source .venv/bin/activate    # Windows: source .venv/Scripts/activate
pip install -e ".[dev,notebooks]"
pytest -m "not slow"                                 # fast tests
pmmd extract                                     # first simulation
jupyter lab notebooks/
```

```python
from pmmd.scaling import natural_length
from pmmd.solvers import DD2D, DG2D

natural_length("frank_taur", 9e-7, 1.5e-7) * 1e7   # 5.28 nm, FinFET natural length
ss, dibl = DG2D(20e-7).ss_dibl()                   # 0.089 V/dec, 0.196 V/V at L = 20 nm

d = DD2D(L=100e-7, hc=2e-7, vsat=1e7)             # 2D drift-diffusion, same device as pmmd
d.solve_dd(1.0, 1.0)                               # V_GS = 1 V, V_DS = 1 V
d.drain_current() * 100                            # 670.9 uA/um
```

## Layout

```
├── src/pmmd/             analytical models (mos, mosfet, scaling, ...), doping, extraction, compact
│                         models, ADE session, CLI, and solvers (Poisson1D, MOS2D, DG2D, DD2D)
├── src/pmmd/decks/       example decks shipped in the package: doping_types.yaml (library),
│                         doping_variants.yaml (batch deck), profiles/ (pmmd decks lists them)
├── notebooks/            1_mos_gate · 2_long_channel_mosfet · 3_short_channel_mosfet · 4_multigate_mosfet ·
│                         5_real_device_effects · 6_simulator · 7_circuits
├── tests/                physical limits, solver convergence, reference values
├── tb/                   pmmd regression testbench: cases.yaml, run_tb.py
├── ci/                   common.cfg: shared settings for premerge and the CI workflows
├── scripts/              premerge.sh, run_notebooks.py
├── figures/              Origin-style figures used by the derivation pages
├── docs/simulator/img/   plots used by the simulator guide
├── docs/INSTALL_AND_RELEASE.md   install without cloning, releases, PyPI, troubleshooting
├── patches/              git format-patch files of the renaming changes, with an index (README)
└── SIMULATOR_GUIDE.md    how to run pmmd
```

Simulation results (`results/`, `sim-results/`), testbench and test reports (`tb-results/`,
`test-results/`) and run logs (`logs/`) are generated locally and ignored by git.

## Checks before pushing

```bash
bash scripts/premerge.sh --quick      # lint, fast tests, smoke testbench (~6 min)
bash scripts/premerge.sh              # what CI runs on a push (~25 min)
```
CI runs the same script on every push to `mosfet`, with the results, details and plots in
the job summary. See [tb/README.md](tb/README.md) for the testbench.

## Workflow on this branch

Work goes directly onto `mosfet`, checked by `scripts/premerge.sh` locally and by CI on every
push. This branch is never merged into `main`. Releases are tagged `mosfet-vX.Y.Z`; changes
since the last release are listed under *Unreleased* in the [CHANGELOG](CHANGELOG.md).

## Licence

Code under MIT; text and figures under CC BY 4.0 (see [LICENSE](LICENSE)).
