# MOSFET Physics and Modeling

[![tests](https://github.com/SayantanMandal2000/semiconductor-device-modeling/actions/workflows/tests.yml/badge.svg?branch=mosfet)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/actions/workflows/tests.yml)
[![branch](https://img.shields.io/badge/branch-mosfet-blue)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/tree/mosfet)
[![license](https://img.shields.io/badge/code-MIT-green)](LICENSE)

> **This is the `mosfet` branch:** an extended study of MOSFET physics and modeling,
> developed separately from the course material. The complete MEL G631 course repository
> (all 26 chapters, solved exams, the 339-page book and the website) is on
> [`main`](https://github.com/SayantanMandal2000/semiconductor-device-modeling/tree/main).

From the gate stack to the multi-gate transistor: derivations, tested analytical models and
2D numerical solvers for the MOSFET, each model checked against a limit with a known answer
or against an independent numerical solution.

| | |
|---|---|
| **13 chapters** | MOS gate → long-channel MOSFET → short-channel MOSFET → FinFET |
| **`pmmd` package** | tested analytical models and 1D / 2D Poisson solvers |
| **Derivation pages** | every chapter as a GitHub page with full derivation and plots |
| **95 figures** | IEEE-style |

## The MOSFET story

| Part | Chapters | Question it answers |
|---|---|---|
| [1 The MOS gate](notebooks/1_mos_gate/) | 10–13 | How does the gate control charge in the silicon? |
| [2 Long-channel MOSFET](notebooks/2_long_channel_mosfet/) | 14–17 | How much current flows, and how fast can the device switch? |
| [3 Short-channel MOSFET](notebooks/3_short_channel_mosfet/) | 18–21 | What breaks when the channel gets short? |
| [4 Multi-gate MOSFETs](notebooks/4_multigate_mosfet/) | 22 | How do more gates restore control? |

## Roadmap

| Stage | Content | Status |
|---|---|---|
| Structure | MOSFET-centred layout and documentation | ✔ this release |
| Simulator | 2D drift-diffusion solver: full I_D–V_GS and I_D–V_DS, extraction of V_t, SS, DIBL, g_m, r_o | planned |
| Real-device effects | inversion-layer mobility, CLM and DIBL in the output curves, series resistance | planned |
| Quantum effects | 1D Schrödinger–Poisson: subbands, charge centroid, V_t shift | planned |
| Gate stack | high-k / metal gate: EOT, gate leakage, work-function engineering | planned |
| Advanced devices | GAA nanosheet; ballistic and quasi-ballistic transport | planned |

Every new model is validated against the 2D simulator once it exists.

## Quick start

```bash
git clone -b mosfet https://github.com/SayantanMandal2000/semiconductor-device-modeling.git
cd semiconductor-device-modeling
python -m venv .venv && source .venv/bin/activate    # Windows: source .venv/Scripts/activate
pip install -e ".[dev,notebooks]"
pytest
jupyter lab notebooks/
```

```python
from pmmd.scaling import natural_length
from pmmd.solvers import DG2D

natural_length("frank_taur", 9e-7, 1.5e-7) * 1e7   # 5.28 nm, FinFET natural length
ss, dibl = DG2D(20e-7).ss_dibl()                   # 0.089 V/dec, 0.196 V/V at L = 20 nm
```

## Layout

```
├── src/pmmd/        analytical models (mos, mosfet, scaling, ...) and solvers (Poisson1D, MOS2D, DG2D)
├── notebooks/       1_mos_gate · 2_long_channel_mosfet · 3_short_channel_mosfet · 4_multigate_mosfet
├── tests/           physical limits, solver convergence, reference values
├── figures/         IEEE-style figures used by the derivation pages
└── scripts/         run_notebooks.py
```

## Workflow on this branch

All work reaches `mosfet` through pull requests from feature branches (`feat/...`, `docs/...`),
with **base: `mosfet`**. This branch is never merged into `main`. Releases are tagged
`mosfet-vX.Y.Z`.

## Licence

Code under MIT; text and figures under CC BY 4.0 (see [LICENSE](LICENSE)).
