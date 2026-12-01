# PMMD: Physics and Modeling of Microelectronic Devices

[![tests](https://github.com/SayantanMandal2000/semiconductor-device-modeling/actions/workflows/tests.yml/badge.svg)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/actions/workflows/tests.yml)
[![book](https://img.shields.io/badge/book-PDF-blue)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/releases/latest)
[![license](https://img.shields.io/badge/code-MIT-green)](LICENSE)
[![text](https://img.shields.io/badge/text-CC%20BY%204.0-lightgrey)](LICENSE)

Derivations, numerical models and figures for **MEL G631: Physics and Modeling of Microelectronic Devices**.
The course runs from carrier statistics through the MOSFET to FinFET electrostatics, and this repository
also covers the 2020–2022 mid- and end-semester examinations.

| | |
|---|---|
| **26 notebooks** | each derivation step by step, then checked numerically and plotted |
| **`pmmd` package** | tested analytical models plus 1D and 2D Poisson solvers |
| **339-page book** | typeset LaTeX with nine mathematical appendices and 192 IEEE-style figures |
| **errata register** | 17 corrections to official exam solutions, the numerical ones checked in CI |

## Quick start

```bash
git clone https://github.com/SayantanMandal2000/semiconductor-device-modeling.git
cd semiconductor-device-modeling
python -m venv .venv && source .venv/bin/activate    # Windows: .venv\Scripts\activate
pip install -e ".[dev,notebooks]"
pytest                                               # 40 tests, about 1 s
jupyter lab notebooks/
```

```python
from pmmd.scaling import natural_length, yau_rolloff
from pmmd.mosfet import vdsat_vsat

natural_length("double", 9e-7, 1.5e-7) * 1e7        # 4.50 nm  parabolic FinFET natural length
natural_length("frank_taur", 9e-7, 1.5e-7) * 1e7    # 5.28 nm  exact Frank-Taur root
vdsat_vsat(1.0, 45e-7)                              # 0.372 V  velocity-saturated V_Dsat
```

## Layout

```
pmmd/
├── src/pmmd/              importable package (lengths in cm, energies in eV)
│   ├── constants.py       physical constants and the exam papers' constant sets
│   ├── materials.py  statistics.py  transport.py  junctions.py
│   ├── mos.py  mosfet.py  scaling.py
│   ├── solvers/           Poisson1D, MOS2D (bulk), DG2D (double gate / FinFET)
│   └── plotting/          IEEE matplotlib style
├── notebooks/             1_fundamentals · 2_junctions · 3_mos · 4_scaling · 5_exams
├── tests/                 limits, book values, solver convergence, exam corrections
├── errata/errata.yaml     corrections to official solutions (book Appendix H)
├── book/                  LaTeX sources and build tools for the PDF
├── figures/               192 IEEE-style PNGs used by the book
├── docs/                  Jupyter Book website
└── scripts/               run_notebooks.py · build_book.sh · check_errata.py
```

| Part | Notebooks |
|---|---|
| I Fundamentals | 01 statistics · 02 density of states · 03 free carriers · 04 extrinsic · 05 transport · 06 G–R |
| II Junctions | 07 homojunction electrostatics · 08 p–n transport · 09 metal–semiconductor |
| III MOS | 10 MOS capacitor · 11 exact electrostatics · 12 C–V · 13 three-terminal · 14–15 I–V · 16 subthreshold · 17 capacitances |
| IV Scaling | 18 scaling theory · 19 short-channel effects · 20 V_t roll-off · 21 velocity saturation · 22 FinFET |
| V Exams | 23 mid-sem 2020 & 2021 · 24 end-sem 2020 · 25 end-sem 2021 · 26 end- & mid-sem 2022 |

## Common tasks

| Command | Does |
|---|---|
| `make test` | run the test suite |
| `make notebooks` | execute every notebook into `build/executed/` |
| `make book` | compile `book/main.pdf` (needs XeLaTeX) |
| `make docs` | build the Jupyter Book website |
| `make errata` | print the errata register and which entries are tested |

## Notebooks and the package

The notebooks are self-contained: each one defines the functions it uses, so it reads on its own
like a chapter. The `pmmd` package contains the same models in tested form. Moving the notebooks
to `import pmmd` is planned (see [CHANGELOG](CHANGELOG.md)). Notebooks are committed without
outputs. The executed versions are on the website, and the plots are in `figures/` and the book.

## Citing

See [CITATION.cff](CITATION.cff), or use GitHub's "Cite this repository" button.

## Licence

Code (`src/`, `tests/`, `scripts/`, `book/tools/`) is under the MIT licence. Text, notebooks' prose,
figures and the book are under CC BY 4.0. The original lecture notes and exam papers belong to the
course and are **not** redistributed here.
