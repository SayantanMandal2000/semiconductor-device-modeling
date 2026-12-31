# pmmd: 2D MOSFET device simulator

`pmmd` is a 2D drift-diffusion simulator for planar bulk MOSFETs, run from the command line:
n- and p-MOSFETs, gate stacks (SiO₂ / high-k), doping from implants and anneals, mobility
models, compact-model extraction, process variation and a CMOS inverter.

```bash
pip install pmmd            # or: pipx install pmmd   (the command in its own environment)
pmmd --version
pmmd extract --L 60nm       # V_t, SS, DIBL, I_on, I_off, g_m, C_gg, f_T of a 60 nm n-MOSFET
```

## What it does

| command | what you get |
|---|---|
| `pmmd idvg`, `pmmd idvd` | transfer and output characteristics |
| `pmmd extract` | figures of merit: V_t (lin / sat), SS, DIBL, I_on, I_off, g_m, C_gg, f_T |
| `pmmd aging` | BTI and hot carriers: V_t shift and current loss over the years, aged curves, lifetime against V_DD |
| `pmmd rdf` | random dopant fluctuation: σ of V_t, I_on, I_off, which dopants matter, A_VT, gate-area scaling |
| `pmmd mismatch` | local variation of V_t: random dopants, metal grains, rough gate edges; A_VT, Pelgrom's law |
| `pmmd heat` | self-heating: I_D-V_DS with and without, temperature map, thermal resistance (bulk, buried oxide) |
| `pmmd leakage` | off current by mechanism: subthreshold, gate tunnelling, GIDL, SRH; V_GS of least leakage |
| `pmmd ig` | gate leakage: tunnelling current, where it flows, oxide thickness, high-k against SiO2 |
| `pmmd quantum` | all characteristics and specs with and without quantum confinement (and poly depletion) |
| `pmmd bands`, `pmmd maps` | band diagrams through the gate stack; 2D maps of ψ, n, E, J |
| `pmmd compare`, `pmmd sweep`, `pmmd batch` | doping variants and parameter sweeps, fair comparisons |
| `pmmd variation` | Monte Carlo process variation: σ of V_t, SS, I_on, I_off and the parameter that matters |
| `pmmd cv` | C-V of the gate (QS and HF): CET, V_FB, Q_f, doping profile, D_it; fit to measured C-V |
| `pmmd inverter` | CMOS inverter: VTC, V_M, gain, noise margins, short-circuit current, W_p/W_n sizing |
| `pmmd ac`, `pmmd mueff`, `pmmd rsd`, `pmmd vsfit` | small-signal, effective mobility, series resistance, virtual-source fit |

- **p-MOSFETs:** add `--type p` (source-referenced V_SG, V_SD, I_SD).
- **Gate stacks:** `--gate-stack SiO2:0.5nm,HfO2:2nm --gate TiN`.
- **Doping:** uniform boxes, Gaussian and Pearson implants, diffusion and anneals, from the command
  line or a YAML library (`pmmd decks --copy` writes the examples).
- Every run writes CSV files, plots (PNG / PDF / SVG) and a log.

```bash
pmmd extract --type p --L 100nm                     # p-MOSFET
pmmd inverter --L 100nm --wp-wn auto,1,3            # CMOS inverter, W_p/W_n for V_M = V_DD/2
pmmd variation --L 60nm --vary L=3%,tox=2%,Na=5%,phi_m=20mV -n 100 -j 2
```

## Documentation

- [Simulator guide](https://github.com/SayantanMandal2000/semiconductor-device-modeling/blob/mosfet/SIMULATOR_GUIDE.md):
  every command, the physics and the numerical method
- [Install and release](https://github.com/SayantanMandal2000/semiconductor-device-modeling/blob/mosfet/docs/INSTALL_AND_RELEASE.md):
  pip, pipx, uv, conda, wheels
- [Changelog](https://github.com/SayantanMandal2000/semiconductor-device-modeling/blob/mosfet/CHANGELOG.md)
- [Source code (`mosfet` branch)](https://github.com/SayantanMandal2000/semiconductor-device-modeling/tree/mosfet)

Python 3.10 or newer; needs NumPy, SciPy, Matplotlib and PyYAML (installed with it).
MIT licence.
