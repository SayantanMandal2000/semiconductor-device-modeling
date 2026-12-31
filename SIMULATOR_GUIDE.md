# pmmd: user guide

`pmmd` is a 2D drift-diffusion device simulator for planar bulk n-MOSFETs (TCAD-style,
lite version). One command builds the device, solves it at every bias point and writes the
tables, plots and a run log.

All sample output on this page was produced by the commands shown (default device,
`--grid fast`, branch `mosfet`). Timings are from a 2-core machine.

**Contents**

1. [Install](#1-install)
2. [How the simulator works](#2-how-the-simulator-works)
3. [The device and its options](#3-the-device-and-its-options) ([gate stack](#gate-stack-work-function-oxide-charge-interface-traps))
4. [Doping](#4-doping) (profiles, graded boxes, [Gaussian implants](#gaussian-implants), [process-style implants and sweeps](#process-style-implants-and-implant-sweeps), [diffusion and anneals](#diffusion-and-anneals), [delta layers, profiles from a file and combined types](#delta-layers-profiles-from-a-file-and-combined-types), [fair comparison: I_on at equal I_off](#fair-comparison-i_on-at-equal-i_off-and-where-the-leakage-flows), [grid](#grid), [doping types and comparison](#doping-types-library-and-comparison))
5. [Commands with sample output](#5-commands-with-sample-output)
6. [ADE-style session](#6-ade-style-session)
7. [Output files and run logs](#7-output-files-and-run-logs)
8. [Showing plots](#8-showing-plots)
9. [Typical workflows](#9-typical-workflows)
10. [Tests, testbench and premerge](#10-tests-testbench-and-premerge)
11. [Troubleshooting](#11-troubleshooting)

---

## 1. Install

### Without cloning the repository

Full details (what is installed, every option per system, upgrading, releases, PyPI,
troubleshooting): **[docs/INSTALL_AND_RELEASE.md](docs/INSTALL_AND_RELEASE.md)**.

`pmmd` is a normal Python package with a command. The example decks (doping-type library,
batch decks, the SIMS-like profile) are inside the package, so everything below works from any
folder. Python 3.10 or newer is needed.

**No venv to manage (recommended): `pipx`** installs the command in its own hidden environment
and puts `pmmd` on your PATH.
```bash
sudo apt install pipx && pipx ensurepath          # Ubuntu / WSL (once); Windows: py -m pip install --user pipx
pipx install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"
pmmd --version
pipx upgrade pmmd                                 # later: get the newest mosfet
pipx uninstall pmmd
```

`uv` works the same way: `uv tool install "git+https://github.com/...git@mosfet"`.

**A fixed release** (wheel attached to the GitHub Release of each tag, no git needed):
```bash
pipx install https://github.com/SayantanMandal2000/semiconductor-device-modeling/releases/download/mosfet-vX.Y.Z/pmmd-X.Y.Z-py3-none-any.whl
```

**From PyPI**, once it is published there: `pipx install pmmd` (or `pip install pmmd`).

**Plain pip, no venv:** `pip install --user "git+https://...git@mosfet"` works on Windows and
macOS. On Ubuntu 23.04+ / Debian 12+ pip refuses with *externally-managed-environment* (the
system Python is protected): use `pipx` instead, not `--break-system-packages`.

**In a venv** (when you also want the Python API, `from pmmd.solvers import DD2D`):
```bash
python -m venv venv && source venv/bin/activate
pip install "git+https://github.com/SayantanMandal2000/semiconductor-device-modeling.git@mosfet"
```

**Example decks.** `pmmd decks` lists the shipped decks; they are used by name from any
folder (`pmmd batch decks/doping_variants.yaml`, `--doping-type punch_stop`). To edit them:
```bash
pmmd decks --copy decks          # ./decks/doping_types.yaml now wins over the shipped library
```

### From the repository (development)

```bash
# WSL / Linux
cd "/mnt/d/BITS HYD Microelectronics Classes/DeviceModeling/semiconductor-device-modeling"
python3 -m venv venv && source venv/bin/activate

# Git Bash on Windows
cd "/d/BITS HYD Microelectronics Classes/DeviceModeling/semiconductor-device-modeling"
python -m venv .venv && source .venv/Scripts/activate

pip install -e ".[dev]"
pmmd --version
pmmd --help                 # list of commands
pmmd idvg --help            # options of one command
```

The example decks live in `src/pmmd/decks/` in the repository.

### Releases

Pushing a tag `mosfet-vX.Y.Z` runs `.github/workflows/release.yml`: it builds the wheel and
sdist, installs the wheel on Linux, Windows and macOS and runs `pmmd` from an empty folder,
then attaches both files to the GitHub Release of the tag (creating the release if you have not
made it yet). The tag must equal `__version__` in `src/pmmd/__init__.py`, or nothing is
published. *Actions > release > Run workflow* builds and tests without publishing.

PyPI publishing is off until switched on: check that the name is free on pypi.org, add a
trusted publisher there (this repository, workflow `release.yml`, environment `pypi`), create
the GitHub environment `pypi`, and set the Actions variable `PUBLISH_PYPI = true`.

---

## 2. How the simulator works

```mermaid
flowchart LR
    A["pmmd COMMAND<br/>device + bias options"] --> B["Build device MOS2D<br/>grid, oxide, contacts"]
    B --> C["Doping<br/>body + S/D + --dope profiles<br/>N_D, N_A, net"]
    C --> D["Bias loop<br/>V_GS, V_DS, V_BS"]
    D --> E["Gummel iteration<br/>DD2D.solve_dd"]
    E --> F["Post-processing<br/>I_D, Q_G, small-signal,<br/>profiles, extraction"]
    F --> G["Results folder<br/>CSV + PNG + run.json + run.log"]
    G -.->|--show| H["matplotlib windows"]
```

Each bias point is solved by a Gummel loop:

```mermaid
flowchart TD
    S["Start: extrapolated guess<br/>from previous bias points"] --> P["Newton Poisson for ψ<br/>(n from φn, p from φp = V_B)"]
    P --> N["Electron continuity<br/>Scharfetter-Gummel, mobility model"]
    N --> U["Update φn<br/>(step clipped to 0.1 V)"]
    U --> Q{"max |Δφn| < 1e-6 V ?"}
    Q -- no --> P
    Q -- yes --> R["Converged: current, charges,<br/>continuity error check (< 1 %)"]
    Q -- "no, max iterations" --> X["Split the bias step in two<br/>(up to 4 levels)"] --> S
```

| Piece | Model |
|---|---|
| Electrostatics | 2D Poisson in oxide and silicon, Newton |
| Transport | electron drift-diffusion, Scharfetter-Gummel discretisation |
| Holes | quasi-equilibrium, φp = V_B (body) |
| Mobility | `constant`, `doping` (Caughey-Thomas), `field` (vertical field), `full`; velocity saturation on top |
| Temperature | n_i(T), E_g(T), μ(T), v_sat(T) |
| Charges | gate charge from finite-volume flux, Ward-Dutton drain charge |
| Small-signal | quasi-static: g_m, g_ds, capacitance matrix, Y-parameters, f_T |

---

## 3. The device and its options

```mermaid
flowchart TB
    subgraph dev["Planar bulk n-MOSFET (cross-section; --type p for the p-MOSFET)"]
      direction TB
      G["Gate (work function --phi-m)"]
      OX["Gate dielectric: --tox (SiO2)<br/>or --gate-stack / --eot (high-k)"]
      subgraph si["Silicon, depth --depth"]
        direction LR
        SRC["n+ source<br/>--Nsd, --xj"] --- CH["channel, length --L<br/>body --Na / --body-type<br/>+ --dope profiles"] --- DRN["n+ drain<br/>--Nsd, --xj"]
      end
      B["Body contact (bottom), V_BS = --vbs"]
      G --- OX --- si --- B
    end
```

Every command accepts the same device and model options:

| Option | Default | Meaning |
|---|---|---|
| `--L` | 100nm | gate length |
| `--tox` | 2nm | SiO₂ gate oxide thickness |
| `--gate-stack LAYERS` | none | layered gate dielectric from the silicon up, e.g. `SiO2:0.5nm,HfO2:2nm` (see [High-k](#high-k-gate-stack-and-eot)) |
| `--eot` | none | equivalent oxide thickness: alone = SiO₂ of that thickness; with `--gate-stack` the top layer is sized to reach it |
| `--Na`, `--body-doping` | 1e18 | body doping, cm⁻³ |
| `--body-type` | p | body dopant type (p = n-MOSFET) |
| `--dope SPEC` | none | extra doping profile, repeatable (see [Doping](#4-doping)) |
| `--doping-type NAME` | none | named doping type from the library (`pmmd compare --list`) (see [Doping types](#doping-types-library-and-comparison)) |
| `--doping-lib FILE` | ./decks/doping_types.yaml, else the shipped one | another doping-type library |
| `--depth` | 120nm | simulated silicon depth |
| `--xj` | 20nm | source/drain junction depth |
| `--Nsd` | 1e20 | source/drain doping |
| `--lsd` | 40nm | source/drain length (side contact to channel edge) |
| `--ov` | 3nm | gate overlap of each source/drain edge; negative = underlap |
| `--sd-sigma` | 3nm | width of the error-function source/drain edges |
| `--phi-m` | 4.05 | gate work function, eV (n⁺ poly) |
| `--gate` | n+poly | gate material instead of `--phi-m`: n+poly, p+poly, midgap, Al, TaN, W, TiN, Pt (see [Gate stack](#gate-stack-work-function-oxide-charge-interface-traps)) |
| `--qf` | 0 | fixed oxide charge at the interface, cm⁻² (positive charge) |
| `--dit` | 0 | interface-trap density, cm⁻² eV⁻¹ |
| `--T` | 300 | temperature, K |
| `--vbs` | 0 | body-source voltage (negative = reverse bias) |
| `--mu0` | 300 | low-field mobility, cm²/Vs |
| `--vsat` | 1e7 | saturation velocity, cm/s, or `none` |
| `--mobility` | constant | `constant`, `doping`, `field` or `full` |
| `--ecrit` | 1.5e6 | critical vertical field, V/cm |
| `--grid` | fast | channel grid: fast 2 nm, normal 1 nm, fine 0.5 nm |
| `--no-refine` | off | do not refine the grid for extra doping profiles (see [Grid](#grid)) |

Output options: `--out DIR`, `--no-plot`, `--show`, `--log-dir`, `--log-level {INFO,DEBUG}`.

Units: lengths take `nm`, `um`, `cm`, `m` (`100nm` = `0.1um`); a bare number is cm.
Voltage lists are `0.05,1.0` or ranges `start:stop:step` (`0:1.2:0.05`).

---

### Gate stack: work function, oxide charge, interface traps

A real gate is not ideal. Three options describe it:

| Option | Physics | Effect |
|---|---|---|
| `--gate NAME` / `--phi-m EV` | the gate's work function sets the flat-band voltage, V_FB = φ_m − φ_s | V_t moves one-for-one with φ_m |
| `--qf Q` (cm⁻²) | fixed positive charge in the oxide at the interface | V_t shifts by −qQ_f/C_ox |
| `--dit D` (cm⁻² eV⁻¹) | traps at the Si/SiO₂ interface, uniform over the gap, neutral at midgap: they hold Q_it = −qD_it(E_F − E_i) and soak up part of the gate's control | SS rises by 59.6 mV × qD_it/C_ox; V_t rises by about qD_it φ_F/C_ox |

Gate materials (typical values; they depend on the deposition and the dielectric):

| `--gate` | n+poly | Al | Ti | TaN | W | Mo | HfN | midgap | TiN | Au | Ni | p+poly | Pt |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| φ_m (eV) | 4.05 | 4.28 | 4.33 | 4.40 | 4.55 | 4.60 | 4.60 | 4.61 | 4.65 | 5.10 | 5.15 | 5.17 | 5.65 |

```bash
pmmd extract --gate TiN                          # metal gate: V_t +0.60 V
pmmd extract --qf 1e12                           # oxide charge: V_t -93 mV
pmmd extract --dit 1e12                          # damaged interface: SS +5.5 mV/dec
pmmd sweep --param dit --values 0,1e11,1e12,3e12 # SS against interface quality
```

Check against theory (L = 1 µm, t_ox = 2 nm so C_ox = 1.73 µF/cm², N_A = 1e18; baseline
V_t,lin 0.260 V, SS 71.9 mV/dec):

| Case | ΔV_t,lin | theory | ΔSS | theory |
|---|---|---|---|---|
| `--gate TiN` | +600.0 mV | +600 mV | 0 | 0 |
| `--qf 1e12` | −92.5 mV | −92.8 mV | 0 | 0 |
| `--qf -5e11` | +46.2 mV | +46.4 mV | 0 | 0 |
| `--dit 1e12` | +43.3 mV | ≈ +44 mV | +5.57 | +5.53 |
| `--dit 3e12` | +131.1 mV | ≈ +133 mV | +16.8 | +16.6 |

**Setting V_t with the gate** (`--vt-target V`): the work function slides the transfer curve
one-for-one along V_GS, so pmmd runs the device once, shifts φ_m by V_t,lin − V, and runs
it again. It prints the φ_m needed and the nearest material, e.g. a TiN gate on the 1e18 body
at L = 60 nm (V_t,lin 0.627 V):

```
  --vt-target 0.3 V: V_t,lin was 0.6272 V with phi_m = 4.650 eV; phi_m = 4.323 eV gives the target (nearest gate: Ti (4.33 eV))
```

This is the second fair comparison next to `--iso-ioff`: equal V_t instead of equal leakage
(`compare --set vt_target=0.3`). `--vt-at sat` sets V_t,sat instead of V_t,lin. `--snap-gate`
then uses the nearest listed material and prints the V_t it gives:

```
  --vt-target 0.3 V (V_t,sat): it was -0.0490 V with phi_m = 4.050 eV; phi_m = 4.399 eV gives the target (nearest gate: TaN (4.40 eV))
  --snap-gate: using TaN (4.40 eV): expected V_t,sat = 0.301 V
```

When V_t,lin is above half of V_on (designs keep it near
0.2–0.35 V_DD), a warning says how much overdrive is left and which φ_m would give V_t = 0.3 V.

Q_f and D_it are sheet charges on the interface row of the mesh, in the Poisson equation and
its Newton Jacobian; the traps follow the local surface potential and the electron
quasi-Fermi level, so they also act in the off state (SS) and along the channel. Good
thermal oxides have D_it ≈ 1e10 and Q_f ≈ 1e10 cm⁻²; damaged or high-k interfaces 1e11–1e12.
Not modelled yet: poly depletion, trap dynamics (the traps are always in equilibrium).
For high-k dielectrics see the next section.

### High-k gate stack and EOT

Below about 1.2 nm of SiO₂ the gate leaks too much (direct tunnelling grows about ×10 per
0.2 nm thinner). A dielectric with a higher k gives the same capacitance from a physically
thicker film, so the gate keeps its control of the channel but the tunnelling barrier is
wider. Real stacks keep a thin SiO₂ interlayer (≈0.5 nm) on the silicon for a clean interface,
with the high-k film (HfO₂) on top.

The layers are capacitors in series:

```
C_ox = eps_0 / sum(t_i / k_i) = 3.9 eps_0 / EOT,      EOT = sum(t_i * 3.9 / k_i)
```

EOT (equivalent oxide thickness) is the SiO₂ thickness with the same C_ox. Example:
0.5 nm SiO₂ + 2 nm HfO₂ (k 22) has EOT = 0.5 + 2 × 3.9/22 = 0.855 nm, from 2.5 nm of
material. EOT, not physical thickness, sets the long-channel electrostatics: V_t, SS, body
effect, and the V_t shift of Q_f and D_it (−qQ_f/C_ox and qD_it/C_ox use this C_ox).

```bash
pmmd extract --gate-stack SiO2:0.5nm,HfO2:2nm                # stack listed from the silicon up
pmmd extract --gate-stack SiO2:0.5nm,HfO2:2nm --eot 0.8nm    # HfO2 sized for EOT 0.8 nm
pmmd extract --eot 1nm                                       # same as --tox 1nm
pmmd extract --gate-stack SiO2:0.5nm,k18:2nm                 # any k
pmmd sweep --param eot --values 0.7,1.0,1.4nm --gate-stack SiO2:0.5nm,HfO2:2nm --L 60nm
```

Dielectrics (typical k; they depend on the deposition, phase and anneal):

| Material | SiO2 | Si3N4 | Al2O3 | HfSiO | Y2O3 | HfO2 | ZrO2 | La2O3 | TiO2 |
|---|---|---|---|---|---|---|---|---|---|
| k | 3.9 | 7.5 | 9 | 11 | 15 | 22 | 25 | 27 | 80 |

Rules: `--tox` is plain SiO₂, so it cannot be combined with `--gate-stack` or `--eot`. With
`--gate-stack` and `--eot`, the top (gate-side) layer is made as thick as needed and the
layers under it are kept; the EOT must be above the EOT of those lower layers. Runs with a
stack print it, gate side first (`gate stack HfO2 2 nm / SiO2 0.5 nm (EOT 0.855 nm)`), and
`extract` adds an `eot` row to `figures_of_merit.csv` (batch: column `EOT (nm)`).
`eot` is sweepable; ADE takes `gate_stack` and `eot` as design variables (they replace
`tox`).

**In the solver.** Each layer is meshed with its own permittivity, with at least two cells per
layer and a node on every layer boundary. A horizontal edge on a boundary row takes the
height-weighted permittivity of the half cells above and below, the same rule as the Si/SiO₂
interface. Gauss's law at the silicon (`mueff`) uses the k of the layer touching the
silicon. A single SiO₂ layer is meshed exactly as before, so all earlier results are unchanged.

**Check: same EOT, same device** (EOT 1 nm: 1 nm SiO₂ against 0.5 nm SiO₂ + 2.82 nm HfO₂,
N_A = 1e18):

| L | quantity | 1 nm SiO₂ | SiO₂ + HfO₂ | why |
|---|---|---|---|---|
| 1 µm | V_t,lin | 0.096 V | 0.096 V | EOT sets the electrostatics |
| 1 µm | SS | 66.2 mV/dec | 66.2 mV/dec | |
| 1 µm | C_gg at V_on | 23.75 fF/µm | 23.88 fF/µm | +0.5 %: more fringing to the S/D through the thicker film |
| 50 nm | DIBL | 68.8 mV/V | 69.5 mV/V | fringe-induced barrier lowering (FIBL): the drain field reaches the channel through the thick high-k |
| 50 nm | I_off | 11.7 µA/µm | 12.0 µA/µm | same |

**EOT scaling** at L = 60 nm (0.5 nm SiO₂ interlayer, HfO₂ sized for each EOT):

```
$ pmmd sweep --param eot --values 0.7,1.0,1.4nm --gate-stack SiO2:0.5nm,HfO2:2nm --L 60nm
eot (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)  I_on/I_off
     0.7       -0.096       -0.128         67.4         33.4          2950            6.5         454
       1       -0.068       -0.110         69.9         43.7          2056           3.18         647
     1.4       -0.032       -0.088         73.5         59.3          1440           1.41    1.02e+03
```

A thinner EOT gives the gate more control: SS and DIBL improve and I_on rises (more charge
per volt). V_t falls because the depletion charge costs less gate voltage (Q_dep/C_ox), so
I_off rises here at a fixed gate: for a fair comparison set V_t with `--vt-target` or compare at
equal I_off (`--iso-ioff`). (The n⁺-poly default gate gives negative V_t on this body; use
`--gate TiN` for a realistic one.)

FIBL grows when the physical thickness is no longer small against L, and for very high k
(TiO₂): that is why the interlayer and moderate k (HfO₂) are used, not the highest k.

Not modelled: gate leakage current (the point of high-k; no tunnelling model here), the
mobility loss from remote phonon and Coulomb scattering in high-k stacks (lower `--mu0` to
mimic it), Fermi-level pinning and dipoles that shift V_FB with high-k (use `--phi-m`),
charge trapped in the bulk of the high-k (`--qf` puts charge at the Si interface only),
Quantum confinement of the inversion layer (the electrical thickness CET is larger than EOT by
about 0.3–0.4 nm in real devices) is off by default: `--quantum` adds it.

### Quantum confinement and poly gates: `--quantum`, `--poly-doping`

Both options work in every device command (`idvg`, `idvd`, `extract`, `design`, `sweep`, `maps`,
`ac`, `inverter`, `variation`, `cv`, ...), for n- and p-MOSFETs. Without them nothing changes.

- `--quantum`: density-gradient correction of electrons and holes along every vertical line of the
  2D grid, coupled to Poisson and the current. The charge peaks about 1 nm below the oxide.
- `--poly-doping 1e20`: the n+ / p+ poly gate depletes. A metal gate with it is refused.
- [`pmmd quantum`](#514-quantum-everything-with-and-without) runs everything with and without.

For the commands it does not run, do the two cases yourself (`pmmd inverter --quantum`, or a `batch`
deck with the variants `classical: {}` and `quantum: {quantum: true}`). `--poly-doping` cannot be
combined with a tuned work function (`--vt-target`, and `inverter` without `--default-gates`):
a poly gate has a fixed one.

Checked: at mid-channel of a long device the inversion charge is that of the 1D solver of `cv`
(itself checked against Schrödinger–Poisson) within 2 mV of gate voltage, 1e17–5e18 doping.
Limits: confinement is normal to the oxide only (no source–drain tunnelling, which matters below
~10 nm), it fades out between 10 and 15 nm depth, and the poly charge is 1D (no gate-edge fringing).
The mobility parameters stay the same; recalibrate `--mu0` / `--ecrit` if you fit measured I-V.

### p-MOSFET: `--type p`

`--type p` simulates a p-MOSFET: n-type body (`--Na` is then the donor doping N_d), p⁺ source
and drain, holes in the channel, and a p⁺-poly gate (5.17 eV) by default. Every command that
works with terminal currents takes it: `idvg`, `idvd`, `extract`, `design`, `sweep`, `compare`,
`batch`, `variation`, `ac`, `rsd`, `vsfit`, `mueff`, `ade`.

```bash
pmmd extract --type p --L 100nm
```
```
p-MOSFET: voltages and currents are source-referenced, V_SG = -V_GS, V_SD = -V_DS, V_SB = -V_BS, I_SD = -I_D (all positive when on); V_t is |V_t,p|; gate charge -Q_G
                              quantity    value    unit
-------------------------------------------------------
            V_t,lin (constant current)    0.165       V
            V_t,sat (constant current)    0.141       V
                       SS (saturation)     72.2  mV/dec
                                  DIBL     24.7    mV/V
                                  I_on    291.8   uA/um
                                 I_off  0.00113   uA/um
                  g_m,max (saturation)    581.2   uS/um
                    gate work function    5.170      eV
```

**Source-referenced values.** A p run takes and reports V_SG, V_SD, V_SB and I_SD, so the
numbers are positive when the device is on and every option keeps its meaning: `--vgs 0:1`
sweeps V_SG from 0 to 1 V (V_GS from 0 to −1 V), `--vds 1` is V_SD = 1 V, `--vbs -0.5` is a
reverse body bias. Tables, CSV headers (`VSG_V`, `ISD_uA_per_um_VSD_1V`) and plot labels use
these names. V_t is |V_t,p| (here V_t,p = −0.165 V); SS, DIBL, g_m and capacitances keep their
sign; the gate charge column is −Q_G (`minusQG_fC_per_um`).

**How it is solved.** The p-MOSFET is the mirror image of an n-MOSFET: changing the sign of
every charge and potential turns the hole equations into the electron equations, with the
donors and acceptors swapped, φ_m′ = 2χ + E_g − φ_m (p⁺ poly ↔ n⁺ poly), Q_f′ = −Q_f and the
same D_it (neutral level at midgap). The tested n-channel solver then runs unchanged with the
hole transport parameters. With the same transport model for both carriers the two devices
agree to 10⁻¹¹ (`tests/test_pmos.py`).

**Hole parameters** (used when the option is not given):

| option | electrons (`--type n`) | holes (`--type p`) |
|---|---|---|
| `--mu0` | 300 cm²/Vs | 125 cm²/Vs |
| `--vsat` | 1×10⁷ cm/s | 8×10⁶ cm/s |
| velocity-field sharpness β | 2 | 1 |
| `--ecrit` (surface degradation) | 1.5 MV/cm | 0.85 MV/cm (μ_eff ≈ 86 at 0.5, 58 at 1 MV/cm) |
| `--mobility doping` / `full` | Caughey–Thomas, electrons | Caughey–Thomas, holes |
| E_eff in `mueff` | (Q_dep + Q_inv/2)/ε_Si | (Q_dep + Q_inv/3)/ε_Si |

With the same gate geometry and body, the p-MOSFET above gives 292 µA/µm against 671 µA/µm for
the n-MOSFET (`pmmd extract --L 100nm`): the hole mobility and saturation velocity are lower.
For equal drive a CMOS inverter makes the p-MOSFET about 2–2.5 times wider.

Both devices in one plot (`pmmd plot` puts the p columns on the same axes as the n ones):

```bash
pmmd idvg --vgs -0.2:1:0.1 --vds 0.05,1 --out results/n_idvg
pmmd idvg --type p --vgs -0.2:1:0.1 --vds 0.05,1 --out results/p_idvg
pmmd plot results/n_idvg results/p_idvg --what idvg --labels nMOS,pMOS --title "nMOS vs pMOS"
```
The axes read "VGS (n) / VSG (p)" and "ID (n) / ISD (p)"; `--what design` overlays all eight
design panels the same way (from two `pmmd design` runs).

**Hole mobility check.** With `--mobility field`, `pmmd mueff --type p --L 1um --Na 1e17` follows
the Lombardi hole model (the TCAD default hole parameters: surface roughness δ = 2.05×10¹⁴ V/s,
acoustic phonons μ₂ = 8.84×10⁵, α = 0.0317, plus Caughey–Thomas) within 5 % from 0.3 to
1.2 MV/cm; μ₀ = 125 cm²/Vs and E_c = 0.85 MV/cm were fitted to it. `tests/test_pmos.py` and the
`pmos_mueff_holes` testbench case keep it there. The electron defaults are unchanged.

**Gate.** The default p⁺-poly gate is the mirror of the n⁺-poly default (same |V_t|). A higher
work function lowers |V_t|: `--gate TiN` (4.65 eV) on this body gives a large |V_t|, and
`--vt-target 0.3` finds φ_m = 5.035 eV for |V_t,lin| = 0.3 V (here between Au and p⁺ poly).

**Not yet for `--type p`:** `maps`, `bands` and `profile` (they draw electron fields and band
edges) stop with a message; the doping plots and `doping.csv` already show the real device
(n body, p⁺ source/drain; panel (b) shows the donors). The hole mobility values are typical,
fitted to the universal curve, not to a given technology: set `--mu0`, `--vsat` and `--ecrit`
for one.

### CMOS inverter: `pmmd inverter`

`pmmd inverter` builds a CMOS inverter from an n- and a p-MOSFET with the same geometry
(`--L`, gate stack, `--Na` for the body of both, mobility model, grid) and gives its voltage
transfer curve (VTC), switching threshold, gain, noise margins and short-circuit current.
Derivation: [chapter 31](notebooks/7_circuits/31_cmos_inverter.md).

```bash
pmmd inverter --L 100nm --wp-wn auto,1,3
```
```
  gates: n-MOSFET phi_m = 4.217 eV, p-MOSFET phi_m = 5.035 eV (|V_t,lin| = 0.3 V for both)
  W_p/W_n for V_M = V_DD/2: 1.692   (W_n = 1 um)

                       quantity  W_p/W_n = 1.69 (auto)  W_p/W_n = 1  W_p/W_n = 3
--------------------------------------------------------------------------------
                        V_M (V)                    0.5       0.4817       0.5202
                       V_IL (V)                 0.4552       0.4347        0.477
                       V_IH (V)                 0.5421       0.5224       0.5644
                       V_OH (V)                  0.966       0.9677       0.9654
                       V_OL (V)                 0.0349      0.03468      0.03418
                       NM_L (V)                 0.4203          0.4       0.4429
                       NM_H (V)                 0.4239       0.4453        0.401
       peak gain |dV_out/dV_in|                  36.32        36.68         36.4
peak short-circuit current (uA)                   22.8         16.9         30.6
```

**How it works.**
1. **V_t matching.** Both gates are tuned so that |V_t,lin| = `--vt-target` (default 0.3 V):
   here φ_m = 4.22 eV (n) and 5.04 eV (p). `--default-gates` keeps n⁺ and p⁺ poly instead.
2. **I–V tables.** Each device is simulated once on a grid V_G, V_D ∈ [0, V_DD]
   (`--table-vg-step` 0.05 V, `--table-vd-step` 0.1 V: 21 × 11 points; for the p-MOSFET these
   are V_SG, V_SD and I_SD). One device walks the grid in a zig-zag, and the two tables are built
   at the same time (`-j 2`, the default): about 8 minutes on two cores at L = 100 nm.
3. **The VTC.** For each V_in the output is the V_out where the currents are equal (Kirchhoff's
   current law at the output, no load):
   W_n I_n(V_GS = V_in, V_DS = V_out) = W_p I_p(V_SG = V_DD − V_in, V_SD = V_DD − V_out).
   Between grid points the current is interpolated with monotone cubics, along V_G in log I (so the
   subthreshold exponential is kept) and along V_D in I. The gate step matters most: a 0.2 V
   step that misses V_DD/2 moves W_p/W_n by 4 %, a 0.1 V drain step moves the noise margins by
   less than 5 mV.

**What it reports** (`inverter_summary.csv`, one column per W_p/W_n; `inverter.csv`: V_out,
gain and I_sc along V_in):

| quantity | meaning |
|---|---|
| V_M | switching threshold, V_out = V_in |
| V_IL, V_IH | input voltages where the gain is −1 |
| V_OH, V_OL | outputs at V_IL and V_IH |
| NM_L = V_IL − V_OL, NM_H = V_OH − V_IH | noise margins |
| peak gain | max −dV_out/dV_in (at V_M) |
| I_sc | current through both devices, peak near V_M (µA for `--wn`, default 1 µm) |

`inverter.png`: (a) VTC with V_M (o) and V_IL/V_IH (x), (b) gain, (c) short-circuit current.

**Sizing.** `--wp-wn auto` is the W_p/W_n that puts V_M at V_DD/2, here 1.69: at the same
|V_t| and with both devices in saturation at V_DD/2, the hole current is 1.69 times lower. With
W_p = W_n, V_M falls to 0.48 V and NM_L < NM_H; at W_p/W_n = 3 it is the other way round.
`--wp-wn` takes a list (one curve each), and a new ratio needs no new simulation:

```bash
pmmd inverter --tables sim-results/inverter_<time> --wp-wn 1,1.5,2,2.5,3     # seconds
```
`--tables` reuses `nmos_table.csv` and `pmos_table.csv` of a run (only W_p/W_n, `--wn` and
`--vin-step` change; a different V_DD needs tables that reach it).

**Options.** `--vdd` (default 1 V), `--wp-wn`, `--wn`, `--vt-target`, `--default-gates`,
`--table-vg-step`, `--table-vd-step`, `--vin-step` (0.005 V), `-j`, `--tables`, and every device
option shared by both devices. Options that set one device only (`--type`, `--gate`, `--phi-m`,
`--mu0`, `--vsat`, `--ecrit`, `--body-type`) are refused: each device takes the defaults of its
type. `nmos/` and `pmos/` hold the doping of each device.

**Limits.** DC only (no load capacitance, no delay yet); the two devices share one geometry and
body doping level; no body effect (both sources at their body).

## 4. Doping

Doping is a list of profiles. Each profile is one type (`n` donor or `p` acceptor);
profiles of the same type add up:

```mermaid
flowchart LR
    B["body: uniform p, --Na"] --> SUM
    SD["source/drain: n+, erfc edges"] --> SUM
    D1["--dope uniform:p:5e17:surface:15nm"] --> SUM
    D2["--dope uniform:p:3e18:layer:30nm-60nm"] --> SUM
    SUM["N_A = Σ p profiles<br/>N_D = Σ n profiles<br/>net = N_D − N_A"] --> SOLVER["Poisson + mobility"]
```

Formats:
- `--dope uniform:TYPE:CONC[:REGION]`: constant doping with sharp edges.
- `--dope box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]`: a rectangle with error-function edges of
  width SIGMA (default 0, sharp). Use `-inf` or `inf` for an open edge. X1 and X2 can be
  given from the source or drain edge, `xs+8nm` or `xd-15nm`, so the box follows the
  device when L or lsd change.
- `--dope gauss:TYPE:DOSE:RP:DRP[:X1,X2[:SIGX]]`: an ion implant, Gaussian in depth. DOSE in
  cm⁻², peak depth RP, straggle DRP; optionally through a mask window X1,X2 (`xs`/`xd`
  allowed) with lateral straggle SIGX. Peak concentration = DOSE / (2.507 · DRP).
- `--dope pearson:TYPE:DOSE:RP:DRP:GAMMA[:BETA][:X1,X2[:SIGX]]`: a skewed implant (Pearson IV)
  with skewness GAMMA (boron: negative) and kurtosis BETA (default: just inside the
  Pearson IV region).
- `--dope implant:SPECIES:ENERGY:DOSE[:screen=D][:tilt=DEG][:window=X1,X2][:lateral=D][:gamma=G]`:
  a process-style implant: B, BF2, P or As at 5–200 keV, range from the LSS table.
- `--dope delta:TYPE:DOSE:DEPTH[:width=1nm][:window=X1,X2][:anneal=LD]`: a sheet of DOSE
  (cm⁻²) at DEPTH: delta doping, ground plane (see [delta layers and profiles from a file](#delta-layers-profiles-from-a-file-and-combined-types)).
- `--dope file:TYPE:PATH[:col=2][:depth=nm][:scale=1][:background=0][:shift=0][:window=X1,X2][:anneal=LD]`:
  a depth profile read from a CSV/text file (SIMS, a TCAD export).
- `--dope erfc:TYPE:NS:LD[:window=X1,X2][:species=S]` and `--dope drive:TYPE:DOSE:LD[...]`:
  diffusion from a constant source (erfc) or a fixed dose (drive-in); `anneal=LD` on
  `gauss:`, `pearson:` and `implant:` spreads an implant. LD is a length or `TEMP/TIME`.

x is measured from the left (source) side wall and y down from the silicon surface. The
source edge is at x = `--lsd` (40 nm) and the drain edge at x = lsd + L.

Uniform regions:

| Region | Example | Where |
|---|---|---|
| `body` (default) | `uniform:p:2e17` | the whole silicon |
| `surface:D` | `uniform:p:5e17:surface:15nm` | from the surface down to depth D |
| `layer:Y1-Y2` | `uniform:p:3e18:layer:30nm-60nm` | buried layer between depths Y1 and Y2 |
| `box:X1,X2,Y1,Y2` | `uniform:n:1e19:box:10nm,20nm,0,5nm` | a rectangle (x from the left edge, y from the surface) |

Look at a profile without solving anything (about 2 s):

```bash
pmmd doping --dope uniform:p:5e17:surface:15nm --out results/doping --show
```
```
doping profile  |  L = 100 nm, t_ox = 2 nm, N_a = 1e+18 cm^-3, x_j = 20 nm, + uniform:p:5e+17:surface:15nm, ...
  vertical cut: N_A 1e+18 .. 1.5e+18, N_D 0 .. 0 cm^-3
  lateral  cut: N_A 1.5e+18 .. 1.5e+18, N_D 0 .. 1e+20 cm^-3

results: results/doping
```

![doping profile](docs/simulator/img/doping.png)

(a) net doping map with the junction line, (b) acceptor map N_A (implants and pockets),
(c) vertical cut at the channel centre, (d) lateral cut at the surface. Every command writes
this `doping.png` and `doping.csv`.

Light body doping needs a deeper device; the simulator tells you:

```bash
pmmd extract --body-doping 1e17
  warning: maximum depletion width 104 nm is close to the simulated depth 120 nm
           (bottom contact distorts the result); use --depth 208nm
pmmd extract --body-doping 1e17 --depth 210nm       # no warning
```

### Graded boxes and the source/drain geometry

A graded box is a product of one edge function per side,
N = conc · e(x−x1) · e(x2−x) · e(y−y1) · e(y2−y) with e(u) = ½ erfc(−u/σ),
so N = conc inside, conc/2 on an edge and conc/4 at a corner. Example: shallow source/drain
extensions reaching 8 nm under the gate, with deeper main junctions:

```bash
pmmd doping --xj 30nm \
  --dope box:n:2e19:-inf,48nm,0,10nm:2nm \
  --dope box:n:2e19:132nm,inf,0,10nm:2nm --out results/ext --show
```
```
  channel: gate length 106 nm (L + 2 x overlap), S/D edges 100 nm apart (L), metallurgical length 80.26 nm
  grid: 95 x 73 nodes (+4 lines for the doping profiles)
```
![graded box extensions](docs/simulator/img/doping_box.png)

Panel (c) shades the gate and gives the gate length and the metallurgical length (distance
between the junctions at the surface).

The built-in source/drain has three geometry options, also sweepable:

| Option | Effect (L = 100 nm) |
|---|---|
| `--sd-sigma` 1 / 3 / 6 nm | more graded junction: L_met 96 / 89 / 80 nm, V_t,lin 0.138 / 0.133 / 0.122 V, DIBL 22.5 / 23.9 / 28.0 mV/V |
| `--ov -6nm` (underlap) | junction edge left ungated: I_on 656 instead of 671 µA/µm; lower C_gd and C_gg in `ac` |
| `--lsd` | longer source/drain: more series resistance with `--mobility doping` |

```bash
pmmd sweep --param sd_sigma --values 1nm,3nm,6nm
pmmd sweep --param ov --values -6nm,0nm,3nm,6nm
```

Effect of a +5e17 surface layer on the default device (`extract`):

| | default | + `uniform:p:5e17:surface:15nm` |
|---|---|---|
| V_t,lin | 0.133 V | 0.192 V |
| I_off | 3.0e-3 µA/µm | 4.4e-4 µA/µm |
| SS | 72.9 mV/dec | 73.1 mV/dec |

### Gaussian implants

Real doping is made by ion implantation: a dose (atoms per cm²) lands around a projected
range R_p with a spread ΔR_p.

```bash
pmmd doping --dope gauss:p:9e12:45nm:10nm --show                   # punch-through stopper
pmmd doping --dope gauss:p:3e12:20nm:6nm:xs-5nm,xs+15nm:3nm \
                --dope gauss:p:3e12:20nm:6nm:xd-15nm,xd+5nm:3nm --show # halo pockets through a mask
pmmd extract --doping-type gauss_vt_implant
```

![Gaussian halo pockets](docs/simulator/img/doping_gauss_halo.png)

Panel (b) shows the acceptors alone, so implants and pockets stand out; (a) is the net
doping with the junctions, (c) and (d) the vertical and lateral cuts.

**Check against theory.** A shallow implant of dose D at mean depth ȳ shifts V_t by
q·D·(1 − ȳ/W_dep)/C_ox. Long channel, N_A = 1e17:

| Implant | simulated ΔV_t | theory |
|---|---|---|
| 1e11 cm⁻² at 8 nm | 8.7 mV | 8.5 mV |
| 3e11 cm⁻² at 8 nm | 25.4 mV | 25.6 mV |
| 3e11 cm⁻² at 15 nm | 23.6 mV | 23.8 mV |

**Box against Gaussian** (L = 100 nm, `pmmd compare`):

| Type | ΔV_t,lin vs baseline | DIBL (mV/V) | I_on (µA/µm) |
|---|---|---|---|
| vt_implant (box, 7.5e11 in 15 nm) | +59 mV | 22.7 | 599 |
| gauss_vt_implant (same dose, at 10 nm) | +53 mV | 22.5 | 606 |
| punch_stop (box, 9e12 at 30–60 nm) | +17 mV | 17.1 | 626 |
| gauss_punch_stop (same dose, at 45 nm) | +25 mV | 17.1 | 617 |
| halo_box (peak 2e18) | +15 mV | 22.5 | 644 |
| gauss_halo (peak 2e18, 25 % less dose) | +11 mV | 22.9 | 651 |
| retrograde_step (2.7e18 from 25 nm) | −78 mV | 18.5 | 740 |
| gauss_retrograde (peak at 70 nm) | −82 mV | 23.2 | 762 |

At the same dose the shape hardly matters: V_t follows the dose and its mean depth (the
Gaussian V_t implant sits deeper, 10 nm against 7.5 nm, so it shifts V_t a little less, as
the formula predicts), and DIBL is the same. What matters is *where* the doping is: the
Gaussian retrograde well puts its doping at 70 nm, below the region that controls
punch-through (about 20–60 nm), so it loses most of the DIBL benefit of the box version.

![box against Gaussian doping](docs/simulator/img/compare_gauss_doping.png)

### Process-style implants and implant sweeps

Give an implant the way a process engineer writes it: species, energy, dose.

```bash
pmmd doping --dope implant:B:10keV:1e13 --show                       # R_p 33 nm, dR_p 17 nm
pmmd doping --dope implant:BF2:25keV:8e11:screen=2nm --show          # through a 2 nm screen oxide
pmmd doping --dope implant:B:15keV:9e12:gamma=-0.5 --show            # skewed (Pearson IV)
pmmd doping --doping-type implant_halo_tilt --show                   # 30° tilted halo
```

| Option | Effect |
|---|---|
| `screen=D` | the ions pass a screen oxide first: the profile moves up by D, the part stopped in the oxide is lost |
| `tilt=DEG` | angle from the normal (positive towards the drain): depth R_p·cos θ, the window shifts by R_p·sin θ under the gate edge |
| `window=X1,X2` | mask opening (`xs`/`xd` positions allowed), edges blurred by the lateral straggle |
| `lateral=D` | lateral straggle (default ΔR_p) |
| `gamma=G`, `beta=B` | skewness and kurtosis: a Pearson IV profile instead of a Gaussian |

R_p and ΔR_p come from an LSS range table (5–200 keV; e.g. B 100 keV: 299/71 nm, P 100 keV:
124/46 nm, As 100 keV: 58/21 nm); BF₂ gives the boron 11/49 of the energy.

**Sweep an implant parameter**: put `{v}` in a `--dope` spec and sweep `dope`:

```bash
# V_t against dose (the V_t tuning chart)
pmmd sweep --param dope --dope "gauss:p:{v}:10nm:4nm" --values 1e11,3e11,1e12,2e12
# DIBL against the depth of a punch-through stopper, at L = 60 nm
pmmd sweep --param dope --dope "gauss:p:9e12:{v}:10nm" --values 25nm,35nm,45nm,60nm,80nm --L 60nm
# the same for several doping types
pmmd compare --types baseline,halo_box --sweep dope --values 1e11,1e12 --set "dope=gauss:p:{v}:10nm:4nm"
```
Each sweep also writes `sweep_doping.png`, the profile of every value.

**V_t against dose** (10 nm implant, L = 100 nm):

| Dose (cm⁻²) | V_t,lin | DIBL | I_on | I_off |
|---|---|---|---|---|
| 0 (baseline) | 0.133 V | 23.9 | 671 | 3.0e-3 |
| 1e11 | 0.140 V | 23.7 | 662 | 2.4e-3 |
| 3e11 | 0.154 V | 23.3 | 645 | 1.5e-3 |
| 1e12 | 0.203 V | 22.0 | 585 | 3.1e-4 |
| 2e12 | 0.270 V | 20.2 | 503 | 4.0e-5 |

V_t is linear in dose: **68 mV per 1e12 cm⁻²**, against 66 mV from q·(1 − ȳ/W_dep)/C_ox (ȳ = 10 nm,
W_dep = 35 nm). Each 1e12 cm⁻² cuts I_off about 9× and I_on 13 %.

![V_t against implant dose](docs/simulator/img/sweep_implant_dose.png)

**Punch-through stopper depth** (9e12 cm⁻², ΔR_p 10 nm, L = 60 nm):

| R_p | V_t,sat | DIBL | I_on | I_off |
|---|---|---|---|---|
| 25 nm | 0.179 V | **40.7** | 642 | 5.9e-4 |
| 35 nm | 0.067 V | 50.2 | 795 | 0.014 |
| 45 nm | 0.006 V | 60.9 | 880 | 0.085 |
| 60 nm | −0.035 V | 72.6 | 936 | 0.270 |
| 80 nm | −0.048 V | 79.4 | 954 | 0.390 |
| none (baseline) | −0.049 V | 80.2 | 956 | 0.402 |

Each 10 nm deeper costs about 10 mV/V of DIBL; at 80 nm the stopper does nothing. It works
only just below the junctions (x_j = 20 nm), where the drain field reaches under the
channel. The shallow stopper also raises V_t (its tail reaches the channel), so part of its
benefit could equally come from heavier channel doping: compare at equal V_t before choosing.

![punch-through stopper depth: profiles](docs/simulator/img/sweep_punch_stop_depth_doping.png)

![punch-through stopper depth: figures of merit](docs/simulator/img/sweep_punch_stop_depth.png)

### Diffusion and anneals

Implants are annealed, and wells and junctions are often diffused. pmmd uses the
textbook solutions of Fick's law with a constant diffusivity
D = D0·exp(−Ea/kT) (B, P, As; intrinsic values, 600–1700 K). The spread is the diffusion
length L_D = √(D·t), given as a length or as a process step:

| Write | L_D (boron) |
|---|---|
| `8nm` | 8 nm |
| `1000C/10s` | 3.9 nm |
| `1000C/60s` | 9.6 nm |
| `1100C/30min` | 165 nm |

| Spec | Profile | Dose | Junction depth on N_B |
|---|---|---|---|
| `erfc:TYPE:NS:LD` | N_s·erfc(y / 2L_D) (constant source, pre-deposition) | 2·N_s·L_D/√π, grows with √t | 2L_D·erfcinv(N_B/N_s) |
| `drive:TYPE:DOSE:LD` | half Gaussian, peak DOSE/(√π·L_D) (drive-in) | fixed | 2L_D·√ln(N_s/N_B) |
| `...:anneal=LD` on an implant | ΔR_p² → ΔR_p² + 2L_D², R_p kept | fixed | |

Options: `window=X1,X2` (a mask opening; the lateral edge spreads with the same L_D),
`species=As` (D of another species; default B for p, P for n).

```bash
pmmd doping --dope erfc:n:1e20:1000C/5min:window=-inf,xs:species=As --show   # As source diffusion
pmmd doping --dope drive:p:3e13:1100C/30min --Na 1e15 --depth 250nm --show  # boron well drive-in
pmmd doping --dope implant:B:15keV:9e12:anneal=1000C/60s --show              # annealed punch stop
pmmd compare --types implant_punch_stop_b,annealed_punch_stop,diffused_sd --set L=60nm
```

**Thermal budget sweep.** A boron punch-through implant (15 keV, 9e12 cm⁻², R_p 49.5 nm)
annealed at 1000 °C for longer and longer, L = 60 nm:

```bash
pmmd sweep --param dope --dope "implant:B:15keV:9e12:anneal=1000C/{v}" \
               --values 0s,10s,30s,60s,180s --L 60nm
```

| anneal | L_D | ΔR_p | V_t,lin (V) | SS | DIBL | I_on (µA/µm) | I_off (µA/µm) |
|---|---|---|---|---|---|---|---|
| none | 0 | 22.8 nm | 0.109 | 78.5 | 60.2 | 823 | 0.0223 |
| 10 s | 3.9 nm | 23.4 nm | 0.111 | 78.5 | 60.2 | 820 | 0.0209 |
| 30 s | 6.8 nm | 24.7 nm | 0.115 | 78.5 | 60.2 | 815 | 0.0185 |
| 60 s | 9.6 nm | 26.5 nm | 0.120 | 78.4 | 60.3 | 809 | 0.0162 |
| 180 s | 16.6 nm | 32.7 nm | 0.129 | 78.3 | 61.1 | 799 | 0.0126 |

The anneal spreads the peak: it drops a little at 50 nm and its tail reaches the surface,
so the channel is more heavily doped (V_t +20 mV, I_off −43 %, I_on −3 %). The stopper
itself is still there, so DIBL hardly moves. A long anneal turns a punch-through stopper
partly into a V_t implant.

![anneal time: profiles](docs/simulator/img/sweep_anneal_time_doping.png)

![anneal time: figures of merit](docs/simulator/img/sweep_anneal_time.png)

**Diffused source/drain.** `diffused_sd` adds an As erfc diffusion (1e20, 1000 °C / 5 min,
L_D 6.9 nm) under each side. On the 1e18 body it reaches 25 nm sideways under the gate, so at
L = 60 nm the metallurgical channel shrinks from 49 to 14 nm: V_t −0.14 V, SS 90 mV/dec,
DIBL 155 mV/V, I_off ×59. This is why real source/drain anneals are short (spike / RTA)
and junctions are kept shallow. The halo anneal (`annealed_halo`, 1000 °C / 10 s) changes
the figures of merit by under 1 %.

![diffused and annealed profiles](docs/simulator/img/compare_diffusion_doping.png)

### Delta layers, profiles from a file and combined types

**Delta layer** (stage 5): a sheet of dopant at one depth, e.g. a ground plane under the
channel. It is drawn as a Gaussian of width 1 nm (`width=` to change it); the grid refines
around it, so the dose is kept exactly.

```bash
pmmd doping --dope delta:p:5e12:25nm --show                  # ground plane at 25 nm
pmmd extract --dope delta:p:7.5e11:5nm --L 60nm              # V_t adjust as a sheet
```

**Profile from a file** (stage 6): any measured or simulated depth profile (SIMS, a TCAD
cut). Column 1 is the depth, a later column the concentration; `#` comments and a text
header are skipped.

```
# SIMS, boron
depth_nm,boron_cm3
0,1.2e17
1,1.3e17
...
```
```bash
pmmd doping --dope file:p:sims.csv:background=1e15 --show         # remove the SIMS floor
pmmd doping --dope file:p:tcad.txt:col=3:depth=um --show          # 3rd column, depth in µm
pmmd doping --dope file:p:sims.csv:shift=-5nm:anneal=1000C/10s    # strip 5 nm, then anneal
```

| Option | Meaning |
|---|---|
| `col=N` | concentration column (default 2) |
| `depth=nm\|um\|cm\|a` | unit of the depth column (default nm) |
| `scale=F` | multiply the concentration |
| `background=C` | subtract C (the SIMS floor, or the body doping already in the data) |
| `shift=D` | move the profile down by D (negative: up; the part above the surface is cut) |
| `window=X1,X2`, `lateral=S` | only under a mask opening, edges spread by S (default sharp) |
| `anneal=LD` | diffuse it numerically (Gaussian kernel of variance 2L_D², reflecting surface) |

Between the points the concentration is interpolated on a log scale; below the last point it
is 0. A relative path in the library is taken from the library's folder.
`profiles/sims_boron_punch_stop.csv` (shipped next to the library; `pmmd decks`) is a synthetic SIMS-like example (library type
`sims_punch_stop`); it is not a measurement.

**Combined types**: the best single fixes of the 60 nm study together:

| Type | Contents |
|---|---|
| `combo_short_channel` | shallow junctions (x_j 10 nm) + punch stop (3e18, 30–60 nm) + halo boxes |
| `combo_process` | the same from process steps: punch-stop and tilted halo implants, 1000 °C / 10 s |
| `combo_rf` | punch stop + halo boxes + 6 nm underlap |

```bash
pmmd compare --types baseline,shallow_junction,punch_stop,halo_box,combo_short_channel,\
combo_process,combo_rf,delta_ground_plane,delta_vt_adjust,sims_punch_stop,implant_punch_stop_b \
  --set L=60nm -j 2 --show
```

| Type (L = 60 nm) | V_t,lin | SS | DIBL | I_on | I_off | I_on at equal I_off* | f_T |
|---|---|---|---|---|---|---|---|
| baseline | 0.027 | 78.3 | 80.2 | 956 | 0.40 | 0 % | 215 |
| shallow_junction | 0.076 | 77.4 | 55.8 | 857 | 0.050 | +0.5 % | 212 |
| punch_stop | 0.057 | 78.9 | 60.6 | 888 | 0.100 | 0 % | 214 |
| halo_box | 0.073 | 77.9 | 71.4 | 888 | 0.086 | +0.9 % | 214 |
| **combo_short_channel** | 0.133 | 78.8 | **38.8** | 749 | 0.0060 | −0.4 % | 208 |
| **combo_process** | 0.180 | 79.1 | **38.7** | 691 | 0.0015 | +0.5 % | 207 |
| **combo_rf** | 0.092 | 79.1 | 56.9 | 783 | 0.034 | −6.1 % | **257** |
| delta_ground_plane | 0.111 | 80.5 | 46.3 | 789 | 0.015 | −0.7 % | 211 |
| delta_vt_adjust | 0.091 | 77.3 | 76.5 | 871 | 0.059 | +1.3 % | 214 |
| sims_punch_stop | 0.114 | 78.6 | 59.6 | 815 | 0.019 | +1.1 % | 213 |
| implant_punch_stop_b | 0.102 | 78.4 | 61.7 | 833 | 0.028 | +1.0 % | 213 |

\* against the baseline's own trade-off curve (its transfer curve shifted along V_GS, `ion_ioff.csv`)
at the same I_off.

- The fixes add up: the combinations halve DIBL (80 → 39 mV/V) and cut I_off 70–270× at
  almost no cost in I_on at equal leakage (within ±1 %).
- A 5e12 delta ground plane at 25 nm gives DIBL 46, close to the combinations, with one profile.
- A V_t-adjust dose as a sheet (`delta_vt_adjust`) acts like the box implant of the same dose.
- `sims_punch_stop` (the file profile) and `implant_punch_stop_b` agree within 2 mV/V in DIBL:
  the file path gives the same device as the analytic implant it was made from.
- `combo_rf` keeps the high f_T of the underlap (257 GHz) with DIBL 57.

![combined, delta and file profiles](docs/simulator/img/compare_combo_delta_file.png)

**A device that does not turn off.** When the current at the lowest V_GS (`--vg-min`,
default −0.3 V) is still above I_crit, `extract`, `design`, `sweep` and `compare` extend the
sweep down in 0.1 V steps, to `--vg-floor` (default −1.5 V) at most. If it is still on there,
the results are written, V_t, SS and DIBL are `nan`, a warning says why (punch-through or
no on-state), and the exit code is 3 (`compare`/`batch` show the status `no off-state`; a
sweep marks the points). A result with DIBL > 300 mV/V or I_on/I_off < 100 gets a
punch-through warning. Example: `light_body` at L = 60 nm turns off only at V_GS ≈ −0.9 V:
V_t,sat −0.90 V, DIBL 655 mV/V, SS 300 mV/dec, I_on/I_off 12.

### Fair comparison: I_on at equal I_off, and where the leakage flows

**I_on at a fixed I_off** (`--iso-ioff`, in µA/µm). Most doping changes move V_t, and a
higher V_t trades I_on for I_off, so raw I_on values compare V_t, not devices. In a process,
V_t is tuned at the end (gate work function or a V_t implant), which slides the transfer curve
along V_GS without changing its shape. pmmd does the same:

    dV = V_GS where I_D,sat = target,   I_on,iso = I_D,sat(V_on + dV)

`dV` is the V_GS reading point; the V_t shift needed is −dV. The saturation sweep is extended
above V_on (up to 1 V) or below `--vg-min` (to `--vg-floor`) when the target needs it.

```bash
pmmd extract --L 60nm --iso-ioff 1e-3                       # I_on at I_off = 1 nA/µm
pmmd compare --types all --set L=60nm --set iso_ioff=1e-3 -j 2
pmmd sweep --param L --values 200nm,100nm,60nm --iso-ioff 1e-3
```

**The I_on–I_off trade-off** (`ion_ioff.csv` per run, `ion_ioff.png` in `compare`/`batch` and
`sweep`): sliding dV traces each device's own trade-off line; the dot is the device as
simulated, the star its I_on at the `--iso-ioff` target. A line higher up is a better device.

**Leakage depth and L_met at it.** With the gate off (V_GS = 0, V_DS = V_on side), the drain
current at mid-channel is split by depth (`leakage_depth.csv`); its current-weighted mean is
`y_leak`. `lmet_depth.csv` (written with every doping) gives the junction distance at every
depth, and `L_met,leak` = L_met(y_leak) is the channel length the leakage actually sees.

| Type (L = 60 nm, target 1 nA/µm) | I_on | I_on,iso | dV | y_leak | L_met → L_met,leak |
|---|---|---|---|---|---|
| baseline | 956 | 668 | −0.209 | 1.1 nm | 49.1 → 49.1 |
| vt_implant | 880 | 680 | −0.146 | 0.9 nm | 49.9 → 49.9 |
| heavy_body | 517 | **679** | +0.123 | 0.4 nm | 52.0 → 52.0 |
| shallow_junction | 857 | 678 | −0.132 | 0.8 nm | 49.1 → 49.1 |
| punch_stop | 888 | 669 | −0.160 | 0.9 nm | 49.1 → 49.1 |
| halo_box | 888 | 679 | −0.152 | 0.9 nm | 49.1 → 49.1 |
| combo_short_channel | 749 | 667 | −0.061 | 0.6 nm | 49.1 → 49.1 |
| combo_process | 691 | 671 | −0.014 | 0.6 nm | 49.6 → 49.6 |
| delta_ground_plane | 789 | 662 | −0.094 | 0.7 nm | 49.1 → 49.1 |
| sd_extensions | 1079 | **619** | −0.328 | 1.8 nm | 40.3 → 39.2 |
| diffused_sd | 1207 | **544** | −0.472 | 2.2 nm | 14.2 → 15.9 |
| light_body | 1331 | nan | — | **10.4 nm** | 45.6 → 45.6 |

- Raw I_on ranks heavy_body last (517) and diffused_sd first (1207). At equal leakage the
  order turns over: heavy_body is among the best (679), diffused_sd the worst (544, −19 %).
  The raw ranking only measured V_t.
- All well-behaved types are within ±2 % at equal leakage; the doping mostly sets V_t and
  short-channel immunity (DIBL), not current. Extensions and diffused S/D lose 7–19 %: their
  worse SS and DIBL cost more than their shorter channel gains.
- The leakage flows within ~1 nm of the surface in normal devices, deeper where the junctions
  spread (2 nm) and at 10 nm in the punched-through light body, which never reaches 1 nA/µm
  even at V_GS = −1.5 V.

![I_on against I_off at L = 60 nm](docs/simulator/img/compare_ion_ioff.png)

**All fair comparisons at once** (`compare --fair`, or `--set iso_ioff=auto`): against a
reference (`--relative-to`, else baseline), the I_on change raw, at equal V_t,lin, at equal
V_t,sat and at the reference's own I_off, in one table (`fair.csv`). No extra runs: each
variant's trade-off curve (`ion_ioff.csv`, extended 0.4 V above V_on by `--span-up`) is read
at V_on + ΔV, with ΔV the V_t difference, or at the reference's I_off.

```bash
pmmd compare --types baseline,combo_short_channel,sd_extensions,heavy_body --set L=60nm --fair -j 2
```
```
fair comparison against baseline (I_on change; reference I_on 955.6 uA/um, I_off 0.402 uA/um):
            variant  V_t,lin (V)  V_t,sat (V)  I_off (uA/um)  I_on raw (%)  equal V_t,lin (%)  equal V_t,sat (%)  equal I_off (%)
---------------------------------------------------------------------------------------------------------------------------------
           baseline      0.02721     -0.04902          0.402          +0.0               +0.0               +0.0             -0.0
combo_short_channel       0.1334      0.09658        0.00597         -21.6               -6.5               -0.8             -0.9
      sd_extensions     -0.02911      -0.1443           3.68         +12.9               +4.4               -1.4             -0.7
         heavy_body        0.324        0.282        2.8e-05         -45.9               -3.9               +1.2             +1.1
```

- The raw I_on differences (−46 to +13 %) are almost all V_t.
- At equal V_t,sat or equal I_off every type is within ±1.5 %: at this length the doping sets
  V_t and DIBL, not the current.
- At equal V_t,lin the high-DIBL types look better than they are (sd_extensions +4.4 %, the
  combo −6.5 %): their V_t at V_DS = 1 V is lower than the matched V_t,lin suggests. Compare at
  V_t,sat or I_off when DIBL differs.

### Grid

The grid is fixed for the default device: 0.25 nm at the surface, 1 nm down to 30 nm, 4 nm
below; laterally `--grid` (2 / 1 / 0.5 nm) in the channel and 2 nm in the source/drain.
Extra doping profiles refine it automatically:

- every **step** (uniform regions, boxes with σ = 0, sharp mask windows) is averaged over
  each node's finite-volume cell, so its dose is exact on any grid, and gets a grid line
  where no node is close;
- every **smooth** profile is checked between neighbouring nodes, and an interval is halved
  (down to 0.25 nm) until log₁₀ of its doping is linear within 0.05 decades;
- neighbouring spacings stay within 4.5:1 (very unequal cells stop the Gummel iteration
  converging).

Only the extra profiles drive this, so the baseline and a doping type are meshed alike
elsewhere. `pmmd doping` prints the result, e.g. `grid: 91 x 77 nodes (+4 lines for the
doping profiles)`; a profile narrower than 0.25 nm gives a warning; `--no-refine` turns it off.

| Profile | dose seen by the solver, fixed grid | refined grid |
|---|---|---|
| 2 nm sharp layer at 60 nm | **−100 %** (falls between nodes) | 0.0 % |
| implant 0.3 nm wide at 50 nm | +73 % | +0.1 % |
| 4 nm box at 40–44 nm | +12 % | −0.4 % |
| uniform layer 30–60 nm | +3.9 % | −0.1 % |
| Gaussian 9e12 at 45 nm (10 nm wide) | −0.3 % | −0.3 % (no lines needed) |

Long channels (L > 400 nm) keep the fine spacing within 60 nm of each junction and grow
smoothly to at most 10 nm in the middle, where the potential varies slowly: about 3× faster
at 1–2 µm, with I_D within 0.04 % of the uniform grid.

### Doping types: library and comparison

Named doping recipes live in **`doping_types.yaml`**, shipped with the package
(`src/pmmd/decks/` in the repository; `pmmd decks --copy decks` gives you an editable
`./decks/doping_types.yaml`, which then wins). Each type has a description,
its profiles (`dope`) and device options (`options`); later doping stages add new types
there.

```yaml
doping_types:
  vt_implant:
    description: +5e17 p in the top 15 nm (threshold-adjust implant)
    dope: uniform:p:5e17:surface:15nm
  sd_extensions:
    description: deeper main junctions (30 nm) with shallow 2e19 extensions 8 nm under the gate
    options: {xj: 30nm}
    dope:
      - box:n:2e19:-inf,xs+8nm,0,10nm:2nm
      - box:n:2e19:xd-8nm,inf,0,10nm:2nm
  light_body:
    description: lightly doped body 1e17 in a deeper device
    options: {Na: 1e17, depth: 210nm}
```

```bash
pmmd compare --list                                    # the types in the library
pmmd extract --doping-type vt_implant                  # use one type
pmmd extract --doping-type light_body --Na 2e17        # command line wins over the type
pmmd idvg --doping-type halo_box --dope uniform:p:5e17:surface:15nm   # type + custom profile
```

```mermaid
flowchart LR
    LIB["doping_types.yaml<br/>named types"] --> T["--doping-type NAME"]
    CLI["command-line options<br/>(--Na, --xj, ...)"] --> M
    T --> M["device = defaults<br/>← type options<br/>← command-line options"]
    T --> P["profiles = type dope<br/>+ --dope (custom)"]
    M --> RUN["any command"]
    P --> RUN
    LIB --> CMP["pmmd compare<br/>--types ... [--sweep P --values ...]"]
    CMP --> OUT["summary.csv, fom_compare.png<br/>sweep_compare.csv/png<br/>doping_compare.png, idvg_compare.png"]
```

**Compare all types in one run** (every figure of merit):
```bash
pmmd compare --types all -j 2 --show
```
```
         variant  L_met  V_t,lin  V_t,sat     SS   DIBL   I_on      I_off  g_m,max   C_gg    f_T
        baseline  89.12   0.1332   0.1105  72.86  23.94  670.9   0.002974     1238  1.586  124.2
      vt_implant  89.85    0.192   0.1704  73.05  22.73  599.4  0.0004432     1213  1.573  122.7
      punch_stop  89.12   0.1503    0.134   74.4  17.12  626.4   0.001556     1214  1.579  122.3
 retrograde_step   88.1  0.05521  0.03765  74.93  18.48  739.6    0.03149     1250  1.597  124.6
      light_body  85.63  -0.1405  -0.2157  76.12  79.17   1031      17.35     1321  1.628  129.1
      heavy_body  92.01   0.4065   0.3955  79.89  11.62  310.3   1.15e-06     1017   1.49  108.6
   sd_extensions  80.27   0.1178  0.08765  73.02  31.73  720.8   0.006194     1274  1.605  126.3
        halo_box  89.12    0.148   0.1266  73.43  22.54  644.3    0.00183     1223  1.583    123
       abrupt_sd  96.06   0.1382   0.1168  72.83  22.48  656.3    0.00243     1227  1.582  123.4
       graded_sd  80.15   0.1216  0.09507  72.99  27.95  703.5   0.004886     1260  1.597  125.6
        underlap  89.12   0.1333   0.1102   72.9  24.35  656.2   0.003015     1191  1.308    145
shallow_junction  89.12    0.149   0.1315  73.33  18.38  628.4   0.001557     1205  1.574  121.8
```
(`summary.csv` has every column: also V_t from max g_m, SS in saturation, I_on/I_off and
g_m/I_D; units V, mV/dec, mV/V, µA/µm, µS/µm, fF/µm, GHz.)

![figures of merit of all doping types](docs/simulator/img/compare_fom.png)

**Compare types over a sweep** (every figure of merit against the parameter):
```bash
pmmd compare --types baseline,vt_implant,punch_stop,halo_box,sd_extensions \
  --sweep L --values 200nm,100nm,60nm -j 2 --show
```
```
      variant  L (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)  I_on/I_off
------------------------------------------------------------------------------------------------------------------
     baseline     200       0.1912       0.1831         72.2        8.479         407.6       0.000287    1.42e+06
     baseline     100       0.1332       0.1105        72.86        23.94         670.9       0.002974   2.256e+05
     baseline      60      0.02721     -0.04902        78.25        80.24         955.6         0.4015        2380
   vt_implant     200       0.2496       0.2418         72.7        8.227         353.3      4.659e-05   7.583e+06
   vt_implant     100        0.192       0.1704        73.05        22.73         599.4      0.0004432   1.353e+06
   vt_implant      60      0.08439      0.01134        77.52         76.9         879.8        0.07205   1.221e+04
   punch_stop     200       0.2021       0.1949        73.55        7.594           381      0.0002227   1.711e+06
   punch_stop     100       0.1503        0.134         74.4        17.12         626.4       0.001556   4.025e+05
   punch_stop      60       0.0567   -0.0008926        78.89        60.62         888.1         0.1026        8656
     halo_box     200       0.1946       0.1861        72.39        9.024         398.6      0.0002641   1.509e+06
     halo_box     100        0.148       0.1266        73.43        22.54         644.3        0.00183   3.521e+05
     halo_box      60      0.07306     0.005233        77.94         71.4         887.6        0.08603   1.032e+04
sd_extensions     200       0.1882       0.1797        72.15        8.981         424.3      0.0003188   1.331e+06
sd_extensions     100       0.1178      0.08765        73.02        31.73         720.8       0.006194   1.164e+05
sd_extensions      60     -0.02911      -0.1443        82.67        121.2          1079          3.676       293.4
```
The halo pockets and the punch-through stopper reduce the V_t roll-off and DIBL at 60 nm
(DIBL 71 and 61 mV/V against 80); the extensions make the short device much worse (121 mV/V).

![doping types over an L sweep](docs/simulator/img/compare_sweep.png)

**Compare every design curve** (I_D–V_GS, I_D–V_DS, g_m, g_m/I_D, g_ds, C_gg, f_T):
```bash
pmmd compare --types baseline,vt_implant,punch_stop,sd_extensions --command design -j 2 --show
```
```
      variant  V_t,lin   DIBL   I_on  g_m,max  g_m/I_D max   g_ds  gain g_m/g_ds   C_gg    C_gd    f_T
     baseline   0.1332  23.94  670.9     1238         31.9  51.03          24.26  1.586  0.2199  124.2
   vt_implant    0.192  22.73  599.4     1213        31.85   47.2          25.69  1.573  0.2161  122.7
   punch_stop   0.1503  17.12  626.4     1214        31.12  37.61          32.28  1.579   0.208  122.3
sd_extensions   0.1178  31.73  720.8     1274        31.88   61.4          20.74  1.605   0.272  126.3
```
For analog design the punch-through stopper is the best of these: it lowers g_ds by 26 %
and raises the intrinsic gain from 24 to 32 V/V; the extensions give the most current but
the lowest gain and the largest C_gd.

![design curves of four doping types](docs/simulator/img/compare_design.png)

The colour is the doping type; in (a) and (b) the line style is V_DS (solid linear,
dashed saturation), in (c) and (f) it is V_GS. `idvd_compare.png`, `idvg_compare.png` and
`fom_compare.png` (with g_m/I_D, C_gg, g_ds and gain) are written as well.

**Compare only the doping** (no solve, a few seconds):
```bash
pmmd compare --command doping --types all --group --show
pmmd compare --command doping --types punch_stop,gauss_punch_stop,implant_counter_doping \
                 --relative-to baseline --cut-depth 45nm --show
pmmd compare --command doping --types all --highlight diffused_sd --show
```

`doping_compare.png` has three panels, (a) a vertical cut at the channel centre, (b) a lateral
cut at the surface and (c) a lateral cut at a depth (`--cut-depth`, default x_j):

- the net doping is **signed**: n-type above the axis, p-type below, so a junction is where a
  line crosses 0 (a dot in (b) and (c)) and counter-doping shows as a change of side; the axis
  starts one decade below the lightest channel doping (`--abs` gives the old |net| log view);
- every type has its own colour and line style (10 colours × 4 styles), and the legend gives
  its metallurgical length L_met;
- the depth axis stops at the usual device depth (`--ymax` to change it);
- `--relative-to NAME` draws net − net(NAME): only what each type adds (NAME is run too);
- `--highlight NAME` draws one type bold and the others grey;
- `doping_maps.png` (8 types or fewer) has one 2D map per type with the junction line;
- `--group` adds one figure (and map set) per library group, `doping_compare_<group>.png`:
  `body`, `vt`, `punch`, `sd`, `halo`, each with the `reference` type (baseline) in black;
- `summary.csv` has the doses at the channel centre, beyond the body doping:
  `extra p dose` and `n dose` (cm⁻²), e.g. 9e12 for `punch_stop` (3e18 over 30 nm).

![doping of all types, signed](docs/simulator/img/compare_doping.png)

![group sd: source/drain types](docs/simulator/img/compare_doping_sd.png)

![group sd: 2D maps](docs/simulator/img/compare_doping_maps_sd.png)

![what each punch-through type adds to the baseline](docs/simulator/img/compare_doping_relative.png)

Options of `compare`:

| Option | Meaning |
|---|---|
| `--types all` or `a,b,c` | which types (default all) |
| `--command` | `extract` (default), `design` (every design curve), `doping`, `idvg`, `idvd`, `profile`, `maps`, `mueff`, `ac` |
| `--sweep P --values V` | a sweep of P for each type instead (any sweepable parameter) |
| `--set KEY=VALUE` | option for every run, repeatable: `--set L=60nm --set mobility=full`; `--set dope=SPEC` adds a custom profile on top of every type |
| `-j N`, `--check`, `--list` | parallel runs, check only, list the library |
| `--out`, `--show`, `--no-plot`, `--log-dir` | output, as for the other commands |
| `--fair` | also the fair comparison table (equal V_t,lin, V_t,sat, I_off) against the reference, `fair.csv` |
| `--wide` | print every column of the summary; by default the key columns (V_t, SS, DIBL, I_on, I_off, I_on,iso, φ_m, g_m, gain, f_T) and then what fits the terminal; `summary.csv` always has all |
| `--cut-depth D`, `--ymax D` | depth of the lateral cut (c); depth axis limit |
| `--relative-to NAME`, `--highlight NAME`, `--abs`, `--group` | doping-plot views (above); all but `--group` work in `batch` too |

Types can also be used in `batch` decks (`doping_type: halo_box` in a variant, with your
own options and `dope` on top) and in the ADE state (`pmmd ade set doping_type=vt_implant`;
there the design variables are explicit options and so win over the type's options).

---

## 5. Commands with sample output

| Command | What it does | Main outputs | Time* |
|---|---|---|---|
| `doping` | doping profile only, no solve | doping.csv/png | 2 s |
| `idvg` | transfer curves I_D-V_GS | idvg.csv/png, small_signal_*.csv | 15 s |
| `idvd` | output curves I_D-V_DS | idvd.csv/png, gds.csv | 25 s |
| `extract` | V_t, SS, DIBL, I_on, I_off, g_m, C_gg, f_T | figures_of_merit.csv, extract.png | 55 s |
| `design` | every design curve + figures of merit incl. g_ds, gain (see [5.3b](#53b-design-every-design-curve-in-one-run)) | design.png, idvg/idvd/gds/small_signal.csv | 3–4 min |
| `quantum` | every characteristic and spec with and without quantum confinement (see [5.14](#514-quantum-everything-with-and-without)) | quantum_compare.csv, characteristics.png, channel.png, one folder per variant | 4–5 min; 8 min with `--poly-doping` |
| `sweep` | figures of merit versus one parameter | sweep.csv/png | 1 min/value |
| `maps` | 2D maps (potential, n, p, field, current with flow lines, φ_n, E_c, doping); cutlines; GIF | maps.png, fields.npz, cut_*.csv, cuts.png | 15 s |
| `bands` | band diagrams through the gate stack and along the channel, several biases; GIF | bands.png, bands_*.csv | 5 s |
| `plot` | redraw or overlay saved runs from their CSV files (no simulation) | plot_*.png | 2 s |
| `variation` (`mc`) | process variation: Monte Carlo over L, t_ox/EOT, N_A, φ_m, ...; σ of V_t, SS, I_on, I_off; which parameter matters | variation.png, samples.csv, sensitivity.csv | 1 extract per sample |
| `mismatch` | local variation of V_t: random dopants, metal grains, edge roughness; A_VT (see [5.20](#520-mismatch-local-variation)) | mismatch.png, mismatch_summary.csv, mismatch_width.csv, gate_weight.csv | 40 s |
| `profile` | band edge, charge, velocity, field along the channel | profile.csv/png | 20 s |
| `cv` | C-V of the gate: QS and HF curves, CET, V_FB, Q_f, doping profile, D_it, V_t; calibration to measured C-V (`--measured --fit`) | cv.png, cv.csv, cv_extract.csv, cv_doping_profile.csv | 1-3 s |
| `inverter` | CMOS inverter: VTC, V_M, gain, noise margins, I_sc, W_p/W_n for V_M = V_DD/2 (`--tables` reuses the I-V tables) | inverter.png, inverter.csv, inverter_summary.csv, nmos/pmos_table.csv | 8 min (seconds with `--tables`) |
| `mueff` | effective mobility versus effective field | mueff.csv/png | 30 s |
| `ac` | capacitance matrix, Y-parameters, \|h21\|, f_T | ac.csv/png | 40 s |
| `rsd` | source/drain resistance (L-array) | rsd.csv/png | 40 s |
| `vsfit` | MIT virtual-source compact-model fit | vsfit.csv/png | 2 min |
| `ade` | ADE-style session (see [section 6](#6-ade-style-session)) | op/dc/ac csv, waveforms.png | 1 min |
| `compare` | compare doping types from the library, single runs or sweeps (see [Doping types](#doping-types-library-and-comparison)) | `summary.csv`, `fom_compare.png`, `sweep_compare.*` | types × command |
| `batch` | one command over the variants of a YAML deck (see [5.11](#511-batch-compare-doping-variants-from-a-yaml-deck)) | `summary.csv`, `*_compare.png` | variants × command |
| `decks` | list the example decks shipped with the package, or `--copy DIR` them to edit | files in DIR | none |

\* default options, `--grid fast`, 2 cores.

### 5.1 `idvg`: transfer characteristics

```bash
pmmd idvg --L 100nm --vgs 0:1:0.25 --vds 0.05,1.0 --out results/idvg
```
```
I_D-V_GS  |  L = 100 nm, t_ox = 2 nm, N_a = 1e+18 cm^-3, x_j = 20 nm, mu0 = 300 cm^2/Vs, v_sat = 1e+07 cm/s, mobility = constant, grid = fast
  V_DS = 0.05 V: 5 points in 2.0 s
  V_DS = 1 V: 5 points in 10.0 s

V_GS (V)  I_D @ 0.05 V (uA/um)  I_D @ 1 V (uA/um)
-------------------------------------------------
   0.000              0.001504           0.002974
   0.250                  2.87              5.682
   0.500                 49.25              130.4
   0.750                 108.3              374.8
   1.000                 166.8              670.9

results: results/idvg
log:     logs/pmmd/idvg_20261213_152057_1e46bf19.log
```
![idvg](docs/simulator/img/idvg.png)

### 5.2 `idvd`: output characteristics

```bash
pmmd idvd --L 100nm --vgs 0.6,1.0 --vds 0:1:0.25 --out results/idvd
```
```
V_DS (V)  I_D @ 0.6 V (uA/um)  I_D @ 1 V (uA/um)
------------------------------------------------
   0.000            -3.02e-09         -2.235e-09
   0.250                189.9              567.6
   0.500                202.8              639.8
   0.750                211.6              657.2
   1.000                219.2              670.9
```
![idvd](docs/simulator/img/idvd.png)

### 5.3 `extract`: figures of merit

```bash
pmmd extract --out results/extract
```
```
                  quantity     value    unit
--------------------------------------------
            V_t,lin (constant current)     0.133       V
            V_t,sat (constant current)     0.111       V
                 V_t (max g_m, linear)     0.268       V
                           SS (linear)      72.9  mV/dec
                       SS (saturation)      72.3  mV/dec
                                  DIBL      23.9    mV/V
                                  I_on     670.9   uA/um
                                 I_off   0.00297   uA/um
                          I_on / I_off  2.26e+05        
                  g_m,max (saturation)      1238   uS/um
              g_m/I_D max (saturation)      31.9     1/V
             C_gg at V_on (saturation)     1.586   fF/um
                           f_T at V_on     124.2     GHz
```
![extract](docs/simulator/img/extract.png)

### 5.3b `design`: every design curve in one run

```bash
pmmd design --out results/design --show                 # default device
pmmd design --doping-type punch_stop --vgs-out 0.5,0.75,1.0
```
Runs the transfer curves (linear and saturation V_DS, with small-signal) and an output
family, and writes the figures of merit including **g_ds, r_o, intrinsic gain g_m/g_ds and
C_gd**:
```
                     g_ds (saturation)     51.03    uS/um
                                   r_o    0.0196  V*um/uA
               intrinsic gain g_m/g_ds      24.3      V/V
                     C_gd (saturation)    0.2199    fF/um
```
`design.png` has the eight curves used in analog and digital design:

| Panel | Curve | Used for |
|---|---|---|
| (a) | I_D–V_GS, log, at V_DS,lin and V_DS,sat | V_t, SS, I_off, DIBL |
| (b) | I_D–V_GS, linear | V_t extrapolation, I_on |
| (c) | I_D–V_DS family (`--vgs-out`) | output characteristics, saturation, CLM |
| (d) | g_m–V_GS (saturation) | transconductance |
| (e) | g_m/I_D–I_D | g_m/I_D sizing (weak / moderate / strong inversion) |
| (f) | g_ds–V_DS | output conductance, gain |
| (g) | C_gg–V_GS | gate capacitance (C-V) |
| (h) | f_T–g_m/I_D | speed against efficiency |

![design curves](docs/simulator/img/design.png)

To compare the design curves of several doping types, see
[Doping types](#doping-types-library-and-comparison) (`compare --command design`).

### 5.4 `sweep`: one parameter at a time

```bash
pmmd sweep --param L --values 200nm,100nm,60nm --out results/sweep
```
Sweepable: `L, tox, xj, Na, depth, lsd, ov, sd_sigma, dope, mu0, vsat, ecrit, T, phi_m, qf, dit, vbs` (`dope`: a `--dope` spec with `{v}`).
```
L (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)  I_on/I_off  y_leak (nm)  L_met,leak (nm)
---------------------------------------------------------------------------------------------------------------------------------
   200        0.191        0.183         72.2          8.5         407.6       0.000287    1.42e+06       0.5492            189.1
   100        0.133        0.111         72.9         23.9         670.9        0.00297    2.26e+05       0.6213            89.12
    60        0.027       -0.049         78.3         80.2         955.6          0.402    2.38e+03        1.143            49.12
```
Short-channel effects in one table: V_t roll-off, DIBL and I_off rise as L shrinks.

![sweep](docs/simulator/img/sweep.png)

### 5.5 `maps`: 2D fields at one bias

```bash
pmmd maps --L 50nm --vgs 0 --vds 1.0 --out results/maps
```
```
                  quantity   value
----------------------------------
               I_D (uA/um)   4.001
barrier height psi_min (V)  0.4529
     barrier position (nm)    58.0
  Gummel iterations (last)      53
```
![maps](docs/simulator/img/maps.png)

**More fields.** `--fields` picks the maps, from `psi` (potential), `n`, `p` (holes, in
equilibrium with the body), `E` (|electric field|), `J` (electron current density with flow
lines of the conventional current; no lines where |J| is below 10⁻⁴ of its peak), `phin`
(electron quasi-Fermi potential), `Ec` (conduction-band edge) and `doping` (net doping, signed
log). Every map shows the dielectric layers, the Si surface and the metallurgical junctions
(dashed). `fields.npz` holds all of them as arrays (ψ, n, p, E_x, E_y, J_x, J_y, φ_n, net doping).

**Cutlines.** `--cut x=30nm` is a vertical line at 30 nm from the source junction (values along
the depth, through the dielectric), `--cut y=1nm` a horizontal line 1 nm below the Si surface
(negative = in the dielectric); repeat for more. Each writes `cut_<axis>_<pos>.csv` with every
field in plain units, and `cuts.png` plots the chosen fields along each line (cyan dotted on
the maps).

```bash
pmmd maps --L 60nm --gate TiN --vgs 1 --vds 0.5 --fields psi,n,E,J,phin,Ec --cut x=30nm --cut y=1nm
```
```
  cutline x = 30 nm from the source junction: cut_x_30nm.csv (73 points, 8 fields)
  cutline y = 1 nm depth: cut_y_1nm.csv (71 points, 8 fields)
```
![maps of every field](docs/simulator/img/maps_fields.png)
![cutlines](docs/simulator/img/maps_cuts.png)

Things to see: the current flows from drain to source along the surface (flow lines) and
spreads into the source/drain; φ_n stays at the source value along most of the channel and
drops to V_DS at the drain end, where the field peaks; along `y = 1 nm` the hole density
falls from the body value to nothing in the inverted channel.

**Animation.** `--animate` with a list or range of `--vgs` writes `maps.gif`, one frame per
gate voltage with the same colour scale in every frame (`--fps`, default 4):

```bash
pmmd maps --L 60nm --vgs 0:1:0.1 --vds 0.5 --fields n,J --animate
```

### 5.5b `bands`: band diagrams

```bash
pmmd bands --L 60nm --gate-stack SiO2:0.5nm,HfO2:2nm --gate TiN --vgs 0,0.5,1 --vds 0.05
```
```
V_GS (V)  V_DS (V)  I_D (uA/um)  E_c - E_Fn at surface (eV)  barrier top E_c (eV)  E_ox per layer, gate side first (MV/cm)
--------------------------------------------------------------------------------------------------------------------------
       0      0.05     1.38e-09                       0.658                 0.645                           0.0935 / 0.533
     0.5      0.05      0.05438                       0.204                 0.190                             0.186 / 1.05
       1      0.05        238.2                      -0.047                -0.056                             0.682 / 3.85
  vertical cut at x = 30 nm from the source junction; lateral at depth 0 nm; energies from the source Fermi level
  E_ox: k_i E_i is the same in every layer (displacement continuity): the high-k layer has the low field
```
![bands](docs/simulator/img/bands.png)

Three panels: (a) the gate stack zoomed (gate Fermi level, each dielectric with its own bands,
the Si surface), (b) the vertical cut into the body, (c) the bands along the channel at
`--cut-depth` (default the surface). Energies are from the source Fermi level:
E_c = E_g/2 − qψ, E_v = E_c − E_g, E_Fn = −qφ_n (dashed), E_Fp = −qV_B (dotted; holes in
equilibrium with the body), gate E_F = −qV_G (thick). In a dielectric the bands follow the same
potential, offset by its conduction-band offset to Si (typical values, J. Robertson, J. Vac.
Sci. Technol. B 18, 1785 (2000)):

| | SiO2 | Si3N4 | Al2O3 | HfSiO | Y2O3 | HfO2 | ZrO2 | La2O3 | TiO2 |
|---|---|---|---|---|---|---|---|---|---|
| E_g (eV) | 9.0 | 5.3 | 8.8 | 6.5 | 6.0 | 5.8 | 5.8 | 6.0 | 3.05 |
| CB offset (eV) | 3.2 | 2.4 | 2.8 | 1.8 | 2.3 | 1.5 | 1.4 | 2.3 | 0.0 |

A dielectric given only as `k22` has no band data: it is shaded but its bands are not drawn.

What the run shows: E_c − E_Fn at the surface goes negative (strong inversion) above V_t; the
barrier top along the channel drops with V_G; the field in the SiO₂ interlayer is
22/3.9 = 5.6 times that in HfO₂ (displacement continuity), so the thin interlayer carries much
of the voltage and is where reliability limits bite. `bands_vertical.csv` and
`bands_lateral.csv` hold every curve.

Options: `--vgs`, `--vds` (lists; at most 8 bias points overlaid), `--x` (vertical cut, from
the source junction; default the channel centre), `--cut-depth`, `--ymax` (depth shown,
default 40 nm), `--animate` / `--fps` (a GIF over all the bias points, e.g. `--vgs 0:1:0.05`).

### 5.6 `profile`: along the channel

```bash
pmmd profile --L 100nm --vgs 1.0 --vds 0.05,1.0 --out results/profile
```
```
V_DS (V)  I_D (uA/um)  barrier E_c (eV)  at x (nm)  v_inj (cm/s)  v_max (cm/s)  peak |E_x| (V/cm)  at x (nm)
------------------------------------------------------------------------------------------------------------
    0.05        166.8           -0.0621       46.0      1.07e+06      1.64e+06           2.44e+04      138.0
       1        670.9           -0.0683       44.0      3.19e+06      1.04e+07           5.09e+05      136.0
  source/drain junctions at x = 40 and 140 nm
```
![profile](docs/simulator/img/profile.png)

### 5.7 `mueff`: effective mobility

Derivation: [chapter 30](notebooks/5_real_device_effects/30_mobility_pmos.md).

```bash
pmmd mueff --L 1um --vgs 0.6:1.2:0.2 --mobility full --out results/mueff
```
Sample (`--mobility full`: μ_eff falls as the effective field E_eff rises):
```
V_GS (V)  I_D (uA/um)  N_inv (cm^-2)  E_eff (MV/cm)  mu_eff (cm^2/Vs)
---------------------------------------------------------------------
     0.6        1.659       2.44e+12          0.754             211.7
     0.8        2.761       4.38e+12          0.906             196.8
       1        3.772       6.39e+12          1.063             184.3
     1.2        4.696       8.44e+12          1.223             173.8
```
Use a long channel and a small V_DS. With the default constant mobility μ_eff stays at μ0 = 300.

![mueff](docs/simulator/img/mueff.png)

### 5.8 `ac`: small-signal and f_T

```bash
pmmd ac --L 100nm --vgs 0.4:1.0:0.3 --vds 1.0 --out results/ac
```
```
V_GS (V)  g_m (uS/um)  g_ds (uS/um)   C_gg   C_gs    C_gd  C_dg (fF/um)  f_T (GHz)
----------------------------------------------------------------------------------
     0.4        587.5         13.69   1.18  0.9342  0.1935        0.4035      84.32
     0.7         1064         34.67  1.477    1.25  0.2061        0.6095      125.9
       1         1249         49.31  1.593   1.364  0.2182        0.6919      138.5
  Y11 = jwC_gg, Y12 = -jwC_gd, Y21 = g_m - jwC_dg, Y22 = g_ds + jwC_dd;  f_T where |h21| = 1  (quasi-static: indicative only above f_T)
```
![ac](docs/simulator/img/ac.png)

### 5.9 `rsd`: series resistance by the L-array method

```bash
pmmd rsd --out results/rsd                  # lengths 60,80,100,150,200nm
```
```
  L = 60 nm: V_t = 0.192 V, R_tot = 345.5, 226.5, 169.8, 136.7 ohm um  (5 s)
  ...
V_ov (V)  r_ch (ohm um/nm)  R(L=0) (ohm um)
-------------------------------------------
    0.40             5.474            16.22
    0.60             3.571            11.33
    0.80             2.637            10.89
    1.00             2.085            11.06
  R_SD = 6.851 ohm um  (R_S = R_D = 3.426 ohm um),  dL = -1.60 nm;  lines cross within 0.82 ohm um, linearity r^2 >= 0.99999
  for the virtual-source fit: pmmd vsfit --rs 3.426 ...
```
![rsd](docs/simulator/img/rsd.png)

### 5.10 `vsfit`: virtual-source compact model

```bash
pmmd vsfit --out results/vsfit              # or --rs 3.426 from rsd
```
```
parameter  value      unit      meaning                     compare with
---------  ---------  --------  --------------------------  -----------------------
vt0        0.3796     V         threshold at V_DS = 0
n0         1.153                subthreshold factor         SS / (ln10 V_T) = 1.224
delta      0.01774    V/V       DIBL                        DIBL = 0.0239
vx0        6.271e+06  cm/s      virtual-source velocity     v_sat = 1e+07
mu         480.6      cm^2/V s  apparent mobility           mu0 = 300 (constant)
rs         45.66      ohm um    series resistance per side  fitted
beta       2.451                saturation transition
cinv       1.622e-06  F/cm^2    inversion capacitance       dQ_inv/dV_GS (solver)
  fit error (rms): all 6.7 %, subthreshold 6.4 %, linear 6.2 %, saturation 7.0 %; worst above threshold 17 %  (114 points)
```
![vsfit](docs/simulator/img/vsfit.png)

### 5.11 `batch`: compare doping variants from a YAML deck

Write the variants once in a YAML deck and run them all with one command:

```yaml
# decks/doping_variants.yaml
command: extract                 # doping | idvg | idvd | extract | profile | maps | mueff | ac | cv
common:                          # options shared by every variant
  L: 100nm
  grid: fast
variants:                        # name -> its own options (option names without the dashes)
  baseline: {}
  vt_implant:
    dope: uniform:p:5e17:surface:15nm
  punch_stop:
    dope: uniform:p:3e18:layer:30nm-60nm
  graded_sd:
    sd_sigma: 6nm
  underlap:
    ov: -6nm
  sd_extensions:
    xj: 30nm
    dope:                        # a list for several profiles
      - box:n:2e19:-inf,48nm,0,10nm:2nm
      - box:n:2e19:132nm,inf,0,10nm:2nm
  light_body:
    Na: 1e17
    depth: 210nm
  halo_plus_implant:             # a library type with a custom profile on top
    doping_type: halo_box
    dope: uniform:p:5e17:surface:15nm
```

```bash
pmmd batch decks/doping_variants.yaml --check            # validate, run nothing
pmmd batch decks/doping_variants.yaml -j 2 --show        # run (2 in parallel) and compare
```
```
batch decks/doping_variants.yaml: pmmd extract over 8 variant(s)
  baseline         --L=100nm --grid=fast
  vt_implant       --L=100nm --grid=fast --dope=uniform:p:5e17:surface:15nm
  ...
          variant  status  time (s)  L_gate (nm)  L_met (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)
---------------------------------------------------------------------------------------------------------------------------------------------
         baseline      ok        47          106       89.12       0.1332       0.1105        72.86        23.94         670.9       0.002974
       vt_implant      ok        43          106       89.85        0.192       0.1704        73.05        22.73         599.4      0.0004432
       punch_stop      ok        43          106       89.12       0.1503        0.134         74.4        17.12         626.4       0.001556
        graded_sd      ok        44          106       80.15       0.1216      0.09507        72.99        27.95         703.5       0.004886
         underlap      ok        44           88       89.12       0.1333       0.1102         72.9        24.35         656.2       0.003015
    sd_extensions      ok        37          106       80.27       0.1178      0.08765        73.02        31.73         720.8       0.006194
       light_body      ok        78          106       85.63      -0.1405      -0.2157        76.12        79.17          1031          17.35
halo_plus_implant      ok        45          106       89.85        0.206       0.1855        73.67        21.59         574.4      0.0002868
```
The buried punch-through stopper cuts DIBL from 23.9 to 17.1 mV/V; the V_t implant raises
V_t by 59 mV and cuts I_off 7×; the extensions and the graded junctions shorten the channel.

![batch doping comparison](docs/simulator/img/batch_doping_compare.png)

![batch I-V comparison](docs/simulator/img/batch_idvg_compare.png)

Output folder: one results folder per variant, `summary.csv`, `doping_compare.png`,
`idvg_compare.png` (or `idvd_compare.png`) and `batch.log`. Rules:
- option names without the dashes: `sd_sigma` → `--sd-sigma`, `phi_m` → `--phi-m`;
- a variant's options override `common`; `dope` lists are added together;
- values are passed as written (`vgs: 0:1.2:0.05` needs no quotes);
- `out`, `show`, `no_plot` and `log_dir` are set by `batch` itself;
- every variant is checked before anything runs; a variant that fails while running is
  marked `FAIL` in the summary (see `<variant>/stderr.txt`) and `batch` exits with 1.

---

### 5.12 `variation`: process variation (Monte Carlo)

Real devices are not all the same: gate length, oxide thickness, doping and the gate work
function (metal grains) vary from device to device. `variation` draws random devices around
the nominal one and reports how much V_t, SS, DIBL, I_on and I_off spread, and which parameter
causes most of it.

```bash
pmmd variation --L 60nm --gate TiN --vary L=3%,tox=2%,Na=5%,phi_m=20mV -n 100 -j 4
pmmd mc --gate-stack SiO2:0.5nm,HfO2:2nm --vary eot=2%,phi_m=30mV -n 50 -j 4      # same command
```

`--vary` gives each parameter's 1-sigma spread, relative (`3%`) or absolute in its unit
(`L=2nm`, `tox=0.05nm`, `Na=5e16`, `phi_m=20mV`). It can vary L, tox, eot, xj, Na, phi_m, mu0, qf,
dit, T. Every sample draws each parameter independently from a Gaussian cut at ±3σ (a positive
parameter must stay positive there); `--seed` makes the samples repeatable (default 1). A sample
is one `pmmd extract` run of that device (all device and extract options apply), run `-j` at a
time; varying `phi_m` with `--gate X` uses the gate's work function as the nominal value.

Besides the `-n` samples it runs the nominal device and, for each varied parameter, the device
at +1σ and −1σ with the others nominal (skip with `--no-sensitivity`). Half the difference is
that parameter's change per 1σ; squared and added (RSS) they estimate the spread linearly, and
each square's share says which parameter matters most. When the device is close to linear in
the parameters the RSS matches the Monte Carlo σ; a large difference means strong
nonlinearity (short channels near punch-through) and the Monte Carlo value is the one to use.

Output, in `sim-results/variation_<time>/`:

| File | Contents |
|---|---|
| `variation_summary.csv` | per figure of merit: nominal, mean, σ, σ/mean, min, max, n; currents also as log10 (σ in decades) |
| `sensitivity.csv` | per figure of merit and parameter: change per +1σ, share of the variance, RSS, Monte Carlo σ |
| `samples.csv` | every sample: the drawn parameters, its figures of merit, status |
| `variation.png` | histograms with nominal, mean and ±σ band |
| `ion_ioff_cloud.png` | I_on against I_off of every sample, coloured by the first varied parameter |
| `sensitivity.png` | share of the variance of V_t,sat, log I_on and log I_off per parameter |
| `runs/` | each extract run (nominal, plus_*/minus_*, mc_*) |

Example (a small run, L = 1 µm, n⁺-poly gate):

```
$ pmmd variation --L 1um --vary L=3%,Na=5%,phi_m=20mV -n 8 -j 2 --vg-step 0.1
statistics over 8 samples:
   quantity    unit    nominal       mean     sigma  sigma/|mean| (%)        min        max  n
    V_t,lin       V     0.2628     0.2701    0.0128              4.73     0.2515     0.2914  8
         SS  mV/dec      72.53      72.54     0.297              0.41      72.08      72.88  8
log10 I_off     dec     -4.481     -4.587     0.185                       -4.896     -4.319  8
  a sigma from 8 samples is itself uncertain by about +-27% (1 sigma); more samples (-n) narrow it

sensitivity, one parameter at a time (change per +1 sigma; linear RSS vs Monte Carlo sigma):
    V_t,sat       V                 L 3%             +0.00113                      0
    V_t,sat       V                Na 5%             +0.00869                     17
    V_t,sat       V          phi_m 20 mV              +0.0192                     83
    V_t,sat       V     all (linear RSS)              +0.0211                    100             0.0132
  V_t,sat spread is dominated by phi_m 20 mV (83% of the variance)
```

V_t follows φ_m almost 1:1 (+19 mV per +20 mV) and N_A by +8.7 mV per 5 %; a 3 % change of a
1 µm gate does nothing to V_t. I_off spreads by 0.19 decade ≈ σ(V_t)/SS. With 8 samples the Monte
Carlo σ (13 mV) is uncertain by ±27 % and comes out below the linear estimate (21 mV); use 50–100
samples for a firm number.

Reading it: σ(V_t) of tens of mV is typical of short devices; I_off spreads over decades
because it depends exponentially on V_t (σ(log₁₀ I_off) ≈ σ(V_t)/SS). If φ_m dominates, the
metal gate grain size is the lever; if L dominates (short channels), lithography control and a
flatter V_t roll-off; if N_A dominates, the channel doping (random dopants), which is why
undoped channels (FinFET, FD-SOI) are used.

Time: each sample is a full extract (about 1–2 min); 50 samples with `-j 4` take roughly
15–30 min. `--vg-step 0.1` halves the bias points at the cost of a few mV of V_t interpolation
noise. Failed samples are left out of the statistics and listed. The nominal device runs
first (if it fails, nothing else runs) and sets the timeout: a run taking more than 5× as long
(at least 60 s; `--timeout SECONDS`, 0 = never) is stopped and left out, as a safety net for
a run that hangs. If a ±1σ run fails, that parameter has no sensitivity
(the statistics are not affected).

**Local variation: `--local`.** `--vary` is the global (chip-to-chip) spread you give. `--local` adds the
spread between neighbouring transistors, calculated from the device as in [5.20](#520-mismatch-local-variation):
random dopants and metal grains as a spread of φ_m, edge roughness as a spread of L.

```bash
pmmd variation --gate TiN --L 60nm --vary L=2%,tox=2% --local -n 50 -j 4        # all sources that apply
pmmd variation --local rdf,ler --W 200nm -n 50 -j 4                              # only these, wider device
```
The table then ends with both parts, e.g. `global (chip to chip) 9.6 mV, local (neighbours) 34.5 mV`, and the
spread of the difference of a matched pair (√2 × local). `--W` defaults to L.

### 5.13 `cv`: C-V of the MOS gate

`pmmd cv` gives the capacitance–voltage curve of the gate (V_G against the body), the curve fabs
measure on every gate stack, and extracts the standard parameters from it. It takes the device
options: gate stack (`--tox`, `--gate-stack`, `--gate`, `--phi-m`), doping (`--Na`, `--dope`,
`--doping-type`, SIMS files), `--qf`, `--dit`, `--T` and `--type p` (n body, real V_G).

```bash
pmmd cv                                   # default device: 2 nm SiO2, p 1e18, n+ poly
pmmd cv --gate-stack SiO2:0.5nm,HfO2:2nm --gate TiN --dope implant:B:15keV:9e12 --qf 3e11 --dit 2e11
```
```
                             quantity         unit  model (input)  from simulated C-V
-------------------------------------------------------------------------------------
                    C_ox (gate stack)       fF/um2          17.27                   -
                                C_max       fF/um2              -               16.78
                            EOT / CET           nm              2               2.058
                           C_min (HF)       fF/um2              -               2.417
doping N in depletion (Mott-Schottky)        cm^-3          1e+18           9.998e+17
         V_FB (flat-band capacitance)            V         -1.036              -1.036
                        Q_f from V_FB        cm^-2              0               < 1e9
                V_t (psi_s = 2 phi_F)            V          0.242              0.2419
       D_it (high-low, mid-depletion)  cm^-2 eV^-1              0               < 1e9
```
The "model" column is what the device is; the next column is what the standard methods read
from its simulated C–V. They agree, which validates both the solver and the extraction; on a
measured curve the same methods give the "from measured C-V" column.

**How it is solved.** The vertical cut at the channel centre (stack, silicon, body contact) is
solved in 1D in equilibrium (Poisson with Boltzmann electrons and holes, Q_f and D_it at the
interface, ~200–300 nodes down to 4 depletion widths), so a whole curve takes about a second.
The capacitance C = dQ_G/dV_G comes from the linearized equations at each bias (exact, no finite
differences):

| curve | what follows the small signal | measured as |
|---|---|---|
| **QS** (quasi-static, low frequency) | majority and minority carriers, interface traps | quasi-static C–V (QSCV) |
| **HF** (high frequency) | majority carriers and the depletion edge; minority carriers and traps frozen | 100 kHz – 1 MHz C–V |

**Extraction** (the industry-standard methods, `cv_extract.csv`):

| quantity | method |
|---|---|
| CET | ε_SiO₂ / C in accumulation, read at V_FB − 2 V (+2 V for an n body) so it does not depend on the `--vg` range; a measured curve uses its C_max; EOT is the stack value |
| N, N(W) | Mott–Schottky: N = 2 / (q ε_Si \|d(1/C_HF²)/dV\|), W = ε_Si (1/C − 1/C_ox); `cv_doping_profile.csv`, not within 2 Debye lengths of the surface |
| V_FB | flat-band capacitance C_FB = (1/C_ox + L_D/ε_Si)⁻¹ |
| Q_f | C_ox (φ_ms − V_FB) / q, with φ_m of the gate |
| V_t | V_FB + 2φ_F + √(4qε_Si N φ_F)/C_ox (signs flip for an n body); the model column is ψ_s = 2φ_F |
| D_it | high–low: q D_it = (1/C_QS − 1/C_ox)⁻¹ − (1/C_HF − 1/C_ox)⁻¹, against ψ_s from the Berglund integral; `cv_dit.csv` |

Notes the table prints when they apply: with D_it, the V_FB method gives Q_f plus the trap charge
at flat band, and Mott–Schottky N is raised by the stretch-out; with non-uniform doping (implants)
Mott–Schottky gives the average over the depleted depth, and the model column is that average;
at thin EOT, 1 mV of V_FB is ~2.5×10¹⁰ cm⁻² of Q_f.

**Your measured C–V and calibration.** Give the measured curve (two columns, V_G and C; CSV or
spaces; header optional), its unit, and the parameters to fit:

```bash
pmmd cv --tox 2nm --Na 1e18 --measured wafer_hf.csv --c-unit pF --area 1e4 --fit eot,phi_m,na
```
```
  calibration (eot, phi_m, na): RMS error 0.29 % of C_max in 1.8 s
fitted parameter             start                    fitted
------------------------------------------------------------
             eot              2 nm                    2.3 nm
           phi_m           4.05 eV                  4.149 eV
              na  1e+18 cm^-3 (x1)  6.016e+17 cm^-3 (x0.602)
```
- `--c-unit`: fF/um2 (default), uF/cm2, F/cm2, or F / pF with `--area` (µm²).
- `--measured-freq hf|qs`: what the curve is (default hf).
- `--measured-qs FILE`: also a quasi-static curve, for D_it of the measured device by high–low.
- `--fit`: any of eot, phi_m, qf, na (a scale of the doping profile), dit; phi_m and qf both only
  shift V_FB, so fit one of them. Least squares on the curve, a few seconds.
- The fitted values are what to give the other commands (`--eot`, `--phi-m`, `--Na`, `--dit`)
  to simulate your real device: this is the first step of calibrating TCAD to silicon.

Files: `cv.csv` (V_G, C_QS, C_HF in fF/µm² and over C_ox, ψ_s, Q_G), `cv_extract.csv`,
`cv_doping_profile.csv`, `cv_dit.csv`, `cv_fit.csv` and `cv_fit_curve.csv` with `--fit`, and
`cv.png`: (a) C–V with V_FB and V_t, measured and fitted; (b) Mott–Schottky; (c) doping profile
from C–V against the device; (d) D_it or the surface potential.

**Many variants in one run.** `--variant "LABEL: OPTIONS"` (repeatable) runs one C–V per variant
with the options that change; every other option on the command line applies to all of them.
`--sweep NAME=V1,V2,...` is the short form for one option. All curves go on one figure and one
table; each variant's curve (with ψ_s) is in `variant_NN/cv.csv`. About a third of a second per
variant.

- **The first variant is the reference:** drawn thick and on top, and the d columns and panel (d)
  are changes against it. Put the baseline first.
- **`cv_compare.png`:** (a) QS and (b) HF C–V, (c) C/C_ox with each variant's V_FB (circle) and V_t
  (square), (d) the change of C/C_ox against the reference, where small effects (Q_f, D_it) show
  as clear peaks and dips (normalized, so a thinner or high-k oxide does not swamp them). Every
  variant has its own colour and line style; the title lists the common settings.
- **V_G range:** without `--vg`, V_FB − 1 V to V_t + 1 V of all variants (the plot centres on what
  changes); `--vg` sets another.
- **Table:** the key columns (CET, V_FB, Q_f, V_t, D_it and the changes); `--wide` adds C_ox,
  C_min and N; `cv_compare.csv` always has all of them.

```bash
pmmd cv --variant "SiO2 2 nm: --tox 2nm" --variant "SiO2 4 nm: --tox 4nm" \
        --variant "HfO2 stack: --gate-stack SiO2:0.5nm,HfO2:2nm" --variant "TiN gate: --gate TiN" \
        --variant "N 3e17: --Na 3e17" --variant "implant: --dope implant:B:15keV:9e12" \
        --variant "Q_f 5e11: --qf 5e11" --variant "D_it 3e11: --dit 3e11" --show
pmmd cv --sweep tox=2nm,3nm,4nm,5nm
pmmd cv --gate TiN --sweep qf=0,2e11,5e11,1e12          # common TiN gate, four fixed charges
```
```
   variant  C_ox (fF/um2)  CET (nm)  ...  V_FB (V)  Q_f (cm^-2)  V_t (V)  D_it (cm^-2 eV^-1)  dCET (nm)  dV_FB (V)  dV_t (V)
 SiO2 2 nm          17.27     2.058  ...    -1.036        < 1e9    0.242               < 1e9          0          0         0
 SiO2 4 nm          8.633     4.112  ...    -1.036        < 1e9   0.5678               < 1e9     +2.054          0    +0.326
HfO2 stack          40.41    0.8797  ...    -1.036        < 1e9  0.05543               < 1e9     -1.178          0    -0.187
  TiN gate          17.27     2.043  ...   -0.4362        < 1e9    0.842               < 1e9     -0.014     +0.600    +0.600
    N 3e17          17.27     2.058  ...    -1.005        < 1e9  0.05759               < 1e9          0     +0.031    -0.184
   implant          17.27     2.057  ...     -1.07   2.284e+11*   0.2995               < 1e9          0     -0.034    +0.058
  Q_f 5e11          17.27     2.059  ...    -1.083    4.998e+11   0.1956               < 1e9     +0.001     -0.046    -0.046
 D_it 3e11          17.27     2.058  ...    -1.052   1.595e+11*   0.2553               3e+11     +0.001     -0.015    +0.013
  * not a fixed oxide charge: implant: non-uniform doping; D_it 3e11: trap charge at flat band
```
The d columns are the changes against the first variant (to 1 mV and 1 pm; smaller is numerical
noise and prints 0): a TiN gate moves V_FB and V_t by +0.600 V, Q_f = 5e11 moves both by −46 mV.
A `*` marks a Q_f that the V_FB method cannot read as a fixed oxide charge, with the reason
(non-uniform doping: φ_ms is taken at the Mott–Schottky N; D_it: the trapped charge at flat band
is added); `cv_compare.csv` has it in `Q_f_note`. In `cv_compare.png`, panel (c) marks each
variant's V_FB (circle) and V_t (square) on its curve.

The same study as a batch deck (`command: cv`; the summary has CET, N, V_FB, Q_f, V_t, D_it and
`cv_compare.png` overlays the QS and HF curves):
```yaml
command: cv
common: {gate: TiN}
variants:
  base: {}
  thick: {tox: 4nm}
  high_k: {gate_stack: "SiO2:0.5nm,HfO2:2nm"}
  qf: {qf: 5e11}
```

**Units.** `--unit uF/cm2` gives C in µF/cm² (1 fF/µm² = 0.1 µF/cm²) in the tables, the CSV
columns (`C_QS_uF_per_cm2`) and the plots; the default is fF/µm². `--measured` and `--fit` work on one device
at a time, not with `--variant` / `--sweep`.

**Metal or poly gate.** By default every gate is an ideal metal: all its charge sits at the
oxide, so C returns to C_ox in inversion. A real poly-silicon gate is a doped semiconductor: in
inversion its side of the oxide depletes too (a few nm), which puts a small capacitor in series
and lowers C in inversion. `--poly-doping N` (cm⁻³) turns this on for an n+ or p+ poly gate (the
default gate is one: n+ poly for nMOS, p+ poly for `--type p`; or `--gate n+poly|p+poly`). The
1D solver then also solves Poisson inside the poly (20 nm, carriers referred to the gate
contact), so V_FB does not move and the effect is exact, not a fitted series capacitor. A metal
gate (`--gate TiN`, `W`, `Al`, or a numeric `--phi-m`) with `--poly-doping` stops with a message:
metals do not deplete. Leave `--poly-doping` out and nothing changes.

```bash
pmmd cv --poly-doping 1e20                              # n+ poly gate with depletion
pmmd cv --type p --poly-doping 1e20                     # p+ poly on the p-MOSFET
pmmd cv --poly-doping 1e20 --variant "n+ poly 1e20: --gate n+poly" \
        --variant "n+ poly 2e19: --poly-doping 2e19" --variant "TiN metal: --gate TiN"
pmmd cv --sweep poly_doping=1e19,2e19,5e19,1e20         # how much doping the poly needs
```
```
  gate: n+ poly, 1e+20 cm^-3, solved with poly depletion
  ...
     T_inv (inversion CET, V_t + 1 V)           nm              -               2.495
  poly depletion: T_inv 2.495 nm against 2.094 nm for a metal gate (+0.40 nm; C in inversion 16.0 % lower), 129 mV lost in the poly at V_t + 1 V
```
- **T_inv** (inversion CET, ε_SiO₂ / C_QS at V_t + 1 V) is the number industry quotes for a gate
  stack: it includes poly depletion and, with `--quantum`, the quantum correction. It is a new row of
  `cv_extract.csv` and a column of the comparison (`T_inv`, `dT_inv`; key columns when a poly
  gate is in the run). In accumulation the poly accumulates, so CET there changes by only ~0.05 nm.
- The extraction knows the poly: V_FB adds the poly Debye length to C_FB, V_t adds the poly
  depletion voltage Q_dep² / (2 q ε N_poly).
- On 2 nm SiO₂ and N_a = 1e18: 1e20 adds 0.40 nm to T_inv, 2e19 adds 1.6 nm and moves V_t by
  +46 mV. Checked against the depletion approximation V_poly = Q_G² / (2 q ε N_poly).
- `--fit poly` (with a starting `--poly-doping`) fits the poly doping to a measured inversion
  C–V, e.g. `--fit eot,poly`.

**Quantum correction.** Classically the inversion charge is densest right at the oxide. In a real
device the carriers are waves that cannot sit there: the charge peaks about 1 nm below the oxide,
which acts as extra oxide. `--quantum` adds this with the density-gradient model (the standard
TCAD method), for electrons and holes, in inversion and accumulation, with a small penetration
into the oxide. The default stays classical.

```bash
pmmd cv --quantum                                       # metal gate + quantum
pmmd cv --quantum --poly-doping 1e20                    # poly gate + quantum
pmmd cv --quantum --variant "classical: --no-quantum" --variant "quantum: --tox 2nm" \
        --variant "quantum + poly: --poly-doping 1e20" --show
pmmd cv --quantum --measured wafer.csv --measured-freq qs --fit eot,phi_m,na
```
```
  quantum correction: T_inv 2.340 nm against 2.097 nm classical (+0.24 nm), CET +0.29 nm, V_t +87 mV; inversion charge centred 1.30 nm below the oxide (classical 0.30 nm)
```
| 2 nm SiO₂, N_a = 1e18 | T_inv | V_t |
|---|---|---|
| classical, metal gate | 2.10 nm | 0.242 V |
| quantum, metal gate | 2.34 nm | 0.329 V |
| quantum, n+ poly 1e20 | 2.72 nm | 0.356 V |

- **V_t with `--quantum`** is the V_G with the same inversion charge as the classical device at
  ψ_s = 2φ_F, because 2φ_F itself no longer marks threshold.
- **Fit measured data with `--quantum`.** On a synthetic 1.70 nm wafer with 0.3 % noise the quantum
  fit gives 1.700 nm; the classical fit gives 2.005 nm. A few seconds more than the classical fit.
- **V_FB extraction** adds the thin carrier-free layer at the oxide to C_FB, so V_FB stays exact.
- `cv_quantum.csv` has the inversion carriers against depth, quantum and classical, at V_t + 1 V;
  panel (d) of `cv.png` plots them (when there is no D_it).
- **Accuracy.** The two effective masses (0.70 m₀ electrons, 0.25 m₀ holes) are set once against
  self-consistent Schrödinger–Poisson with Boltzmann statistics. For 1e17–5e18 doping on 2 nm
  SiO₂: T_inv within 0.01 nm for electrons and 0.05 nm for holes; V_t shift within 17 % for
  electrons and 20 % for holes (the largest errors at 1e17, where they are 5–7 mV).

**Limits.** Boltzmann statistics (Fermi–Dirac adds a little to CET at high field), the quantum
correction is in the silicon only (the poly side is classical), uniform poly doping, no gate leakage (very leaky thin
stacks distort measured C–V), no deep depletion, a uniform D_it neutral at midgap.

### 5.14 `quantum`: everything with and without

Derivation: [chapter 25](notebooks/5_real_device_effects/25_quantum_confinement.md).

```bash
pmmd quantum --show                          # classical against quantum
pmmd quantum --poly-doping 1e20 --show       # ... and quantum + poly depletion
pmmd quantum --type p --L 60nm --tox 1.5nm   # any device options, n or p
```
It simulates the same device in each case and prints one table (100 nm nMOS, 2 nm SiO₂, 1e18):

| | classical | quantum | quantum + poly 1e20 |
|---|---|---|---|
| V_t (linear) | 0.133 V | +79 mV | +101 mV |
| SS (linear) | 72.9 mV/dec | +2.9 | +3.9 |
| DIBL | 24.0 mV/V | +4.6 | +6.6 |
| I_on | 671 µA/µm | −25 % | −34 % |
| I_off | 2.98e-3 µA/µm | −88 % | −93 % |
| g_m,max | 1239 µS/µm | −14 % | −23 % |
| C_gg | 1.59 fF/µm | −13 % | −21 % |
| f_T | 124 GHz | −2 % | −3 % |

The full table also has g_ds, gain, g_mb, C_gs, C_gd, inversion density, charge depth, effective
field and mobility, V_FB, CET and T_inv. For the p-MOSFET the shift is larger (+122 mV) because
holes are lighter normal to the oxide and sit deeper.

- `characteristics.png`: I_D–V_GS (log, linear), I_D–V_DS, g_m, g_m/I_D, g_ds, C_gg, f_T.
- `channel.png`: carriers and band edge against depth, gate C–V, carriers and velocity along the
  channel, and the change of I_D in % against V_GS.
- `quantum_compare.csv`: the table with full precision; each variant's curves are in its folder.
- Most of the I_on loss is the higher V_t, and I_off falls for the same reason. For equal V_t use
  `--vt-target 0.3` (tunes the metal gate of each variant): what is left is the lower C.
- The V_t shift gets smaller in short channels (off state, V_DS = 50 mV: 74 mV at 100 nm, 61 mV at
  60 nm): the source and drain hold part of the depletion charge, so the vertical field is weaker.
- `-j` sets how many variants run at once (default: one per core).

### 5.15 `ig`: gate leakage

Derivation: [chapter 26](notebooks/5_real_device_effects/26_gate_leakage.md).

Through a thin oxide electrons tunnel: the gate draws a current I_G.

```bash
pmmd ig --show                                                  # 2 nm SiO2
pmmd ig --eot-list 1.2nm,1.5nm,2nm --show                       # how fast it grows
pmmd ig --gate-stack SiO2:0.5nm,HfO2:4nm --vs-sio2 --show       # high-k against SiO2, same EOT
pmmd ig --quantum --poly-doping 1e20                            # with both corrections
pmmd extract --gate-leakage                                     # I_G on / off in the spec table
```
- `ig.png`: (a) J_G at mid-channel for every stack, (b) the parts, (c) I_G against I_D, (d) J_G along
  the gate. `ig_summary.csv`: the table; one folder per stack with the curves.
- **On** (V_GS high): channel to gate, I_G > 0. **Off** (V_GS = 0, V_DS high): gate to the
  drain side, I_G < 0, mostly into the last ~20 nm of the channel and less into the drain overlap;
  it adds to the drain current (`I_D off + I_G`).
- `--gate-leakage` adds I_G to `idvg`, `idvd`, `extract`, `design` and `quantum` (which also draws
  `gate_leakage.png`).
- **Model**: Tsu-Esaki supply times WKB transmission through the band diagram of the solution; with
  `--quantum` a sum over the levels of the surface well. SiO2: barrier 3.15 eV, mass 0.40 m0
  (holes 4.70 eV). Within 15 % (classical) and a factor 3 (quantum) of BSIM4 from 1.2 to 3 nm.
- **Calibration**: `--ig-layer HfO2:1.4:0.2` (barrier eV, mass) and `--ig-scale`. High-k films vary by
  orders of magnitude: use the built-in values for trends only.
- **Limits**: I_G does not feed back on the solution (a warning appears above 5 % of I_D); no
  valence-band electrons (body current above ~1.2 V), no traps (SILC). For p-MOSFETs the carriers are
  holes.

### 5.16 `leakage`: what limits the off current

Derivation: [chapter 27](notebooks/5_real_device_effects/27_gidl_srh.md).

```bash
pmmd leakage --show                                               # 2 nm SiO2
pmmd leakage --gate-stack SiO2:0.5nm,HfO2:8nm --show              # without gate leakage: GIDL and SRH appear
pmmd leakage --T 400 --show                                       # hot: SRH and subthreshold grow
pmmd extract --gate-leakage --gidl                                # all of it in the spec table
```
- `leakage.png`: (a) every mechanism against V_GS with the least-leakage point, (b) their shares,
  (c) total and body current per V_DS, (d) where GIDL and SRH are generated at the lowest V_GS.
  `leakage_VDS_*.csv`, `leakage_summary.csv`.
- **Subthreshold** falls with V_GS; **GIDL** and **SRH** rise again for negative V_GS, so the total has a
  minimum. Their electrons go to the drain, the holes to the body.
- **GIDL**: where the bands bend by more than E_g, the length of the tunnelling path gives the mean field F
  of Kane's rate G = A F^2.5 exp(-B/F) (`--gidl-a` 4e14, `--gidl-b` 1.9e7 V/cm).
- **SRH**: midgap defects, lifetimes 1e-5 s (electrons) and 3e-6 s (holes) in light doping
  (`--srh-tau`), falling with doping, shortened in a strong field by trap-assisted tunnelling
  (`--no-tat` turns that off).
- **Limits**: no feedback on the solution, no impact ionization, no defects at the oxide interface.
  GIDL depends exponentially on the drain profile (`--sd-sigma`, `--ov`) and SRH on the process:
  calibrate A, B and tau before using the absolute values. Below 1e-7 uA/um the subthreshold current
  is extrapolated along its slope.

### 5.17 `heat`: self-heating

Derivation: [chapter 28](notebooks/5_real_device_effects/28_self_heating.md).

```bash
pmmd heat --show                                       # bulk: a small effect
pmmd heat --box 145nm --show                           # buried oxide: I_D falls at high V_DS
pmmd heat --rth 50 --show                              # measured R_th, K um/mW
pmmd extract --self-heating                            # specs of the warm device, power and temperatures
```
- `heat.png`: (a) I_D-V_DS with and without, (b) temperature against power (slope = R_th), (c) temperature
  map and (d) temperature and released heat along the surface at the highest bias. `heat_VGS_*.csv`,
  `heat_summary.csv`.
- **Heat**: div(k grad T) = -J.F, k = 1.48 (T/300)^-1.3 W/(cm K) (`--k-si`); the heat released is I_D V_DS.
  It is solved in turn with the current until the temperature changes by less than 1 mK.
- **Effect**: mobility and v_sat fall with the local temperature (lower I_D); V_t falls too (higher I_D),
  through V_T, n_i and E_g taken at the source end of the channel. At high V_GS the mobility wins.
- **Below the simulated silicon**: bulk, R' = ln(4W/l) / (pi k) for a device of width W (`--heat-width`, 1 um)
  and simulated length l; `--box T`, the buried oxide plus source and drain as cooling fins (Su et al., IEEE TED
  41, 69, 1994), for source and drain regions much longer than the fins need. `--rth` replaces both.
- **Limits**: no heat through the contacts, the gate or neighbouring devices; Fourier's law, which is too
  cool at the hot spot (smaller than the phonon mean free path); `--box` changes the heat only, the device
  stays electrically bulk. Steady state: g_m, g_ds and f_T are low-frequency values, since the heating
  cannot follow a fast signal. Use a measured `--rth` for absolute numbers.

### 5.18 `rdf`: random dopant fluctuation

```bash
pmmd rdf --show                                        # square gate, W = L
pmmd rdf --W 1um --show                                # wider device: smaller spread
pmmd rdf --lengths 60nm,200nm --show                   # scaling with the gate area
pmmd rdf --direct 20 --show                            # 20 random devices solved in full, as a check
```
- `rdf.png`: (a) I_D-V_GS of random devices, (b) V_t shift caused by one more dopant at every place,
  (c) spread of V_t, (d) sigma against 1/sqrt(W L). `rdf_summary.csv`, `rdf_samples.csv`, `rdf_idvg.csv`,
  `rdf_map.npz`, `rdf_lengths.csv`, `rdf_direct.csv`.
- **Idea**: the number of dopants in a cell is Poisson distributed, so sigma^2(V_t) = sum of (shift per
  atom)^2 x (mean number of atoms). The shift per atom at every place comes from one linear solve of the
  adjoint 2D equations (impedance field method). Full derivation:
  [chapter 23](notebooks/5_real_device_effects/23_random_dopant_fluctuation.md).
- **A_VT** = sigma sqrt(W L) is that of one device; multiply by sqrt(2) for the difference of a matched pair.
- **Against the simple formula** q/C_ox sqrt(N W_d / 3 W L): larger in short channels, because the current is set
  at the top of the barrier, so fewer atoms decide. At L = 1 um they agree within 10 %.
- **Limits**: the cross-section is 2D, an atom counts as a line along the width; the current cannot pass
  beside it as in 3D. The other local sources (gate grains, edge roughness) are in `pmmd mismatch` (5.20);
  `pmmd variation` covers process variation (L, t_ox, doping level).

### 5.19 `aging`: BTI and hot carriers

```bash
pmmd aging --show                                      # n-MOSFET, 1.2 V, 125 C, 10 years
pmmd aging --type p --show                             # p-MOSFET: BTI dominates
pmmd aging --stress-vds 0 --show                       # gate on, no current: BTI alone
pmmd aging --vdd 1.5 --years 5 --show                  # another supply voltage and time
pmmd aging --bti-scale 0.5 --hci-scale 2 --show        # calibrated to your stress data
```
- `aging.png`: (a) traps along the channel, (b) fresh and aged I_D-V_GS (log and linear), (c) V_t shift and (d) loss of
  I_D,lin against time, (e) lifetime against V_DD, (f) oxide field and carrier energy. `aging_summary.csv`,
  `aging_time.csv`, `aging_full.csv`, `aging_traps.csv`, `aging_idvg.csv`, `aging_lifetime.csv`.
- **BTI**: N = N_B exp(0.6 (E_ox - 5 MV/cm)) exp(-0.1 eV/k (1/T - 1/398 K)) (t / 10 years)^(1/6), under the whole gate;
  N_B = 4e11 cm^-2 (p), 1e11 (n).
- **Hot carriers**: their energy follows the lateral field averaged over 65 nm upstream; bonds are broken by one hot
  carrier (1.5 eV) or many colder ones (0.5 eV), growing as t^(1/2). The damage sits at the drain, so it costs
  current more than V_t.
- **Effect**: the traps hold carriers of the channel (charge) and scatter them (`--alpha-it`). The lines come from the
  linearized device ([chapter 23](notebooks/5_real_device_effects/23_random_dopant_fluctuation.md)), the dots from
  the aged device solved in full.
- **Lifetime**: V_t shift of `--dvt-max` (50 mV) or `--loss-max` (10 %) less I_D,lin, whichever comes first.
- **Limits**: the constants are typical, not of your process: calibrate before using absolute lifetimes or the
  voltage dependence of the hot-carrier part. Constant stress, no recovery (`--duty` only shortens the time), so
  BTI is an upper limit for a switching gate. Derivations:
  [chapter 24](notebooks/5_real_device_effects/24_transistor_aging.md).

### 5.20 `mismatch`: local variation

```bash
pmmd mismatch --gate TiN --show                        # dopants, grains and edges of a square gate
pmmd mismatch --gate TiN --L 60nm --W 200nm --show
pmmd mismatch --gate TiN --grain 5nm --ler 0.7nm       # finer grains, smoother edges
pmmd mismatch --gate TiN --direct 12                   # 12 grain patterns solved in full, as a check
pmmd inverter --sigma-vt 20mV --show                   # what the spread does to an inverter
```
```
                                 source  sigma_Vt_lin_mV  sigma_Vt_sat_mV  share_sat_%  A_VT_sat_mV_um
------------------------------------------------------------------------------------------------------
                         random dopants            13.95            15.03           53             1.5
             metal grains, 10 nm, 98 mV            13.01            13.98           46             1.4
        edge roughness, 1 nm rms, 25 nm             1.16             1.62            1           0.162
  together (root of the sum of squares)            19.11            20.59          100            2.06
difference of a matched pair (x sqrt 2)            27.02            29.12                         2.91
```
- `mismatch.png`: (a) which part of the gate sets V_t, (b) the sources, (c) sigma against 1/sqrt(W L).
- **Metal grains** (`--grain` 10nm, `--sigma-phi` 0.098 eV): the work function differs from grain to grain. The gate
  over the top of the barrier counts most, so sigma is larger than a plain average over the gate area (9.5 mV here).
  Only with a metal gate (`--gate`, `--phi-m`); left out for poly-silicon.
- **Edge roughness** (`--ler` 1nm, `--ler-corr` 25nm): `--ler` is the rms of **one** edge; papers often give 3 sigma.
  sigma_L of the mean length times the slope dV_t/dL of the roll-off: small at 100 nm, large in short channels.
- **Random dopants**: as in `pmmd rdf`.
- `--sources rdf,grains,ler` selects; `--W` defaults to L. The numbers behind grains and edges are typical values:
  measure them for your process.
- **Derivations**: [chapter 32](notebooks/7_circuits/32_process_variation.md).
- **Inverter**: `--sigma-vt N[,P]` gives each transistor of `-n` (500) inverters its own V_t: spread of V_M, noise
  margins and delays; `inverter_spread.png`, `inverter_spread.csv`, `inverter_samples.csv`. With `--tables` in seconds.
- **Limits**: 2D cross-section with averages along the width; linear response (with strips of 98 mV the full solution
  deviates by about 10–15 %); no local oxide-thickness or oxide-charge variation.

## 6. ADE-style session

A Cadence ADE-L flavour: design variables, analyses and outputs with specs, kept in a
YAML state file.

```mermaid
flowchart LR
    I["ade init"] --> S["ade_state.yaml<br/>variables, analyses, outputs"]
    S --> E["ade set L=60nm vds=0.8<br/>or edit the file"]
    E --> S
    S --> V["ade show<br/>panel"]
    S --> R["ade run"]
    R --> O["op: I_D, g_m, C_gg, f_T"]
    R --> DC["dc: sweep"]
    R --> AC["ac: H21, Y11, Y21"]
    R --> P["param: one variable"]
    O & DC & AC & P --> C["calculator outputs<br/>cross, ymax, value"] --> SP["specs: pass / fail"]
```

```bash
pmmd ade init                    # writes ade_state.yaml
pmmd ade set L=60nm vds=0.8      # change design variables
pmmd ade show                    # print the panel
pmmd ade run --out results/ade   # run the enabled analyses
```
`ade run` with the default state:
```
 Results
#   Name      Expression                     Value       Unit   Spec            Pass/Fail
--  --------  -----------------------------  ----------  -----  --------------  ---------
1   Id        id                             670.9       uA/um  > 500           pass
2   gm        gm                             1249        uS/um
3   gds       gds                            49.31       uS/um
4   gm/Id     gm_id                          1.861       1/V
5   Av        gain                           25.32       V/V    > 20            pass
6   Vth       vth                            0.1108      V      range 0.05 0.3  pass
7   region    region                         saturation
8   Cgg       cgg                            1.593       fF/um
9   fT        ft                             124.8       GHz    > 100           pass
10  Cgd       cgd                            0.2182      fF/um
11  fT_h21    cross(H21, 1) / 1e9            139.8       GHz
12  gm_max    ymax(GM)                       1303        uS/um
13  Vt_cc     cross(ID, 0.1)                 0.1108      V
14  Ion/Ioff  value(ID, 1.2) / value(ID, 0)  3.12e+05

results: results/ade
specs:   all pass
```
![ade waveforms](docs/simulator/img/ade_waveforms.png)

Device variables in the state: `L, tox, Na, xj, mobility, vsat, T, vgs, vds, vbs`, and also
`body_type`, `depth`, `lsd`, `ov`, `sd_sigma` and `dope` (extra doping profiles, several
separated by `;`):

```bash
pmmd ade set lsd=50nm ov=-6nm sd_sigma=6nm
pmmd ade set "dope=uniform:p:5e17:surface:15nm; box:n:2e19:-inf,48nm,0,10nm:2nm"
pmmd ade set dope=          # remove the extra profiles
```

---

## 7. Output files and run logs

```mermaid
flowchart LR
    RUN["pmmd idvg ... --out results/idvg"] --> R["results/idvg/"]
    RUN --> L["logs/pmmd/"]
    R --> R1["idvg.csv, idvg.png"]
    R --> R2["small_signal_VDS_*.csv"]
    R --> R3["doping.csv, doping.png"]
    R --> R4["run.json (summary)"]
    R --> R5["run.log (copy of the log)"]
    L --> L1["idvg_TIME_RUNID.log (readable)"]
    L --> L2["idvg_TIME_RUNID.jsonl (one JSON event per line)"]
    L --> L3["history.log / history.jsonl (one line per run)"]
```

- Without `--out`, results go to `sim-results/<command>_<time>/`.
- `results/`, `sim-results/`, `tb-results/`, `test-results/` and `logs/` are git-ignored.
- CSV columns carry units in their names, e.g. `VGS_V,ID_uA_per_um_VDS_0.05V,ID_uA_per_um_VDS_1V`.

`run.log` (start of the file):
```
pmmd run 1e46bf19
command     pmmd idvg --L 100nm --vgs 0:1:0.25 --vds 0.05,1.0 --out r/idvg
packages    pmmd 0.4.0 | numpy 2.5.3 | scipy 1.18.1 | matplotlib 3.11.2
device      L = 100 nm, t_ox = 2 nm, N_a = 1e+18 cm^-3, x_j = 20 nm, ...
...  INFO  run=1e46bf19 dd2d  bias_point  vgs=0.5 vds=0.05 vbs=0 id_uA_um=56.3926 ... gummel=...
SUMMARY     status=ok  exit_code=0  wall=14.3s
solver      bias_points=10  converged=10  failed=0  splits=0  gummel_mean=28.1  gummel_max=59
messages    warnings=0  errors=0
```
`--log-level DEBUG` also logs every Gummel iteration.

---

## 8. Showing plots

```bash
pmmd idvg --show                  # result plot + doping plot in matplotlib windows
pmmd doping --dope ... --show     # doping plot only
export PMMD_SHOW=1                    # make --show the default
pmmd idvg --no-show               # turn it off for one run
```
The windows support zoom, pan and save. Close them to end the command. If no window can
open (WSL without a display), the PNGs open in the system image viewer instead.
`--show` cannot be combined with `--no-plot`.

The saved files are sized for a paper column; a shown window opens about 1250 pixels wide with
text and lines scaled up to match, so it stays readable when enlarged or maximized (the files
are not changed). `export PMMD_SHOW_WIDTH=1600` sets another width, e.g. for a large screen.

### Figure formats

Every figure is saved as PNG; `--format` adds vector copies next to it, for papers, slides and
the thesis. `--dpi` sets the PNG resolution. The figures look like OriginLab Origin graphs (Arial, framed, a symbol
per curve); `--plot-style ieee`, or `export PMMD_STYLE=ieee` for every run, gives the IEEE style.

```bash
pmmd design --format pdf,svg            # design.png + design.pdf + design.svg (also doping.*)
pmmd bands --format pdf --dpi 600
export PMMD_FORMAT=pdf                  # default for every run, batch and compare sub-runs included
export PMMD_DPI=300
```
Formats: `png`, `pdf`, `svg`, `eps`, `tiff` (or `tif`; raster at the PNG's dpi, for journals
that ask for it). `--format` holds for that run (and the runs `batch` or `compare` start); the
environment variables for all runs.

**Animations with `--show`.** `bands --animate --show` and `maps --animate --show` open the
animation in its own window and play it in a loop, next to the still figure; close the windows
to finish. Without a display window, the GIF opens in the system viewer with the PNGs.
On WSL, to open a saved GIF in Windows: `explorer.exe "$(wslpath -w sim-results/<run>/bands.gif)"`
(Photos, or right-click → Open with a browser, which always animates).

### Redraw or overlay saved runs: `pmmd plot`

`pmmd plot` reads the CSV files of earlier runs and draws them again, alone or overlaid, without
simulating:

```bash
pmmd plot sim-results/idvd_A sim-results/idvd_B --list            # what can be plotted
pmmd plot runA runB --labels "t_ox 1nm,t_ox 2nm"                  # every plot both runs have
pmmd plot runA runB runC --what idvg,design,fom --format pdf
pmmd plot runA --what bands_vertical --log none                   # one run, redrawn
```
![overlay](docs/simulator/img/plot_overlay_idvd.png)

A plot name is the stem of a CSV in the run folders (`idvg`, `idvd`, `gds`, `small_signal`,
`sweep`, `profile`, `mueff`, `cv`, `bands_vertical`, `cut_x_30nm`, `ion_ioff`, ...), or `design`
(the 8 design panels) or `fom` (figures of merit as bars). The first column is the x axis; the
other columns are grouped into one panel per quantity (`ID_uA_per_um_VDS_0.05V` is `ID` at
`VDS 0.05V`): colour = run, line style = bias. A panel is logarithmic when its data are positive
and span more than three decades (`--log y` or `--log none` to force). Output:
`plot_<name>.png` (+ `--format`) in `sim-results/plot_<time>/` or `--out`.

---

## 9. Typical workflows

**Short-channel study**
```bash
pmmd sweep --param L --values 400nm,200nm,100nm,60nm,40nm
pmmd maps --L 40nm --vgs 0 --vds 1.0        # see the barrier lowering
```

**Compare the doping types of the library**
```bash
pmmd compare --types all -j 2 --show
pmmd compare --types baseline,punch_stop --sweep L --values 200nm,100nm,60nm -j 2
```

**Doping study in one go**
```bash
pmmd decks --copy decks && cp decks/doping_variants.yaml my_deck.yaml   # edit the variants
pmmd batch my_deck.yaml -j 2 --show
```

**Threshold tuning**
```bash
pmmd extract --phi-m 4.15                                   # metal gate: +0.1 V
pmmd extract --gate TiN --dit 1e11                          # metal gate with interface traps
pmmd extract --dope uniform:p:5e17:surface:15nm             # V_t implant
pmmd sweep --param vbs --values 0,-0.5,-1                   # body effect
```

**Compact model**
```bash
pmmd rsd --mobility doping            # R_SD = 2 R_S
pmmd vsfit --mobility doping --rs <R_S from rsd>
```

**RF**
```bash
pmmd ac --vgs 0.2:1.2:0.2 --vds 1.0
```

**Realistic mobility**
```bash
pmmd extract --mobility full
pmmd mueff --L 1um --mobility full
```

---

## 10. Tests, testbench and premerge

```mermaid
flowchart LR
    PM["scripts/premerge.sh<br/>(reads ci/common.cfg)"] --> RC["repository checks"]
    PM --> LI["ruff lint"]
    PM --> PY["pytest<br/>numerical checks + plots"]
    PM --> TB["tb/run_tb.py<br/>testbench cases (tb/cases.yaml)"]
    PM --> REP["test-results/premerge_TIME/report.md"]
    CI["GitHub Actions<br/>premerge.yml, tb.yml, tests.yml"] --> PM
```

```bash
pytest -m "not slow"                       # fast unit tests (~6 min)
pytest tests/test_doping.py                # one file
python tb/run_tb.py                        # smoke testbench (~45 s)
python tb/run_tb.py --tag doping -j 2      # one category
python tb/run_tb.py --tag regression -j 4  # full regression
python tb/run_tb.py --list                 # list cases

bash scripts/premerge.sh --quick           # lint + fast pytest + smoke (~6 min)
bash scripts/premerge.sh                   # what CI runs on a push (~25 min)
bash scripts/premerge.sh --full            # everything (~35 min)
```
Premerge first fetches your branch from GitHub and stops at once if your branch has split from
it (a push would be rejected): run `git sync` (`git fetch origin && git rebase origin/mosfet`),
then premerge again. See [docs/INSTALL_AND_RELEASE.md](docs/INSTALL_AND_RELEASE.md#8-troubleshooting).
See [tb/README.md](tb/README.md) for the testbench cases and check types.

After a deliberate change of the physics or the numerics that moves results:
```bash
python tb/run_tb.py --tag all -j 2 --out /tmp/tb
python tb/update_refs.py /tmp/tb/all_*/report.md --dry-run   # what would change
python tb/update_refs.py /tmp/tb/all_*/report.md             # update expected values (review the diff)
bash scripts/regen_guide.sh                                  # re-run the guide's examples and figures
```

---

## 11. Troubleshooting

| Message or symptom | Cause | Fix |
|---|---|---|
| `warning: maximum depletion width ... use --depth 208nm` | light body doping, depletion reaches the bottom | add the suggested `--depth` |
| `warning: n-type body: ... cannot model a p-MOSFET` | `--body-type n`: the solver is electron-only | use `p` for meaningful results |
| `deep-off point(s) below the numerical current floor` | currents below ~1e-9 µA/µm at very negative V_GS | harmless: those points are left out of the extraction |
| log event `gummel_noise_floor`, `below_floor=yes` on a `bias_point` | the drain current at that bias is below the solver's noise floor (10⁻¹⁰ A/cm = 10⁻⁸ µA/µm): the potential has converged, the current is noise | expected in the deep off state of high-V_t devices; the point is accepted at once instead of being retried, and extraction leaves it out |
| `I_off at V_GS = 0 is below the current floor: extrapolated along the subthreshold slope from V_GS = …` | a high-V_t device (e.g. TiN gate) whose off-current at V_GS = 0 is below ~1e-9 µA/µm, the solver's noise floor | expected: I_off is the subthreshold line (slope SS, fitted on the lowest points below I_crit) extended down to V_GS = 0; `figures_of_merit.csv` gets the row `ioff_extrap_from` |
| bias point logged as WARNING (continuity error > 1 %) | poorly converged point | use `--grid normal`, a smaller voltage step |
| bias point split messages in the log | hard convergence, step was halved | nothing to do unless it fails after 4 levels |
| slow runs | `--grid fine`, many points | keep `--grid fast` while exploring (long channels are graded automatically) |
| `--show cannot be used with --no-plot` | conflicting options | drop one |
| `error: argument --dope: species must be 'n' or 'p'` (or similar) | wrong `--dope` format | `uniform:TYPE:CONC[:REGION]`, `box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]` or `gauss:TYPE:DOSE:RP:DRP[:X1,X2[:SIGX]]`, see [Doping](#4-doping) |
| `the grid cannot resolve a doping profile at y = ...` | a profile narrower than 0.25 nm | widen it (straggle or box size) |
| `gate overlap ov must be between -L/2 and lsd` | impossible geometry | keep -L/2 < ov < lsd, lsd >= 15 nm, sd-sigma > 0 |
