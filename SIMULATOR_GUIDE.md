# pmmd-sim: user guide

`pmmd-sim` is a 2D drift-diffusion device simulator for planar bulk n-MOSFETs (TCAD-style,
lite version). One command builds the device, solves it at every bias point and writes the
tables, plots and a run log.

All sample output on this page was produced by the commands shown (default device,
`--grid fast`, branch `mosfet`). Timings are from a 2-core machine.

**Contents**

1. [Install](#1-install)
2. [How the simulator works](#2-how-the-simulator-works)
3. [The device and its options](#3-the-device-and-its-options)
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

```bash
# WSL / Linux
cd "/mnt/d/BITS HYD Microelectronics Classes/DeviceModeling/semiconductor-device-modeling"
python3 -m venv venv && source venv/bin/activate

# Git Bash on Windows
cd "/d/BITS HYD Microelectronics Classes/DeviceModeling/semiconductor-device-modeling"
python -m venv .venv && source .venv/Scripts/activate

pip install -e ".[dev]"
pmmd-sim --version
pmmd-sim --help                 # list of commands
pmmd-sim idvg --help            # options of one command
```

---

## 2. How the simulator works

```mermaid
flowchart LR
    A["pmmd-sim COMMAND<br/>device + bias options"] --> B["Build device MOS2D<br/>grid, oxide, contacts"]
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
    subgraph dev["Planar bulk n-MOSFET (cross-section)"]
      direction TB
      G["Gate (work function --phi-m)"]
      OX["Oxide, thickness --tox"]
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
| `--tox` | 2nm | oxide thickness |
| `--Na`, `--body-doping` | 1e18 | body doping, cm⁻³ |
| `--body-type` | p | body dopant type (p = n-MOSFET) |
| `--dope SPEC` | none | extra doping profile, repeatable (see [Doping](#4-doping)) |
| `--doping-type NAME` | none | named doping type from `decks/doping_types.yaml` (see [Doping types](#doping-types-library-and-comparison)) |
| `--doping-lib FILE` | decks/doping_types.yaml | another doping-type library |
| `--depth` | 120nm | simulated silicon depth |
| `--xj` | 20nm | source/drain junction depth |
| `--Nsd` | 1e20 | source/drain doping |
| `--lsd` | 40nm | source/drain length (side contact to channel edge) |
| `--ov` | 3nm | gate overlap of each source/drain edge; negative = underlap |
| `--sd-sigma` | 3nm | width of the error-function source/drain edges |
| `--phi-m` | 4.05 | gate work function, eV (n⁺ poly) |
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
pmmd-sim doping --dope uniform:p:5e17:surface:15nm --out results/doping --show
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
pmmd-sim extract --body-doping 1e17
  warning: maximum depletion width 104 nm is close to the simulated depth 120 nm
           (bottom contact distorts the result); use --depth 208nm
pmmd-sim extract --body-doping 1e17 --depth 210nm       # no warning
```

### Graded boxes and the source/drain geometry

A graded box is a product of one edge function per side,
N = conc · e(x−x1) · e(x2−x) · e(y−y1) · e(y2−y) with e(u) = ½ erfc(−u/σ),
so N = conc inside, conc/2 on an edge and conc/4 at a corner. Example: shallow source/drain
extensions reaching 8 nm under the gate, with deeper main junctions:

```bash
pmmd-sim doping --xj 30nm \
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
| `--sd-sigma` 1 / 3 / 6 nm | more graded junction: L_met 96 / 89 / 80 nm, V_t,lin 0.121 / 0.117 / 0.105 V, DIBL 21.5 / 22.8 / 26.3 mV/V |
| `--ov -6nm` (underlap) | junction edge left ungated: I_on 718 instead of 737 µA/µm; lower C_gd and C_gg in `ac` |
| `--lsd` | longer source/drain: more series resistance with `--mobility doping` |

```bash
pmmd-sim sweep --param sd_sigma --values 1nm,3nm,6nm
pmmd-sim sweep --param ov --values -6nm,0nm,3nm,6nm
```

Effect of a +5e17 surface layer on the default device (`extract`):

| | default | + `uniform:p:5e17:surface:15nm` |
|---|---|---|
| V_t,lin | 0.117 V | 0.173 V |
| I_off | 4.7e-3 µA/µm | 7.4e-4 µA/µm |
| SS | 72.2 mV/dec | 72.2 mV/dec |

### Gaussian implants

Real doping is made by ion implantation: a dose (atoms per cm²) lands around a projected
range R_p with a spread ΔR_p.

```bash
pmmd-sim doping --dope gauss:p:9e12:45nm:10nm --show                   # punch-through stopper
pmmd-sim doping --dope gauss:p:3e12:20nm:6nm:xs-5nm,xs+15nm:3nm \
                --dope gauss:p:3e12:20nm:6nm:xd-15nm,xd+5nm:3nm --show # halo pockets through a mask
pmmd-sim extract --doping-type gauss_vt_implant
```

![Gaussian halo pockets](docs/simulator/img/doping_gauss_halo.png)

Panel (b) shows the acceptors alone, so implants and pockets stand out; (a) is the net
doping with the junctions, (c) and (d) the vertical and lateral cuts.

**Check against theory.** A shallow implant of dose D at mean depth ȳ shifts V_t by
q·D·(1 − ȳ/W_dep)/C_ox. Long channel, N_A = 1e17:

| Implant | simulated ΔV_t | theory |
|---|---|---|
| 1e11 cm⁻² at 8 nm | 8.0 mV | 8.5 mV |
| 3e11 cm⁻² at 8 nm | 23.8 mV | 25.6 mV |
| 3e11 cm⁻² at 15 nm | 22.1 mV | 23.8 mV |

**Box against Gaussian** (L = 100 nm, `pmmd-sim compare`):

| Type | ΔV_t,lin vs baseline | DIBL (mV/V) | I_on (µA/µm) |
|---|---|---|---|
| vt_implant (box, 7.5e11 in 15 nm) | +57 mV | 21.6 | 664 |
| gauss_vt_implant (same dose, at 10 nm) | +50 mV | 21.4 | 673 |
| punch_stop (box, 9e12 at 30–60 nm) | +17 mV | 16.2 | 690 |
| gauss_punch_stop (same dose, at 45 nm) | +23 mV | 16.2 | 683 |
| halo_box (peak 2e18) | +14 mV | 21.6 | 710 |
| gauss_halo (peak 2e18, 25 % less dose) | +11 mV | 21.9 | 717 |
| retrograde_step (2.7e18 from 25 nm) | −71 mV | 17.3 | 802 |
| gauss_retrograde (peak at 70 nm) | −77 mV | 22.1 | 829 |

At the same dose the shape hardly matters: V_t follows the dose and its mean depth (the
Gaussian V_t implant sits deeper, 10 nm against 7.5 nm, so it shifts V_t a little less, as
the formula predicts), and DIBL is the same. What matters is *where* the doping is: the
Gaussian retrograde well puts its doping at 70 nm, below the region that controls
punch-through (about 20–60 nm), so it loses most of the DIBL benefit of the box version.

![box against Gaussian doping](docs/simulator/img/compare_gauss_doping.png)

### Process-style implants and implant sweeps

Give an implant the way a process engineer writes it: species, energy, dose.

```bash
pmmd-sim doping --dope implant:B:10keV:1e13 --show                       # R_p 33 nm, dR_p 17 nm
pmmd-sim doping --dope implant:BF2:25keV:8e11:screen=2nm --show          # through a 2 nm screen oxide
pmmd-sim doping --dope implant:B:15keV:9e12:gamma=-0.5 --show            # skewed (Pearson IV)
pmmd-sim doping --doping-type implant_halo_tilt --show                   # 30° tilted halo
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
pmmd-sim sweep --param dope --dope "gauss:p:{v}:10nm:4nm" --values 1e11,3e11,1e12,2e12
# DIBL against the depth of a punch-through stopper, at L = 60 nm
pmmd-sim sweep --param dope --dope "gauss:p:9e12:{v}:10nm" --values 25nm,35nm,45nm,60nm,80nm --L 60nm
# the same for several doping types
pmmd-sim compare --types baseline,halo_box --sweep dope --values 1e11,1e12 --set "dope=gauss:p:{v}:10nm:4nm"
```
Each sweep also writes `sweep_doping.png`, the profile of every value.

**V_t against dose** (10 nm implant, L = 100 nm):

| Dose (cm⁻²) | V_t,lin | DIBL | I_on | I_off |
|---|---|---|---|---|
| 0 (baseline) | 0.117 V | 22.8 | 737 | 4.7e-3 |
| 1e11 | 0.123 V | 22.6 | 729 | 3.8e-3 |
| 3e11 | 0.137 V | 22.1 | 711 | 2.4e-3 |
| 1e12 | 0.182 V | 20.9 | 651 | 5.5e-4 |
| 2e12 | 0.245 V | 18.9 | 568 | 7.7e-5 |

V_t is linear in dose: **64 mV per 1e12 cm⁻²**, against 66 mV from q·(1 − ȳ/W_dep)/C_ox (ȳ = 10 nm,
W_dep = 35 nm). Each 1e12 cm⁻² cuts I_off about 7× and I_on 11 %.

![V_t against implant dose](docs/simulator/img/sweep_implant_dose.png)

**Punch-through stopper depth** (9e12 cm⁻², ΔR_p 10 nm, L = 60 nm):

| R_p | V_t,sat | DIBL | I_on | I_off |
|---|---|---|---|---|
| 25 nm | 0.159 V | **37.9** | 719 | 9.8e-4 |
| 35 nm | 0.054 V | 47.0 | 873 | 0.021 |
| 45 nm | −0.004 V | 57.2 | 959 | 0.114 |
| 60 nm | −0.043 V | 68.4 | 1014 | 0.343 |
| 80 nm | −0.055 V | 74.8 | 1032 | 0.487 |
| none (baseline) | −0.056 V | 75.6 | 1034 | 0.501 |

Each 10 nm deeper costs about 10 mV/V of DIBL; at 80 nm the stopper does nothing. It works
only just below the junctions (x_j = 20 nm), where the drain field reaches under the
channel. The shallow stopper also raises V_t (its tail reaches the channel), so part of its
benefit could equally come from heavier channel doping: compare at equal V_t before choosing.

![punch-through stopper depth: profiles](docs/simulator/img/sweep_punch_stop_depth_doping.png)

![punch-through stopper depth: figures of merit](docs/simulator/img/sweep_punch_stop_depth.png)

### Diffusion and anneals

Implants are annealed, and wells and junctions are often diffused. pmmd-sim uses the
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
pmmd-sim doping --dope erfc:n:1e20:1000C/5min:window=-inf,xs:species=As --show   # As source diffusion
pmmd-sim doping --dope drive:p:3e13:1100C/30min --Na 1e15 --depth 250nm --show  # boron well drive-in
pmmd-sim doping --dope implant:B:15keV:9e12:anneal=1000C/60s --show              # annealed punch stop
pmmd-sim compare --types implant_punch_stop_b,annealed_punch_stop,diffused_sd --set L=60nm
```

**Thermal budget sweep.** A boron punch-through implant (15 keV, 9e12 cm⁻², R_p 49.5 nm)
annealed at 1000 °C for longer and longer, L = 60 nm:

```bash
pmmd-sim sweep --param dope --dope "implant:B:15keV:9e12:anneal=1000C/{v}" \
               --values 0s,10s,30s,60s,180s --L 60nm
```

| anneal | L_D | ΔR_p | V_t,lin (V) | SS | DIBL | I_on (µA/µm) | I_off (µA/µm) |
|---|---|---|---|---|---|---|---|
| none | 0 | 22.8 nm | 0.093 | 77.4 | 56.4 | 901 | 0.0317 |
| 10 s | 3.9 nm | 23.4 nm | 0.095 | 77.4 | 56.4 | 898 | 0.0297 |
| 30 s | 6.8 nm | 24.7 nm | 0.098 | 77.4 | 56.4 | 893 | 0.0265 |
| 60 s | 9.6 nm | 26.5 nm | 0.103 | 77.3 | 56.5 | 887 | 0.0232 |
| 180 s | 16.6 nm | 32.7 nm | 0.111 | 77.2 | 57.3 | 877 | 0.0184 |

The anneal spreads the peak: it drops a little at 50 nm and its tail reaches the surface,
so the channel is more heavily doped (V_t +19 mV, I_off −42 %, I_on −3 %). The stopper
itself is still there, so DIBL hardly moves. A long anneal turns a punch-through stopper
partly into a V_t implant.

![anneal time: profiles](docs/simulator/img/sweep_anneal_time_doping.png)

![anneal time: figures of merit](docs/simulator/img/sweep_anneal_time.png)

**Diffused source/drain.** `diffused_sd` adds an As erfc diffusion (1e20, 1000 °C / 5 min,
L_D 6.9 nm) under each side. On the 1e18 body it reaches 25 nm sideways under the gate, so at
L = 60 nm the metallurgical channel shrinks from 49 to 14 nm: V_t −0.14 V, SS 89 mV/dec,
DIBL 146 mV/V, I_off ×50. This is why real source/drain anneals are short (spike / RTA)
and junctions are kept shallow. The halo anneal (`annealed_halo`, 1000 °C / 10 s) changes
the figures of merit by under 1 %.

![diffused and annealed profiles](docs/simulator/img/compare_diffusion_doping.png)

### Delta layers, profiles from a file and combined types

**Delta layer** (stage 5): a sheet of dopant at one depth, e.g. a ground plane under the
channel. It is drawn as a Gaussian of width 1 nm (`width=` to change it); the grid refines
around it, so the dose is kept exactly.

```bash
pmmd-sim doping --dope delta:p:5e12:25nm --show                  # ground plane at 25 nm
pmmd-sim extract --dope delta:p:7.5e11:5nm --L 60nm              # V_t adjust as a sheet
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
pmmd-sim doping --dope file:p:sims.csv:background=1e15 --show         # remove the SIMS floor
pmmd-sim doping --dope file:p:tcad.txt:col=3:depth=um --show          # 3rd column, depth in µm
pmmd-sim doping --dope file:p:sims.csv:shift=-5nm:anneal=1000C/10s    # strip 5 nm, then anneal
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
`decks/profiles/sims_boron_punch_stop.csv` is a synthetic SIMS-like example (library type
`sims_punch_stop`); it is not a measurement.

**Combined types**: the best single fixes of the 60 nm study together:

| Type | Contents |
|---|---|
| `combo_short_channel` | shallow junctions (x_j 10 nm) + punch stop (3e18, 30–60 nm) + halo boxes |
| `combo_process` | the same from process steps: punch-stop and tilted halo implants, 1000 °C / 10 s |
| `combo_rf` | punch stop + halo boxes + 6 nm underlap |

```bash
pmmd-sim compare --types baseline,shallow_junction,punch_stop,halo_box,combo_short_channel,\
combo_process,combo_rf,delta_ground_plane,delta_vt_adjust,sims_punch_stop,implant_punch_stop_b \
  --set L=60nm -j 2 --show
```

| Type (L = 60 nm) | V_t,lin | SS | DIBL | I_on | I_off | I_on at equal I_off* | f_T |
|---|---|---|---|---|---|---|---|
| baseline | 0.016 | 77.2 | 75.6 | 1034 | 0.50 | 0 % | 216 |
| shallow_junction | 0.062 | 76.4 | 52.4 | 934 | 0.069 | −0.9 % | 213 |
| punch_stop | 0.044 | 77.8 | 56.9 | 966 | 0.136 | −0.8 % | 215 |
| halo_box | 0.059 | 76.9 | 67.2 | 966 | 0.115 | 0 % | 215 |
| **combo_short_channel** | 0.116 | 77.7 | **36.4** | 825 | 0.0090 | −2.4 % | 209 |
| **combo_process** | 0.160 | 77.9 | **36.1** | 767 | 0.0024 | −1.9 % | 209 |
| **combo_rf** | 0.077 | 78.0 | 53.6 | 832 | 0.047 | −10 % | **249** |
| delta_ground_plane | 0.095 | 79.3 | 43.4 | 867 | 0.021 | −2.1 % | 213 |
| delta_vt_adjust | 0.076 | 76.2 | 71.9 | 949 | 0.080 | +0.1 % | 215 |
| sims_punch_stop | 0.097 | 77.4 | 55.8 | 893 | 0.027 | −0.5 % | 214 |
| implant_punch_stop_b | 0.087 | 77.3 | 57.9 | 911 | 0.039 | −0.4 % | 214 |

\* against the pure V_t-shift types (vt implants, counter-doping, body doping) at the same I_off.

- The fixes add up: the combinations halve DIBL (76 → 36 mV/V) and cut I_off 50–200× for
  about 2 % of I_on at equal leakage.
- A 5e12 delta ground plane at 25 nm gives DIBL 43, close to the combinations, with one profile.
- A V_t-adjust dose as a sheet (`delta_vt_adjust`) acts like the box implant of the same dose.
- `sims_punch_stop` (the file profile) and `implant_punch_stop_b` agree within 2 mV/V in DIBL:
  the file path gives the same device as the analytic implant it was made from.
- `combo_rf` keeps the high f_T of the underlap (249 GHz) with DIBL 54.

![combined, delta and file profiles](docs/simulator/img/compare_combo_delta_file.png)

**A device that does not turn off.** When the current at the lowest V_GS (`--vg-min`,
default −0.3 V) is still above I_crit, `extract`, `design`, `sweep` and `compare` extend the
sweep down in 0.1 V steps, to `--vg-floor` (default −1.5 V) at most. If it is still on there,
the results are written, V_t, SS and DIBL are `nan`, a warning says why (punch-through or
no on-state), and the exit code is 3 (`compare`/`batch` show the status `no off-state`; a
sweep marks the points). A result with DIBL > 300 mV/V or I_on/I_off < 100 gets a
punch-through warning. Example: `light_body` at L = 60 nm turns off only at V_GS ≈ −0.9 V:
V_t,sat −0.88 V, DIBL 640 mV/V, SS 295 mV/dec, I_on/I_off 12.

### Fair comparison: I_on at equal I_off, and where the leakage flows

**I_on at a fixed I_off** (`--iso-ioff`, in µA/µm). Most doping changes move V_t, and a
higher V_t trades I_on for I_off, so raw I_on values compare V_t, not devices. In a process,
V_t is tuned at the end (gate work function or a V_t implant), which slides the transfer curve
along V_GS without changing its shape. pmmd-sim does the same:

    dV = V_GS where I_D,sat = target,   I_on,iso = I_D,sat(V_on + dV)

`dV` is the V_GS reading point; the V_t shift needed is −dV. The saturation sweep is extended
above V_on (up to 1 V) or below `--vg-min` (to `--vg-floor`) when the target needs it.

```bash
pmmd-sim extract --L 60nm --iso-ioff 1e-3                       # I_on at I_off = 1 nA/µm
pmmd-sim compare --types all --set L=60nm --set iso_ioff=1e-3 -j 2
pmmd-sim sweep --param L --values 200nm,100nm,60nm --iso-ioff 1e-3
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
| baseline | 1034 | 718 | −0.214 | 1.1 nm | 49.1 → 49.1 |
| vt_implant | 958 | 732 | −0.154 | 0.9 nm | 49.9 → 49.9 |
| heavy_body | 593 | **735** | +0.100 | 0.4 nm | 52.0 → 52.0 |
| shallow_junction | 934 | 729 | −0.141 | 0.8 nm | 49.1 → 49.1 |
| punch_stop | 966 | 720 | −0.168 | 0.9 nm | 49.1 → 49.1 |
| halo_box | 966 | 730 | −0.160 | 0.9 nm | 49.1 → 49.1 |
| combo_short_channel | 825 | 719 | −0.074 | 0.6 nm | 49.1 → 49.1 |
| combo_process | 767 | 723 | −0.030 | 0.5 nm | 49.6 → 49.6 |
| delta_ground_plane | 867 | 714 | −0.105 | 0.7 nm | 49.1 → 49.1 |
| sd_extensions | 1159 | **669** | −0.327 | 1.8 nm | 40.3 → 39.3 |
| diffused_sd | 1289 | **591** | −0.464 | 2.2 nm | 14.2 → 15.9 |
| light_body | 1409 | nan | — | **10.4 nm** | 45.6 → 45.6 |

- Raw I_on ranks heavy_body last (593) and diffused_sd first (1289). At equal leakage the
  order turns over: heavy_body is among the best (735), diffused_sd the worst (591, −18 %).
  The raw ranking only measured V_t.
- All well-behaved types are within ±3 % at equal leakage; the doping mostly sets V_t and
  short-channel immunity (DIBL), not current. Extensions and diffused S/D lose 7–18 %: their
  worse SS and DIBL cost more than their shorter channel gains.
- The leakage flows within ~1 nm of the surface in normal devices, deeper where the junctions
  spread (2 nm) and at 10 nm in the punched-through light body, which never reaches 1 nA/µm
  even at V_GS = −1.5 V.

![I_on against I_off at L = 60 nm](docs/simulator/img/compare_ion_ioff.png)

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
elsewhere. `pmmd-sim doping` prints the result, e.g. `grid: 91 x 77 nodes (+4 lines for the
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

Named doping recipes live in **`decks/doping_types.yaml`**. Each type has a description,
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
pmmd-sim compare --list                                    # the types in the library
pmmd-sim extract --doping-type vt_implant                  # use one type
pmmd-sim extract --doping-type light_body --Na 2e17        # command line wins over the type
pmmd-sim idvg --doping-type halo_box --dope uniform:p:5e17:surface:15nm   # type + custom profile
```

```mermaid
flowchart LR
    LIB["decks/doping_types.yaml<br/>named types"] --> T["--doping-type NAME"]
    CLI["command-line options<br/>(--Na, --xj, ...)"] --> M
    T --> M["device = defaults<br/>← type options<br/>← command-line options"]
    T --> P["profiles = type dope<br/>+ --dope (custom)"]
    M --> RUN["any command"]
    P --> RUN
    LIB --> CMP["pmmd-sim compare<br/>--types ... [--sweep P --values ...]"]
    CMP --> OUT["summary.csv, fom_compare.png<br/>sweep_compare.csv/png<br/>doping_compare.png, idvg_compare.png"]
```

**Compare all types in one run** (every figure of merit):
```bash
pmmd-sim compare --types all -j 2 --show
```
```
         variant  L_met  V_t,lin  V_t,sat     SS   DIBL   I_on      I_off   g_m,max  C_gg   f_T
        baseline  89.12   0.1166  0.09491  72.19  22.79  737.5   0.004731     1332  1.697 124.9
      vt_implant  89.85   0.1732   0.1527  72.24  21.63  663.9   0.000739     1308  1.685 123.5
      punch_stop  89.12   0.1336   0.1183  73.6   16.17  690.2   0.002449     1308  1.691 123.1
 retrograde_step  88.1    0.0456  0.02915  74.18  17.31  801.7    0.04058     1342  1.708 125.1
      light_body  85.63  -0.1432  -0.2156  75.48  76.24   1098      18.18     1413  1.739 129.3
      heavy_body  92.01    0.373   0.3625  78.75  11.06  371.4  2.467e-06     1126  1.608 111.5
   sd_extensions  80.2    0.1017  0.07335  72.23  29.84  789.8   0.009543     1369  1.717   127
        halo_box  89.12   0.1308   0.1103  72.62  21.58  710.1   0.002951     1317  1.694 123.7
       abrupt_sd  96.06   0.1213   0.1009  72.09  21.53  722.3   0.003899     1321  1.694 124.1
       graded_sd  80.15   0.1054  0.08043  72.25  26.26  771.5   0.007596     1355  1.708 126.2
        underlap  89.12   0.1166  0.09457  72.24   23.2  718.2   0.004795     1266  1.388 145.1
shallow_junction  89.12   0.1316   0.1149  72.51  17.59  693.2   0.002541     1298  1.685 122.6
```
(`summary.csv` has every column: also V_t from max g_m, SS in saturation, I_on/I_off and
g_m/I_D; units V, mV/dec, mV/V, µA/µm, µS/µm, fF/µm, GHz.)

![figures of merit of all doping types](docs/simulator/img/compare_fom.png)

**Compare types over a sweep** (every figure of merit against the parameter):
```bash
pmmd-sim compare --types baseline,vt_implant,punch_stop,halo_box,sd_extensions \
  --sweep L --values 200nm,100nm,60nm -j 2 --show
```
```
      variant  L (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)  I_on/I_off
------------------------------------------------------------------------------------------------------------------
     baseline     200       0.1725       0.1646         71.4        8.393         454.6      0.0004923   9.235e+05
     baseline     100       0.1166      0.09491        72.19        22.79         737.5       0.004731   1.559e+05
     baseline      60      0.01572      -0.0561        77.21         75.6          1034         0.5014        2062
   vt_implant     200       0.2289       0.2211        71.86        8.131         398.2       8.35e-05   4.769e+06
   vt_implant     100       0.1732       0.1527        72.24        21.63         663.9       0.000739   8.985e+05
   vt_implant      60      0.07094     0.002274        76.38        72.28         956.2        0.09356   1.022e+04
   punch_stop     200       0.1835       0.1765        72.77        7.407         425.8      0.0003763   1.132e+06
   punch_stop     100       0.1336       0.1183         73.6        16.17         690.2       0.002449   2.818e+05
   punch_stop      60      0.04499    -0.008546        77.84        56.36         963.2         0.1283        7505
     halo_box     200       0.1761       0.1676         71.6        8.935         445.1       0.000452   9.847e+05
     halo_box     100       0.1308       0.1103        72.62        21.58         710.1       0.002951   2.406e+05
     halo_box      60      0.05932     -0.00443        76.89         67.1         965.1          0.114        8468
sd_extensions     200       0.1696       0.1612        71.45        8.881         472.7      0.0005462   8.656e+05
sd_extensions     100       0.1017      0.07335        72.23        29.84         789.8       0.009543   8.276e+04
sd_extensions      60     -0.03776      -0.1468         81.5        114.8          1160          4.147       279.7
```
The halo pockets and the punch-through stopper reduce the V_t roll-off and DIBL at 60 nm
(DIBL 67 and 56 mV/V against 76); the extensions make the short device much worse (115 mV/V).

![doping types over an L sweep](docs/simulator/img/compare_sweep.png)

**Compare every design curve** (I_D–V_GS, I_D–V_DS, g_m, g_m/I_D, g_ds, C_gg, f_T):
```bash
pmmd-sim compare --types baseline,vt_implant,punch_stop,sd_extensions --command design -j 2 --show
```
```
      variant  V_t,lin   DIBL   I_on  g_m,max  g_m/I_D max   g_ds  gain g_m/g_ds  C_gg   C_gd    f_T
     baseline   0.1166  22.79  737.5     1332        32.22  53.19          25.04  1.697 0.2284  124.9
   vt_implant   0.1732  21.63  663.9     1308        32.19  49.29          26.53  1.685 0.2242  123.5
   punch_stop   0.1336  16.17  690.2     1308        31.45  39.26          33.31  1.691 0.2158  123.1
sd_extensions   0.1017  29.84  789.8     1369        32.21  63.32          21.63  1.717 0.2823    127
```
For analog design the punch-through stopper is the best of these: it lowers g_ds by 26 %
and raises the intrinsic gain from 25 to 33 V/V; the extensions give the most current but
the lowest gain and the largest C_gd.

![design curves of four doping types](docs/simulator/img/compare_design.png)

The colour is the doping type; in (a) and (b) the line style is V_DS (solid linear,
dashed saturation), in (c) and (f) it is V_GS. `idvd_compare.png`, `idvg_compare.png` and
`fom_compare.png` (with g_m/I_D, C_gg, g_ds and gain) are written as well.

**Compare only the doping** (no solve, a few seconds):
```bash
pmmd-sim compare --command doping --types all --group --show
pmmd-sim compare --command doping --types punch_stop,gauss_punch_stop,implant_counter_doping \
                 --relative-to baseline --cut-depth 45nm --show
pmmd-sim compare --command doping --types all --highlight diffused_sd --show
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
| `--cut-depth D`, `--ymax D` | depth of the lateral cut (c); depth axis limit |
| `--relative-to NAME`, `--highlight NAME`, `--abs`, `--group` | doping-plot views (above); all but `--group` work in `batch` too |

Types can also be used in `batch` decks (`doping_type: halo_box` in a variant, with your
own options and `dope` on top) and in the ADE state (`pmmd-sim ade set doping_type=vt_implant`;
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
| `sweep` | figures of merit versus one parameter | sweep.csv/png | 1 min/value |
| `maps` | 2D potential, electron density, surface potential | maps.png, fields.npz | 15 s |
| `profile` | band edge, charge, velocity, field along the channel | profile.csv/png | 20 s |
| `mueff` | effective mobility versus effective field | mueff.csv/png | 30 s |
| `ac` | capacitance matrix, Y-parameters, \|h21\|, f_T | ac.csv/png | 40 s |
| `rsd` | source/drain resistance (L-array) | rsd.csv/png | 40 s |
| `vsfit` | MIT virtual-source compact-model fit | vsfit.csv/png | 2 min |
| `ade` | ADE-style session (see [section 6](#6-ade-style-session)) | op/dc/ac csv, waveforms.png | 1 min |
| `compare` | compare doping types from the library, single runs or sweeps (see [Doping types](#doping-types-library-and-comparison)) | `summary.csv`, `fom_compare.png`, `sweep_compare.*` | types × command |
| `batch` | one command over the variants of a YAML deck (see [5.11](#511-batch-compare-doping-variants-from-a-yaml-deck)) | `summary.csv`, `*_compare.png` | variants × command |

\* default options, `--grid fast`, 2 cores.

### 5.1 `idvg`: transfer characteristics

```bash
pmmd-sim idvg --L 100nm --vgs 0:1:0.25 --vds 0.05,1.0 --out results/idvg
```
```
I_D-V_GS  |  L = 100 nm, t_ox = 2 nm, N_a = 1e+18 cm^-3, x_j = 20 nm, mu0 = 300 cm^2/Vs, ...
  V_DS = 0.05 V: 5 points in 2.0 s
  V_DS = 1 V: 5 points in 11.3 s

V_GS (V)  I_D @ 0.05 V (uA/um)  I_D @ 1 V (uA/um)
-------------------------------------------------
   0.000              0.002451           0.004731
   0.250                 4.409              8.485
   0.500                 56.39              152.5
   0.750                 119.2              418.4
   1.000                 181.5              737.5

results: results/idvg
log:     logs/pmmd-sim/idvg_20261213_152057_1e46bf19.log
```
![idvg](docs/simulator/img/idvg.png)

### 5.2 `idvd`: output characteristics

```bash
pmmd-sim idvd --L 100nm --vgs 0.6,1.0 --vds 0:1:0.25 --out results/idvd
```
```
V_DS (V)  I_D @ 0.6 V (uA/um)  I_D @ 1 V (uA/um)
------------------------------------------------
   0.000           -2.683e-09         -1.974e-09
   0.250                217.9              622.8
   0.500                232.2              704.9
   0.750                241.6              723.2
   1.000                249.7              737.5
```
![idvd](docs/simulator/img/idvd.png)

### 5.3 `extract`: figures of merit

```bash
pmmd-sim extract --out results/extract
```
```
                  quantity     value    unit
--------------------------------------------
V_t,lin (constant current)     0.117       V
V_t,sat (constant current)     0.095       V
     V_t (max g_m, linear)     0.252       V
               SS (linear)      72.2  mV/dec
           SS (saturation)      71.5  mV/dec
                      DIBL      22.8    mV/V
                      I_on     737.5   uA/um
                     I_off   0.00473   uA/um
              I_on / I_off  1.56e+05
      g_m,max (saturation)      1332   uS/um
  g_m/I_D max (saturation)      32.2     1/V
 C_gg at V_on (saturation)     1.697   fF/um
               f_T at V_on     124.9     GHz
```
![extract](docs/simulator/img/extract.png)

### 5.3b `design`: every design curve in one run

```bash
pmmd-sim design --out results/design --show                 # default device
pmmd-sim design --doping-type punch_stop --vgs-out 0.5,0.75,1.0
```
Runs the transfer curves (linear and saturation V_DS, with small-signal) and an output
family, and writes the figures of merit including **g_ds, r_o, intrinsic gain g_m/g_ds and
C_gd**:
```
         g_ds (saturation)     53.19    uS/um
                       r_o    0.0188  V*um/uA
   intrinsic gain g_m/g_ds        25      V/V
         C_gd (saturation)    0.2284    fF/um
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
pmmd-sim sweep --param L --values 200nm,100nm,60nm --out results/sweep
```
Sweepable: `L, tox, xj, Na, depth, lsd, ov, sd_sigma, dope, mu0, vsat, ecrit, T, phi_m, vbs` (`dope`: a `--dope` spec with `{v}`).
```
L (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)  I_on/I_off
---------------------------------------------------------------------------------------------------
   200        0.173        0.165         71.4          8.4         454.6       0.000492    9.23e+05
   100        0.117        0.095         72.2         22.8         737.5        0.00473    1.56e+05
    60        0.016       -0.056         77.2         75.6          1034          0.501    2.06e+03
```
Short-channel effects in one table: V_t roll-off, DIBL and I_off rise as L shrinks.

![sweep](docs/simulator/img/sweep.png)

### 5.5 `maps`: 2D fields at one bias

```bash
pmmd-sim maps --L 50nm --vgs 0 --vds 1.0 --out results/maps
```
```
                  quantity   value
----------------------------------
               I_D (uA/um)   4.477
barrier height psi_min (V)  0.4575
     barrier position (nm)    58.0
  Gummel iterations (last)      64
```
![maps](docs/simulator/img/maps.png)

### 5.6 `profile`: along the channel

```bash
pmmd-sim profile --L 100nm --vgs 1.0 --vds 0.05,1.0 --out results/profile
```
```
V_DS (V)  I_D (uA/um)  barrier E_c (eV)  at x (nm)  v_inj (cm/s)  v_max (cm/s)  peak |E_x| (V/cm)  at x (nm)
------------------------------------------------------------------------------------------------------------
    0.05        181.5           -0.0673       46.0      1.09e+06      1.62e+06           2.18e+04      138.0
       1        737.5           -0.0738       44.0      3.34e+06         1e+07           5.13e+05      136.0
  source/drain junctions at x = 40 and 140 nm
```
![profile](docs/simulator/img/profile.png)

### 5.7 `mueff`: effective mobility

```bash
pmmd-sim mueff --L 1um --vgs 0.6:1.2:0.2 --mobility full --out results/mueff
```
Sample (constant mobility, so μ_eff ≈ μ0 = 300):
```
V_GS (V)  I_D (uA/um)  N_inv (cm^-2)  E_eff (MV/cm)  mu_eff (cm^2/Vs)
---------------------------------------------------------------------
     0.6        2.752        2.8e+12          0.782             306.7
     0.8        4.763       4.88e+12          0.946             304.4
       1        6.835       7.04e+12          1.114             302.9
     1.2        8.936       9.24e+12          1.285             301.8
```
Use a long channel and a small V_DS. With `--mobility field` or `full` the curve falls with E_eff.

![mueff](docs/simulator/img/mueff.png)

### 5.8 `ac`: small-signal and f_T

```bash
pmmd-sim ac --L 100nm --vgs 0.4:1.0:0.3 --vds 1.0 --out results/ac
```
```
V_GS (V)  g_m (uS/um)  g_ds (uS/um)   C_gg   C_gs    C_gd  C_dg (fF/um)  f_T (GHz)
----------------------------------------------------------------------------------
     0.4        669.3         15.22  1.276  1.028  0.1985         0.447      89.16
     0.7         1151         36.23  1.581  1.349  0.2126        0.6562      127.4
       1         1344         51.24  1.705  1.468  0.2264        0.7424      139.3
  Y11 = jwC_gg, Y12 = -jwC_gd, Y21 = g_m - jwC_dg, Y22 = g_ds + jwC_dd;  f_T where |h21| = 1
```
![ac](docs/simulator/img/ac.png)

### 5.9 `rsd`: series resistance by the L-array method

```bash
pmmd-sim rsd --out results/rsd                  # lengths 60,80,100,150,200nm
```
```
  L = 60 nm: V_t = 0.180 V, R_tot = 325.6, 213.5, 160.1, 129 ohm um  (6 s)
  ...
V_ov (V)  r_ch (ohm um/nm)  R(L=0) (ohm um)
-------------------------------------------
    0.40             5.112            18.46
    0.60             3.334            12.77
    0.80             2.461            11.86
    1.00             1.947            11.76
  R_SD = 6.618 ohm um  (R_S = R_D = 3.309 ohm um),  dL = -2.21 nm
  for the virtual-source fit: pmmd-sim vsfit --rs 3.309 ...
```
![rsd](docs/simulator/img/rsd.png)

### 5.10 `vsfit`: virtual-source compact model

```bash
pmmd-sim vsfit --out results/vsfit              # or --rs 3.309 from rsd
```
```
parameter  value      unit      meaning                     compare with
---------  ---------  --------  --------------------------  -----------------------
vt0        0.3619     V         threshold at V_DS = 0
n0         1.137                subthreshold factor         SS / (ln10 V_T) = 1.213
delta      0.01644    V/V       DIBL                        DIBL = 0.0228
vx0        6.238e+06  cm/s      virtual-source velocity     v_sat = 1e+07
mu         468.8      cm^2/V s  apparent mobility           mu0 = 300 (constant)
rs         41.39      ohm um    series resistance per side  fitted
beta       2.481                saturation transition
cinv       1.742e-06  F/cm^2    inversion capacitance       dQ_inv/dV_GS (solver)
  fit error (rms): all 6.8 %, subthreshold 6.1 %, linear 6.2 %, saturation 7.1 %
```
![vsfit](docs/simulator/img/vsfit.png)

### 5.11 `batch`: compare doping variants from a YAML deck

Write the variants once in a YAML deck and run them all with one command:

```yaml
# decks/doping_variants.yaml
command: extract                 # doping | idvg | idvd | extract | profile | maps | mueff | ac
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
```

```bash
pmmd-sim batch decks/doping_variants.yaml --check            # validate, run nothing
pmmd-sim batch decks/doping_variants.yaml -j 2 --show        # run (2 in parallel) and compare
```
```
batch decks/doping_variants.yaml: pmmd-sim extract over 7 variant(s)
  baseline         --L=100nm --grid=fast
  vt_implant       --L=100nm --grid=fast --dope=uniform:p:5e17:surface:15nm
  ...
      variant  status  time (s)  L_gate (nm)  L_met (nm)  V_t,lin (V)  V_t,sat (V)  SS (mV/dec)  DIBL (mV/V)  I_on (uA/um)  I_off (uA/um)
-----------------------------------------------------------------------------------------------------------------------------------------
     baseline      ok        68          106       89.12       0.1166      0.09491        72.19        22.79         737.5       0.004731
   vt_implant      ok        74          106       89.85       0.1732       0.1527        72.24        21.63         663.9       0.000739
   punch_stop      ok       108          106       89.12       0.1336       0.1183         73.6        16.17         690.2       0.002449
    graded_sd      ok       106          106       80.15       0.1054      0.08043        72.25        26.26         771.5       0.007596
     underlap      ok       110           88       89.12       0.1166      0.09457        72.24         23.2         718.2       0.004795
sd_extensions      ok       108          106        80.2       0.1017      0.07335        72.23        29.84         789.8       0.009543
   light_body      ok        89          106       85.63      -0.1432      -0.2156        75.48        76.24          1098          18.18
```
The buried punch-through stopper cuts DIBL from 22.8 to 16.2 mV/V; the V_t implant raises
V_t by 57 mV and cuts I_off 6×; the extensions and the graded junctions shorten the channel.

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
pmmd-sim ade init                    # writes ade_state.yaml
pmmd-sim ade set L=60nm vds=0.8      # change design variables
pmmd-sim ade show                    # print the panel
pmmd-sim ade run --out results/ade   # run the enabled analyses
```
`ade run` with the default state:
```
 Results
#   Name      Expression                     Value       Unit   Spec            Pass/Fail
--  --------  -----------------------------  ----------  -----  --------------  ---------
1   Id        id                             737.5       uA/um  > 500           pass
2   gm        gm                             1343        uS/um
3   gds       gds                            51.24       uS/um
4   gm/Id     gm_id                          1.821       1/V
5   Av        gain                           26.21       V/V    > 20            pass
6   Vth       vth                            0.09492     V      range 0.05 0.3  pass
7   region    region                         saturation
8   Cgg       cgg                            1.705       fF/um
9   fT        ft                             125.4       GHz    > 100           pass
10  Cgd       cgd                            0.2264      fF/um
11  fT_h21    cross(H21, 1) / 1e9            140.6       GHz
12  gm_max    ymax(GM)                       1401        uS/um
13  Vt_cc     cross(ID, 0.1)                 0.09492     V
14  Ion/Ioff  value(ID, 1.2) / value(ID, 0)  2.143e+05

results: results/ade
specs:   all pass
```
![ade waveforms](docs/simulator/img/ade_waveforms.png)

Device variables in the state: `L, tox, Na, xj, mobility, vsat, T, vgs, vds, vbs`, and also
`body_type`, `depth`, `lsd`, `ov`, `sd_sigma` and `dope` (extra doping profiles, several
separated by `;`):

```bash
pmmd-sim ade set lsd=50nm ov=-6nm sd_sigma=6nm
pmmd-sim ade set "dope=uniform:p:5e17:surface:15nm; box:n:2e19:-inf,48nm,0,10nm:2nm"
pmmd-sim ade set dope=          # remove the extra profiles
```

---

## 7. Output files and run logs

```mermaid
flowchart LR
    RUN["pmmd-sim idvg ... --out results/idvg"] --> R["results/idvg/"]
    RUN --> L["logs/pmmd-sim/"]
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
pmmd-sim run 1e46bf19
command     pmmd-sim idvg --L 100nm --vgs 0:1:0.25 --vds 0.05,1.0 --out r/idvg
packages    pmmd 1.0.0 | numpy 2.5.3 | scipy 1.18.1 | matplotlib 3.11.2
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
pmmd-sim idvg --show                  # result plot + doping plot in matplotlib windows
pmmd-sim doping --dope ... --show     # doping plot only
export PMMD_SHOW=1                    # make --show the default
pmmd-sim idvg --no-show               # turn it off for one run
```
The windows support zoom, pan and save. Close them to end the command. If no window can
open (WSL without a display), the PNGs open in the system image viewer instead.
`--show` cannot be combined with `--no-plot`.

---

## 9. Typical workflows

**Short-channel study**
```bash
pmmd-sim sweep --param L --values 400nm,200nm,100nm,60nm,40nm
pmmd-sim maps --L 40nm --vgs 0 --vds 1.0        # see the barrier lowering
```

**Compare the doping types of the library**
```bash
pmmd-sim compare --types all -j 2 --show
pmmd-sim compare --types baseline,punch_stop --sweep L --values 200nm,100nm,60nm -j 2
```

**Doping study in one go**
```bash
cp decks/doping_variants.yaml my_deck.yaml     # edit the variants
pmmd-sim batch my_deck.yaml -j 2 --show
```

**Threshold tuning**
```bash
pmmd-sim extract --phi-m 4.15                                   # metal gate: +0.1 V
pmmd-sim extract --dope uniform:p:5e17:surface:15nm             # V_t implant
pmmd-sim sweep --param vbs --values 0,-0.5,-1                   # body effect
```

**Compact model**
```bash
pmmd-sim rsd --mobility doping            # R_SD = 2 R_S
pmmd-sim vsfit --mobility doping --rs <R_S from rsd>
```

**RF**
```bash
pmmd-sim ac --vgs 0.2:1.2:0.2 --vds 1.0
```

**Realistic mobility**
```bash
pmmd-sim extract --mobility full
pmmd-sim mueff --L 1um --mobility full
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
See [tb/README.md](tb/README.md) for the testbench cases and check types.

---

## 11. Troubleshooting

| Message or symptom | Cause | Fix |
|---|---|---|
| `warning: maximum depletion width ... use --depth 208nm` | light body doping, depletion reaches the bottom | add the suggested `--depth` |
| `warning: n-type body: ... cannot model a p-MOSFET` | `--body-type n`: the solver is electron-only | use `p` for meaningful results |
| `deep-off point(s) below the numerical current floor` | currents below ~1e-9 µA/µm at very negative V_GS | harmless: those points are left out of the extraction |
| bias point logged as WARNING (continuity error > 1 %) | poorly converged point | use `--grid normal`, a smaller voltage step |
| bias point split messages in the log | hard convergence, step was halved | nothing to do unless it fails after 4 levels |
| slow runs | `--grid fine`, many points | keep `--grid fast` while exploring (long channels are graded automatically) |
| `--show cannot be used with --no-plot` | conflicting options | drop one |
| `error: argument --dope: species must be 'n' or 'p'` (or similar) | wrong `--dope` format | `uniform:TYPE:CONC[:REGION]`, `box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]` or `gauss:TYPE:DOSE:RP:DRP[:X1,X2[:SIGX]]`, see [Doping](#4-doping) |
| `the grid cannot resolve a doping profile at y = ...` | a profile narrower than 0.25 nm | widen it (straggle or box size) |
| `gate overlap ov must be between -L/2 and lsd` | impossible geometry | keep -L/2 < ov < lsd, lsd >= 15 nm, sd-sigma > 0 |
