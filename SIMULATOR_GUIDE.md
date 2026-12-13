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
4. [Doping](#4-doping)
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

Two formats:
- `--dope uniform:TYPE:CONC[:REGION]`: constant doping with sharp edges.
- `--dope box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]`: a rectangle with error-function edges of
  width SIGMA (default 0, sharp). Use `-inf` or `inf` for an open edge.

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

(a) net doping map with the junction line, (b) vertical cut at the channel centre,
(c) lateral cut at the surface. Every command writes this `doping.png` and `doping.csv`.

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
  channel: gate length 106 nm (L + 2 x overlap), S/D edges 100 nm apart (L), metallurgical length 80.2 nm
```
![graded box extensions](docs/simulator/img/doping_box.png)

Panel (c) shades the gate and gives the gate length and the metallurgical length (distance
between the junctions at the surface).

The built-in source/drain has three geometry options, also sweepable:

| Option | Effect (L = 100 nm) |
|---|---|
| `--sd-sigma` 1 / 3 / 6 nm | more graded junction: L_met 96 / 89 / 80 nm, V_t,lin 0.121 / 0.117 / 0.105 V, DIBL 21.5 / 22.8 / 26.3 mV/V |
| `--ov -6nm` (underlap) | junction edge left ungated: I_on 718 instead of 737 µA/µm |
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

---

## 5. Commands with sample output

| Command | What it does | Main outputs | Time* |
|---|---|---|---|
| `doping` | doping profile only, no solve | doping.csv/png | 2 s |
| `idvg` | transfer curves I_D-V_GS | idvg.csv/png, small_signal_*.csv | 15 s |
| `idvd` | output curves I_D-V_DS | idvd.csv/png, gds.csv | 25 s |
| `extract` | V_t, SS, DIBL, I_on, I_off, g_m, C_gg, f_T | figures_of_merit.csv, extract.png | 55 s |
| `sweep` | figures of merit versus one parameter | sweep.csv/png | 1 min/value |
| `maps` | 2D potential, electron density, surface potential | maps.png, fields.npz | 15 s |
| `profile` | band edge, charge, velocity, field along the channel | profile.csv/png | 20 s |
| `mueff` | effective mobility versus effective field | mueff.csv/png | 30 s |
| `ac` | capacitance matrix, Y-parameters, \|h21\|, f_T | ac.csv/png | 40 s |
| `rsd` | source/drain resistance (L-array) | rsd.csv/png | 40 s |
| `vsfit` | MIT virtual-source compact-model fit | vsfit.csv/png | 2 min |
| `ade` | ADE-style session (see [section 6](#6-ade-style-session)) | op/dc/ac csv, waveforms.png | 1 min |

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

### 5.4 `sweep`: one parameter at a time

```bash
pmmd-sim sweep --param L --values 200nm,100nm,60nm --out results/sweep
```
Sweepable: `L, tox, xj, Na, depth, lsd, ov, sd_sigma, mu0, vsat, ecrit, T, phi_m, vbs`.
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
`body_type`, `depth`, `lsd`, `ov` and `sd_sigma`.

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
| slow runs | `--grid fine`, long channels, many points | keep `--grid fast` while exploring |
| `--show cannot be used with --no-plot` | conflicting options | drop one |
| `error: argument --dope: species must be 'n' or 'p'` (or similar) | wrong `--dope` format | `uniform:TYPE:CONC[:REGION]` or `box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]`, see [Doping](#4-doping) |
| `gate overlap ov must be between -L/2 and lsd` | impossible geometry | keep -L/2 < ov < lsd, lsd >= 15 nm, sd-sigma > 0 |
