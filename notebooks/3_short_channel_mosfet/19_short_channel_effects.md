# Short-Channel Effects: 2D Electrostatics, DIBL, $`V_t`$ Roll-off, GIDL and FIBL

**Abstract.** When the gate length becomes comparable to the source/drain depletion widths, the lateral term $`\partial^2\phi/\partial x^2`$ in Poisson's equation can no longer be neglected. The source and drain then share control of the channel with the gate.

We solve the **2D nonlinear Poisson equation** for a planar n-MOSFET cross-section:

- finite volumes on a non-uniform grid, with Newton iteration
- n$`^{+}`$ source/drain with graded junctions, gate dielectric, gate, substrate and contacts
- in subthreshold, the electron quasi-Fermi level tied to the source before the barrier top and to the drain after it

From these solutions we obtain:

- equipotential maps for long (350 nm) and short (45 nm) devices
- the surface-potential (conduction-band) barrier and how it is lowered by short gate length (charge sharing / $`V_t`$ roll-off) and by drain bias (DIBL)
- $`V_t`$ roll-off and the DIBL coefficient versus $`L`$, compared with the quasi-2D natural-length model $`\Delta V_t\approx-[2(V_{bi}-2\phi_f)+V_{DS}](e^{-L/2\lambda}+2e^{-L/\lambda})`$ and with Yau's charge-sharing model
- subthreshold $`I_D`$–$`V_{GS}`$ curves showing the DIBL shift and swing degradation

We then compare natural lengths for planar, double-gate and gate-all-around devices, model GIDL by band-to-band tunnelling in the gate–drain overlap, and **compute FIBL** directly by replacing SiO$`_{2}`$ with a physically thicker high-$`\kappa`$ dielectric of the same EOT.

**Builds on:** Chapter 11 (Exact MOS Electrostatics) (1D Poisson), Chapter 16 (Subthreshold Conduction) (barrier-controlled current), Chapter 18 (Scaling Theory).

## Setup and the 2D Poisson solver

**Equation.** In the silicon, with Boltzmann statistics,

```math
\nabla\cdot(\varepsilon\nabla\psi)=-q\big(p-n+N_D-N_A\big),\qquad n=n_ie^{(\psi-\phi_n)/\phi_t},\quad p=n_ie^{-\psi/\phi_t}.
```

In the gate dielectric, $`\nabla\cdot(\varepsilon\nabla\psi)=0`$. Here $`\psi`$ is the intrinsic potential, with the body Fermi level at 0.

**Boundary conditions.**

- Gate (n$`^{+}`$-poly-like work function, $`E_F=E_c`$): $`\psi=V_G+E_g/2q`$.
- Ohmic source, drain and substrate: charge-neutral $`\psi`$ plus the contact voltage.
- Elsewhere: zero normal field.

**Electron quasi-Fermi level.** In subthreshold the current is tiny, so $`\phi_n`$ is flat on each side of the source barrier. It is 0 (source) before the barrier top and $`V_{DS}`$ (drain) after it. The barrier position is found self-consistently.

**Device.**

- $`N_A=10^{18}`$ cm$`^{-3}`$, $`t_{ox}=2`$ nm
- S/D $`10^{20}`$ cm$`^{-3}`$ with $`x_j=20`$ nm and 3 nm grading
- gate overlap 3 nm per side
- $`L`$ is the metallurgical channel length between the junctions

**Computed output.**

```
grid 161 x 73 = 11753 nodes; Newton iterations 1; 0.24 s
phi_f = 0.476 V, classical long-channel V_t = 0.242 V, W_dm = 35.1 nm, V_bi = 1.071 V, natural length lambda = 14.5 nm
```

## 2D potential profile: long vs short channel

**Long channel.** $`\partial F_x/\partial x\ll\partial F_y/\partial y`$ over most of the channel. The equipotentials are parallel to the surface, and the 1D MOS-capacitor model holds. Regions ① and ② near the junctions are negligible.

**Short channel.** The source and drain depletion regions bend the equipotentials across the whole channel. The 2D term matters everywhere, as the notes sketch with $`\phi_1`$–$`\phi_4`$.

![Short-Channel Effects: D potential profile: long vs short channel.](../../figures/short_channel_effects_01.png)

**Reading Figure 19.1.** Solid lines are equipotentials, dashed lines the metallurgical junctions, the red bar the gate, and ▼ the barrier top.

- **L = 350 nm:** the junction fields are confined near the ends, and the middle of the channel is flat and gate-controlled. Raising $`V_{DS}`$ only changes the drain end.
- **L = 45 nm:** the curved equipotentials of the source and drain meet in the middle. At $`V_{DS}=1`$ V the drain's contours reach toward the source and lower the barrier, and the barrier top moves toward the source.

## The source barrier: gate control, charge sharing and DIBL

The conduction-band edge along the surface is $`E_c(x)=-q\psi_s(x)+\text{const}`$. Electrons injected from the source must cross its maximum, i.e. the minimum of $`\psi_s`$. The subthreshold current is proportional to $`e^{-(\text{barrier})/\phi_t}`$.

**Quasi-2D (natural-length) model.** Integrating Poisson's equation over the depletion depth gives

```math
\frac{d^2\psi_s}{dx^2}=\frac{\psi_s-\psi_{s,LC}}{\lambda^2},\qquad\lambda=\sqrt{\frac{\varepsilon_{si}}{\varepsilon_{ox}}t_{ox}W_{dep}}.
```

The boundary conditions are the junction potentials at $`x=0`$ and $`x=L`$, and the solution is

```math
\psi_s(x)=\psi_{s,LC}+(\psi_S-\psi_{s,LC})\frac{\sinh\frac{L-x}\lambda}{\sinh\frac L\lambda}+(\psi_D-\psi_{s,LC})\frac{\sinh\frac x\lambda}{\sinh\frac L\lambda}.
```

We compare it with the 2D solution, using the long-channel $`\psi_{s,LC}`$ and the edge values from the 2D solver.

**Computed output.**

```
L =  350 nm: barrier psi_min = 0.2920 V (V_DS=0.05), 0.2920 V (V_DS=1); lowering vs long channel   0.0 mV (charge sharing), extra with V_DS   0.0 mV (DIBL)
L =  100 nm: barrier psi_min = 0.3081 V (V_DS=0.05), 0.3187 V (V_DS=1); lowering vs long channel  16.1 mV (charge sharing), extra with V_DS  10.6 mV (DIBL)
L =   45 nm: barrier psi_min = 0.4235 V (V_DS=0.05), 0.4813 V (V_DS=1); lowering vs long channel 131.5 mV (charge sharing), extra with V_DS  57.8 mV (DIBL)
```

![Short-Channel Effects: The source barrier: gate control, charge sharing and DIBL.](../../figures/short_channel_effects_02.png)

**Reading Figure 19.2.**

- **(a, b)** These reproduce the notes' lateral-profile sketch.
  - At 350 nm the barrier is flat and unaffected by $`V_{DS}`$.
  - At 100 nm it is slightly lowered.
  - At 45 nm it is lowered even at $`V_{DS}\approx0`$ (charge sharing, i.e. $`V_t`$ roll-off), and further at $`V_{DS}=1`$ V (DIBL). Its peak moves toward the source.
- **(c)** With $`\lambda=\sqrt{3t_{ox}W_{dm}}`$, the natural-length model captures the shape of the 2D barrier well. The sensitivity to $`\lambda`$ shows why it is the key design parameter.

## $`V_t`$ roll-off and DIBL vs channel length

**Threshold definition.** The subthreshold current is proportional to the electron sheet density at the top of the barrier, $`n_s(x_b)`$. We define $`V_t`$ as the gate voltage at which $`n_s(x_b)`$ equals its value in the long-channel device at the classical $`V_t`$ (constant-charge criterion). We solve this with secant iteration in $`\ln n_s`$.

**Analytic models.**

- **Natural length (Liu et al.):** $`\Delta V_t\approx-[2(V_{bi}-2\phi_f)+V_{DS}](e^{-L/2\lambda}+2e^{-L/\lambda})`$, with DIBL coefficient $`\eta=-\partial V_t/\partial V_{DS}\approx e^{-L/2\lambda}+2e^{-L/\lambda}`$.
- **Charge sharing (Yau):** $`\Delta V_t=-\frac{qN_AW_{dm}}{C_{ox}}\frac{x_j}{L}\Big[\sqrt{1+\frac{2W_{dm}}{x_j}}-1\Big]`$.

**Computed output.**

```
threshold criterion: n_s(barrier) = 8.894e+10 cm^-2 (long channel at V_t = 0.242 V)
computed in 53 s
  L (nm) | V_t (0.05 V) | V_t (1 V) | roll-off (mV) | DIBL (mV/V)
     30  |   -0.0764     |  -1.1868   |    -318.2     |  1168.9
     35  |   -0.0078     |  -0.3880   |    -249.6     |   400.2
     40  |   0.0383     |  -0.1279   |    -203.6     |   174.9
     45  |   0.0741     |  -0.0501   |    -167.7     |   130.7
     55  |   0.1277     |  0.0480   |    -114.1     |    83.9
     70  |   0.1757     |  0.1310   |     -66.1     |    47.0
     90  |   0.2100     |  0.1878   |     -31.8     |    23.4
    120  |   0.2300     |  0.2207   |     -11.8     |     9.7
    180  |   0.2387     |  0.2352   |      -3.2     |     3.7
    350  |   0.2418     |  0.2404   |       0.0     |     1.5
```

**Computed output.**

```
fitted effective natural length from 2D DIBL: 14.0 nm (analytic 14.5 nm)
L = 45 nm: 2D roll-off -168 mV, analytic -72 mV, Yau -163 mV; DIBL 2D 131 mV/V, analytic 302 mV/V
L = 90 nm: 2D roll-off -32 mV, analytic -12 mV, Yau -81 mV; DIBL 2D 23 mV/V, analytic 49 mV/V
```

![Short-Channel Effects: $`V_t`$ roll-off and DIBL vs channel length.](../../figures/short_channel_effects_03.png)

**Reading Figure 19.3.**

- **(a)** $`V_t`$ is flat down to about 150 nm, then rolls off steeply: −32 mV at 90 nm and −168 mV at 45 nm. $`V_{DS}=1`$ V adds a further shift (DIBL).
- **Comparison with the analytic models:**
  - The natural-length model (with $`\lambda=\sqrt{3t_{ox}W_{dm}}`$ = 14.5 nm) has the exponential form but underestimates the roll-off (−72 mV at 45 nm).
  - Yau's charge-sharing model happens to match at 45 nm (−163 mV) but overestimates at 90 nm (−81 mV), because it decays only as $`1/L`$.
- **(b, c)** DIBL falls exponentially with $`L`$: 131 mV/V at 45 nm, 47 at 70 nm, 10 at 120 nm.
  - At 30 nm it exceeds 1 V/V. The source and drain depletion regions have effectively merged (punch-through), and the gate has lost control.
  - DIBL drops below 100 mV/V at about $`L\approx50`$ nm, roughly $`3.5\lambda`$ here.
- A fit of the 2D DIBL over 40–120 nm to $`e^{-L/2\lambda_{eff}}`$ gives **$`\lambda_{eff}`$ = 14.0 nm, almost exactly the analytic $`\sqrt{3t_{ox}W_{dm}}`$ = 14.5 nm**. The natural-length model gets the decay length right.
- Its prefactor is about 2$`\times`$ too large: 302 vs 131 mV/V at 45 nm. The model simplifies the junction boundary conditions, so in practice the prefactor and roll-off magnitude are calibrated.
- The 1–4 mV/V residual at $`L\geq180`$ nm is a numerical floor (grid and quasi-Fermi-level approximation), not physics.
- The design rule stands: keep $`L\gtrsim4`$–$`5\lambda`$, and shrink $`\lambda`$ with thinner oxides, thinner bodies and more gates.

## Subthreshold $`I_D`$–$`V_{GS}`$: DIBL shift and swing degradation

In subthreshold, the current is diffusion over the barrier. We estimate it from the barrier-top sheet density (Chapter 16 (Subthreshold Conduction)):

```math
I_D\approx qW\frac{D_n}{L}\,n_s(x_b)\big(1-e^{-V_{DS}/\phi_t}\big),\qquad D_n=\mu\phi_t,\ \mu=300\ \text{cm}^2/\text{Vs},\ W=1\ \mu\text{m}.
```

This is valid below about $`V_t`$, which is the region where short-channel effects set the leakage.

We also add the GIDL tail (§7) as an illustrative component, so the curves resemble the notes' sketch.

**Computed output.**

```
subthreshold swing (mV/dec):
   L = 350 nm, V_DS = 0.05: SS = 74.3
   L = 350 nm, V_DS = 1.0: SS = 74.3
   L = 90 nm, V_DS = 0.05: SS = 72.9
   L = 90 nm, V_DS = 1.0: SS = 72.2
   L = 45 nm, V_DS = 0.05: SS = 88.4
   L = 45 nm, V_DS = 1.0: SS = 112.2
```

![Short-Channel Effects: Subthreshold $`I_D`$–$`V_{GS}`$: DIBL shift and swing degradation.](../../figures/short_channel_effects_04.png)

**Reading Figure 19.4.**

- **(a)** For 350 nm the curves for $`V_{DS}`$ = 0.05 and 1 V coincide; the extra drain voltage only removes the back-diffusion factor.
- For 45 nm, $`V_{DS}=1`$ V shifts the curve left (DIBL), and the whole curve sits left of the long-channel one ($`V_t`$ roll-off).
- The **swing degrades** for short channels: 74 mV/dec at 350 nm, but 88 mV/dec at 45 nm with $`V_{DS}`$ = 0.05 V and 112 mV/dec at 1 V. The gate controls a smaller share of the barrier.
- **(b)** Adding band-to-band tunnelling in the gate–drain overlap produces the "hook" at negative $`V_{GS}`$. Lowering $`V_G`$ further cannot reduce the off-current, as in the notes' sketch.

## Natural length and device architecture

The natural length depends on how many gates surround the channel:

| Architecture | $`\lambda`$ |
|---|---|
| Planar bulk | $`\sqrt{\frac{\varepsilon_{si}}{\varepsilon_{ox}}t_{ox}W_{dm}}`$ |
| Double gate / FinFET (2 gates) | $`\sqrt{\frac{\varepsilon_{si}}{2\varepsilon_{ox}}t_{si}t_{ox}}`$ |
| Gate-all-around, nanowire of diameter $`d`$ (Auth & Plummer) | $`\sqrt{\frac{2\varepsilon_{si}d^2\ln(1+2t_{ox}/d)+\varepsilon_{ox}d^2}{16\varepsilon_{ox}}}`$ |

With $`\eta\approx e^{-L/2\lambda}`$, keeping DIBL below about 100 mV/V requires $`L\gtrsim2\lambda\ln10\approx4.6\lambda`$.

![Short-Channel Effects: Natural length and device architecture.](../../figures/short_channel_effects_05.png)

**Reading Figure 19.5.**

- A planar device cannot get its natural length much below about 5–8 nm, because $`W_{dm}`$ shrinks only slowly with doping.
- Thin-body double-gate devices (FinFET) and gate-all-around nanowires reach 2–4 nm. That allows gate lengths of roughly 10–20 nm with acceptable DIBL.

This is the electrostatic reason for the transition from planar to FinFET (about 22 nm node) and then to gate-all-around nanosheets.

## Gate-induced drain leakage (GIDL)

The gate always overlaps the drain slightly ($`L_g>L_{ch}`$). With the gate low and the drain high, the overlap region sees a large voltage $`V_{DG}`$ across the thin oxide. The resulting vertical field in the drain surface is approximately (Chan et al.)

```math
F_s\approx\frac{V_{DG}-1.2\ \text{V}}{3\,t_{ox}}
```

where 1.2 V $`\approx`$ the band bending needed for band-to-band tunnelling ($`\gtrsim E_g`$) and 3 $`\approx`$ $`\varepsilon_{si}/\varepsilon_{ox}`$.

Electrons tunnel from the valence band to the conduction band (Kane):

```math
J_{GIDL}\propto F_s^2\exp(-B/F_s),\qquad B\approx2\times10^7\ \text{V/cm}.
```

- The electrons go to the drain, adding to $`I_D`$.
- The holes go to the body (substrate current).

**Computed output.**

```
t_ox = 1.5 nm, V_DG = 2 V: F = 1.78 MV/cm, exp(-B/F) = 7.41e-06
t_ox = 3 nm, V_DG = 2 V: F = 0.89 MV/cm, exp(-B/F) = 5.49e-11
```

![Short-Channel Effects: Gate-induced drain leakage (GIDL).](../../figures/short_channel_effects_06.png)

**Reading Figure 19.6.** The GIDL current depends on $`V_{DG}`$, not $`V_{GS}`$, and it rises extremely steeply with the overlap field. Halving the oxide thickness raises it by many orders of magnitude at the same bias. GIDL therefore sets an off-current floor in thin-oxide, high-voltage and DRAM devices.

Mitigations:

- graded or lightly doped drain extensions (LDD), which reduce the surface field;
- limiting the gate–drain overlap;
- avoiding strongly negative gate bias.

## Fringe-induced barrier lowering (FIBL)

A high-$`\kappa`$ dielectric gives the same capacitance ($`C=\varepsilon/t`$) as a thinner SiO$`_{2}`$ layer, so its physical thickness is $`t_{phys}=\text{EOT}\cdot\kappa/3.9`$. For HfO$`_{2}`$ ($`\kappa`$ $`\approx`$ 25) at EOT = 2 nm, that is about 13 nm. The thick, high-permittivity layer lets the drain's field fringe through the dielectric (and the spacers) back into the channel near the source, lowering the barrier.

We compute this directly with the 2D solver. The gate dielectric, which also covers the source/drain regions like a spacer, is replaced by a layer of permittivity $`\kappa`$ and thickness EOT$`\cdot\kappa`$/3.9 at fixed EOT = 2 nm. We then extract $`V_t`$ and DIBL.

**Computed output.**

```
computed in 18 s
  kappa | t_phys (nm) | V_t(0.05) | V_t(1.0) | DIBL (mV/V)
    3.9 |      2.0    |  0.0741  |  -0.0501 |   130.7
    7.5 |      3.8    |  0.0798  |  -0.0531 |   139.9
   15.0 |      7.7    |  0.0758  |  -0.0718 |   155.4
   25.0 |     12.8    |  0.0603  |  -0.1208 |   190.6
   40.0 |     20.5    |  0.0270  |  -0.2329 |   273.5
```

![Short-Channel Effects: Fringe-induced barrier lowering (FIBL).](../../figures/short_channel_effects_07.png)

**Reading Figure 19.7.**

- **(a)** At fixed EOT, so with the same long-channel gate capacitance, a physically thicker high-$`\kappa`$ dielectric increases DIBL: 131 mV/V for SiO$`_{2}`$, 191 mV/V for $`\kappa`$ = 25 (12.8 nm) and 274 mV/V for $`\kappa`$ = 40. It also lowers $`V_t`$. That is FIBL, computed here from first principles.
- **(b)** The equipotentials from the drain spread laterally through the thick dielectric and re-enter the channel closer to the source.
- Mitigations: a thin low-$`\kappa`$ interfacial layer under the high-$`\kappa`$, low-$`\kappa`$ spacers, and keeping $`t_{phys}`$ small compared with $`L`$.
- This calculation is a *planar* device, which shows that FIBL is not limited to 3D structures.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | 2D profile | Poisson in 2D; long channel ignores regions ①, ② | Correct (Figure 19.1). Quantified by the natural length $`\lambda`$: the end regions extend about $`\lambda`$ into the channel. |
| 2 | DIBL, lower-left band diagram | "DIBL" drawn at $`V_{DS}=0`$ | At $`V_{DS}=0`$ the lowering is charge sharing / $`V_t`$ roll-off. DIBL is the extra lowering with $`V_{DS}`$ (Figure 19.2b). |
| 3 | DIBL, 45 vs 350 nm sketch | Barrier lowered for short $`L`$ | Correct; reproduced quantitatively (Figure 19.2). |
| 4 | log $`I_D`$ sketch | Curves shifted left by DIBL | Correct. Short channels also show degraded subthreshold swing (Figure 19.4). |
| 5 | GIDL | BTBT in the gate–drain overlap; $`L_g>L_{ch}`$ | Correct. Depends on $`V_{DG}`$; field $`\approx(V_{DG}-1.2)/3t_{ox}`$; strongly $`t_{ox}`$-dependent (Figure 19.6). |
| 6 | $`V_t`$ roll-off | "$`V_t`$ lowering due to scaling" | It is the $`L`$-dependence of $`V_t`$ at fixed process (charge sharing / 2D electrostatics, Figure 19.3). Halo implants can partly reverse it (reverse SCE). |
| 7 | FIBL | "only in 3D devices" | FIBL arises from physically thick high-$`\kappa`$ gate dielectrics and spacers. It occurs in planar devices too (computed in Figure 19.7). It matters in FinFET/GAA, but is not exclusive to them. |
| 8 | Not covered | — | Velocity saturation, hot-carrier injection, mobility degradation, series resistance and punch-through (the extreme of DIBL). |

**Model limitations.**

- Boltzmann statistics, no quantum confinement.
- Subthreshold quasi-Fermi-level approximation (valid below $`V_t`$).
- Abrupt-ish graded junctions, no halo doping.
- Current estimated from the barrier-top density.
- The GIDL prefactor is illustrative.

## Conclusions

1. The 2D Poisson solution shows directly how the source and drain take over channel control once $`L`$ approaches a few natural lengths $`\lambda=\sqrt{(\varepsilon_{si}/\varepsilon_{ox})t_{ox}W_{dm}}`$.
2. The source barrier is lowered by short $`L`$ even at $`V_{DS}\approx0`$ ($`V_t`$ roll-off) and further by $`V_{DS}`$ (DIBL). Both grow as $`e^{-L/2\lambda}`$: the 2D results give $`\lambda_{eff}`$ = 14.0 nm against the analytic 14.5 nm. The subthreshold swing degrades too (74 $`\rightarrow`$ 112 mV/dec).
3. Keeping DIBL below about 100 mV/V needs $`L\gtrsim4`$–$`5\lambda`$. Thin bodies and multiple gates (FinFET, GAA) shrink $`\lambda`$ to a few nanometres, which is the electrostatic driver of modern device architecture.
4. GIDL (band-to-band tunnelling in the overlap) adds a $`V_{DG}`$-controlled leakage floor that grows steeply as $`t_{ox}`$ shrinks.
5. Physically thick high-$`\kappa`$ dielectrics allow drain fields to fringe into the channel (FIBL), raising DIBL even at fixed EOT, in planar as well as 3D devices.

**Possible extensions:** halo doping and reverse short-channel effect; full drift-diffusion 2D simulation (current continuity) for above-threshold DIBL and output conductance; quantum confinement in thin bodies; FinFET 3D Poisson; punch-through current; statistical $`V_t`$ variability from roll-off slope $`\times`$ $`L`$ variation.
