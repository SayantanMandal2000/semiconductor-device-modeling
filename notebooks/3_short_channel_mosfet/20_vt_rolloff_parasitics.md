# $`V_t`$ Roll-off, Parasitic Resistance and Capacitance, Parasitic BJT and CMOS Latch-up

**Abstract.** This notebook works through the five topics of the notes.

1. **Yau's charge-sharing model of $`V_t`$ roll-off.** The gate controls only a trapezoid of the depletion charge, with the rest terminated by the source and drain junctions:

```math
L'=L-2r_j\Big[\sqrt{1+2W_{dm}/r_j}-1\Big],\qquad\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{L}\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big).
```

We test it, and each of the notes' "engineering insights", against a **2D nonlinear Poisson solver**. The trends in $`L`$, $`r_j`$ and $`t_{ox}`$ are confirmed. The doping trend comes out **opposite** to the Yau prediction in bulk devices: heavier doping *reduces* roll-off in the 2D solution, which is why halos are used. Halo pockets also produce a *reverse* short-channel effect.

2. **Parasitic source/drain resistance.** We verify the notes' exact result $`R_{tot}=R_{par}+R_{ch}`$ with $`R_{ch}=L/\big(\mu C_{ox}W[V_{GS}-V_t-\frac m2V_{DS}]\big)`$, valid when $`R_S=R_D`$ because the body-effect and drain terms cancel. We also derive the transconductance degradation $`g_m/(1+mg_mR_S)`$.
3. **Parasitic (overlap and fringe) capacitance.** We compute its share of $`C_{gg}`$ versus $`L`$ and its effect on $`f_T`$.
4. **The parasitic lateral NPN**, with gain $`\beta\propto1/L`$, triggered by impact-ionization body current.
5. **CMOS latch-up.** We use a loop-gain model of the PNPN (SCR) structure with well and substrate shunt resistances, which shows why well/substrate taps and guard rings prevent it.

**Builds on:** Chapter 19 (Short-Channel Effects) (2D Poisson solver), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 17 (MOSFET Intrinsic Capacitances).

## Setup and 2D Poisson solver

This is the same solver as in Chapter 19 (Short-Channel Effects): a finite-volume, nonlinear Poisson equation with Newton iteration for a planar n-MOSFET cross-section. The electron quasi-Fermi level is tied to the source before the barrier top and to the drain after it, which is valid in subthreshold.

$`V_t`$ is extracted with a constant-charge criterion: the electron sheet density at the barrier top equals its value in the 350 nm device of the same process at the classical long-channel $`V_t`$.

**Computed output.**

```
classical V_t: N_a=3e17: 0.058 V, 1e18: 0.242 V, 3e18: 0.525 V
```

## Yau's charge-sharing model: derivation

In a long channel the gate supports the whole depletion charge $`Q_{dm}=qN_aW_{dm}`$ per unit area. Near the source and drain, the curved junction depletion regions already contain part of that charge: its field lines end on the n$`^{+}`$ junctions, not on the gate. Yau's model treats the gate-controlled region as a **trapezoid**, with top width $`L`$ and bottom width $`L'`$:

```math
\text{gate-controlled area}=\tfrac12(L+L')W_{dm},\qquad\text{total}=LW_{dm},\qquad\text{shared}=LW_{dm}\Big[1-\frac{L+L'}{2L}\Big].
```

**Geometry.**

- The junction is a cylinder of radius $`r_j`$ centred at A, the junction edge at the surface.
- Its depletion edge is at radius $`r_j+W_{dm}`$, assuming the junction depletion width equals $`W_{dm}`$.
- C is the point where the depletion edge reaches depth $`W_{dm}`$.

Then

```math
AB=\sqrt{(r_j+W_{dm})^2-W_{dm}^2},\qquad DB=AB-r_j=\frac{L-L'}2
```

```math
\Rightarrow\ \boxed{L'=L-2r_j\Big[\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big]}
```

**Threshold.** In $`V_t=V_{fb}+2\phi_f+|Q_{dm}|/C_{ox}`$, only the gate-controlled fraction $`(L+L')/2L`$ of $`Q_{dm}`$ counts:

```math
\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\Big(1-\frac{L+L'}{2L}\Big)=\boxed{-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{L}\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big)}
```

**Physical meaning.** Part of the depletion charge the gate would normally have to balance is "borrowed" by the source and drain. The gate therefore reaches inversion at a lower voltage. The effect scales as $`r_j/L`$: deep junctions and short channels share more charge.

**Computed output.**

```
W_dm(1e18) = 35.1 nm; Q_dm/C_ox = 0.326 V
L = 45 nm: L' = 0.1 nm, Yau Delta V_t = -162.6 mV (r_j = 20 nm)
L = 90 nm: L' = 45.1 nm, Yau Delta V_t = -81.3 mV (r_j = 20 nm)
L = 180 nm: L' = 135.1 nm, Yau Delta V_t = -40.7 mV (r_j = 20 nm)
```

![V_t Roll-off and Parasitics: Yau's charge-sharing model: derivation.](../../figures/vt_rolloff_parasitics_01.png)

**Reading Figure 20.1.**

- **(a)** The trapezoid drawn to scale for $`L=80`$ nm.
- **(b)** When $`L'`$ shrinks toward zero the trapezoid becomes a triangle; for shorter channels $`L'<0`$ and the model loses its geometric meaning. Deep junctions reach that limit at longer $`L`$.
- **(c)** In Yau's model the roll-off falls off as $`1/L`$, in proportion to $`r_j`$ (for $`r_j\gg W_{dm}`$).

## Yau vs 2D Poisson: $`L`$, $`r_j`$, $`t_{ox}`$

We test three of the notes' engineering insights quantitatively:

1. $`L\uparrow`$
2. $`C_{ox}\uparrow`$ (thinner $`t_{ox}`$ or high-$`\kappa`$)
3. $`r_j\downarrow`$ (shallow extensions)

We compute $`V_t(L)`$ with the 2D solver for junction depths of 10, 20 and 40 nm, and for $`t_{ox}`$ of 2 and 4 nm.

**Computed output.**

```
2D sweeps: 89 s
  L (nm) | x_j=10: 2D / Yau (mV) | x_j=20: 2D / Yau (mV) | x_j=40: 2D / Yau (mV)
     35  |  -161.3 /  -170.4     |  -249.6 /  -209.1     |  -325.2 /  -245.5    
     45  |  -100.7 /  -132.6     |  -167.7 /  -162.6     |  -228.2 /  -191.0    
     60  |   -53.9 /   -99.4     |   -94.5 /  -122.0     |  -144.6 /  -143.2    
     80  |   -27.0 /   -74.6     |   -44.9 /   -91.5     |   -74.2 /  -107.4    
    120  |    -9.1 /   -49.7     |   -11.8 /   -61.0     |   -20.0 /   -71.6    
    200  |    -4.0 /   -29.8     |    -2.3 /   -36.6     |    -3.2 /   -43.0    
t_ox = 4 nm (x_j 20): 35 nm: -466 mV, 45 nm: -320 mV, 60 nm: -183 mV, 80 nm: -90 mV, 120 nm: -25 mV, 200 nm: -5 mV
```

![V_t Roll-off and Parasitics: Yau vs 2D Poisson: $`L`$, $`r_j`$, $`t_{ox}`$.](../../figures/vt_rolloff_parasitics_02.png)

**Reading Figure 20.2.** The 2D solution confirms the notes' insights 1, 2 and 4:

- longer $`L`$, thinner $`t_{ox}`$ and shallower junctions all reduce roll-off;
- the ranking by junction depth is the same as Yau's.

Quantitatively, Yau's $`1/L`$ law decays too slowly compared with the exponential ($`e^{-L/2\lambda}`$) decay of the 2D solution. It overestimates roll-off at long $`L`$ and becomes unreliable at very short $`L`$, where barrier lowering dominates charge sharing. It remains a useful first-order design formula in the intermediate range.

## The doping paradox and halo implants

The notes' insight 3 is "$`N_a\downarrow`$" (low-doped or undoped substrate, FDSOI). Within Yau's model, $`\Delta V_t\propto\sqrt{N_a}\cdot\big(\sqrt{1+2W_{dm}/r_j}-1\big)`$, which does increase with $`N_a`$.

The 2D electrostatics say the opposite for a **bulk** device. Lighter doping gives a wider $`W_{dm}`$ and a longer natural length $`\lambda=\sqrt{3t_{ox}W_{dm}}`$, so the source/drain potentials penetrate further, and in the limit punch-through occurs. This is why bulk technologies used **heavier** channel doping and, more selectively, **halo (pocket) implants**: p-type pockets around the source/drain edges that locally raise $`N_a`$ where charge sharing happens. Halos can even make $`V_t`$ *rise* at moderate $`L`$ (the reverse short-channel effect).

"Undoped" works in **FDSOI or FinFETs**. There the depletion depth is limited by the thin silicon body $`t_{si}`$, not by doping, and $`\lambda=\sqrt{\varepsilon_{si}t_{si}t_{ox}/\varepsilon_{ox}}`$ is small.

**Computed output.**

```
2D sweeps: 126 s
  L (nm) | N_a=3e+17: 2D / Yau (mV) | N_a=1e+18: 2D / Yau (mV) | N_a=3e+18: 2D / Yau (mV)
     35  |  -296.3 /  -165.8        |  -249.6 /  -209.1        |  -232.2 /  -251.0       
     45  |  -169.8 /  -128.9        |  -167.7 /  -162.6        |  -131.1 /  -195.3       
     60  |  -101.6 /   -96.7        |   -94.5 /  -122.0        |   -54.6 /  -146.4       
     80  |   -58.0 /   -72.5        |   -44.9 /   -91.5        |   -20.9 /  -109.8       
    120  |   -21.7 /   -48.3        |   -11.8 /   -61.0        |    -1.2 /   -73.2       
    200  |    -3.9 /   -29.0        |    -2.3 /   -36.6        |     0.9 /   -43.9       

absolute V_t (V) with halo pockets (N_a = 1e18):
  L (nm) | halo 0e+00 | halo 5e+18 | halo 1e+19 | halo 2e+19
     35  |   -0.008    |   0.122    |   0.247    |   0.490   
     45  |   0.074    |   0.156    |   0.243    |   0.438   
     60  |   0.147    |   0.189    |   0.246    |   0.415   
     80  |   0.197    |   0.214    |   0.248    |   0.409   
    120  |   0.230    |   0.234    |   0.248    |   0.408   
    200  |   0.239    |   0.240    |   0.248    |   0.408   
    350  |   0.242    |   0.243    |   0.248    |   0.408
```

![V_t Roll-off and Parasitics: The doping paradox and halo implants.](../../figures/vt_rolloff_parasitics_03.png)

**Reading Figure 20.3.**

- **(a)** For a bulk device the 2D roll-off is *largest at the lowest doping*. The source/drain potentials penetrate further, and $`3\times10^{17}`$ cm$`^{-3}`$ is close to punch-through at 35–45 nm.
- Yau's model predicts the reverse ordering, because it counts only the shared depletion charge (which grows with $`N_a`$) and ignores the 2D barrier lowering (which shrinks with $`N_a`$).
- **(b)** Halo pockets raise the local doping just inside the channel edges, where charge sharing and barrier lowering act:
  - a moderate dose ($`5\times10^{18}`$) reduces the roll-off;
  - $`10^{19}`$ almost exactly cancels it, with $`V_t`$ flat to within a few mV down to 35 nm;
  - $`2\times10^{19}`$ over-compensates, so $`V_t`$ *rises* as $`L`$ shrinks (0.41 $`\rightarrow`$ 0.49 V): the **reverse short-channel effect**. The pockets also raise the long-channel $`V_t`$, because they sit at the ends of every channel.
- The dose must be tuned for the target $`L`$. Process variation in $`L`$ then still shifts $`V_t`$.

Halos were the main bulk-CMOS tool against $`V_t`$ roll-off from about 250 nm to 32 nm. They come at the price of higher junction capacitance, band-to-band leakage and random-dopant variability.

## Drain-bias extension of the charge-sharing model

The notes' Yau formula uses the same depletion width $`W_{dm}`$ at both junctions. With drain bias, the drain junction depletes further:

```math
W_S=\sqrt{\frac{2\varepsilon_{si}V_{bi}}{qN_a}},\qquad W_D=\sqrt{\frac{2\varepsilon_{si}(V_{bi}+V_{DS})}{qN_a}}
```

```math
\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{2L}\Big[\Big(\sqrt{1+\tfrac{2W_S}{r_j}}-1\Big)+\Big(\sqrt{1+\tfrac{2W_D}{r_j}}-1\Big)\Big].
```

This gives a charge-sharing "DIBL". We compare it with the 2D DIBL.

**Computed output.**

```
2D sweep: 36 s
L = 35 nm: DIBL 2D = punch-through (no V_t at 1 V), charge-sharing = 28.6 mV/V
L = 45 nm: DIBL 2D = 115.4 mV/V, charge-sharing = 22.3 mV/V
L = 60 nm: DIBL 2D = 69.7 mV/V, charge-sharing = 16.7 mV/V
L = 80 nm: DIBL 2D = 33.9 mV/V, charge-sharing = 12.5 mV/V
L = 120 nm: DIBL 2D = 9.7 mV/V, charge-sharing = 8.4 mV/V
L = 200 nm: DIBL 2D = 1.0 mV/V, charge-sharing = 5.0 mV/V
```

![V_t Roll-off and Parasitics: Drain-bias extension of the charge-sharing model.](../../figures/vt_rolloff_parasitics_04.png)

**Reading Figure 20.4.** Charge sharing alone accounts for only a small part of DIBL at short channel lengths; at long $`L`$ its slow $`1/L`$ tail makes it larger than the 2D result. At 35–60 nm the 2D DIBL is several times larger. Most of it comes from the drain field lowering the source barrier (the 2D potential effect), which the trapezoid picture cannot capture.

DIBL is therefore modelled with natural-length (exponential) models, not charge sharing.

## Parasitic source/drain resistance

**Circuit.** With gate underlap ($`L_g<L_{ch}`$), and in any real device through extension, contact and spreading resistance, resistors $`R_S`$ and $`R_D`$ sit in series with the intrinsic channel. The intrinsic transistor then sees

```math
V_{GS}'=V_{GS}-I_DR_S,\qquad V_{DS}'=V_{DS}-I_D(R_S+R_D),\qquad V_{SB}'=I_DR_S\ \Rightarrow\ V_t'=V_t+(m-1)I_DR_S.
```

**Channel resistance.** Using the linear-region $`m`$-model:

```math
R_{ch}\equiv\frac{V_{DS}'}{I_D}=\frac{L_{ch}}{\mu C_{ox}W\big[V_{GS}'-V_t'-\frac m2V_{DS}'\big]}.
```

Substituting:

```math
V_{GS}'-V_t'-\tfrac m2V_{DS}'=V_{GS}-V_t-\tfrac m2V_{DS}-mI_DR_S+\tfrac m2I_D(R_S+R_D).
```

For a symmetric device ($`R_S=R_D=R_{par}/2`$) the last two terms **cancel exactly**:

```math
\boxed{R_{ch}=\frac{L_{ch}}{\mu C_{ox}W\big[V_{GS}-V_t-\frac m2V_{DS}\big]},\qquad R_{tot}=\frac{V_{DS}}{I_D}=R_{par}+R_{ch}}
```

with $`R_{ch}`$ written entirely in the *external* voltages. Physically, the drop across $`R_S`$ reduces the gate drive (by $`I_DR_S`$) and adds body bias ($`\times`$ $`(m-1)`$). At the same time, the drop across both resistors reduces $`V_{DS}'`$, which reduces the $`\frac m2V_{DS}`$ penalty by exactly the same amount.

**Saturation: source degeneration.** $`I_D=f(V_{GS}-V_t-mI_DR_S)`$, so

```math
g_{m,ext}=\frac{g_m}{1+m\,g_mR_S}.
```

The body effect *amplifies* the degeneration by $`m`$.

**Example device:** $`L_{ch}=45`$ nm, $`W=1`$ $`\mu`$m, $`t_{ox}=2`$ nm, $`\mu=250`$ cm$`^{2}`$/Vs, $`V_t=0.3`$ V, $`m=1.2`$.

**Computed output.**

```
beta = mu C_ox W/L = 9.59 mA/V^2
 R_par | V_GS | V_DS  | R_tot = V_DS/I (sim) | R_par + R_ch(formula) | rel. diff
     0 |  1.0 |  0.05 |        155.60        |         155.60        | 0.0e+00
     0 |  1.0 |  0.20 |        179.75        |         179.75        | 0.0e+00
     0 |  0.8 |  0.10 |        236.94        |         236.94        | 1.1e-16
   100 |  1.0 |  0.05 |        255.60        |         255.60        | 2.2e-16
   100 |  1.0 |  0.20 |        279.75        |         279.75        | 0.0e+00
   100 |  0.8 |  0.10 |        336.94        |         336.94        | 0.0e+00
   300 |  1.0 |  0.05 |        455.60        |         455.60        | 0.0e+00
   300 |  1.0 |  0.20 |        479.75        |         479.75        | 2.2e-16
   300 |  0.8 |  0.10 |        536.94        |         536.94        | 0.0e+00
  1000 |  1.0 |  0.05 |       1155.60        |        1155.60        | 0.0e+00
  1000 |  1.0 |  0.20 |       1179.75        |        1179.75        | 2.2e-16
  1000 |  0.8 |  0.10 |       1236.94        |        1236.94        | 0.0e+00
```

**Computed output.**

```
g_m intrinsic = 4.00 mS/um at V_GS = 0.8 V; R_ch = R_par crossover for R_par = 300 Ohm.um at L = 87 nm
R_S = 102: g_m,ext/g_m0 = 0.5915; formula with g_m at actual bias = 0.5915; without body effect = 0.6214
R_S = 295: g_m,ext/g_m0 = 0.3457; formula with g_m at actual bias = 0.3457; without body effect = 0.3764
```

![V_t Roll-off and Parasitics: Parasitic source/drain resistance.](../../figures/vt_rolloff_parasitics_05.png)

**Reading Figure 20.5.**

- **Table above:** the simulated $`V_{DS}/I_D`$ equals $`R_{par}+R_{ch}`$ to machine precision in the linear region, confirming the notes' exact cancellation.
- **(a)** Parasitic resistance reduces the drive current and stretches the linear region.
- **(b)** $`R_{ch}`$ shrinks in proportion to $`L`$, but $`R_{par}`$ does not scale (contacts and extensions have to stay large enough to work). Below a crossover length, about 90 nm for $`R_{par}=300`$ $`\Omega\cdot\mu`$m here, the transistor is limited by its *parasitic* resistance, not its channel. This is why contact resistivity (Chapter 9 (Metal–Semiconductor Junctions)) and raised source/drain became critical in scaled CMOS.
- **(c)** Source resistance degrades $`g_m`$ as $`g_m/(1+mg_mR_S)`$. Here $`g_m`$ is the intrinsic transconductance at the *actual*, degraded operating point; with that, the formula reproduces the simulation. Ignoring the body effect (dotted) underestimates the loss.

## Parasitic capacitance

The gate overlaps each junction by $`L_{ov}`$ (here $`L_g>L_{ch}`$). There is also a fringing field from the gate sidewall to the source/drain:

```math
C_{ov}=WL_{ov}C_{ox},\qquad C_f\approx\frac{2\varepsilon_{ox}W}{\pi}\ln\Big(1+\frac{t_g}{t_{ox}}\Big)\quad(t_g:\text{gate thickness}).
```

Both are bias-independent, and they add to $`C_{gs}`$ and $`C_{gd}`$ in every region. That is why the notes' sketch shows a floor at $`C_{ov}`$. Unlike the intrinsic $`\frac23WLC_{ox}`$, they **do not shrink with $`L`$**.

**Computed output.**

```
C_ov = 0.086 fF/um, C_f = 0.072 fF/um, (2/3)WLC_ox at 45 nm = 0.518 fF/um
L = 1000 nm: parasitic share = 3%, f_T intrinsic 2 GHz -> 2 GHz
L = 100 nm: parasitic share = 22%, f_T intrinsic 249 GHz -> 195 GHz
L = 45 nm: parasitic share = 38%, f_T intrinsic 1228 GHz -> 763 GHz
L = 20 nm: parasitic share = 58%, f_T intrinsic 6217 GHz -> 2621 GHz
```

![V_t Roll-off and Parasitics: Parasitic capacitance.](../../figures/vt_rolloff_parasitics_06.png)

**Reading Figure 20.6.**

- **(a)** The notes' C–V sketch with realistic parasitics. Overlap plus fringe is the floor under both capacitances. In saturation, $`C_{gd}`$ is entirely parasitic.
- **(b)** At 1 $`\mu`$m the parasitics are a few percent of $`C_{gg}`$. At 45 nm they are about half, and they dominate below about 30 nm.
- **(c)** As a result $`f_T`$ no longer improves as $`1/L^2`$, because $`C_{gg}`$ stops shrinking. The absolute $`f_T`$ values use long-channel $`g_m`$ without velocity saturation, so they are far too high at short $`L`$. Only the trend matters here. Spacer engineering (low-$`\kappa`$ spacers, air gaps) and reduced overlap target exactly this.

## The parasitic BJT

Every n-MOSFET contains a **lateral NPN** transistor:

- emitter = n$`^{+}`$ source
- base = p body
- collector = n$`^{+}`$ drain
- base width $`W_B\approx L_{ch}`$ minus the junction depletion widths

In normal operation the body is tied to the source ($`V_{BE}=0`$) and the BJT is off. It turns on when the body–source junction becomes forward-biased, about 0.6 V. That can happen through:

- **impact ionization** near the drain: holes generated at high field flow into the body, and $`V_{BS}=I_{sub}R_{body}`$;
- a **floating body** (partially depleted SOI): the kink effect and history effects;
- **ESD** events (exploited deliberately in grounded-gate NMOS ESD clamps).

**Gain.** For a short, uniformly doped base (Gummel number ratio):

```math
\beta\approx\frac{D_nN_EW_E}{D_pN_BW_B}\propto\frac1{L}.
```

Short channels therefore make a high-gain parasitic BJT. Once triggered, the BJT current can far exceed the MOSFET current. The result is **snapback** and, potentially, destruction. It is the BJT's current gain and the *current path through the bulk* that dominate.

**Trigger estimate** (Hu's empirical substrate-current model):

```math
\frac{I_{sub}}{I_D}=C_1(V_{DS}-V_{Dsat})\exp\Big(-\frac{B_il}{V_{DS}-V_{Dsat}}\Big),\qquad l\approx\sqrt{3t_{ox}x_j}.
```

The parameters ($`C_1\approx2`$, $`B_i\approx1.7\times10^6`$ V/cm, $`N_{E,eff}=10^{19}`$ cm$`^{-3}`$ for band-gap narrowing, and the body resistances) are illustrative.

**Computed output.**

```
R_body = 1e+03 Ohm: BJT turn-on (V_BS = 0.6 V) at V_DS = 2.15 V
R_body = 1e+04 Ohm: BJT turn-on (V_BS = 0.6 V) at V_DS = 1.14 V
R_body = 1e+05 Ohm: BJT turn-on (V_BS = 0.6 V) at V_DS = 0.84 V
```

![V_t Roll-off and Parasitics: The parasitic BJT.](../../figures/vt_rolloff_parasitics_07.png)

**Reading Figure 20.7.**

- **(a)** The parasitic NPN's gain grows as the neutral base ($`L-2W_S`$) shortens, reaching tens to hundreds. Below about 80 nm here, the source and drain depletion regions merge. There is then no neutral base at all, and the device is in punch-through, the extreme form of this bipolar-like leakage.
- **(b)** Impact-ionization current through the body resistance forward-biases the source junction at some drain voltage. A high body resistance (distant body contacts, or a floating SOI body) triggers it at lower $`V_{DS}`$.

Body ties, lightly doped drains (which reduce the peak field) and limiting $`V_{DD}`$ keep the BJT off.

## CMOS latch-up

**Structure.** In bulk CMOS the PMOS sits in an n-well in a p-substrate, next to the NMOS. Together they form a **PNPN thyristor (SCR)**:

- a **vertical PNP**: p$`^{+}`$ PMOS source / n-well / p-substrate;
- a **lateral NPN**: n$`^{+}`$ NMOS source / p-substrate / n-well;
- each transistor's collector feeds the other's base;
- the well and substrate resistances $`R_{nwell}`$ and $`R_{psub}`$ shunt the two base–emitter junctions.

Once triggered (by supply overshoot, I/O transients or radiation), the loop can sustain itself, creating a low-impedance path from $`V_{DD}`$ to ground that can destroy the chip.

**Loop-gain model.**

1. Pick the NPN base–emitter voltage $`w`$ (the substrate potential near the NMOS source).
2. The NPN collector current $`I_{Cn}(w)`$ is drawn from the n-well. It is supplied partly through $`R_{nwell}`$ and partly as the PNP base current. That fixes the PNP's emitter–base voltage $`u`$ from $`u/R_{nw}+I_{Cp}(u)/\beta_p=I_{Cn}(w)`$.
3. The PNP collector current $`I_{Cp}(u)`$ is injected into the substrate.
4. To sustain $`w`$, the substrate node needs $`w/R_{psub}+I_{Cn}/\beta_n`$.

The loop gain is

```math
\mathcal L(w)=\frac{I_{Cp}(u(w))}{w/R_{psub}+I_{Cn}(w)/\beta_n}.
```

Latch-up can be sustained where $`\mathcal L\geq1`$.

- At high current the shunts become negligible and $`\mathcal L\to\beta_n\beta_p`$, the classic criterion $`\beta_n\beta_p>1`$.
- At low current the shunts divert current. The trigger needed to reach $`\mathcal L=1`$ is set by $`R_{psub}`$ and $`R_{nwell}`$.

**Computed output.**

```
R = 1e+02 Ohm: loop gain reaches 1 at w = 0.770 V; substrate trigger current ~ 9.437 mA
R = 1e+03 Ohm: loop gain reaches 1 at w = 0.707 V; substrate trigger current ~ 0.858 mA
R = 1e+04 Ohm: loop gain reaches 1 at w = 0.646 V; substrate trigger current ~ 0.079 mA
R = 1e+05 Ohm: loop gain reaches 1 at w = 0.584 V; substrate trigger current ~ 0.007 mA
```

![V_t Roll-off and Parasitics: CMOS latch-up.](../../figures/vt_rolloff_parasitics_08.png)

**Reading Figure 20.8.**

- **(a)** At low substrate potential the shunt resistors swallow the current and $`\mathcal L\ll1`$. As the potential rises, the BJTs take over and $`\mathcal L`$ approaches $`\beta_n\beta_p`$.
- **(b)** The trigger current needed to reach $`\mathcal L=1`$ rises steeply as the well/substrate resistances fall: from microamps at 100 k$`\Omega`$ to milliamps at 100 $`\Omega`$. Hence the standard **layout rules**: frequent substrate and well taps, guard rings around I/O devices, minimum n-well–p-well spacing.
- **(c)** With $`\beta_n\beta_p<1`$ no sustained state exists at all. Process solutions reduce the parasitic gains or the resistances, or eliminate the structure:
  - retrograde wells and heavily doped substrates with a thin epi layer;
  - trench isolation;
  - **SOI**, which removes the PNPN path entirely.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | §6, Yau model | Trapezoid, $`L'`$, $`\Delta V_t`$ | Derivation correct. Assumes junction depletion width $`=W_{dm}`$ and no drain bias. Gives $`1/L`$ decay, while the 2D solution decays exponentially; underestimates DIBL (§5). |
| 2 | §6 | "$`V_t`$ reduction due to scaling" | It is the $`L`$-dependence at fixed process (charge sharing / 2D effects). |
| 3 | §6, insight 3 | "$`N_a\downarrow`$ (low-doped or undoped substrate)" | True in FDSOI/FinFET (body thickness limits depletion). **In bulk, lower $`N_a`$ increases roll-off** (longer $`\lambda`$, punch-through). Yau's model wrongly suggests otherwise (§4). Bulk processes used heavier doping and halos; a halo of $`10^{19}`$ flattens $`V_t`$ here, and $`2\times10^{19}`$ gives reverse SCE. |
| 4 | §6 sketch | n$`^{-}`$ regions labelled "shallow source/drain pocket extensions 'halo'" | Two different implants: **extensions/LDD** are shallow n$`^{-}`$ (reduce $`r_j`$ and peak field); **halos/pockets** are p-type, around the extensions (raise local $`N_a`$). |
| 5 | §6, insight 4 | $`r_j\downarrow`$ via shallow extensions | Correct (§3), at the cost of higher extension resistance (§6). |
| 6 | §7 | $`R_{ch}`$ and $`R_{tot}=R_{par}+R_{ch}`$ | Correct and *exact* for $`R_S=R_D`$ in the linear-region model (verified numerically). In saturation, $`R_S`$ degrades $`g_m`$ by $`1+mg_mR_S`$. |
| 7 | §7 | "due to gate underlap" ($`L_g<L_{ch}`$) | Underlap adds resistance, but parasitic resistance exists in all devices: extension sheet resistance, spreading, contact $`\rho_c/A`$. §8 assumes overlap ($`L_g>L_{ch}`$); the two are different design choices. |
| 8 | §8 sketch | x-axis labelled "$`C_{gs}`$"; boundary at $`V_{DS}+V_t`$ | Axis should be $`V_{GS}`$; with body effect the boundary is $`V_t+mV_{DS}`$. Fringe capacitance adds to $`C_{ov}`$. |
| 9 | §9 | "BJT being a bulk device dominates over MOSFET behaviour" | Only once the body–source junction is forward-biased (impact ionization, floating body, ESD). Normally the BJT is off. Its gain $`\propto1/L`$ makes it strong when triggered. |
| 10 | §10, latch-up | PNPN with $`R_{nwell}`$, $`R_{psub}`$ | Correct structure. Sustained latch-up needs $`\beta_n\beta_p\gtrsim1`$, and the trigger current scales inversely with the shunt resistances (§9). Prevented by taps, guard rings, epi/retrograde wells, trench isolation, SOI. |

## Conclusions

1. Yau's charge-sharing model gives a transparent first-order $`V_t`$ roll-off, $`\Delta V_t\propto(Q_{dm}/C_{ox})(r_j/L)`$. The 2D Poisson solution confirms its dependence on $`L`$, $`r_j`$ and $`t_{ox}`$, but shows exponential rather than $`1/L`$ decay, and much larger DIBL than charge sharing predicts.
2. Doping works the opposite way in bulk: heavier doping and halo pockets reduce roll-off (and can cause a reverse short-channel effect). "Undoped" channels need thin-body devices.
3. Parasitic series resistance adds exactly, $`R_{tot}=R_{par}+R_{ch}`$, and dominates below a crossover length, degrading $`g_m`$ by $`1+mg_mR_S`$. Parasitic overlap and fringe capacitance take over $`C_{gg}`$ and saturate $`f_T`$.
4. Every MOSFET hides a lateral NPN whose gain grows as $`L`$ shrinks. Every bulk CMOS pair hides a PNPN thyristor. Both are kept off by low body/well/substrate resistances, and eliminated by SOI.

**Possible extensions:** full 2D drift-diffusion for snapback and latch-up I–V; halo-dose optimisation ($`V_t`$ roll-off vs junction leakage); TLM extraction of $`R_{par}`$; ESD clamp design using the parasitic BJT; random-dopant $`V_t`$ variability ($`\sigma_{V_t}\propto t_{ox}N_a^{1/4}/\sqrt{WL}`$).
