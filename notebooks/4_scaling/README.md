# Part IV: Scaling and Nanoscale MOSFETs

Scaling theory, 2D short-channel electrostatics, parasitics, velocity saturation and the FinFET. Notebooks 19, 20 and 22 run 2D Poisson solvers and take a few minutes each.

Each chapter below has a summary and its key figure. The linked page has the **complete step-by-step derivation, the computed results and every plot**; the notebook reproduces them.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 18 | [MOSFET Scaling Theory](18_scaling_theory.md) | 5 | [`18_scaling_theory.ipynb`](18_scaling_theory.ipynb) |
| 19 | [Short-Channel Effects](19_short_channel_effects.md) | 7 | [`19_short_channel_effects.ipynb`](19_short_channel_effects.ipynb) |
| 20 | [$`V_t`$ Roll-off, Parasitic Resistance and Capacitance, Parasitic BJT and CMOS Latch-up](20_vt_rolloff_parasitics.md) | 8 | [`20_vt_rolloff_parasitics.ipynb`](20_vt_rolloff_parasitics.ipynb) |
| 21 | [Velocity Saturation in Short-Channel MOSFETs](21_velocity_saturation.md) | 7 | [`21_velocity_saturation.ipynb`](21_velocity_saturation.ipynb) |
| 22 | [2D Electrostatics of the Double-Gate MOSFET / FinFET](22_finfet_electrostatics.md) | 7 | [`22_finfet_electrostatics.ipynb`](22_finfet_electrostatics.ipynb) |

---

## 18. MOSFET Scaling Theory: Generalized, Constant-Field and Constant-Voltage Scaling, and Why Dennard Scaling Ended

In generalized scaling (Baccarani–Wordeman–Dennard), all dimensions shrink by $`\kappa`$ and all electric fields grow by $`\alpha`$. Then:

- voltages scale as $`\alpha/\kappa`$
- doping as $`\alpha\kappa`$
- capacitance per area as $`\kappa`$
- current as $`\alpha^2/\kappa`$ (long channel) or $`\alpha/\kappa`$ (velocity-saturated)
- delay as $`1/\alpha\kappa`$ or $`1/\kappa`$
- power as $`\alpha^3/\kappa^2`$ or $`\alpha^2/\kappa^2`$
- power density as $`\alpha^3`$ or $`\alpha^2`$

Constant-field ($`\alpha=1`$) and constant-voltage ($`\alpha=\kappa`$) scaling are the two limits.

We derive every factor and generate the tables for any $`(\alpha,\kappa)`$. We then verify them by **numerically scaling a real long-channel MOSFET model**: exact first-integral electrostatics plus the bulk-charge current model.

The checks confirm the circuit-level factors, but show that **quantities tied to the thermal voltage $`kT/q`$ do not scale**: $`\phi_f`$, $`V_{FB}`$, the Debye length, the inversion-layer thickness, $`C_{inv}`$ and the subthreshold swing. In particular:

- The inversion charge scales as $`\alpha`$ (Gauss's law), not $`\sqrt{\alpha\kappa}`$ as in the notes; for constant-field scaling, 1 rather than $`\sqrt\kappa`$.
- The off-current grows *exponentially* if $`V_t`$ is scaled, because $`SS=m\phi_t\ln10`$ is fixed.

That last point sets a floor on $`V_t`$ and hence $`V_{DD}`$, which ended Dennard scaling. We show the resulting rise in power density along a representative supply-voltage history.

**Builds on:** Chapter 11 (Exact MOS Electrostatics), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 16 (Subthreshold Conduction), Chapter 17 (MOSFET Intrinsic Capacitances).

![MOSFET Scaling Theory: Generalized, Constant-Field and Constant-Voltage Scaling, and Why Dennard Scaling Ended](../../figures/scaling_theory_01.png)

**[Full derivation with all 5 figures →](18_scaling_theory.md)**  ·  [Notebook](18_scaling_theory.ipynb)

---

## 19. Short-Channel Effects: 2D Electrostatics, DIBL, $`V_t`$ Roll-off, GIDL and FIBL

When the gate length becomes comparable to the source/drain depletion widths, the lateral term $`\partial^2\phi/\partial x^2`$ in Poisson's equation can no longer be neglected. The source and drain then share control of the channel with the gate.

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

![Short-Channel Effects: 2D Electrostatics, DIBL, $`V_t`$ Roll-off, GIDL and FIBL](../../figures/short_channel_effects_01.png)

**[Full derivation with all 7 figures →](19_short_channel_effects.md)**  ·  [Notebook](19_short_channel_effects.ipynb)

---

## 20. $`V_t`$ Roll-off, Parasitic Resistance and Capacitance, Parasitic BJT and CMOS Latch-up

This notebook works through the five topics of the notes.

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

![$`V_t`$ Roll-off, Parasitic Resistance and Capacitance, Parasitic BJT and CMOS Latch-up](../../figures/vt_rolloff_parasitics_01.png)

**[Full derivation with all 8 figures →](20_vt_rolloff_parasitics.md)**  ·  [Notebook](20_vt_rolloff_parasitics.ipynb)

---

## 21. Velocity Saturation in Short-Channel MOSFETs

At high lateral field, carrier drift velocity stops growing linearly with field and saturates at $`v_{sat}\approx10^7`$ cm/s. In this notebook we:

1. Combine the empirical velocity–field law

```math
v_{dr}=\frac{\mu_nF}{\big[1+(F/F_c)^n\big]^{1/n}},\qquad F_c=\frac{v_{sat}}{\mu_n}
```

with the charge-sheet, bulk-charge ($`m`$) model of the 4-terminal MOSFET.

2. Re-derive the notes' closed-form results for $`n=1`$:

```math
I_d=\frac{\mu_nC_{ox}(W/L)}{1+\mu_nV_{DS}/(Lv_{sat})}\Big[V_{ov}-\tfrac m2V_{DS}\Big]V_{DS},\qquad
V_{Dsat}=\frac{2V_{ov}/m}{1+\sqrt{1+\xi}},\qquad
I_{Dsat}=WC_{ox}v_{sat}V_{ov}\frac{\sqrt{1+\xi}-1}{\sqrt{1+\xi}+1},
```

with $`\xi=\dfrac{\mu_n}{Lv_{sat}}\dfrac{2V_{ov}}{m}`$.

3. Verify all three against an **independent numerical channel solver** that works for any $`n`$, including $`n=2`$ for electrons, where no closed form exists.
4. Show the physical meaning: at saturation the carriers at the drain end move at exactly $`v_{sat}`$. The charge there stays finite, so this replaces the pinch-off picture.
5. Explore the consequences:
   - $`I_{Dsat}`$ becomes independent of $`L`$ and linear in $`V_{ov}`$ (alpha-power law, $`\alpha\to1`$);
   - $`g_m`$ saturates at $`WC_{ox}v_{sat}`$;
   - $`f_T`$ scales as $`1/L`$ instead of $`1/L^2`$.
6. Examine the notes' "ballistic" limit, comparing it with Lundstrom's ballistic/backscattering model.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) (charge-sheet / $`m`$-model), Chapter 18 (Scaling Theory), Chapter 19 (Short-Channel Effects).

![Velocity Saturation in Short-Channel MOSFETs](../../figures/velocity_saturation_01.png)

**[Full derivation with all 7 figures →](21_velocity_saturation.md)**  ·  [Notebook](21_velocity_saturation.ipynb)

---

## 22. 2D Electrostatics of the Double-Gate MOSFET / FinFET: Parabolic Model, Natural Length and Short-Channel Control

A FinFET with a tall fin acts as a **symmetric double-gate (DG) MOSFET**. The two sidewall gates sandwich a fin of width $`t_{si}`$, each through an oxide of thickness $`t_{ox}`$.

The notes model it in three steps:

1. Assume the potential is **parabolic across the fin**:

```math
\phi(x,y)=\phi_s(x)-\frac{\varepsilon_{ox}\,y}{\varepsilon_{si}t_{ox}}\Big(1-\frac{y}{t_{si}}\Big)\big[V_{GS}-V_{fb}-\phi_s(x)\big].
```

2. Use it to reduce 2D Poisson to a 1D equation for the surface potential, which has the **natural length**

```math
L_n=\sqrt{\frac{\varepsilon_{si}t_{si}t_{ox}}{2\varepsilon_{ox}}}\;(=4.5\text{ nm for }t_{si}=9,\ t_{ox}=1.5\text{ nm}).
```

3. Solve it with $`\sinh`$ functions to get the surface potential and field along the channel.

In this notebook we:

- **verify every step against a 2D finite-volume Poisson solver** that resolves the silicon and both oxides;
- correct two sign errors (the lateral-field bracket and the surface-field box) and the missing built-in potential in the boundary conditions;
- compare $`L_n`$ with the exact **Frank–Taur** scale length and with lengths extracted from the 2D solution (Frank–Taur matches the 2D decay to within 1 % for fins up to 12 nm);
- compute **subthreshold swing and DIBL** versus $`L`$ from the subthreshold current, and compare single-gate, double-gate and gate-all-around devices;
- show that all devices collapse onto a universal curve in $`L/\lambda`$.

**Builds on:** Chapter 19 (Short-Channel Effects) (bulk natural length, DIBL), Chapter 20 ($`V_t`$ Roll-off and Parasitics) (doping vs body-thickness control), Chapter 16 (Subthreshold Conduction).

![2D Electrostatics of the Double-Gate MOSFET / FinFET: Parabolic Model, Natural Length and Short-Channel Control](../../figures/finfet_electrostatics_01.png)

**[Full derivation with all 7 figures →](22_finfet_electrostatics.md)**  ·  [Notebook](22_finfet_electrostatics.ipynb)


Run the whole part: `python scripts/run_notebooks.py 4_scaling`
