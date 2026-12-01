# Part III: The MOS System and the MOSFET

From the two-terminal MOS capacitor to the four-terminal MOSFET: exact electrostatics, C–V, I–V, subthreshold conduction and intrinsic capacitances.

Each chapter below has a summary and its key figure. The linked page has the **complete step-by-step derivation, the computed results and every plot**; the notebook reproduces them.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 10 | [The Two-Terminal MOS Structure](10_mos_capacitor.md) | 7 | [`10_mos_capacitor.ipynb`](10_mos_capacitor.ipynb) |
| 11 | [Two-Terminal MOS Electrostatics](11_mos_electrostatics.md) | 6 | [`11_mos_electrostatics.ipynb`](11_mos_electrostatics.ipynb) |
| 12 | [Two-Terminal MOS Capacitances](12_mos_capacitances.md) | 6 | [`12_mos_capacitances.ipynb`](12_mos_capacitances.ipynb) |
| 13 | [Three-Terminal MOS (Gated Diode) Electrostatics](13_mos3t_electrostatics.md) | 7 | [`13_mos3t_electrostatics.ipynb`](13_mos3t_electrostatics.ipynb) |
| 14 | [Four-Terminal MOS (MOSFET) I–V Characteristics](14_mosfet_iv.md) | 5 | [`14_mosfet_iv.ipynb`](14_mosfet_iv.ipynb) |
| 15 | [MOSFET I–V](15_mosfet_iv_approaches.md) | 5 | [`15_mosfet_iv_approaches.ipynb`](15_mosfet_iv_approaches.ipynb) |
| 16 | [MOSFET Subthreshold Conduction](16_mosfet_subthreshold.md) | 7 | [`16_mosfet_subthreshold.ipynb`](16_mosfet_subthreshold.ipynb) |
| 17 | [MOSFET Intrinsic Capacitances](17_mosfet_capacitances.md) | 6 | [`17_mosfet_capacitances.ipynb`](17_mosfet_capacitances.ipynb) |

---

## 10. The Two-Terminal MOS Structure: Surface Regimes, Exact Electrostatics, Threshold Voltage and C–V Characteristics

The MOS capacitor (gate–oxide–semiconductor) is the core of every MOSFET. For a p-type substrate we derive the surface carrier densities as functions of the surface potential, $`p(0)=N_ae^{-\phi_s/\phi_t}`$ and $`n(0)=(n_i^2/N_a)e^{\phi_s/\phi_t}`$, and use them to define the eight regimes of the notes: flat band, accumulation, depletion, intrinsic, weak inversion, the onset of moderate inversion ($`\phi_s=2\phi_f`$, $`n(0)=N_a`$), moderate inversion and strong inversion ($`n(0)\ge e^3N_a`$). We derive the exact semiconductor charge from the first integral of the Poisson–Boltzmann equation, verify it against an independent finite-difference solution, and compute exact band diagrams for each regime. Adding the oxide gives the gate-voltage relation, from which we derive the threshold voltage, the pinning of the surface potential in strong inversion, the linear inversion charge $`|Q_i|\approx C_{ox}(V_G-V_t)`$ and the subthreshold slope $`\phi_t\ln10(1+C_d/C_{ox})`$, whose 60 mV/decade floor limits low-power CMOS. We map the threshold voltage against doping and oxide thickness, compute low- and high-frequency C–V curves, and show how oxide thickness, substrate doping and flat-band voltage are extracted from a C–V measurement.

**Builds on:** carrier statistics ($`n=n_ie^{(E_F-E_i)/kT}`$), the Debye length and the Poisson equation (homojunction notebook).

![The Two-Terminal MOS Structure: Surface Regimes, Exact Electrostatics, Threshold Voltage and C–V Characteristics](../../figures/mos_capacitor_01.png)

**[Full derivation with all 7 figures →](10_mos_capacitor.md)**  ·  [Notebook](10_mos_capacitor.ipynb)

---

## 11. Two-Terminal MOS Electrostatics: the Exact Surface Field and Semiconductor Charge

We derive, step by step, the exact relation between the surface potential $`\phi_s`$ of a MOS structure and the electric field $`F_s`$ and total charge $`Q_s`$ in the semiconductor. Starting from Boltzmann statistics and Poisson's equation under the long-channel assumption, the charge density is written as a function of the local band bending $`\phi`$ alone; multiplying Poisson's equation by $`2\,d\phi/dy`$ turns it into an exact differential that integrates in closed form (the "first integral"), giving

```math
F_s=\pm\sqrt{\tfrac{2qN_a\phi_t}{\varepsilon_s}}\Big[\big(e^{-\phi_s/\phi_t}+\tfrac{\phi_s}{\phi_t}-1\big)+e^{-2\phi_f/\phi_t}\big(e^{\phi_s/\phi_t}-\tfrac{\phi_s}{\phi_t}-1\big)\Big]^{1/2},\qquad Q_s=-\varepsilon_sF_s.
```

We verify every step numerically: the field–potential relation is checked against full finite-difference solutions of Poisson's equation (whose trajectories lie exactly on the analytic curve), and Gauss's law against direct integration of the charge density. We compute potential, carrier and charge profiles, the thickness of the inversion layer, the accuracy of the depletion and regional approximations, and solve the implicit gate-voltage equation for $`\phi_s`$ by Newton iteration, as surface-potential compact models used in circuit simulators do. Finally we quantify the long-channel assumption and the channel length below which it fails.

**Builds on:** the MOS capacitor notebook (surface regimes, $`V_G=V_{FB}+\phi_s-Q_s/C_{ox}`$).

![Two-Terminal MOS Electrostatics: the Exact Surface Field and Semiconductor Charge](../../figures/mos_electrostatics_01.png)

**[Full derivation with all 6 figures →](11_mos_electrostatics.md)**  ·  [Notebook](11_mos_electrostatics.ipynb)

---

## 12. Two-Terminal MOS Capacitances: from the Exact Surface Charge to the C–V Curve

The gate capacitance of a MOS capacitor is the series combination of the oxide capacitance and the semiconductor capacitance, $`1/C_{gb}=1/C_{ox}+1/C_{si}`$, where $`C_{si}=|dQ_{si}/d\phi_s|`$ is obtained from the exact surface-charge expression derived in the electrostatics notebook. We derive $`C_{si}`$ in closed form, split it into depletion and inversion parts, and then work through the seven operating regions of the notes (accumulation, flat band, depletion, weak inversion, onset of moderate inversion, moderate inversion, strong inversion). Each regional approximation is derived and checked against the exact result. Three of the notes' formulas, for weak inversion, the onset of moderate inversion and moderate inversion, are shown to be incorrect, and corrected versions are derived and verified. We explain where the "$`2\phi_f+(3\text{–}4)\phi_t`$" boundary comes from ($`\phi_t\ln(2\phi_f/\phi_t)\approx3.5\phi_t`$). We compute the low-frequency, high-frequency and deep-depletion C–V curves, verify the series formula against a direct numerical derivative $`dQ_G/dV_{G}`$, show the exact symmetry between accumulation and strong inversion predicted by the notes, and give design charts of $`C_{min}/C_{ox}`$ versus doping and oxide thickness.

**Builds on:** Chapter 11 (Exact MOS Electrostatics) (exact $`F_s`$ and $`Q_s`$) and Chapter 10 (The Two-Terminal MOS Structure) (surface regimes, C–V measurement).

![Two-Terminal MOS Capacitances: from the Exact Surface Charge to the C–V Curve](../../figures/mos_capacitances_01.png)

**[Full derivation with all 6 figures →](12_mos_capacitances.md)**  ·  [Notebook](12_mos_capacitances.ipynb)

---

## 13. Three-Terminal MOS (Gated Diode) Electrostatics: Body Effect and Temperature Sensitivity of $`V_t`$

Adding an n$`^{+}`$ source to a MOS capacitor turns it into a three-terminal "gated diode". This changes two things. First, inversion electrons are supplied by the source rather than by slow thermal generation, so the channel forms at any frequency. Second, the source–body voltage $`V_{sb}`$ becomes a second control knob. We derive:

- the surface electron density $`n(0)=N_ae^{(\phi_s-2\phi_f-V_{sb})/\phi_t}`$
- the inversion condition $`\phi_s\ge2\phi_f+V_{sb}`$
- the body-effect threshold $`V_t=V_{t0}+\gamma(\sqrt{2\phi_f+V_{sb}}-\sqrt{2\phi_f})`$
- the body sensitivity $`\partial V_t/\partial V_{sb}=C_{dm}/C_{ox}\approx3t_{ox}/W_{dm}`$
- the temperature coefficient $`\partial V_t/\partial T=\frac{m-1}{q}\frac{dE_g}{dT}-(2m-1)\frac kq\left[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}\right]`$

Every result is checked numerically:

- The body effect is compared with an exact charge-based threshold computed from the first integral with a split quasi-Fermi level.
- The temperature coefficient is compared with a direct numerical derivative of $`V_t(T)`$, using Varshni $`E_g(T)`$ and $`N_{c,v}\propto T^{3/2}`$.

We then:

- map the body coefficient across historical and scaled technologies
- simulate how $`I_D`$–$`V_{GS}`$ changes from 300 to 400 K, including off-current growth and the zero-temperature-coefficient point
- simulate Zerbst-type inversion-layer formation in a source-less capacitor and the gated-diode C–V curve under body bias

**Builds on:** Chapter 11 (Exact MOS Electrostatics) (first integral) and Chapter 12 (MOS Capacitances and C–V) (C–V, $`m=1+C_{dm}/C_{ox}`$).

![Three-Terminal MOS (Gated Diode) Electrostatics: Body Effect and Temperature Sensitivity of $`V_t`$](../../figures/mos3t_electrostatics_01.png)

**[Full derivation with all 7 figures →](13_mos3t_electrostatics.md)**  ·  [Notebook](13_mos3t_electrostatics.ipynb)

---

## 14. Four-Terminal MOS (MOSFET) I–V Characteristics: Charge-Sheet and Gradual-Channel Modelling

We derive the long-channel MOSFET drain current from two approximations:

- the **charge-sheet approximation (CSA)**, in which the inversion layer is a sheet of zero thickness
- the **gradual-channel approximation (GCA)**, in which the vertical electrostatics at each point along the channel is one-dimensional and the channel potential $`V(x)`$ varies slowly

Drift transport with current continuity gives $`I_D=-\mu_n\frac WL\int_0^{V_{DS}}Q_{inv}(V)\,dV`$. The inversion charge follows from the gate-stack potential and charge balance, with the surface pinned at $`\phi_s(x)=2\phi_f+V_{SB}+V(x)`$. Integrating exactly gives the **bulk-charge (3/2-power) model**. A second-order Taylor expansion gives the notes' result

```math
I_D=\mu_nC_{ox}\frac WL\Big[(V_{GS}-V_t)V_{DS}-\frac m2V_{DS}^2\Big],\qquad m=1+\frac{C_{dm}}{C_{ox}}.
```

We verify every step numerically and extend the model to saturation (pinch-off at $`V_{Dsat}=(V_{GS}-V_t)/m`$). We then:

- compute the channel profiles $`V(x)`$, $`Q_{inv}(x)`$ and $`F_x(x)`$, which shows that the potential along the channel is *not* linear
- quantify the error of the Taylor expansion and of the simple square law ($`m=1`$)
- examine the body effect on the output and transfer characteristics
- compare everything with the Brews charge-sheet model, which includes diffusion and so covers the subthreshold region

**Builds on:** Chapter 11 (Exact MOS Electrostatics), Chapter 12 (MOS Capacitances and C–V), Chapter 13 (Three-Terminal MOS) (body effect, $`m`$).

![Four-Terminal MOS (MOSFET) I–V Characteristics: Charge-Sheet and Gradual-Channel Modelling](../../figures/mosfet_iv_01.png)

**[Full derivation with all 5 figures →](14_mosfet_iv.md)**  ·  [Notebook](14_mosfet_iv.ipynb)

---

## 15. MOSFET I–V: Linearised Charge, Charge-Control Picture, Saturation and Channel-Length Modulation

We derive the long-channel MOSFET current in two further ways and test both.

- **Approach 2** linearises the inversion charge along the channel, $`Q_{inv}=-C_{ox}(V_{GS}-V_t-mV)`$, before integrating.
- **Approach 3** is the charge-control picture: current = average channel charge $`\times`$ drift velocity / length.

Both reproduce $`I_D=\mu C_{ox}\frac WL[(V_{GS}-V_t)V_{DS}-\frac m2V_{DS}^2]`$. We show that Approach 3 is exact only because two errors cancel: a uniform-field velocity, and a position-averaged charge. The correct statement is an average over channel *voltage*. The true channel charge at saturation is $`\frac23WLC_{ox}V_{ov}`$, the origin of $`C_{gs}=\frac23WLC_{ox}`$.

We then derive saturation ($`V_{Dsat}=V_{ov}/m`$, $`I_{Dsat}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$) and channel-length modulation, $`I_{Dsat}\propto(1-\Delta L/L)^{-1}\approx1+\lambda V_{DS}`$, with $`r_o=V_A/I_D`$. We compare the empirical $`\lambda`$ model with the physical pinch-off depletion length $`\Delta L=\sqrt{2\varepsilon_{si}(V_{DS}-V_{Dsat})/qN_a}`$, extract the Early voltage and its length dependence, and map the intrinsic gain $`g_mr_o`$ against channel length and overdrive.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) (Approach 1, bulk-charge model, channel profiles).

![MOSFET I–V: Linearised Charge, Charge-Control Picture, Saturation and Channel-Length Modulation](../../figures/mosfet_iv_approaches_01.png)

**[Full derivation with all 5 figures →](15_mosfet_iv_approaches.md)**  ·  [Notebook](15_mosfet_iv_approaches.ipynb)

---

## 16. MOSFET Subthreshold Conduction: Diffusion Current, the Body Factor $`m`$ and the 60 mV/decade Limit

Below threshold, a MOSFET still conducts. Electrons injected over the source barrier *diffuse* across the weakly inverted channel. Starting from the exact semiconductor charge of the two-terminal MOS capacitor with the channel quasi-Fermi potential $`V`$ included, we separate the depletion charge from the small subthreshold sheet charge,

```math
Q_{sub}=-\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\;\phi_te^{(\phi_s-2\phi_f-V)/\phi_t}.
```

Integrating along the channel at constant surface potential and linearising $`\phi_s-2\phi_f=(V_{GS}-V_t)/m`$ gives the subthreshold current equation

```math
I_D=\mu C_{ox}\frac WL(m-1)\phi_t^2\,e^{(V_{GS}-V_t)/m\phi_t}\big(1-e^{-V_{DS}/\phi_t}\big)
```

and the inverse subthreshold slope $`SS=m\phi_t\ln10\ge59.5`$ mV/dec at 300 K.

Each approximation is tested separately:

- the square-root expansion of the charge
- constant $`\phi_s`$ along the channel
- the linearisation of $`\phi_s(V_{GS})`$
- replacing $`\sqrt{\varepsilon qN_a/2\phi_s}`$ by $`(m-1)C_{ox}`$

Each is checked against the exact first-integral charge and the Brews charge-sheet model, which includes drift and diffusion. We then study:

- subthreshold output characteristics and their ideal "saturation"
- the transconductance efficiency $`g_m/I_D`$ and intrinsic gain
- the dependence of $`SS`$ on doping, oxide thickness and temperature
- off-current in "large" versus "scaled" devices, a claim in the notes that needs qualification

**Builds on:** Chapter 12 (MOS Capacitances and C–V) (regions, exact $`Q_{si}`$) and Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) (charge-sheet modelling, $`m`$, Brews model).

![MOSFET Subthreshold Conduction: Diffusion Current, the Body Factor $`m`$ and the 60 mV/decade Limit](../../figures/mosfet_subthreshold_01.png)

**[Full derivation with all 7 figures →](16_mosfet_subthreshold.md)**  ·  [Notebook](16_mosfet_subthreshold.ipynb)

---

## 17. MOSFET Intrinsic Capacitances: Channel Charge, Meyer Model, Charge Partition and $`f_T`$

We derive and test the intrinsic capacitances of the long-channel MOSFET in each region:

- **subthreshold:** $`C_{gb}=WL(1/C_{ox}+1/C_{dep})^{-1}`$, $`C_{gs}\approx C_{gd}\approx0`$
- **linear:** $`C_{gs}\approx C_{gd}\approx WLC_{ox}/2`$, $`C_{gb}\approx0`$
- **saturation:** $`C_{gs}=\frac23WLC_{ox}`$, $`C_{gd}\approx0`$

The saturation result follows from the exact channel potential $`V(x)=\frac{V_{ov}}m-\sqrt{(\frac{V_{ov}}m)^2-2\frac xL\frac{V_{ov}}mV_{DS}+\frac xLV_{DS}^2}`$ and the pinch-off charge profile $`Q_i=-C_{ox}V_{ov}\sqrt{1-x/L}`$.

We verify these numerically and go further:

- an exact one-dimensional **split C–V** calculation shows how the inversion layer screens the body
- exact channel-charge profiles show that the notes' trapezoid (linear-in-$`x`$) charge is inaccurate away from $`V_{DS}=0`$
- a numerical **charge-sheet capacitance model** (all terminal derivatives of the gate charge, body charge included) is compared with the notes' step model and the analytic Meyer formulas, as functions of $`V_{GS}`$ and $`V_{DS}`$
- the Ward–Dutton **source/drain charge partition** (50/50 $`\rightarrow`$ 40/60) and the non-reciprocal transcapacitances
- the intrinsic **transit frequency** $`f_T=g_m/2\pi C_{gg}`$

**Builds on:** Chapter 12 (MOS Capacitances and C–V) (C–V of the MOS capacitor), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) and Chapter 15 (MOSFET I–V: Alternative Approaches) (channel profiles, $`\frac23WLC_{ox}`$).

![MOSFET Intrinsic Capacitances: Channel Charge, Meyer Model, Charge Partition and $`f_T`$](../../figures/mosfet_capacitances_01.png)

**[Full derivation with all 6 figures →](17_mosfet_capacitances.md)**  ·  [Notebook](17_mosfet_capacitances.ipynb)


Run the whole part: `python scripts/run_notebooks.py 3_mos`
