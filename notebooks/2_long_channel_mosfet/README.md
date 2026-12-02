# Part 2: The Long-Channel MOSFET

The ideal transistor: charge-sheet and gradual-channel I–V, saturation and channel-length modulation, subthreshold conduction, and the intrinsic capacitances that set f_T.

Each chapter below has a summary and its key figure. The linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 14 | [Four-Terminal MOS (MOSFET) I–V Characteristics](14_mosfet_iv.md) | 5 | [`14_mosfet_iv.ipynb`](14_mosfet_iv.ipynb) |
| 15 | [MOSFET I–V](15_mosfet_iv_approaches.md) | 5 | [`15_mosfet_iv_approaches.ipynb`](15_mosfet_iv_approaches.ipynb) |
| 16 | [MOSFET Subthreshold Conduction](16_mosfet_subthreshold.md) | 7 | [`16_mosfet_subthreshold.ipynb`](16_mosfet_subthreshold.ipynb) |
| 17 | [MOSFET Intrinsic Capacitances](17_mosfet_capacitances.md) | 6 | [`17_mosfet_capacitances.ipynb`](17_mosfet_capacitances.ipynb) |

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

![Four-Terminal MOS (MOSFET) I–V Characteristics](../../figures/mosfet_iv_01.png)

**[Full derivation with all 5 figures →](14_mosfet_iv.md)**  ·  [Notebook](14_mosfet_iv.ipynb)

---

## 15. MOSFET I–V: Linearised Charge, Charge-Control Picture, Saturation and Channel-Length Modulation

We derive the long-channel MOSFET current in two further ways and test both.

- **Approach 2** linearises the inversion charge along the channel, $`Q_{inv}=-C_{ox}(V_{GS}-V_t-mV)`$, before integrating.
- **Approach 3** is the charge-control picture: current = average channel charge $`\times`$ drift velocity / length.

Both reproduce $`I_D=\mu C_{ox}\frac WL[(V_{GS}-V_t)V_{DS}-\frac m2V_{DS}^2]`$. We show that Approach 3 is exact only because two errors cancel: a uniform-field velocity, and a position-averaged charge. The correct statement is an average over channel *voltage*. The true channel charge at saturation is $`\frac23WLC_{ox}V_{ov}`$, the origin of $`C_{gs}=\frac23WLC_{ox}`$.

We then derive saturation ($`V_{Dsat}=V_{ov}/m`$, $`I_{Dsat}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$) and channel-length modulation, $`I_{Dsat}\propto(1-\Delta L/L)^{-1}\approx1+\lambda V_{DS}`$, with $`r_o=V_A/I_D`$. We compare the empirical $`\lambda`$ model with the physical pinch-off depletion length $`\Delta L=\sqrt{2\varepsilon_{si}(V_{DS}-V_{Dsat})/qN_a}`$, extract the Early voltage and its length dependence, and map the intrinsic gain $`g_mr_o`$ against channel length and overdrive.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) (Approach 1, bulk-charge model, channel profiles).

![MOSFET I–V](../../figures/mosfet_iv_approaches_01.png)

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

![MOSFET Subthreshold Conduction](../../figures/mosfet_subthreshold_01.png)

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

![MOSFET Intrinsic Capacitances](../../figures/mosfet_capacitances_01.png)

**[Full derivation with all 6 figures →](17_mosfet_capacitances.md)**  ·  [Notebook](17_mosfet_capacitances.ipynb)


Run this part: `python scripts/run_notebooks.py 2_long_channel_mosfet`
