# MOSFET Intrinsic Capacitances: Channel Charge, Meyer Model, Charge Partition and $`f_T`$

**Abstract.** We derive and test the intrinsic capacitances of the long-channel MOSFET in each region:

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

## Setup

**Computed output.**

```
V_t0 = 0.500 V, V_FB = -0.574 V, m = 1.1445, gamma = 0.2638
WL C_ox = 69.06 fF, (2/3) WL C_ox = 46.04 fF, WL C_ox/2 = 34.53 fF, overlap W L_ov C_ox = 3.45 fF per side
```

## Subthreshold and screening: exact split C–V at $`V_{DS}=0`$

With source and drain tied together ($`V_{DS}=0`$, $`V_{SB}=0`$), the MOSFET is a gated diode. Its gate charge responds to a gate-voltage change in two ways:

- by **holes and depletion charge**, which come from the body: $`C_{gb}=-\partial Q_B/\partial V_G`$
- by **inversion electrons**, which come from the source and drain: $`C_{gc}=C_{gs}+C_{gd}=-\partial Q_{inv}/\partial V_G`$

Measuring these separately ("split C–V") is a standard way to extract mobility.

Using the exact first-integral charge of Chapter 12 (MOS Capacitances and C–V):

```math
Q_{si}=-K\sqrt{g(\phi_s)},\quad Q_B=-K\sqrt{e^{-\phi_s/\phi_t}+\tfrac{\phi_s}{\phi_t}-1},\quad Q_{inv}=Q_{si}-Q_B,\quad V_{GB}=V_{FB}+\phi_s-\frac{Q_{si}}{C_{ox}}.
```

**Notes, subthreshold.** Only depletion charge exists, so

```math
C'_{gb}=WL\Big(\frac1{C_{ox}}+\frac1{C_{dep}}\Big)^{-1},\qquad C_{gs}\approx C_{gd}\approx0.
```

**Computed output.**

```
V_GS = V_t-0.3 V: C_gb = 0.1507, C_gs+C_gd = 0.0000, C_gg = 0.1507  (x WL C_ox)
V_GS = V_t+0.0 V: C_gb = 0.1139, C_gs+C_gd = 0.1103, C_gg = 0.2242  (x WL C_ox)
V_GS = V_t+0.3 V: C_gb = 0.0210, C_gs+C_gd = 0.8269, C_gg = 0.8478  (x WL C_ox)
V_GS = V_t+1.0 V: C_gb = 0.0065, C_gs+C_gd = 0.9450, C_gg = 0.9515  (x WL C_ox)
```

![MOSFET Intrinsic Capacitances: Subthreshold and screening: exact split C–V at $`V_{DS}=0`$.](../../figures/mosfet_capacitances_01.png)

**Reading the figure above.**

- **Subthreshold:** the gate couples only to the body, and $`C_{gb}`$ follows the notes' series formula (dashed).
- **Strong inversion:** $`C_{gb}`$ collapses, because the inversion layer screens the body. The channel capacitance rises toward $`C_{ox}`$. This confirms "inversion charge screening ⇒ $`C_{gb}\approx0`$".
- **Near $`V_t`$:** the handover is gradual, spread over a few hundred millivolts of moderate inversion, not the sharp step drawn in the notes.
- **At $`V_t`$:** $`C_{gb}`$ and $`C_{gs}+C_{gd}`$ are comparable (the equal depletion/inversion capacitances found in Chapter 12 (MOS Capacitances and C–V)).
- The channel capacitance stays somewhat below $`WLC_{ox}`$ even well above $`V_t`$, because the inversion layer has a finite capacitance $`|Q_{inv}|/2\phi_t`$ in series with the oxide.

## Channel charge along the channel

**Notes, linear region (trapezoid).** With $`Q_{inv}(0)=-C_{ox}V_{ov}`$ and $`Q_{inv}(L)=-C_{ox}(V_{ov}-mV_{DS})`$, treating the profile as a straight line in $`x`$:

```math
Q'_{inv}=W\frac L2\big[Q_{inv}(0)+Q_{inv}(L)\big]=-WLC_{ox}\Big(V_{ov}-\frac m2V_{DS}\Big).
```

**Exact (GCA + continuity).** Integrating $`I_D`$ from $`0`$ to $`x`$ and from $`0`$ to $`L`$, and equating them, gives a quadratic in $`V`$. Its physical root is

```math
V(x)=\frac{V_{ov}}m-\sqrt{\Big(\frac{V_{ov}}m\Big)^2-2\frac xL\frac{V_{ov}}mV_{DS}+\frac xLV_{DS}^2},
```

```math
Q_{inv}(x)=-C_{ox}\big(V_{ov}-mV(x)\big)=-C_{ox}\sqrt{V_{ov}^2-2\frac xLV_{ov}(mV_{DS})+\frac xL(mV_{DS})^2}.
```

With $`a=V_{ov}`$ and $`b=V_{ov}-mV_{DS}`$, this is $`|Q_{inv}(x)|=C_{ox}\sqrt{a^2-(a^2-b^2)x/L}`$, and

```math
Q'_{inv}=-W\!\int_0^L|Q_{inv}|dx=-\frac23WLC_{ox}\frac{a^3-b^3}{a^2-b^2}=-\frac23WLC_{ox}\frac{a^2+ab+b^2}{a+b}.
```

At pinch-off ($`b=0`$), $`Q_{inv}=-C_{ox}V_{ov}\sqrt{1-x/L}`$ and $`Q'_{inv}=-\frac23WLC_{ox}V_{ov}`$.

At $`V_{DS}\to0`$ ($`b\to a`$), both expressions give $`-WLC_{ox}V_{ov}`$.

**Computed output.**

```
pinch-off: numerical W*int Q dx / (WL C_ox V_ov) = -0.666667 (2/3 = 0.666667)
V_DS = 0.25 V_Dsat: exact 0.8810, trapezoid 0.8750
V_DS = 0.5 V_Dsat: exact 0.7778, trapezoid 0.7500
V_DS = 0.75 V_Dsat: exact 0.7000, trapezoid 0.6250
V_DS = 1.0 V_Dsat: exact 0.6667, trapezoid 0.5000
```

![MOSFET Intrinsic Capacitances: Channel charge along the channel.](../../figures/mosfet_capacitances_02.png)

**Reading Figure 17.1.**

- The exact charge stays close to its source value along most of the channel and collapses only near the drain. The trapezoid underestimates it everywhere except at the two ends.
- The total charge falls from 1 to 2/3, not from 1 to 1/2. The notes' saturation analysis is exact, but the trapezoid used in the linear region is not consistent with it.

## Gate capacitances from terminal charge derivatives

**Definition.** The intrinsic capacitances are derivatives of the gate charge $`Q_G`$ with respect to each terminal voltage, with the other terminals held fixed:

```math
C_{gs}=-\frac{\partial Q_G}{\partial V_S},\qquad C_{gd}=-\frac{\partial Q_G}{\partial V_D},\qquad C_{gb}=-\frac{\partial Q_G}{\partial V_B},\qquad C_{gg}=\frac{\partial Q_G}{\partial V_G}=C_{gs}+C_{gd}+C_{gb}.
```

**Meyer model ($`m=1`$, body charge ignored).** With $`Q_G=-Q'_{inv}=\frac23WLC_{ox}\frac{a^2+ab+b^2}{a+b}`$, $`a=V_{GS}-V_t`$ and $`b=V_{GD}-V_t`$:

```math
C_{gs}=\frac{\partial Q_G}{\partial a}=\frac23WLC_{ox}\Big[1-\Big(\frac{b}{a+b}\Big)^2\Big],\qquad C_{gd}=\frac{\partial Q_G}{\partial b}=\frac23WLC_{ox}\Big[1-\Big(\frac{a}{a+b}\Big)^2\Big].
```

- At $`V_{DS}=0`$ ($`a=b`$): $`C_{gs}=C_{gd}=\frac12WLC_{ox}`$ (notes, linear).
- At pinch-off ($`b=0`$): $`C_{gs}=\frac23WLC_{ox}`$ and $`C_{gd}=0`$ (notes, saturation).
- In between, both vary smoothly.

**Charge-sheet model (numerical).** For a more complete reference we use the pinned-surface charge-sheet model with the exact body charge. Along the channel, $`\phi_s=2\phi_f+V_{SB}+V`$, and per unit area

```math
Q_{inv}(V)=-C_{ox}\big[V_{GB}-V_{FB}-\phi_s\big]+\gamma C_{ox}\sqrt{\phi_s},\qquad Q_B=-\gamma C_{ox}\sqrt{\phi_s},\qquad Q_G=-(Q_{inv}+Q_B).
```

We integrate along $`x`$ using continuity, $`dx\propto|Q_{inv}|dV`$; the drain end is clamped at $`V_{Dsat}`$ in saturation. Below threshold we use the depletion solution $`V_{GB}=V_{FB}+\phi_s+\gamma\sqrt{\phi_s}`$. Then all derivatives are taken numerically. This includes $`m>1`$ and the non-zero $`C_{gb}`$ in saturation.

**Computed output.**

```
Charge-sheet model, normalised to WL C_ox:   C_gs    C_gd    C_gb    C_gg   (sum check)
   V_GS=0.3, V_DS=1.0    (subthreshold      ): -0.000  -0.000   0.140   0.140  ( 0.140)
   V_GS=1.2, V_DS=0.0001 (linear, V_DS -> 0 ):  0.500   0.500   0.000   1.000  ( 1.000)
   V_GS=2.5, V_DS=0.5    (linear            ):  0.551   0.441   0.000   0.992  ( 0.992)
   V_GS=1.0, V_DS=1.5    (saturation        ):  0.668  -0.000   0.034   0.702  ( 0.702)
   V_GS=2.0, V_DS=2.0    (saturation        ):  0.670  -0.000   0.026   0.695  ( 0.695)

m-model expectation in saturation: C_gs = 2/3 = 0.667; C_gb = (m-1)/(3m) = 0.042
```

**Checks.**

- The terminal capacitances add up to $`C_{gg}`$ in every region.
- In saturation, the charge-sheet model gives $`C_{gs}\approx\frac23WLC_{ox}`$ and $`C_{gd}=0`$, as in the notes, plus a small $`C_{gb}`$ of 0.026–0.034 $`WLC_{ox}`$. The depletion charge near the drain still responds to the gate, so "$`C_{gb}=0`$" is only approximate. The linearised-charge estimate $`\frac{m-1}{3m}WLC_{ox}=0.042\,WLC_{ox}`$ slightly overestimates it, because the exact depletion charge grows only as $`\sqrt{\phi_s}`$.
- In subthreshold, $`C_{gb}`$ is the series depletion value and $`C_{gs}=C_{gd}=0`$.

## The C–V curve at fixed $`V_{DS}`$: step model vs Meyer vs charge-sheet

At a fixed $`V_{DS}`$, raising $`V_{GS}`$ takes the device from subthreshold into **saturation** first ($`V_{GS}<V_t+mV_{DS}`$), and only then into the **linear** region. The overlap capacitance $`C_{ov}=WL_{ov}C_{ox}`$ (50 nm per side here) is added to $`C_{gs}`$ and $`C_{gd}`$ in all three models. This is the "zero error due to parasitics" in the notes' sketch.

**Computed output.**

```
V_GS = 1.66 V: step  C_gs,C_gd = 0.500, 0.500;  Meyer = 0.657, 0.153;  charge-sheet = 0.668, 0.050, C_gb = 0.024
V_GS = 2.15 V: step  C_gs,C_gd = 0.500, 0.500;  Meyer = 0.613, 0.324;  charge-sheet = 0.629, 0.287, C_gb = 0.006
V_GS = 3.50 V: step  C_gs,C_gd = 0.500, 0.500;  Meyer = 0.560, 0.427;  charge-sheet = 0.568, 0.416, C_gb = 0.000
```

![MOSFET Intrinsic Capacitances: The C–V curve at fixed $`V_{DS}`$: step model vs Meyer vs charge-sheet.](../../figures/mosfet_capacitances_03.png)

**Reading Figure 17.3.**

- **(a)** The notes' piecewise model has abrupt steps at $`V_t`$ and at $`V_t+mV_{DS}`$.
- **(b, c)** Entering the linear region, $`C_{gs}`$ falls *gradually* from 2/3 toward 1/2 and $`C_{gd}`$ rises gradually from 0. They approach equality only deep in the linear region ($`V_{GS}\gg V_t+mV_{DS}`$), as $`V_{DS}/V_{ov}\to0`$.
- The charge-sheet model also shows:
  - $`C_{gb}`$ is non-zero in subthreshold (the series depletion value) and small but non-zero in saturation.
  - $`m>1`$ shifts the saturation boundary to $`V_t+mV_{DS}`$.
- **Overlap:** the overlap capacitance ($`\approx`$ 5% of $`WLC_{ox}`$ per side here) is the floor under $`C_{gs}`$ and $`C_{gd}`$ in every region. In short-channel devices it is a much larger fraction.

The step at $`V_t`$ itself is also smoothed in reality, by moderate inversion (the figure above).

## Capacitances vs $`V_{DS}`$

At a fixed $`V_{GS}`$, increasing $`V_{DS}`$ moves the device from deep linear ($`C_{gs}=C_{gd}=\frac12WLC_{ox}`$) to pinch-off ($`C_{gs}=\frac23`$, $`C_{gd}=0`$). Beyond pinch-off they stay constant (no CLM in this model).

![MOSFET Intrinsic Capacitances: Capacitances vs $`V_{DS}`$.](../../figures/mosfet_capacitances_04.png)

**Reading Figure 17.4.** As the drain end of the channel thins, the drain loses control of the channel charge ($`C_{gd}\to0`$), and the source takes over, so $`C_{gs}`$ rises to 2/3.

- Meyer saturates at $`V_{DS}=V_{ov}`$, the charge-sheet model at $`V_{ov}/m`$.
- $`C_{gb}`$ rises from 0 in deep linear to about 0.03 $`WLC_{ox}`$ at pinch-off (linearised estimate $`(m-1)/3m=0.042`$).

## Charge partition (Ward–Dutton) and transcapacitances

**Why Meyer is incomplete.** The Meyer model computes capacitances from the gate charge only and assumes they are reciprocal ($`C_{gd}=C_{dg}`$). For transient simulation one also needs **how the channel charge is split between the source and drain terminals**. The Ward–Dutton partition, which follows from the continuity equation, weights each slice of channel charge by its position:

```math
Q_D=W\!\int_0^L\frac xLQ_{inv}(x)\,dx,\qquad Q_S=Q'_{inv}-Q_D.
```

**Results.**

- At $`V_{DS}=0`$ the split is 50/50.
- In saturation, with $`Q_{inv}=-C_{ox}V_{ov}\sqrt{1-x/L}`$:

```math
Q_D=-WLC_{ox}V_{ov}\int_0^1u\sqrt{1-u}\,du=-\frac4{15}WLC_{ox}V_{ov},\qquad\frac{Q_D}{Q'_{inv}}=\frac{4/15}{2/3}=0.4.
```

This is the classic **40/60** partition.

**Non-reciprocity.** Because $`Q_D`$ depends on $`V_G`$ even in saturation, the transcapacitance $`C_{dg}=-\partial Q_D/\partial V_G\ne0`$, while $`C_{gd}=-\partial Q_G/\partial V_D=0`$. Charge-conserving compact models (BSIM, PSP) therefore use a full non-reciprocal capacitance matrix.

**Computed output.**

```
saturation: Q_D/Q_inv = 0.4000 (0.4), Q_S/Q_inv = 0.6000 (0.6); Q_D/(WL C_ox V_ov) = -0.2667 (-4/15 = -0.2667)
C_dg = 0.2667 WLC_ox vs C_gd = -0.0000 WLC_ox at V_ov = 0.66 V
```

![MOSFET Intrinsic Capacitances: Charge partition (Ward–Dutton) and transcapacitances.](../../figures/mosfet_capacitances_05.png)

**Reading Figure 17.5.**

- **(a)** The drain's share of the channel charge falls from 50% to exactly 40% at pinch-off.
- **(b)** In saturation the drain *terminal* still sees charge moving when the gate changes: $`C_{dg}=\frac4{15}WLC_{ox}`$. Yet the gate sees no charge change when the drain moves ($`C_{gd}=0`$).
- Simple reciprocal capacitor networks (like the notes' $`C_{gs}`$, $`C_{gd}`$, $`C_{gb}`$) cannot capture this. That is why circuit simulators use charge-based, non-reciprocal models.

## Transit frequency $`f_T`$

The unity-current-gain frequency in saturation is

```math
f_T=\frac{g_m}{2\pi C_{gg}},\qquad g_m=\mu C_{ox}\frac WL\frac{V_{ov}}{m},\qquad C_{gg}\approx\frac23WLC_{ox}+2C_{ov}+C_{gb}.
```

Intrinsic, without overlap or $`C_{gb}`$:

```math
f_T=\frac{3\mu V_{ov}}{4\pi mL^2}.
```

This equals $`1/(2\pi\tau)`$ with the transit time $`\tau=\frac43L^2/\mu V_{ov}`$ from Chapter 15 (MOSFET I–V: Alternative Approaches) (for $`m=1`$). The $`\frac23`$ in $`C_{gs}`$ and the $`\frac43`$ in $`\tau`$ are the same physics.

Overlap capacitance does not scale with $`L`$, so it limits $`f_T`$ in short devices.

**Computed output.**

```
L = 0.1 um, V_ov = 0.5 V: f_T = 162.76 GHz with overlap, 392.41 GHz intrinsic; check 3 mu V_ov/(4 pi m L^2) = 417.18 GHz (C_gb excluded)
L = 0.25 um, V_ov = 0.5 V: f_T = 40.14 GHz with overlap, 62.79 GHz intrinsic; check 3 mu V_ov/(4 pi m L^2) = 66.75 GHz (C_gb excluded)
L = 1 um, V_ov = 0.5 V: f_T = 3.44 GHz with overlap, 3.92 GHz intrinsic; check 3 mu V_ov/(4 pi m L^2) = 4.17 GHz (C_gb excluded)
```

![MOSFET Intrinsic Capacitances: Transit frequency $`f_T`$.](../../figures/mosfet_capacitances_06.png)

**Reading Figure 17.6.**

- Long-channel $`f_T`$ grows linearly with $`V_{ov}`$ and as $`1/L^2`$.
- At $`L=1`$ $`\mu`$m and $`V_{ov}=0.5`$ V it is a few GHz. At short $`L`$, the fixed overlap capacitance becomes a large share of $`C_{gg}`$, and $`f_T`$ falls below the intrinsic value (dashed).
- Real short-channel devices also hit velocity saturation, which makes $`f_T\approx v_{sat}/(2\pi L)`$, so $`f_T\propto1/L`$ rather than $`1/L^2`$.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | Subthreshold | $`C'_{gb}=WL(1/C_{ox}+1/C_{dep})^{-1}`$, $`C_{gs}\approx C_{gd}\approx0`$ | Correct (the figure above). In accumulation $`C_{gb}\to WLC_{ox}`$. |
| 2 | Linear | "Inversion charge screening ⇒ $`C_{gb}\approx0`$" | Correct; the handover is gradual over moderate inversion (the figure above). |
| 3 | Linear | Trapezoid $`Q'_{inv}=W\frac L2[Q(0)+Q(L)]`$ "assuming GCA" | Not consistent with GCA + continuity. The charge is linear in $`V`$, not in $`x`$. Exact: $`-\frac23WLC_{ox}\frac{a^2+ab+b^2}{a+b}`$ (Figure 17.1). |
| 4 | Linear | $`C'_g=WLC_{ox}`$, $`C_{gs}=C_{gd}=WLC_{ox}/2`$ | Exact only as $`V_{DS}\to0`$. In general $`C_{gg}=\frac23WLC_{ox}\frac{a^2+4ab+b^2}{(a+b)^2}`$ (falls to 2/3 at pinch-off), and Meyer $`C_{gs}`$, $`C_{gd}`$ vary smoothly (Figs. 5, 6). |
| 5 | Saturation | $`V(x)`$ root, $`Q_i=-C_{ox}V_{ov}\sqrt{1-x/L}`$, $`C_{gs}=\frac23WLC_{ox}`$, $`C_{gd}\approx0`$ | Correct; verified numerically. The $`V(x)`$ formula holds for all $`V_{DS}\le V_{Dsat}`$. |
| 6 | Saturation | $`C_{gb}`$ not discussed | Small but non-zero: 0.026–0.034 $`WLC_{ox}`$ here (linearised estimate $`\frac{m-1}{3m}=0.042`$) (Figure 17.4). |
| 7 | C–V sketch | Abrupt steps at $`V_t`$ and $`V_t+mV_{DS}`$ | Both transitions are smooth: moderate inversion at $`V_t`$, Meyer at the linear/saturation boundary (Figure 17.3). |
| 8 | C–V sketch | $`C_g`$ drawn on $`C_{gs}`$ in sub-$`V_t`$ and saturation | $`C_g=C_{gs}+C_{gd}`$ must lie above $`C_{gs}`$ by $`C_{gd}`$. In sub-$`V_t`$ the total gate capacitance is dominated by $`C_{gb}`$, which is not drawn. |
| 9 | C–V sketch | Overlap written "$`WLC_{ov}`$" | Overlap scales with $`W`$, not $`L`$: $`C_{ov}\approx WL_{ov}C_{ox}`$ per side. |
| 10 | General | Capacitances from gate charge only (Meyer) | Not charge-conserving. The Ward–Dutton partition gives 40/60 and non-reciprocal $`C_{dg}\ne C_{gd}`$ (Figure 17.5). |

## Conclusions

1. Who supplies the charge decides the capacitance:
   - subthreshold: the body, via the depletion edge, so $`C_{gb}`$
   - inversion: the source and drain, which screen the body, so $`C_{gs}`$ and $`C_{gd}`$
2. The exact channel charge follows $`|Q_{inv}|=C_{ox}\sqrt{a^2-(a^2-b^2)x/L}`$. Its total falls from $`WLC_{ox}V_{ov}`$ to $`\frac23WLC_{ox}V_{ov}`$, giving $`C_{gs}=\frac23WLC_{ox}`$ and $`C_{gd}=0`$ at pinch-off.
3. Between deep linear and pinch-off, $`C_{gs}`$ and $`C_{gd}`$ vary smoothly (Meyer formulas). The notes' step model is the limiting case.
4. A complete, charge-conserving description needs the source/drain partition (40/60 in saturation) and non-reciprocal transcapacitances.
5. Long-channel $`f_T=3\mu V_{ov}/(4\pi mL^2)`$; overlap and velocity saturation limit it in short devices.

**Possible extensions:** quantum-mechanical (inversion-layer centroid) and poly-depletion corrections to $`C_{ox}`$; fringe and junction capacitances; non-quasi-static (NQS) channel response at frequencies near $`f_T`$; split-C–V mobility extraction from $`C_{gc}(V_{GS})`$ and $`I_D(V_{GS})`$; BSIM charge models.
