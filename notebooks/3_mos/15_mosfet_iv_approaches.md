# MOSFET I–V: Linearised Charge, Charge-Control Picture, Saturation and Channel-Length Modulation

**Abstract.** We derive the long-channel MOSFET current in two further ways and test both.

- **Approach 2** linearises the inversion charge along the channel, $`Q_{inv}=-C_{ox}(V_{GS}-V_t-mV)`$, before integrating.
- **Approach 3** is the charge-control picture: current = average channel charge $`\times`$ drift velocity / length.

Both reproduce $`I_D=\mu C_{ox}\frac WL[(V_{GS}-V_t)V_{DS}-\frac m2V_{DS}^2]`$. We show that Approach 3 is exact only because two errors cancel: a uniform-field velocity, and a position-averaged charge. The correct statement is an average over channel *voltage*. The true channel charge at saturation is $`\frac23WLC_{ox}V_{ov}`$, the origin of $`C_{gs}=\frac23WLC_{ox}`$.

We then derive saturation ($`V_{Dsat}=V_{ov}/m`$, $`I_{Dsat}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$) and channel-length modulation, $`I_{Dsat}\propto(1-\Delta L/L)^{-1}\approx1+\lambda V_{DS}`$, with $`r_o=V_A/I_D`$. We compare the empirical $`\lambda`$ model with the physical pinch-off depletion length $`\Delta L=\sqrt{2\varepsilon_{si}(V_{DS}-V_{Dsat})/qN_a}`$, extract the Early voltage and its length dependence, and map the intrinsic gain $`g_mr_o`$ against channel length and overdrive.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) (Approach 1, bulk-charge model, channel profiles).

## Setup

**Computed output.**

```
N_a = 1e+17, t_ox = 5 nm: C_ox = 6.906e-07 F/cm^2, phi_f = 0.4167 V, gamma = 0.2638
V_t0 = 0.500 V, m = 1.1445, W_dm = 103.8 nm, 3 t_ox/W_dm = 0.144
```

## Approach 2: the linearised inversion charge

**Inversion charge.** From potential balance $`V_{ox}=V_{GB}-V_{FB}-\phi_s`$, charge balance $`Q_{dep}+Q_{inv}=-C_{ox}V_{ox}`$, and pinning $`\phi_s=2\phi_f+V_{SB}+V`$:

```math
Q_{inv}=-C_{ox}\big[V_{GS}-V_{FB}-2\phi_f-V\big]+\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V_{SB})}\Big[1+\frac{V}{2\phi_f+V_{SB}}\Big]^{1/2}.
```

**Linearise.** Expand the square root to first order, $`\sqrt{1+z}\approx1+z/2`$. The constant part combines with $`V_{FB}+2\phi_f`$ to give $`V_t`$. The coefficient of $`V`$ is

```math
\frac{\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V_{SB})}}{2(2\phi_f+V_{SB})C_{ox}}=\frac{\varepsilon_{si}}{W_{dm}C_{ox}}=\frac{C_{dm}}{C_{ox}}.
```

Hence

```math
\boxed{Q_{inv}(V)=-C_{ox}\big[V_{GS}-V_t-mV\big],\qquad m=1+\frac{C_{dm}}{C_{ox}}}
```

**Integrate** with $`I_D=-\mu\frac WL\int_0^{V_{DS}}Q_{inv}dV`$:

```math
I_D=\mu C_{ox}\frac WL\int_0^{V_{DS}}(V_{ov}-mV)\,dV=\mu C_{ox}\frac WL\Big[V_{ov}V_{DS}-\frac m2V_{DS}^2\Big].
```

This is identical to Approach 1, where the integral was expanded to second order instead. A first-order expansion of the integrand *is* a second-order expansion of its integral.

**Physical meaning.** Each volt of channel potential removes $`mC_{ox}`$ of inversion charge per unit area: $`C_{ox}`$ because the gate–channel voltage falls, $`C_{dm}`$ because the depletion region deepens.

**Computed output.**

```
Approach 2: -mu W/L int Q_lin dV = 1.088404 mA, m-model formula = 1.088404 mA
```

**Computed output.**

```
V_GS = 1.0: V_Dsat exact = 0.443 V, linear (V_ov/m) = 0.437 V
V_GS = 2.0: V_Dsat exact = 1.351 V, linear (V_ov/m) = 1.311 V
V_GS = 3.0: V_Dsat exact = 2.276 V, linear (V_ov/m) = 2.184 V
```

![MOSFET I–V: Alternative Approaches: Approach 2: the linearised inversion charge.](../../figures/mosfet_iv_approaches_01.png)

**Reading Figure 15.1.**

- **(a)** The exact charge is slightly *convex*: the depletion charge grows as $`\sqrt{V}`$, so the local slope $`mC_{ox}`$ decreases toward the drain. The linear charge (dashed) therefore hits zero a little early, so $`V_{Dsat}`$ is underestimated by 1–4%. The $`m=1`$ line (dotted) overestimates the charge everywhere.
- **(b)** The *local* error is large only very near pinch-off, where the charge itself vanishes. It contributes little to the integral, so the current error stays within a few percent (Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) §9).

## Approach 3: the charge-control picture, and why it works

**The notes' argument ($`m=1`$).**

- The gate overdrive is $`V_{ov}`$ at the source and $`V_{ov}-V_{DS}`$ at the drain, with average $`V_{ov}-V_{DS}/2`$.
- The channel charge is $`|Q|=WLC_{ox}(V_{ov}-V_{DS}/2)`$.
- The drift velocity is $`v=\mu V_{DS}/L`$.
- The current is $`I=|Q|/t_{transit}=\frac{|Q|}{L}v`$.

```math
I_D=WC_{ox}\Big(V_{ov}-\frac{V_{DS}}2\Big)\mu\frac{V_{DS}}{L}=\mu C_{ox}\frac WL\Big[V_{ov}V_{DS}-\frac{V_{DS}^2}2\Big].
```

**Two hidden assumptions, both false.**

1. *Uniform field* $`V_{DS}/L`$. The field crowds toward the drain (Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) §8).
2. *Total charge = charge at the mid-voltage.* Since $`V(x)`$ is nonlinear, the channel spends more length at low $`V`$, where the charge is high. The true total charge is larger.

**Exact total charge ($`m=1`$).** Continuity gives $`dx=\mu W|Q_{inv}|dV/I_D`$. Then

```math
Q_{tot}=W\!\int_0^L|Q_{inv}|dx=\frac{\mu W^2}{I_D}\int_0^{V_{DS}}|Q_{inv}|^2dV=\frac23WLC_{ox}\frac{V_{ov}^3-(V_{ov}-V_{DS})^3}{V_{ov}^2-(V_{ov}-V_{DS})^2}.
```

At saturation ($`V_{DS}=V_{ov}`$): $`Q_{tot}=\frac23WLC_{ox}V_{ov}`$, not $`\frac12`$.

**Why the answer is still right.** The exact identity is

```math
I_D=\mu\frac WL\int_0^{V_{DS}}|Q_{inv}|dV=\mu\frac{W}{L}V_{DS}\,\langle|Q_{inv}|\rangle_V,
```

an average over channel **voltage**, not position. For a charge linear in $`V`$, the voltage-average equals the value at $`V_{DS}/2`$. The notes' "average potential" step is therefore exactly right when read as a voltage-average. The physical picture of charge plus transit time must use the true charge and the true transit time:

```math
\tau=\frac{Q_{tot}}{I_D},\qquad\tau_{sat}=\frac{\frac23WLC_{ox}V_{ov}}{\mu C_{ox}\frac WL\frac{V_{ov}^2}{2}}=\frac43\frac{L^2}{\mu V_{ov}}.
```

**Computed output.**

```
V_DS/V_ov = 0.25: Q_tot exact/(WLC_ox V_ov) = 0.8810, notes 0.8750; transit exact = 100.7 ps, notes = 100.0 ps
V_DS/V_ov = 0.50: Q_tot exact/(WLC_ox V_ov) = 0.7778, notes 0.7500; transit exact = 51.9 ps, notes = 50.0 ps
V_DS/V_ov = 1.00: Q_tot exact/(WLC_ox V_ov) = 0.6667, notes 0.5000; transit exact = 33.3 ps, notes = 25.0 ps
```

![MOSFET I–V: Alternative Approaches: Approach 3: the charge-control picture, and why it works.](../../figures/mosfet_iv_approaches_02.png)

**Reading Figure 15.2.**

- **(a)** The true channel charge falls from $`WLC_{ox}V_{ov}`$ to $`\frac23WLC_{ox}V_{ov}`$ at saturation, while the notes' estimate falls to $`\frac12`$.
- **(b)** The true transit time stays finite ($`\frac43L^2/\mu V_{ov}=33`$ ps here), while the notes' $`L^2/\mu V_{DS}`$ underestimates it at saturation.
- **(c)** The charge is underestimated and the velocity overestimated by exactly compensating factors, so the current is exact.

For dynamics (gate capacitance $`C_{gs}=\frac23WLC_{ox}`$, transit-time-limited $`f_T`$, non-quasi-static effects) the correct charge and transit time must be used.

## Impact of $`m`$ and the need for a saturation model

```math
m=1+\frac{C_{dm}}{C_{ox}}=1+\frac{\varepsilon_{si}}{\varepsilon_{ox}}\frac{t_{ox}}{W_{dm}}\approx1+\frac{3t_{ox}}{W_{dm}}.
```

When $`W_{dm}\gg3t_{ox}`$, $`m\approx1`$ and $`I_D=\mu C_{ox}\frac WL[V_{ov}-\frac{V_{DS}}2]V_{DS}`$.

The triode parabola peaks at $`V_{DS}=V_{ov}/m`$. Beyond that it would *fall*, which is the "?" in the notes' sketch. A falling current would mean negative output conductance, which is unphysical. The parabola is invalid there because $`Q_{inv}`$ would be negative (holes!) near the drain. A separate saturation model is needed.

![MOSFET I–V: Alternative Approaches: Impact of $`m`$ and the need for a saturation model.](../../figures/mosfet_iv_approaches_03.png)

## Saturation: pinch-off

At the drain, $`Q_{inv}(V_{DS})=0`$:

```math
0=-C_{ox}\big[V_{ov}-mV_{Dsat}\big]\ \Rightarrow\ \boxed{V_{Dsat}=\frac{V_{ov}}m}
```

```math
I_{Dsat}=\mu C_{ox}\frac WL\Big[V_{ov}-\frac m2\frac{V_{ov}}m\Big]\frac{V_{ov}}m\ \Rightarrow\ \boxed{I_{Dsat}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}}
```

**Physical meaning.** For $`V_{DS}>V_{Dsat}`$, the inversion layer ends at a pinch-off point. Beyond it, a short depleted high-field region carries the electrons to the drain. Continuity, $`n_1v_1=n_2v_2`$ as sketched in the notes, means that where the density collapses the velocity must rise (in reality it saturates at about $`10^7`$ cm/s, and the electrons travel slightly below the surface).

The extra drain voltage $`V_{DS}-V_{Dsat}`$ drops across this region, so the channel itself still sees $`V_{Dsat}`$. To first order the current is independent of $`V_{DS}`$, and the device is a current source.

**Square-law and transconductance.**

- $`\sqrt{I_{Dsat}}\propto V_{ov}`$.
- $`g_m=\partial I_{Dsat}/\partial V_{GS}=\mu C_{ox}\frac WL\frac{V_{ov}}{m}=\frac{2I_D}{V_{ov}}`$.

**Computed output.**

```
 V_GS | V_Dsat exact  V_ov/m | I_Dsat exact (mA)  m-model  error
  1.0 |    0.443     0.437 |    0.3046        0.3017  -0.94%
  1.5 |    0.894     0.874 |    1.2271        1.2069  -1.65%
  2.0 |    1.351     1.311 |    2.7771        2.7155  -2.22%
  2.5 |    1.812     1.747 |    4.9609        4.8275  -2.69%
  3.0 |    2.276     2.184 |    7.7835        7.5429  -3.09%
```

## Channel-length modulation: $`\Delta L`$, $`\lambda`$, $`V_A`$ and $`r_o`$

**Notes' model.** The pinch-off point moves toward the source by $`\Delta L`$, so the effective length is $`L-\Delta L`$:

```math
I_{Dsat}=\mu C_{ox}\frac{W}{L-\Delta L}\frac{V_{ov}^2}{2m}=I_{D0}\Big(1-\frac{\Delta L}L\Big)^{-1}\approx I_{D0}\Big(1+\frac{\Delta L}L\Big),\qquad I_{D0}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}.
```

With the empirical $`\Delta L/L=\lambda V_{DS}`$:

```math
I_{Dsat}=I_{D0}(1+\lambda V_{DS}),\qquad r_o=\Big(\frac{\partial I_D}{\partial V_{DS}}\Big)^{-1}=\frac1{\lambda I_{D0}}=\frac{1+\lambda V_{DS}}{\lambda I_D}\approx\frac1{\lambda I_D}=\frac{V_A}{I_D}.
```

The saturation lines extrapolate to $`I_D=0`$ at $`V_{DS}=-1/\lambda\equiv-V_A`$, the **Early voltage**.

**Physical model.** The pinch-off region is a one-sided depletion layer supporting $`V_{DS}-V_{Dsat}`$:

```math
\Delta L\approx\sqrt{\frac{2\varepsilon_{si}(V_{DS}-V_{Dsat})}{qN_a}}.
```

This gives:

- $`\Delta L\propto\sqrt{V_{DS}-V_{Dsat}}`$, so $`\lambda`$ is not constant: the output conductance falls as $`V_{DS}`$ rises.
- $`\lambda\propto1/L`$, so $`V_A\propto L`$. Long devices are better current sources.

(This simple 1D estimate overstates $`\Delta L`$, since fields from the drain junction and the gate also matter, but it captures the trends.)

**Computed output.**

```
V_DS - V_Dsat = 0.25 V: Delta L = 57 nm (5.7% of 1 um)
V_DS - V_Dsat = 0.50 V: Delta L = 80 nm (8.0% of 1 um)
V_DS - V_Dsat = 1.00 V: Delta L = 114 nm (11.4% of 1 um)
V_DS - V_Dsat = 2.00 V: Delta L = 161 nm (16.1% of 1 um)

   L      fitted lambda (1/V)   V_A = 1/lambda (V)   V_A/L (V/um)
  0.5 um     0.2025                4.94            9.87
  1.0 um     0.0707               14.14            14.14
  2.0 um     0.0307               32.53            16.26
  5.0 um     0.0114               87.65            17.53
```

![MOSFET I–V: Alternative Approaches: Channel-length modulation: $`\Delta L`$, $`\lambda`$, $`V_A`$ and $`r_o`$.](../../figures/mosfet_iv_approaches_04.png)

**Reading Figure 15.5.**

- **(a)** The physical $`\Delta L`$ model gives a saturation current that keeps rising with $`V_{DS}`$. The constant-$`\lambda`$ model (dashed) is its straight-line fit; as in SPICE Level 1, its $`(1+\lambda V_{DS})`$ factor also slightly raises the triode region.
- **(b)** The fitted saturation lines all extrapolate to the same intercept $`-V_A=-14`$ V for $`L=1`$ $`\mu`$m.
- **(c)** The local Early voltage is *not* constant. Just above $`V_{Dsat}`$ the square-root $`\Delta L`$ changes fastest, so $`r_o`$ is smallest there. $`V_A`$ grows with $`V_{DS}`$ and with $`L`$. (The steep rise right at $`V_{Dsat}`$ is an artefact of the abrupt 1D model; real devices are smoother.)
- **(d)** $`V_A`$ grows with $`L`$: 4.9, 14, 33 and 88 V for 0.5, 1, 2 and 5 $`\mu`$m. That is slightly faster than linearly, because $`(1-\Delta L/L)^{-1}`$ is more nonlinear in short channels. A longer channel means a higher $`r_o`$ at the same current, the analogue designer's main knob.

## Intrinsic gain $`g_mr_o`$

In saturation, $`g_m=2I_D/V_{ov}`$ and $`r_o=V_A/I_D`$, so

```math
A_{v0}=g_mr_o=\frac{2V_A}{V_{ov}}\propto\frac{L}{V_{ov}}.
```

The gain is independent of current (in this model). It is raised by a longer channel and a smaller overdrive, at the cost of speed ($`f_T\propto\mu V_{ov}/L^2`$) and area.

We compute $`g_m`$ and $`g_{ds}`$ numerically from the physical CLM model at $`V_{DS}=1.5`$ V.

**Computed output.**

```
L = 0.5 um, V_ov = 0.2 V: g_m = 1.293 mS, r_o = 57.1 kOhm, g_m r_o = 74
L = 1 um, V_ov = 0.2 V: g_m = 0.553 mS, r_o = 316.8 kOhm, g_m r_o = 175
L = 2 um, V_ov = 0.2 V: g_m = 0.258 mS, r_o = 1465.2 kOhm, g_m r_o = 378
L = 5 um, V_ov = 0.2 V: g_m = 0.099 mS, r_o = 9943.2 kOhm, g_m r_o = 985
```

![MOSFET I–V: Alternative Approaches: Intrinsic gain $`g_mr_o`$.](../../figures/mosfet_iv_approaches_05.png)

**Reading the figure above.** At $`V_{ov}=0.2`$ V the gain rises from 74 ($`L=0.5`$ $`\mu`$m) to 175 (1 $`\mu`$m), 378 (2 $`\mu`$m) and 985 (5 $`\mu`$m), roughly as $`V_A\propto L`$. It falls as $`1/V_{ov}`$. These long-channel numbers are optimistic.

In real short-channel devices, DIBL and velocity saturation reduce $`r_o`$ and $`g_m`$, so modern intrinsic gains are about 10–30. Hence cascoding and the use of longer-than-minimum $`L`$ in analogue blocks. The weak-inversion limit $`g_m/I_D=1/m\phi_t`$ caps the $`1/V_{ov}`$ growth at small overdrive (Chapter 16 (Subthreshold Conduction) §8).

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | Approach 2 | First-order Taylor of $`\sqrt{1+V/(2\phi_f+V_{SB})}`$ | Correct. Equivalent to Approach 1. $`z`$ reaches about 1–2 near the drain at high drive, so $`V_{Dsat}`$ is 1–4% low; $`I_{Dsat}`$ is within a few % (§2, §5). |
| 2 | Approach 2 | "$`m=1+C_{si}/C_{ox}`$" | $`C_{si}`$ here is $`C_{dm}=\varepsilon_{si}/W_{dm}(V_{SB})`$. |
| 3 | Approach 3 | Charge $`WLC_{ox}(V_{ov}-V_{DS}/2)`$, velocity $`\mu V_{DS}/L`$ | Right current for the wrong reasons. The true charge is $`\frac23\frac{V_{ov}^3-(V_{ov}-V_{DS})^3}{V_{ov}^2-(V_{ov}-V_{DS})^2}WLC_{ox}`$ ($`\frac23WLC_{ox}V_{ov}`$ at saturation), and the field is non-uniform. The errors cancel exactly (§3). Valid reading: a voltage-average of the charge. |
| 4 | Approach 3 | $`m=1`$ only | Repeating it with $`V_{ov}-mV`$ gives the $`m`$-model. |
| 5 | Impact of $`m`$ | Sketch "?" beyond $`V_{ov}/m`$ | The parabola falls because $`Q_{inv}`$ would go negative near the drain; saturation must be imposed (§4). |
| 6 | Saturation | $`V_{Dsat}=V_{ov}/m`$, $`I_{Dsat}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$ | Correct. |
| 7 | CLM | $`\Delta L/L=\lambda V_{DS}`$ | Empirical. Physically $`\Delta L\approx\sqrt{2\varepsilon(V_{DS}-V_{Dsat})/qN_a}`$ (114 nm at 1 V beyond $`V_{Dsat}`$), so $`\lambda`$ depends on bias and $`\lambda\propto1/L`$, $`V_A\propto L`$ (§6). |
| 8 | CLM | $`(1+\lambda V_{DS})`$ | Continuity at $`V_{Dsat}`$ needs $`(1+\lambda(V_{DS}-V_{Dsat}))`$, or the same factor applied in triode too (SPICE Level 1). |
| 9 | $`r_o`$ | $`r_o=(1+\lambda V_{DS})/\lambda I_D\approx1/\lambda I_D=V_A/I_D`$ | Correct. Exactly, $`r_o=1/(\lambda I_{D0})`$. |
| 10 | General | Long-channel | In short channels, DIBL and velocity saturation dominate $`r_o`$ and $`I_{Dsat}`$. |

## Conclusions

1. Linearising the inversion charge, $`Q_{inv}=-C_{ox}(V_{ov}-mV)`$, gives the $`m`$-model directly: each volt of channel potential costs $`mC_{ox}`$ of charge.
2. The charge-control picture works because $`I_D=\mu\frac WLV_{DS}\langle|Q_{inv}|\rangle_V`$ (a voltage-average). The real channel charge at saturation is $`\frac23WLC_{ox}V_{ov}`$ and the transit time is $`\frac43L^2/\mu V_{ov}`$; these matter for capacitance and speed.
3. Pinch-off at $`V_{Dsat}=V_{ov}/m`$ gives $`I_{Dsat}=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$. Beyond it, the parabola is unphysical.
4. CLM gives finite $`r_o=V_A/I_D`$ with $`V_A\propto L`$ and, physically, $`\Delta L\propto\sqrt{V_{DS}-V_{Dsat}}`$.
5. Intrinsic gain $`g_mr_o=2V_A/V_{ov}`$ grows with $`L`$ and falls with overdrive.

**Possible extensions:** velocity saturation ($`I_{Dsat}\propto V_{ov}`$ in short channels); DIBL as the dominant short-channel $`r_o`$ mechanism; Meyer capacitance model from the channel-charge partition ($`C_{gs}=\frac23WLC_{ox}`$, $`C_{gd}\to0`$ in saturation); non-quasi-static transit-time effects; $`f_T`$ vs $`g_mr_o`$ trade-off in analogue sizing.
