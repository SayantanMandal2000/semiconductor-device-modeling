# Velocity Saturation in Short-Channel MOSFETs

**Abstract.** At high lateral field, carrier drift velocity stops growing linearly with field and saturates at $`v_{sat}\approx10^7`$ cm/s. In this notebook we:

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

## Setup and parameters

The reference device is a thin-oxide n-MOSFET. Currents are quoted per $`\mu`$m of width.

| Symbol | Value | Meaning |
|---|---|---|
| $`t_{ox}`$ | 2 nm | gate oxide ($`C_{ox}=1.73\ \mu`$F/cm$`^{2}`$) |
| $`\mu_n`$ | 300 cm$`^{2}`$/V$`\cdot`$s | effective channel mobility |
| $`v_{sat}`$ | $`10^7`$ cm/s | electron saturation velocity |
| $`F_c=v_{sat}/\mu_n`$ | 3.33 V/$`\mu`$m | critical field |
| $`m`$ | 1.2 | body-effect (bulk-charge) factor |
| $`V_{ov}`$ | 1 V | gate overdrive $`V_{GS}-V_t`$ |

**Computed output.**

```
Cox = 1.727 uF/cm^2,  Fc = 3.33 V/um,  VT = 25.86 mV
Velocity-saturated current limit W*Cox*vsat = 1727 uA/um per volt of overdrive
```

## Velocity–field models

The Caughey–Thomas form

```math
v_{dr}(F)=\frac{\mu F}{\big[1+(F/F_c)^n\big]^{1/n}}
```

interpolates between ohmic drift, $`v=\mu F`$ for $`F\ll F_c`$, and saturation, $`v\to v_{sat}=\mu F_c`$ for $`F\gg F_c`$.

**What $`n`$ does.** It sets how sharp the knee is: $`n\approx2`$ fits electrons, $`n\approx1`$ fits holes, and $`n\to\infty`$ is the piecewise-linear "hard" model.

**Physical origin.** Hot carriers emit optical phonons (energy $`\hbar\omega_{op}\approx63`$ meV in Si) as fast as they gain energy from the field. This energy balance pins the average velocity near $`v_{sat}\approx\sqrt{8\hbar\omega_{op}/(3\pi m^*)}\approx10^7`$ cm/s.

**Note on the notes.** $`v_{sat}`$ is the $`F\to\infty`$ limit. At $`F=F_c`$ the velocity is only $`v_{sat}/2^{1/n}`$: half of $`v_{sat}`$ for $`n=1`$, and $`v_{sat}/\sqrt2`$ for $`n=2`$.

**Computed output.**

```
n=1: v(Fc)/vsat = 0.500;  F needed for 0.9 vsat = 9.00 Fc
n=2: v(Fc)/vsat = 0.707;  F needed for 0.9 vsat = 2.06 Fc
n=4: v(Fc)/vsat = 0.841;  F needed for 0.9 vsat = 1.18 Fc
```

![Velocity Saturation: Velocity–field models.](../../figures/velocity_saturation_01.png)

## Drain current with velocity saturation: derivation

**Current.** Current = inversion charge per area $`\times`$ drift velocity $`\times`$ width. With $`F=|dV/dx|`$, where $`V(x)`$ is the channel quasi-Fermi potential:

```math
I_d=W\,|Q_{inv}|\,\frac{\mu\,dV/dx}{1+\frac{\mu}{v_{sat}}\frac{dV}{dx}}\quad(n=1).
```

**Clearing the denominator.**

```math
I_d\,dx+\frac{\mu I_d}{v_{sat}}\,dV=\mu W|Q_{inv}(V)|\,dV .
```

**Integrating.** By continuity $`I_d`$ is the same everywhere along the channel, so integrate $`x:0\to L`$ and $`V:0\to V_{DS}`$. With $`|Q_{inv}|=C_{ox}(V_{ov}-mV)`$:

```math
I_d\Big(L+\frac{\mu V_{DS}}{v_{sat}}\Big)=\mu WC_{ox}\Big(V_{ov}V_{DS}-\frac m2V_{DS}^2\Big)
```

```math
\boxed{I_d=\frac{\mu C_{ox}(W/L)\big(V_{ov}-\tfrac m2V_{DS}\big)V_{DS}}{1+V_{DS}/(F_cL)}}
```

**Physical significance.** This is the long-channel current divided by $`1+\bar F/F_c`$, where $`\bar F=V_{DS}/L`$ is the *average* lateral field. Only $`n=1`$ makes the velocity law linear-fractional in $`dV/dx`$, which is why it integrates in closed form.

**Saturation voltage.** Setting $`\partial I_d/\partial V_{DS}=0`$ with $`a=1/(F_cL)`$:

```math
\frac{am}{2}V_{Dsat}^2+mV_{Dsat}-V_{ov}=0\;\Rightarrow\;V_{Dsat}=\frac{\sqrt{1+\xi}-1}{a}=\frac{2V_{ov}/m}{1+\sqrt{1+\xi}},\qquad\xi=\frac{2aV_{ov}}{m}=\frac{2V_{ov}}{mF_cL}.
```

**Saturation current: the short way.** The quadratic gives $`V_{ov}-\tfrac m2V_{Dsat}=\tfrac m2V_{Dsat}(1+aV_{Dsat})`$. Substituting into $`I_d`$:

```math
I_{Dsat}=\frac m2\mu C_{ox}\frac WL V_{Dsat}^2=WC_{ox}\big(V_{ov}-mV_{Dsat}\big)\,v_{sat}=WC_{ox}v_{sat}V_{ov}\,\frac{\sqrt{1+\xi}-1}{\sqrt{1+\xi}+1}.
```

The middle form is the key physical statement: **the charge at the drain end, $`C_{ox}(V_{ov}-mV_{Dsat})`$, moves at exactly $`v_{sat}`$.**

The cell below checks every identity numerically.

**Computed output.**

```
 L(nm)    xi    Vdsat   Vdsat(numeric max)   Idsat(uA/um)  (m/2)uCoxW/L Vd^2  WCox(Vov-mVd)vsat
  1000   0.50  0.7491       0.7491             174.4          174.4            174.4
   100   5.00  0.4832       0.4832             725.5          725.5            725.5
    45  11.11  0.3720       0.3720             955.8          955.8            955.8
    20  25.00  0.2733       0.2733            1160.4         1160.4           1160.4
```

## A general-$`n`$ numerical channel solver (verification)

To check the closed forms independently, and to handle $`n=2`$, we invert the velocity law. At any point in the channel, continuity requires the local velocity $`v=I_d/\big(WC_{ox}(V_{ov}-mV)\big)`$. Inverting $`v(F)`$:

```math
F(V)=\frac{v/\mu}{\big[1-(v/v_{sat})^n\big]^{1/n}},\qquad L=\int_0^{V_{DS}}\frac{dV}{F(V)} .
```

**Solving for $`I_d`$.** For given $`V_{DS}`$, find the $`I_d`$ that makes this integral equal to $`L`$.

**Saturation.** The largest possible current is the one that makes $`v=v_{sat}`$ at the drain, where the charge is smallest. That requires $`F\to\infty`$ at the drain. Call the channel length at that current $`L^*(V_{DS})`$.

- If $`L^*(V_{DS})<L`$, the device is in the linear region.
- If $`L^*(V_{DS})=L`$, it is exactly at saturation, which defines $`V_{Dsat}`$.

So **saturation is defined by drain-end carriers reaching $`v_{sat}`$, not by $`Q_{inv}\to0`$.** In this model the current is then flat beyond $`V_{Dsat}`$: channel-length modulation is not included.

**Computed output.**

```
Check n=1: numerical solver vs closed form
  L= 1000 nm Vds=0.1:  numeric    47.270  closed    47.270 uA/um   rel.err 7.9e-15
  L= 1000 nm Vds=0.3:  numeric   116.897  closed   116.897 uA/um   rel.err 2.1e-14
  L= 1000 nm Vds=1.0:  numeric   174.415  closed   174.415 uA/um   rel.err 1.0e-12
  L=   45 nm Vds=0.1:  numeric   649.175  closed   649.175 uA/um   rel.err 7.8e-15
  L=   45 nm Vds=0.3:  numeric   943.836  closed   943.836 uA/um   rel.err 1.1e-16
  L=   45 nm Vds=1.0:  numeric   955.775  closed   955.775 uA/um   rel.err 1.0e-12
  L= 1000 nm: Vdsat numeric 0.74915  closed 0.74915
  L=   45 nm: Vdsat numeric 0.37202  closed 0.37202

n=2 (electron-like) vs n=1 at Vov=1 V:
  L= 1000 nm: Vdsat n=1 0.749 V, n=2 0.734 V;  Idsat n=1   174.4, n=2   205.7 uA/um
  L=  100 nm: Vdsat n=1 0.483 V, n=2 0.363 V;  Idsat n=1   725.5, n=2   974.5 uA/um
  L=   45 nm: Vdsat n=1 0.372 V, n=2 0.238 V;  Idsat n=1   955.8, n=2  1233.6 uA/um
  L=   20 nm: Vdsat n=1 0.273 V, n=2 0.148 V;  Idsat n=1  1160.4, n=2  1420.6 uA/um
```

**Reading the check.** The numerical solver reproduces the closed forms to integration accuracy, which confirms the notes' algebra.

For $`n=2`$ the velocity knee is sharper: carriers stay closer to $`\mu F`$ up to $`F_c`$ and approach $`v_{sat}`$ much sooner. So, compared with $`n=1`$:

- $`I_{Dsat}`$ is **18–35 % higher** (largest near $`L\approx100`$ nm);
- $`V_{Dsat}`$ is **lower**, because the drain-end carriers reach $`v_{sat}`$ at a finite field.

The $`n=1`$ model is therefore noticeably pessimistic for electrons. This is why compact models refit $`F_c`$, typically to $`\approx2v_{sat}/\mu`$, when they use the $`n=1`$ closed form.

## Output characteristics: long vs short channel

The next figure compares output curves at four $`L`$ values. Each panel shows:

- the long-channel square law, which pinches off at $`V_{ov}/m`$;
- the $`n=1`$ velocity-saturation model (closed form);
- the $`n=2`$ numerical solution.

The **saturation locus**, the curve traced by the $`(V_{Dsat},I_{Dsat})`$ points, shifts left as $`L`$ shrinks.

![Velocity Saturation: Output characteristics: long vs short channel.](../../figures/velocity_saturation_02.png)

**Observations.**

- **1 $`\mu`$m:** velocity saturation barely matters. The curves lie just under the square law, and saturation happens near $`V_{ov}/m`$.
- **25 nm:** the current saturates at $`V_{DS}\approx0.2`$–$`0.3`$ V, well before pinch-off. It reaches only a fraction of the square-law value, and the saturated curves are **evenly spaced** in $`V_{ov}`$, so $`I_{Dsat}\propto V_{ov}`$. The square law would space them quadratically.
- **The ideal flat saturation** reflects the model, which has no CLM or DIBL. Real short devices also show finite output conductance (see Chapter 20 ($`V_t`$ Roll-off and Parasitics) and Chapter 19 (Short-Channel Effects)).

## Saturation voltage and current versus $`L`$: a universal curve

Normalising by the long-channel values collapses every device onto one curve in $`\xi=2V_{ov}/(mF_cL)`$:

```math
\frac{V_{Dsat}}{V_{ov}/m}=\frac{2}{1+\sqrt{1+\xi}},\qquad
\frac{I_{Dsat}}{I_{Dsat,long}}=\Big(\frac{2}{1+\sqrt{1+\xi}}\Big)^2 .
```

The current ratio is the *square* of the voltage ratio, because $`I_{Dsat}=\frac m2\mu C_{ox}\frac WLV_{Dsat}^2`$.

**Limits.**

- For $`\xi\ll1`$: both ratios tend to 1 (long-channel).
- For $`\xi\gg1`$: $`V_{Dsat}\to\sqrt{2V_{ov}F_cL/m}`$ and $`I_{Dsat}\to WC_{ox}v_{sat}V_{ov}`$.
- The crossover $`\xi=1`$ happens at $`L_c=2V_{ov}/(mF_c)`$, which is about 0.5 $`\mu`$m here at $`V_{ov}=1`$ V.

**Computed output.**

```
Crossover length L_c (xi=1) at Vov=1 V: 500 nm
  L=  10000 nm  xi=  0.05  Idsat=   21.1 uA/um  (square law     21.6, ratio 0.976)
  L=   1000 nm  xi=  0.50  Idsat=  174.4 uA/um  (square law    215.8, ratio 0.808)
  L=     45 nm  xi= 11.11  Idsat=  955.8 uA/um  (square law   4795.9, ratio 0.199)
  L=     20 nm  xi= 25.00  Idsat= 1160.4 uA/um  (square law  10790.8, ratio 0.108)
Halving L from 45 to 22.5 nm raises Idsat by 19% (square law: +100%)
```

![Velocity Saturation: Saturation voltage and current versus $`L`$: a universal curve.](../../figures/velocity_saturation_03.png)

## Inside the channel: why saturation happens without pinch-off

Integrating $`dx=dV/F(V)`$ gives the full channel profile at a given bias: potential $`V(x)`$, field $`F(x)`$, velocity $`v(x)`$ and charge $`|Q_{inv}(x)|`$. The next figure compares a long and a short device, each biased exactly at $`V_{DS}=V_{Dsat}`$.

**What to look for.**

- **Long device:** the charge falls almost to zero at the drain. This is the classical pinch-off picture, with the velocity rising sharply near the drain to carry the current through a thin layer.
- **Short device:** the charge at the drain is still about 60 % of the source charge, and the velocity is above $`0.6v_{sat}`$ everywhere. The current is limited by **how fast carriers can move**, not by how many there are.
- **$`v\cdot Q`$ is flat** along the channel in both cases, which is current continuity.

**Computed output.**

```
L = 1 µm: Q_inv(drain)/Q_inv(source) = 0.101;  v(source)/vsat = 0.101;  mean field / Fc = 0.22
L = 30 nm: Q_inv(drain)/Q_inv(source) = 0.616;  v(source)/vsat = 0.616;  mean field / Fc = 3.20
```

![Velocity Saturation: Inside the channel: why saturation happens without pinch-off.](../../figures/velocity_saturation_04.png)

**Interpretation.** In the 30 nm device at saturation, 62 % of the source charge is still present at the drain end, against 10 % for 1 $`\mu`$m. The source-end velocity is $`0.62v_{sat}`$.

These two numbers are equal by continuity: $`v_sQ_s=v_{sat}Q_d`$ gives $`v_s/v_{sat}=Q_d/Q_s`$.

**Why $`V_{Dsat}`$ is so small.** The field at the drain end diverges in the $`n=1`$ model, but over a vanishingly thin region. The rest of the channel stays near $`F_c`$, which takes only $`\sim F_cL`$ volts: about 0.1 V for 30 nm.

**Beyond $`V_{Dsat}`$.** The extra $`V_{DS}-V_{Dsat}`$ drops across a high-field region at the drain. That region is the physical origin of channel-length modulation and of impact ionisation in short devices.

## Transfer characteristics: from square law to linear ($`\alpha`$-power law)

Sakurai–Newton's empirical law is $`I_{Dsat}\propto V_{ov}^{\alpha}`$. In this model the local exponent is

```math
\alpha=\frac{d\ln I_{Dsat}}{d\ln V_{ov}} ,
```

which falls from 2 (long channel) towards 1 (fully velocity-saturated) as $`\xi`$ grows. The same is true at fixed $`L`$ as $`V_{ov}`$ rises, because $`\xi\propto V_{ov}`$.

We also show the extra effect of **vertical-field mobility degradation**, $`\mu_{eff}=\mu_0/(1+\theta V_{ov})`$ with $`\theta=0.3`$ V$`^{-1}`$. The notes' model holds $`\mu`$ constant. Degradation lowers $`\mu`$, which raises $`F_c=v_{sat}/\mu`$, so it *partly offsets* velocity saturation in short channels.

**Computed output.**

```
1 µm: mobility degradation reduces Idsat(1 V) by 20%
25 nm: mobility degradation reduces Idsat(1 V) by 6%
Fitted alpha (0.3-1.2 V) for L =   1 µm: 1.87
Fitted alpha (0.3-1.2 V) for L = 250 nm: 1.66
Fitted alpha (0.3-1.2 V) for L =  65 nm: 1.41
Fitted alpha (0.3-1.2 V) for L =  25 nm: 1.27
```

![Velocity Saturation: Transfer characteristics: from square law to linear ($`\alpha`$-power law).](../../figures/velocity_saturation_05.png)

**Takeaways.**

- The local exponent $`\alpha`$ drops from about 2 to about 1.2–1.3 for 25 nm, close to the $`\alpha\approx1.2`$–$`1.4`$ reported for real deep-submicron CMOS.
- Mobility degradation costs a long device much more than a short one. In a velocity-saturated device the current depends on $`v_{sat}`$, not $`\mu`$, so a lower $`\mu`$ matters less.
- This explains why strain engineering, which raises $`\mu`$, gave smaller-than-expected gains in very short devices. It still helped, because real devices are only partly velocity-saturated and because strain also raises the injection velocity (§10).

## Transconductance, $`f_T`$ and intrinsic delay

**Transconductance.** Differentiating $`I_{Dsat}`$:

```math
g_m=\frac{\partial I_{Dsat}}{\partial V_{ov}}\;\to\;\begin{cases}\mu C_{ox}\frac WL\frac{V_{ov}}{m} & \xi\ll1\\[2pt] WC_{ox}v_{sat} & \xi\gg1\end{cases}
```

In the short-channel limit $`g_m`$ is constant, independent of both bias and $`L`$.

**Transit frequency.** With $`C_{gg}\approx\frac23WLC_{ox}`$ in saturation:

```math
f_T=\frac{g_m}{2\pi C_{gg}}\;\to\;\begin{cases}\dfrac{3\mu V_{ov}}{4\pi mL^2}\\[6pt]\dfrac{3v_{sat}}{4\pi L}\end{cases}
```

The physical picture is a transit time $`L/v_{sat}`$. This $`1/L`$ scaling, slower than $`1/L^2`$, is a central consequence of velocity saturation.

**Intrinsic delay.** $`\tau=C_{gg}V_{DD}/I_{Dsat}`$, with $`V_{DD}=V_{ov}+V_t`$ and $`V_t=0.3`$ V. We use the full gate capacitance $`WLC_{ox}`$ for $`\tau`$.

**Computed output.**

```
L=  1000 nm: gm=    316 uS/um, fT=      4 GHz (square law        6), tau=129.170 ps
L=   100 nm: gm=   1021 uS/um, fT=    141 GHz (square law      596), tau= 3.098 ps
L=    45 nm: gm=   1230 uS/um, fT=    377 GHz (square law     2935), tau= 1.060 ps
L=    20 nm: gm=   1388 uS/um, fT=    962 GHz (square law    14982), tau= 0.386 ps
```

![Velocity Saturation: Transconductance, $`f_T`$ and intrinsic delay.](../../figures/velocity_saturation_06.png)

**Caveat.** These are *intrinsic* numbers. They ignore the parasitic overlap and fringe capacitance and the series resistance studied in Chapter 20 ($`V_t`$ Roll-off and Parasitics), which cut real $`f_T`$ by a further factor of 2–5 at these lengths. The trends — $`g_m`$ saturating, $`f_T\propto1/L`$, and $`\tau\propto L/v_{sat}`$ — are the robust content.

## Limiting cases and the "ballistic" regime

**Long channel, $`L\to\infty`$.** $`\xi\to0`$, and with $`\sqrt{1+\xi}\approx1+\xi/2`$ we get $`V_{Dsat}\to V_{ov}/m`$ and $`I_{Dsat}\to\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$. ✓

**$`L\to0`$ in this model.** $`V_{Dsat}\to0`$ and $`I_{Dsat}\to WC_{ox}v_{sat}V_{ov}`$. This is the **velocity-saturated** limit. It is still a drift (scattering-dominated) picture.

**The notes label this "ballistic, $`L\to0`$ & $`v_{sat}\to\infty`$". There are two problems.**

1. The two limits fight each other. Taking $`v_{sat}\to\infty`$ sends $`\xi\to0`$, back to the long-channel result. Only $`L\to0`$ at *fixed* $`v_{sat}`$ gives the boxed result.
2. In true ballistic transport, carriers cross the channel without scattering. The current is limited by **injection from the source** over the barrier top: Lundstrom's model, also known as the virtual-source model. Its result is

```math
I_{D}=WC_{ox}V_{ov}\,v_{inj}\,\frac{1-r}{1+r},\qquad v_{inj}\approx v_T=\sqrt{\frac{2k_BT}{\pi m^*}}\approx1.2\times10^7\ \text{cm/s}
```

for Si electrons with $`m^*=0.19m_0`$, non-degenerate. Here $`r`$ is the backscattering coefficient, $`r=\ell/(\ell+\lambda)`$. $`\lambda=2\mu k_BT/(qv_T)`$ is the near-equilibrium mean free path, and $`\ell`$ is the "kT-layer" length near the source, where scattering still matters (the region over which the potential falls by $`k_BT/q`$ from the barrier top). Its value depends on the shape of the barrier. A linear drop gives $`\ell=L\,k_BT/(qV_{DS})`$, but the real barrier is rounded near the top, so $`\ell`$ is longer. Here we use the illustrative $`\ell=L\sqrt{k_BT/(qV_{DS})}`$.

So the notes' boxed *form* $`WC_{ox}vV_{ov}`$ is right in the ballistic limit, but with $`v`$ meaning the **injection velocity** (which can exceed $`v_{sat}`$ through velocity overshoot), not $`v_{sat}`$ itself.

The figure compares four models of $`I_{Dsat}`$ against $`L`$:

- square law;
- velocity saturation (the notes' model);
- the ballistic ceiling;
- Lundstrom's scattering model, as an illustrative estimate.

**Computed output.**

```
Injection (unidirectional thermal) velocity vT = 1.23e+07 cm/s;  mean free path lambda = 12.6 nm
L=  100 nm: vel-sat    725, Lundstrom    599 uA/um, ballistic ratio 0.28
L=   45 nm: vel-sat    956, Lundstrom    991 uA/um, ballistic ratio 0.46
L=   20 nm: vel-sat   1160, Lundstrom   1410 uA/um, ballistic ratio 0.66
L=   10 nm: vel-sat   1302, Lundstrom   1697 uA/um, ballistic ratio 0.80
```

![Velocity Saturation: Limiting cases and the "ballistic" regime.](../../figures/velocity_saturation_07.png)

**Interpretation.**

- The two pictures cross near 50 nm. Above that, the crude kT-layer estimate is not reliable (it is meant for short channels), and the drift model is the better description. Below 50 nm, Lundstrom's model shows the current continuing to rise towards the ballistic ceiling $`WC_{ox}v_TV_{ov}`$, above the $`v_{sat}`$-limited value.
- This is **velocity overshoot**: in a channel shorter than the energy-relaxation length, carriers do not have time to reach the steady-state $`v_{sat}`$.
- Real 20–30 nm Si MOSFETs measure ballistic ratios of roughly 0.5–0.7. That is consistent with the illustrative curve, which uses a crude kT-layer estimate.
- The universal ceiling $`WC_{ox}vV_{ov}`$ has the same form in both limits. **The physics sets which velocity enters**: $`v_{sat}`$ in drift transport, $`v_{inj}`$ in ballistic transport.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | p.1, velocity–field law | $`v_{dr}=\mu F/[1+(F/F_c)^n]^{1/n}`$; n=2 electrons, n=1 holes | Correct (Caughey–Thomas). Larger $`n`$ = sharper knee (§2). |
| 2 | p.1 margin | "$`v_{dsat}=v_{dr}\vert_{F>F_c}=\mu F_c`$" | $`v_{sat}`$ is the $`F\to\infty`$ limit. At $`F=F_c`$, $`v=v_{sat}/2`$ ($`n=1`$) or $`v_{sat}/\sqrt2`$ ($`n=2`$). |
| 3 | p.1, $`I_d`$ derivation | $`I_d=\mu C_{ox}(W/L)[V_{ov}-\frac m2V_{DS}]V_{DS}/(1+\mu V_{DS}/Lv_{sat})`$ | Correct; verified by an independent numerical solver (§4). Valid in closed form only for $`n=1`$. The notes use $`n=1`$ for electrons, which is mildly pessimistic. |
| 4 | p.1, $`V_{Dsat}`$ | quadratic and rationalised root | Correct. One parameter $`\xi=2V_{ov}/(mF_cL)`$ governs everything (§6). |
| 5 | p.2, $`I_{Dsat}`$ | long algebra to $`WC_{ox}v_{sat}V_{ov}(\sqrt{1+\xi}-1)/(\sqrt{1+\xi}+1)`$ | Correct. Shorter route: $`I_{Dsat}=WC_{ox}(V_{ov}-mV_{Dsat})v_{sat}`$, i.e. drain-end charge moving at $`v_{sat}`$; also $`I_{Dsat}=\frac m2\mu C_{ox}\frac WLV_{Dsat}^2`$ (§3). |
| 6 | p.2–3, long-channel limit | $`V_{ov}/m`$, $`\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}`$ | Correct. |
| 7 | p.3, "ballistic transport regime, $`L\to0`$ & $`v_{sat}\to\infty`$" | $`V_{Dsat}\to0`$, $`I_{Dsat}\to WC_{ox}v_{sat}V_{ov}`$ | The result is the **velocity-saturated** limit ($`L\to0`$ at fixed $`v_{sat}`$). Adding $`v_{sat}\to\infty`$ would instead give the long-channel result. True ballistic transport has the same form with $`v_{inj}\approx v_T`$ in place of $`v_{sat}`$ (§10). |
| 8 | whole lecture | constant $`\mu`$, no CLM | No vertical-field mobility degradation (§8c) and no output conductance beyond $`V_{Dsat}`$. Both matter in real devices. |

## Conclusions

1. Velocity saturation divides the long-channel current by $`1+V_{DS}/(F_cL)`$. The device then saturates when **drain-end carriers reach $`v_{sat}`$**, at $`V_{Dsat}=(2V_{ov}/m)/(1+\sqrt{1+\xi})<V_{ov}/m`$, with finite charge remaining. This replaces pinch-off as the saturation mechanism in short channels.
2. A single parameter, $`\xi=2V_{ov}/(mF_cL)`$, sets the degree of velocity saturation, and the normalised current is $`(2/(1+\sqrt{1+\xi}))^2`$. With $`\mu=300`$ and $`V_{ov}=1`$ V the crossover is at about 0.5 $`\mu`$m. At 20 nm, only about 11 % of the square-law current remains.
3. Consequences in the short-channel limit:
   - $`I_{Dsat}\to WC_{ox}v_{sat}V_{ov}`$, independent of $`L`$ and linear in $`V_{ov}`$ ($`\alpha\to1`$);
   - $`g_m\to WC_{ox}v_{sat}`$;
   - $`f_T\to3v_{sat}/(4\pi L)`$ and delay $`\propto L/v_{sat}`$.
   Drive current must then come from $`C_{ox}`$ (high-$`\kappa`$, EOT scaling) and from carrier velocity (strain, new channel materials), not from shrinking $`L`$.
4. In very short channels, velocity overshoot and quasi-ballistic transport push the current towards $`WC_{ox}v_{inj}V_{ov}`$, with $`v_{inj}\approx v_T>v_{sat}`$. This is the correct reading of the notes' "ballistic" limit.

**Possible extensions:**

- energy-balance or hydrodynamic transport for velocity overshoot;
- virtual-source (MVS) compact model fitted to measured data;
- combining with the series-resistance model ($`R_S`$ further linearises $`I_{Dsat}`$);
- self-heating (lower $`v_{sat}`$ at high $`T`$);
- adding CLM via the pseudo-2D drain high-field region.
