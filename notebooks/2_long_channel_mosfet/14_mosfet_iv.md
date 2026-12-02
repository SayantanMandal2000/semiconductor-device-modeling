# Four-Terminal MOS (MOSFET) I–V Characteristics: Charge-Sheet and Gradual-Channel Modelling

**Abstract.** We derive the long-channel MOSFET drain current from two approximations:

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

## Setup

**Computed output.**

```
N_a = 1e+17, t_ox = 5 nm, C_ox = 6.906e-07 F/cm^2, phi_f = 0.4167 V
gamma = 0.2638 V^0.5, V_FB = -0.575 V, V_t0 = 0.4992 V, m(V_SB=0) = 1.1445
beta = mu C_ox W/L = 2.7625 mA/V^2  (mu = 400 cm^2/Vs, W/L = 10)
```

## Approximations: charge sheet and gradual channel

**1. Charge-sheet approximation (CSA).** The inversion electrons occupy a layer only 1–5 nm thick (see the centroid in Chapter 11 (Exact MOS Electrostatics)), much thinner than the depletion region. We treat it as a sheet of charge $`Q_{inv}`$ (C/cm$`^{2}`$) at $`y=0`$:

- no potential drops across the inversion layer itself
- the depletion charge is $`Q_{dep}=-qN_aW_{dep}`$
- the gate charge mirrors the total, $`Q_G=-(Q_{inv}+Q_{dep})`$

**2. Gradual-channel approximation (GCA).** The drain bias creates a lateral field $`F_x`$. GCA assumes this field varies slowly along the channel compared with the vertical field across the depth:

```math
\left|\frac{\partial F_x}{\partial x}\right|\ll\left|\frac{\partial F_y}{\partial y}\right|.
```

Poisson's equation then reduces, at every $`x`$, to the one-dimensional MOS-capacitor problem already solved. The only change is that the electron quasi-Fermi level is shifted by the local channel potential $`V(x)`$, with $`V(0)=0`$ at the source and $`V(L)=V_{DS}`$ at the drain.

The notes sketch $`V(x)\propto x`$, i.e. a constant lateral field. **GCA does not require this, and it is not true.** As shown in §8, current continuity makes $`V(x)`$ strongly nonlinear: the field grows toward the drain, where the inversion charge is thinner. What GCA requires is only that $`F_x`$ change slowly on the scale of the depletion depth. This fails near pinch-off, which is why saturation needs separate treatment (§7).

**The three structures in the notes.**

| Structure | Electron supply | Inversion condition |
|---|---|---|
| 2T MOS capacitor (LF) | thermal generation | $`\phi_s\ge2\phi_f`$ |
| 3T gated diode | source | $`\phi_s\ge2\phi_f+V_{SB}`$ |
| 4T MOSFET | source and drain; potential $`V(x)`$ along the channel | $`\phi_s(x)\ge2\phi_f+V_{SB}+V(x)`$ |

## Drain current from drift and continuity

The electron drift current density, with $`F_x=-dV/dx`$, is

```math
J_n=q\,n(x,y)\,\mu_nF_x=-q\,n\,\mu_n\frac{dV}{dx}.
```

The sign only fixes the direction: electrons flow source $`\rightarrow`$ drain, so conventional current flows drain $`\rightarrow`$ source. We take $`I_D>0`$ into the drain.

Integrate over the channel cross-section (width $`W`$, inversion depth $`y_{inv}`$), assuming constant mobility:

```math
I_D=W\int_0^{y_{inv}}|J_n|\,dy=W\mu_n\frac{dV}{dx}\,q\int_0^{y_{inv}}n\,dy=-W\mu_nQ_{inv}(x)\frac{dV}{dx},\qquad Q_{inv}=-q\int n\,dy<0.
```

**Current continuity.** In steady state no charge accumulates, so $`I_D`$ is the same at every $`x`$. Integrating both sides from source to drain:

```math
\int_0^LI_D\,dx=I_DL=-\mu_nW\int_0^{V_{DS}}Q_{inv}(V)\,dV\quad\Longrightarrow\quad\boxed{I_D=-\mu_n\frac WL\int_0^{V_{DS}}Q_{inv}(V)\,dV}\qquad(1)
```

**Physical meaning.** The problem reduces from a 2D field problem to a 1D integral over the channel *voltage*, not position. Each slice of channel at potential $`V`$ contributes conductance in proportion to its local sheet charge. A long channel is a resistor whose resistance per unit length depends on the voltage across it.

**Note.** Only drift is included. In strong inversion the diffusion current (due to $`dQ_{inv}/dx`$) is small, about $`\phi_t/(V_{GS}-V_t)`$ relative to drift. In subthreshold it dominates (§11).

## Inversion charge along the channel

**Potential balance:** $`V_{GB}=V_{FB}+V_{ox}+\phi_s`$, so $`V_{ox}=V_{GB}-V_{FB}-\phi_s`$.

**Charge balance (CSA):**

```math
Q_{si}=Q_{inv}+Q_{dep}=-Q_G=-C_{ox}V_{ox}=-C_{ox}\big[V_{GB}-V_{FB}-\phi_s\big].
```

**Depletion charge:** $`Q_{dep}=-qN_aW_{dep}=-\sqrt{2\varepsilon_{si}qN_a\phi_s}`$.

**Inversion charge:**

```math
Q_{inv}=Q_{si}-Q_{dep}=-C_{ox}\big[V_{GB}-V_{FB}-\phi_s\big]+\sqrt{2\varepsilon_{si}qN_a\phi_s}.
```

**Pinned surface potential in strong inversion:** $`\phi_s(x)=2\phi_f+V_{SB}+V(x)`$. This is the 3T condition with the local channel potential added. Using $`V_{GB}-V_{SB}=V_{GS}`$:

```math
\boxed{Q_{inv}(V)=-C_{ox}\big[V_{GS}-V_{FB}-2\phi_f-V\big]+\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V_{SB}+V)}}
```

**Physical meaning.** Moving toward the drain, $`V`$ rises. The gate–channel voltage then shrinks (first term), and the depletion region deepens, holding more bulk charge (second term). Both effects thin the inversion layer. This double effect is what $`m>1`$ captures.

**Computed output.**

```
V = 0.0 V: Q_inv = -6.9118e-07 C/cm^2 (4.314e+12 electrons/cm^2)
V = 0.3 V: Q_inv = -4.5635e-07 C/cm^2 (2.848e+12 electrons/cm^2)
V = 0.6 V: Q_inv = -2.2500e-07 C/cm^2 (1.404e+12 electrons/cm^2)
V = 0.8 V: Q_inv = -7.2150e-08 C/cm^2 (4.503e+11 electrons/cm^2)
```

## Exact integration: the bulk-charge model

Split the integral (1) into the square-root term and the linear terms:

```math
\int_0^{V_{DS}}Q_{inv}\,dV=\sqrt{2\varepsilon_{si}qN_a}\int_0^{V_{DS}}\sqrt{2\phi_f+V_{SB}+V}\,dV-C_{ox}\big(V_{GS}-V_{FB}-2\phi_f\big)V_{DS}+C_{ox}\frac{V_{DS}^2}{2}.
```

For the square root, write $`X\equiv2\phi_f+V_{SB}`$ and substitute $`u=1+V/X`$, so $`dV=X\,du`$ and $`u`$ runs from 1 to $`1+V_{DS}/X`$:

```math
\sqrt{2\varepsilon_{si}qN_aX}\;X\int_1^{1+V_{DS}/X}u^{1/2}du=\sqrt{2\varepsilon_{si}qN_aX}\cdot\frac23X\left[\Big(1+\frac{V_{DS}}{X}\Big)^{3/2}-1\right].
```

Hence, with $`\gamma=\sqrt{2\varepsilon_{si}qN_a}/C_{ox}`$:

```math
\boxed{I_D=\mu_nC_{ox}\frac WL\left[\big(V_{GS}-V_{FB}-2\phi_f\big)V_{DS}-\frac{V_{DS}^2}{2}-\frac23\gamma\Big\{(2\phi_f+V_{SB}+V_{DS})^{3/2}-(2\phi_f+V_{SB})^{3/2}\Big\}\right]}
```

This is the classical **bulk-charge model** (Ihantola & Moll, 1964). It is exact within CSA, GCA, pinned $`\phi_s`$ and constant mobility.

**Computed output.**

```
check closed form against numerical integration of -mu W/L * int Q_inv dV:
   V_GS=1.0, V_DS=0.1, V_SB=0: closed form 0.122576 mA, quadrature 0.122576 mA
   V_GS=1.5, V_DS=0.5, V_SB=0: closed form 0.991266 mA, quadrature 0.991266 mA
   V_GS=2.0, V_DS=1.0, V_SB=1.0: closed form 2.318918 mA, quadrature 2.318918 mA
   V_GS=2.5, V_DS=1.5, V_SB=2.0: closed form 4.115412 mA, quadrature 4.115412 mA
```

## Taylor expansion: the notes' $`m`$-model

Expand $`(1+z)^{3/2}`$ with $`z=V_{DS}/X`$ to second order:

```math
(1+z)^{3/2}\approx1+\frac32z+\frac{\frac32\cdot\frac12}{2!}z^2=1+\frac32z+\frac38z^2.
```

Then

```math
\frac23X\Big[\frac32z+\frac38z^2\Big]=X\Big[z+\frac{z^2}{4}\Big]=V_{DS}+\frac{V_{DS}^2}{4X}.
```

Collect the terms in $`V_{DS}`$ and $`V_{DS}^2`$:

```math
\int_0^{V_{DS}}Q_{inv}\,dV\approx-C_{ox}\Big[V_{GS}-\underbrace{\Big(V_{FB}+2\phi_f+\gamma\sqrt{X}\Big)}_{V_t(V_{SB})}\Big]V_{DS}+\frac{C_{ox}}2\Big[1+\underbrace{\frac{\sqrt{2\varepsilon_{si}qN_aX}}{2XC_{ox}}}_{C_{dm}/C_{ox}}\Big]V_{DS}^2.
```

The coefficient simplifies:

```math
\frac{\sqrt{2\varepsilon_{si}qN_aX}}{2X}=\sqrt{\frac{\varepsilon_{si}qN_a}{2X}}=\frac{\varepsilon_{si}}{W_{dm}}=C_{dm},\qquad W_{dm}=\sqrt{\frac{2\varepsilon_{si}X}{qN_a}}.
```

So

```math
\boxed{I_D=\mu_nC_{ox}\frac WL\Big[(V_{GS}-V_t)V_{DS}-\frac m2V_{DS}^2\Big],\qquad m=1+\frac{C_{dm}}{C_{ox}}=1+\frac{\gamma}{2\sqrt{2\phi_f+V_{SB}}}}
```

**Physical meaning of $`m`$.** It is the same factor as the body sensitivity $`\partial V_t/\partial V_{SB}=m-1`$ and the subthreshold swing $`S=m\phi_t\ln10`$. A rise $`dV`$ in channel potential reduces the inversion charge by $`C_{ox}dV`$ (less gate drive) **plus** $`C_{dm}dV`$ (more depletion charge). So $`|dQ_{inv}/dV|=mC_{ox}`$. In effect, the channel's "own body effect" along its length.

**Validity of the expansion.** The expansion needs $`z=V_{DS}/(2\phi_f+V_{SB})\ll1`$. With $`2\phi_f\approx0.83`$ V and $`V_{DS}`$ up to $`V_{Dsat}`$, $`z`$ reaches about 1–2, so the third-order term matters at high drive (§9).

**Computed output.**

```
Taylor (m-model) vs exact bulk-charge, triode region:
   V_GS=1.0, V_DS=0.05 (z=0.06): exact 0.0652 mA, m-model 0.0652 mA, error -0.01%
   V_GS=1.0, V_DS=0.3 (z=0.36): exact 0.2737 mA, m-model 0.2728 mA, error -0.35%
   V_GS=1.5, V_DS=0.5 (z=0.60): exact 0.9913 mA, m-model 0.9871 mA, error -0.42%
   V_GS=2.5, V_DS=1.0 (z=1.20): exact 3.9748 mA, m-model 3.9464 mA, error -0.71%
   V_GS=2.5, V_DS=1.5 (z=1.80): exact 4.8188 mA, m-model 4.7340 mA, error -1.76%
```

## Saturation and output characteristics

The triode expressions are valid only while an inversion layer exists along the whole channel. As $`V_{DS}`$ grows, the drain end thins until $`Q_{inv}(V_{DS})=0`$: **pinch-off**. At that point $`dI_D/dV_{DS}=0`$. Beyond it, the extra voltage drops across a short depleted region near the drain, which electrons cross at high field, and $`I_D`$ stays (nearly) constant.

**$`m`$-model.** Set $`\partial I_D/\partial V_{DS}=0`$, equivalently $`Q_{inv}(V_{DS})=-C_{ox}[(V_{GS}-V_t)-mV_{DS}]=0`$:

```math
\boxed{V_{Dsat}=\frac{V_{GS}-V_t}{m},\qquad I_{Dsat}=\frac{\mu_nC_{ox}}{2m}\frac WL(V_{GS}-V_t)^2}
```

**Bulk-charge model.** $`Q_{inv}=0`$ gives $`V_{GS}-V_{FB}-2\phi_f-V=\gamma\sqrt{X+V}`$. Write $`s=\sqrt{X+V}`$:

```math
s^2+\gamma s-(V_{GS}-V_{FB}+V_{SB})=0\ \Rightarrow\ V_{Dsat}=\left[\frac{-\gamma+\sqrt{\gamma^2+4(V_{GS}-V_{FB}+V_{SB})}}{2}\right]^2-X.
```

**Square law ($`m=1`$, body charge ignored).** $`V_{Dsat}=V_{GS}-V_t`$ and $`I_{Dsat}=\frac{\mu C_{ox}}{2}\frac WL(V_{GS}-V_t)^2`$. This overestimates the current by the factor $`m`$.

**Computed output.**

```
 V_GS |  V_Dsat: bulk   m-model   m=1   |  I_Dsat (mA): bulk   m-model   m=1
  1.0 |        0.444    0.438    0.501 |          0.3056  0.3027  0.3464
  1.5 |        0.895    0.874    1.001 |          1.2291  1.2088  1.3835
  2.0 |        1.352    1.311    1.501 |          2.7800  2.7183  3.1111
  2.5 |        1.813    1.748    2.001 |          4.9649  4.8313  5.5294
  3.0 |        2.276    2.185    2.501 |          7.7885  7.5478  8.6383
```

![MOSFET I–V: Charge-Sheet and GCA: Saturation and output characteristics.](../../figures/mosfet_iv_01.png)

**Reading Figure 14.1.**

- **(a)** The linear region at small $`V_{DS}`$ bends over and saturates at the pinch-off locus.
- The notes' $`m`$-model (dashed) tracks the exact bulk-charge curves (solid) closely. The simple square law (dotted) overestimates both $`V_{Dsat}`$ and $`I_{Dsat}`$ by roughly the factor $`m\approx1.14`$, because it ignores the growth of depletion charge along the channel.
- **(b)** Reverse body bias raises $`V_t`$ (body effect) and lowers $`m`$ slightly. The net effect is less current: this is why stacked transistors are slower.

## Channel profiles: is $`V(x)`$ linear?

Current continuity, $`I_D=-\mu W Q_{inv}(V)\,dV/dx`$, can be integrated from the source to a point $`x`$:

```math
x(V)=\frac{\mu W}{I_D}\int_0^{V}|Q_{inv}(V')|\,dV'=L\,\frac{G(V)}{G(V_{DS})},\qquad G(V)=\int_0^V|Q_{inv}|\,dV'.
```

Inverting this gives $`V(x)`$. The lateral field and the electron sheet density follow:

```math
F_x=-\frac{dV}{dx}=-\frac{I_D}{\mu W|Q_{inv}|},\qquad n_s=\frac{|Q_{inv}|}{q}.
```

$`I_D`$ is constant along $`x`$, so wherever $`|Q_{inv}|`$ is small (near the drain) the field must be large. The field is therefore not uniform and $`V(x)`$ is not linear, contrary to the GCA sketch in the notes.

**Computed output.**

```
V_DS = 0.1 V_Dsat: V(L/2) = 0.066 V (linear would be 0.068), F(drain)/F(source) = 1.11
V_DS = 0.5 V_Dsat: V(L/2) = 0.282 V (linear would be 0.338), F(drain)/F(source) = 2.02
V_DS = 0.9 V_Dsat: V(L/2) = 0.389 V (linear would be 0.608), F(drain)/F(source) = 10.18
```

![MOSFET I–V: Charge-Sheet and GCA: Channel profiles: is $`V(x)`$ linear?.](../../figures/mosfet_iv_02.png)

**Reading Figure 14.2.**

- **At small $`V_{DS}`$** the channel is nearly uniform, so $`V(x)`$ is almost linear and the notes' sketch holds. This is the linear (resistor) region.
- **As $`V_{DS}\to V_{Dsat}`$**, the electron density at the drain collapses to zero and the field there diverges. $`V(x)`$ becomes a square-root-like curve.
- **Consequences:**
  - GCA breaks down near the drain at pinch-off, where $`\partial F_x/\partial x`$ is no longer small.
  - At such fields, mobility is no longer constant (velocity saturation sets in above about $`10^4`$ V/cm). These are the starting points for channel-length modulation and short-channel models.

## Accuracy of the approximations

We compare three models over the full output plane:

- the **exact bulk-charge** model
- the notes' **$`m`$-model**, with $`m`$ taken at the source
- the **square law** ($`m=1`$)

We also test a common practical refinement. Instead of $`m`$ evaluated at the source ($`V=0`$), a value evaluated part-way along the channel compensates for the dropped third-order term.

**Computed output.**

```
V_GS = 1.0: I_Dsat error m-model -0.94%, square law +13.37%
V_GS = 2.0: I_Dsat error m-model -2.22%, square law +11.91%
V_GS = 3.0: I_Dsat error m-model -3.09%, square law +10.91%
max |error| of m-model in the whole plane: 3.44%
```

![MOSFET I–V: Charge-Sheet and GCA: Accuracy of the approximations.](../../figures/mosfet_iv_03.png)

**Reading Figure 14.3.**

- **(a)** The $`m`$-model is within a few percent of the exact bulk-charge result. It slightly *underestimates* $`I_{Dsat}`$ (−1% to −3.4%) at high drive, where $`z=V_{Dsat}/2\phi_f`$ is large and the dropped $`z^3`$ term matters. The square law overestimates $`I_{Dsat}`$ by 11–14%, roughly the factor $`m`$.
- **(b)** The "best" $`m`$ decreases slowly with $`V_{GS}`$, because the depletion region near the drain is deeper and $`C_{dm}`$ smaller. It lies between the source value and the mid-channel value, so $`m`$ evaluated about a quarter to a third of the way along the channel reproduces it. Compact models such as BSIM use a bias-dependent bulk-charge factor $`A_{bulk}`$ for this reason.
- **(c)** The error is negligible at small $`V_{DS}`$ and grows toward and beyond pinch-off. The worst case is about −3.4% at high $`V_{GS}`$.

## Body bias and transfer characteristics

From the $`m`$-model:

- **Linear region** ($`V_{DS}\ll V_{Dsat}`$): $`I_D\approx\beta(V_{GS}-V_t)V_{DS}`$. The $`I_D`$–$`V_{GS}`$ line extrapolates to $`V_t+mV_{DS}/2`$, which is the standard extraction.
- **Saturation**: $`\sqrt{I_{Dsat}}=\sqrt{\beta/2m}\,(V_{GS}-V_t)`$. The $`\sqrt{I_D}`$–$`V_{GS}`$ line intercepts at $`V_t`$ and has slope $`\sqrt{\beta/2m}`$.

Body bias moves $`V_t`$ according to $`V_t=V_{t0}+\gamma(\sqrt{2\phi_f+V_{SB}}-\sqrt{2\phi_f})`$.

**Computed output.**

```
 V_SB | V_t (theory) | sqrt-extrapolated V_t (bulk-charge sat.) | linear-extrapolated V_t (V_DS = 50 mV)
  0.0 |   0.4992     |   0.5229                                 |   0.4992
  1.0 |   0.6156     |   0.6268                                 |   0.6156
  2.0 |   0.7024     |   0.7092                                 |   0.7024
  3.0 |   0.7749     |   0.7794                                 |   0.7749
```

![MOSFET I–V: Charge-Sheet and GCA: Body bias and transfer characteristics.](../../figures/mosfet_iv_04.png)

**Reading Figure 14.4.**

- The linear-region method, with the $`mV_{DS}/2`$ correction, recovers the body-biased $`V_t`$ to better than 1 mV.
- The $`\sqrt{I_{Dsat}}`$ method reads 5–24 mV high. The exact $`\sqrt{I_{Dsat}}`$ curves slightly upward, because the effective $`m`$ falls with $`V_{GS}`$ (Figure 14.3b), so the maximum-slope tangent overshoots. The error is largest at $`V_{SB}=0`$, where $`m`$ varies most.
- Each volt of $`V_{SB}`$ shifts the curves right, by $`\gamma(\sqrt{2\phi_f+V_{SB}}-\sqrt{2\phi_f})`$.

## Beyond drift: the Brews charge-sheet model and subthreshold

The drift-only model gives $`I_D=0`$ below $`V_t`$, which is wrong: subthreshold leakage exists. Keeping **diffusion** in the current density,

```math
I_D=-\mu W\Big(Q_{inv}\frac{d\phi_s}{dx}-\phi_t\frac{dQ_{inv}}{dx}\Big),
```

and solving the surface potential at each end self-consistently gives the Brews charge-sheet model (1978):

```math
V_{GB}-V_{FB}-\phi_s=\gamma\sqrt{\phi_s+\phi_te^{(\phi_s-2\phi_f-V_{CB})/\phi_t}},\qquad V_{CB}=\begin{cases}V_{SB}&\text{source}\\V_{SB}+V_{DS}&\text{drain}\end{cases}
```

```math
I_D=\beta\Big[(V_{GB}-V_{FB})(\phi_{sL}-\phi_{s0})-\tfrac12(\phi_{sL}^2-\phi_{s0}^2)-\tfrac23\gamma(\phi_{sL}^{3/2}-\phi_{s0}^{3/2})+\phi_t(\phi_{sL}-\phi_{s0})+\phi_t\gamma(\sqrt{\phi_{sL}}-\sqrt{\phi_{s0}})\Big].
```

- The first three terms are drift.
- The $`\phi_t`$ terms are diffusion.

This is the basis of surface-potential compact models (PSP, HiSIM). It covers weak, moderate and strong inversion with a single expression and saturates on its own, without a pinch-off rule.

**Computed output.**

```
V_DS = 0.05: subthreshold swing = 72.1 mV/dec  (m phi_t ln10 = 68.1 mV/dec)
V_DS = 2.0: subthreshold swing = 72.1 mV/dec  (m phi_t ln10 = 68.1 mV/dec)

Strong inversion: Brews vs drift models (V_DS = 2 V) and where the source-end surface potential actually sits
   V_GS = 1.0: Brews 0.1748 mA, bulk-charge 0.3056 mA (-43%), m-model 0.3027 mA;  phi_s(source) - 2phi_f = 5.1 phi_t = 133 mV; equivalent V_t shift = 122 mV
   V_GS = 2.0: Brews 2.1573 mA, bulk-charge 2.7800 mA (-22%), m-model 2.7183 mA;  phi_s(source) - 2phi_f = 7.2 phi_t = 185 mV; equivalent V_t shift = 179 mV
   V_GS = 3.0: Brews 6.5130 mA, bulk-charge 7.6750 mA (-15%), m-model 7.4936 mA;  phi_s(source) - 2phi_f = 8.2 phi_t = 211 mV; equivalent V_t shift = 197 mV
```

![MOSFET I–V: Charge-Sheet and GCA: Beyond drift: the Brews charge-sheet model and subthreshold.](../../figures/mosfet_iv_05.png)

**Reading Figure 14.5.**

- **(a)** Below $`V_t`$ the drift-only models drop to zero, while the Brews model shows the exponential subthreshold current. Its swing equals $`m\phi_t\ln10`$, the same $`m`$ again.
- **(b)** Above threshold the curves have the same shape, but the Brews current is 15–43% lower. The pinned-surface assumption $`\phi_s=2\phi_f+V`$ is not exact. To hold a large inversion charge, $`\phi_s`$ must rise *logarithmically* above $`2\phi_f`$ (by 5–8 $`\phi_t`$ = 133–211 mV at the source, closely matching the equivalent $`V_t`$ shift of 122–197 mV printed above), since $`|Q_{inv}|\propto e^{(\phi_s-2\phi_f)/2\phi_t}`$. That extra band bending is taken from the gate drive, so the effective threshold is 0.1–0.2 V higher than the classical $`V_t`$.
- **Subthreshold swing:** 72 mV/dec, slightly above $`m\phi_t\ln10=68`$ mV/dec. In weak inversion $`\phi_s<2\phi_f`$, so the local $`m=1+\gamma/2\sqrt{\phi_s}`$ is larger than its threshold value.

This is the same physics behind the notes' design rule of defining $`V_t`$ at $`\phi_s=2\phi_f+(3\text{–}4)\phi_t`$. In practice, $`V_t`$ is extracted from measured curves rather than calculated from $`2\phi_f`$.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | p.1, body sensitivity | $`\partial V_t/\partial V_{SB}=C_{dm}/C_{ox}\approx3t_{ox}/W_{dm}`$, "larger devices more robust" | Formula correct. Robustness is set by $`t_{ox}/W_{dm}`$, not size (Chapter 13 (Three-Terminal MOS) §5). |
| 2 | p.1, GCA | "lateral field is linear along the channel", $`V(x)\propto x`$ | GCA requires only slowly varying $`F_x`$. $`V(x)`$ is nonlinear, and $`F_x`$ grows toward the drain, diverging at pinch-off (§8). Linear only at small $`V_{DS}`$. |
| 3 | p.1, $`J_n=(-q)n\mu F_x`$ | Sign | Electron drift current is $`J_n=qn\mu_nF_x`$. The notes' sign only reflects the chosen current direction; the final $`I_D`$ is correct. |
| 4 | p.1, current | Drift only | Valid in strong inversion; diffusion dominates in subthreshold (§11). |
| 5 | p.1, $`Q_{dep}`$ | Labelled $`W_{depmax}`$ with $`\phi_s`$ | Fine: in strong inversion $`W_{dep}=W_{dm}`$ at the local $`\phi_s(x)`$, which grows along the channel. |
| 6 | p.2, $`Q_{inv}(V)`$, substitution, integral | — | Correct. Verified against quadrature (§5). |
| 7 | p.2, Taylor expansion | $`(1+z)^{3/2}\approx1+\frac32z+\frac38z^2`$ | Correct, but $`z=V_{DS}/(2\phi_f+V_{SB})`$ reaches about 1–2 at high drive. The final model is still within a few % (§9). |
| 8 | p.2, final result | $`I_D=\mu C_{ox}\frac WL[(V_{GS}-V_t)V_{DS}-\frac m2V_{DS}^2]`$ | Correct; valid for $`V_{DS}\le V_{Dsat}=(V_{GS}-V_t)/m`$. Saturation, $`I_{Dsat}=\frac{\mu C_{ox}}{2m}\frac WL(V_{GS}-V_t)^2`$, is not in the notes (§7). |
| 9 | p.2, "$`m=1+C_{si}/C_{ox}`$" | Uses $`C_{si}`$ | Here $`C_{si}`$ means the maximum depletion capacitance $`C_{dm}=\varepsilon_{si}/W_{dm}(V_{SB})`$, not the full $`C_{si}`$ of the capacitance notes. |

## Conclusions

1. CSA + GCA + drift + continuity reduce the MOSFET to $`I_D=-\mu\frac WL\int_0^{V_{DS}}Q_{inv}(V)dV`$, an integral over channel voltage.
2. The pinned-surface inversion charge integrates exactly to the bulk-charge (3/2-power) model. The second-order Taylor expansion gives the notes' $`m`$-model, accurate to a few % up to saturation.
3. $`m=1+C_{dm}/C_{ox}`$ appears everywhere: body sensitivity ($`m-1`$), saturation voltage ($`V_{Dsat}=(V_{GS}-V_t)/m`$), saturation current (÷$`m`$) and subthreshold swing ($`\approx m\phi_t\ln10`$). The square law ($`m=1`$) overestimates the current by 11–14% here; the $`m`$-model is within 3.4% of the exact bulk-charge model.
4. The channel potential is linear only in the deep triode region. Near saturation the field crowds at the drain, which marks the limit of GCA and constant mobility.
5. Adding diffusion (Brews charge sheet) extends the model smoothly into subthreshold (swing 72 mV/dec here). It also shows that the pinned-$`\phi_s`$ models overestimate strong-inversion current: the effective $`V_t`$ is 0.1–0.2 V higher because $`\phi_s`$ keeps rising logarithmically above $`2\phi_f`$.

**Possible extensions:** channel-length modulation and output conductance; velocity saturation ($`v=\mu F/(1+F/F_c)`$) and short-channel $`I_{Dsat}\propto(V_{GS}-V_t)`$; vertical-field mobility degradation $`\mu_{eff}(E_{eff})`$; source/drain series resistance; Pao–Sah double-integral model as a reference; EKV/PSP charge-based compact models; small-signal $`g_m`$, $`g_{ds}`$, $`g_{mb}`$ and intrinsic capacitances (Meyer model).
