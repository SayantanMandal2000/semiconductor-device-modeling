# MOSFET Subthreshold Conduction: Diffusion Current, the Body Factor $`m`$ and the 60 mV/decade Limit

**Abstract.** Below threshold, a MOSFET still conducts. Electrons injected over the source barrier *diffuse* across the weakly inverted channel. Starting from the exact semiconductor charge of the two-terminal MOS capacitor with the channel quasi-Fermi potential $`V`$ included, we separate the depletion charge from the small subthreshold sheet charge,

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

## Setup

**Computed output.**

```
N_a=1e+17, t_ox=5 nm: phi_f=0.4167 V, gamma=0.264, m=1.1445, V_t=0.5 V, V_FB=-0.574 V, SS(m) = 68.1 mV/dec
```

## Subthreshold charge: separating depletion and inversion

**Where subthreshold conduction happens.** Conduction below threshold occurs in **weak inversion** ($`\phi_f<\phi_s<2\phi_f`$) and **moderate inversion** ($`2\phi_f<\phi_s<2\phi_f+(3\text{–}4)\phi_t`$). In both, the electron charge is small compared with the depletion charge.

**Charge with a drain bias.** The 2T charge with the electron quasi-Fermi level lowered by the local channel potential $`V`$ (source $`V=0`$, drain $`V=V_{DS}`$) is

```math
Q_{si}=-K\Big[\frac{\phi_s}{\phi_t}-1+e^{-(2\phi_f+V)/\phi_t}\big(e^{\phi_s/\phi_t}-\tfrac{\phi_s}{\phi_t}-1\big)+e^{-\phi_s/\phi_t}\Big]^{1/2},\qquad K=\sqrt{2\varepsilon_{si}qN_a\phi_t}.
```

**Dominant terms.** For $`\phi_s\gg\phi_t`$, keep only the dominant terms. The notes also drop the "$`-1`$", which turns $`\phi_s-\phi_t`$ into $`\phi_s`$:

```math
Q_{si}\approx-K\Big[\frac{\phi_s}{\phi_t}+e^{(\phi_s-2\phi_f-V)/\phi_t}\Big]^{1/2}=-K\sqrt{\frac{\phi_s}{\phi_t}}\Big[1+\frac{\phi_t}{\phi_s}e^{(\phi_s-2\phi_f-V)/\phi_t}\Big]^{1/2}.
```

**Expand the square root.** Use $`\sqrt{1+\epsilon}\approx1+\epsilon/2`$, valid when $`\epsilon=\frac{\phi_t}{\phi_s}e^{(\phi_s-2\phi_f-V)/\phi_t}\ll1`$. This holds below threshold, where the exponent is negative and $`\phi_t/\phi_s\approx1/30`$:

```math
Q_{si}\approx\underbrace{-\sqrt{2\varepsilon_{si}qN_a\phi_s}}_{Q_{dep}=-qN_aW_{dep}}\ \underbrace{-\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\;\phi_te^{(\phi_s-2\phi_f-V)/\phi_t}}_{Q_{sub}}
```

For the second term, use $`K\sqrt{\phi_s/\phi_t}\cdot\frac{\phi_t}{2\phi_s}=\sqrt{2\varepsilon qN_a}\frac{\phi_t}{2\sqrt{\phi_s}}=\sqrt{\frac{\varepsilon qN_a}{2\phi_s}}\phi_t`$.

**Physical meaning.**

- The prefactor $`\sqrt{\varepsilon_{si}qN_a/2\phi_s}=\varepsilon_{si}/W_{dep}=C_{dep}`$ is the depletion capacitance.
- So $`Q_{sub}=-C_{dep}\phi_t\,e^{(\phi_s-2\phi_f-V)/\phi_t}`$: an exponentially small charge, equivalent to "$`C_{dep}`$ charged to $`\phi_t`$" when the surface electron density equals $`N_a`$.
- The inversion layer is a thin sheet of thickness about $`\phi_t/F_s`$. The electrons are confined by the surface field.

**Exact check.** The exact electron charge is the square-root difference $`Q_{inv}=-K\big[\sqrt{g_{full}}-\sqrt{g_{dep}}\big]`$ (Chapter 12 (MOS Capacitances and C–V) §4.6).

**Computed output.**

```
 phi_s - 2phi_f |  eps (expansion parameter) | Q_inv exact | Q_sub notes | ratio
   -0.30 V       |  4.423e-07                | -3.016e-14  | -2.942e-14  | 0.975
   -0.20 V       |  1.782e-05                | -1.319e-12  | -1.292e-12  | 0.979
   -0.10 V       |  7.366e-04                | -5.850e-11  | -5.747e-11  | 0.982
   -0.05 V       |  4.771e-03                | -3.907e-10  | -3.846e-10  | 0.985
   +0.00 V       |  3.102e-02                | -2.600e-09  | -2.580e-09  | 0.992
   +0.05 V       |  2.024e-01                | -1.676e-08  | -1.733e-08  | 1.034
   +0.10 V       |  1.325e+00                | -9.325e-08  | -1.167e-07  | 1.251
```

![Subthreshold Conduction: Subthreshold charge: separating depletion and inversion.](../../figures/mosfet_subthreshold_01.png)

**Reading the figure above.**

- **(a)** In weak inversion the electron sheet density is 4–10 orders of magnitude below the depletion charge. It rises by one decade every $`\phi_t\ln10\approx60`$ mV of surface potential. A channel voltage $`V`$ simply shifts it down by $`e^{-V/\phi_t}`$: the source–drain asymmetry that drives diffusion.
- **(b)** The notes' $`Q_{sub}`$ is within 1–3% of the exact electron charge from weak inversion up to $`2\phi_f`$. The small residual comes from dropping the "$`-1`$" ($`\phi_s`$ vs $`\phi_s-\phi_t`$). In moderate inversion the expansion parameter $`\epsilon`$ approaches 1, and the error grows: +3% at $`2\phi_f+2\phi_t`$ and +25% at $`2\phi_f+4\phi_t`$.

## Subthreshold current: diffusion at constant surface potential

The notes write the current in the same form as for strong inversion:

```math
I_D=W(-q)\!\int n\,dy\;\mu_n\Big(-\frac{dV}{dx}\Big)=-\mu_nW\frac{dV}{dx}Q_{sub}.
```

**Why this is right, and what it describes physically.** Here $`V(x)`$ is the electron **quasi-Fermi potential**. The total electron current, drift plus diffusion, is exactly $`J_n=qn\mu_n\,dV/dx`$ (the quasi-Fermi-level gradient form). In subthreshold the mobile charge is too small to affect the electrostatics. The surface potential $`\phi_s`$ is set by the gate and depletion charge alone, so it is **the same all along the channel**: there is no lateral field. The gradient of $`V`$ therefore appears entirely as a gradient in electron density, $`n\propto e^{-V/\phi_t}`$.

**Subthreshold current is pure diffusion**, like the base current in a bipolar transistor. The source injects electrons over a barrier set by the gate; they diffuse to the drain, where the density is lower by $`e^{-V_{DS}/\phi_t}`$.

**Integrate.** Using continuity and constant $`\phi_s`$:

```math
I_DL=-\mu_nW\int_0^{V_{DS}}Q_{sub}\,dV=\mu_nW\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\phi_te^{(\phi_s-2\phi_f)/\phi_t}\int_0^{V_{DS}}e^{-V/\phi_t}dV
```

```math
\boxed{I_D=\mu_n\frac WL\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\;\phi_t^2\,e^{(\phi_s-2\phi_f)/\phi_t}\big(1-e^{-V_{DS}/\phi_t}\big)}
```

**Equivalent diffusion form.** With $`D_n=\mu_n\phi_t`$ (Einstein), this is $`I_D=qWD_n\frac{n_s(0)-n_s(L)}{L}`$, where $`n_s=|Q_{sub}|/q`$ is the electron sheet density at each end: Fick's law with a linear density profile.

**Computed output.**

```
V_GS = 0.3 V, V_DS = 0.05 V: phi_s = 0.6599 V (2phi_f = 0.8334)
   n_s(source) = 2.205e+07 cm^-2, n_s(drain) = 3.187e+06 cm^-2
   integral formula I_D = 3.1245e-10 A;  Fick's law qWD_n dn/L = 3.1245e-10 A
```

## Relating $`\phi_s`$ to the gate voltage: $`\phi_s-2\phi_f=V_{ov}/m`$

Below threshold the inversion charge is negligible in the potential balance ($`V_{SB}=0`$):

```math
V_{GS}=V_{FB}+\phi_s+\frac{\sqrt{2\varepsilon_{si}qN_a\phi_s}}{C_{ox}}.
```

**Expand around $`2\phi_f`$.** Write $`\phi_s=2\phi_f+(\phi_s-2\phi_f)`$ and use $`\sqrt{1+z}\approx1+z/2`$:

```math
\sqrt{2\phi_f+(\phi_s-2\phi_f)}\approx\sqrt{2\phi_f}\Big[1+\frac{\phi_s-2\phi_f}{4\phi_f}\Big].
```

Hence

```math
V_{GS}\approx\underbrace{V_{FB}+2\phi_f+\frac{\sqrt{2\varepsilon_{si}qN_a(2\phi_f)}}{C_{ox}}}_{V_t}+(\phi_s-2\phi_f)\Big[1+\underbrace{\frac{\sqrt{2\varepsilon_{si}qN_a(2\phi_f)}}{4\phi_fC_{ox}}}_{C_{dm}/C_{ox}}\Big]=V_t+m(\phi_s-2\phi_f).
```

```math
\boxed{\phi_s-2\phi_f=\frac{V_{GS}-V_t}{m}=\frac{V_{ov}}{m}}
```

**Physical meaning.** The gate couples to the surface through a capacitive divider: $`C_{ox}`$ from the gate, $`C_{dm}`$ to the grounded body. Only the fraction $`C_{ox}/(C_{ox}+C_{dm})=1/m`$ of a gate-voltage change reaches the surface. This is the same divider as the body effect, now seen from the gate.

**Exactness.** Differentiating the exact relation gives the local slope $`dV_{GS}/d\phi_s=1+\gamma/(2\sqrt{\phi_s})\equiv m(\phi_s)`$. That equals $`m`$ only at $`\phi_s=2\phi_f`$; deeper in weak inversion, $`\phi_s<2\phi_f`$ and the local $`m`$ is larger.

**Computed output.**

```
V_GS = V_t-0.4 V: phi_s exact 0.4896, linearised 0.4839 (error -5.7 mV = -0.22 phi_t -> current factor e^(err/phi_t) = 0.80); local m = 1.189
V_GS = V_t-0.2 V: phi_s exact 0.6599, linearised 0.6586 (error -1.3 mV = -0.05 phi_t -> current factor e^(err/phi_t) = 0.95); local m = 1.162
V_GS = V_t-0.1 V: phi_s exact 0.7463, linearised 0.7460 (error -0.3 mV = -0.01 phi_t -> current factor e^(err/phi_t) = 0.99); local m = 1.153
```

![Subthreshold Conduction: Relating $`\phi_s`$ to the gate voltage: $`\phi_s-2\phi_f=V_{ov}/m`$.](../../figures/mosfet_subthreshold_02.png)

**Reading Figure 16.2.** The linearisation *underestimates* $`\phi_s`$: by 0.3 mV at $`V_t-0.1`$ V, 1.3 mV at $`V_t-0.2`$ V and 5.7 mV ($`0.22\phi_t`$) at $`V_t-0.4`$ V. The reason is that the true local $`m`$ rises (1.15 $`\rightarrow`$ 1.19) as $`\phi_s`$ falls. Because the current is exponential in $`\phi_s`$, the 5.7 mV error makes the predicted current 20% too low. This is the origin of the slightly larger measured swing (72 vs 68 mV/dec) found in Chapter 14 (MOSFET I–V: Charge-Sheet and GCA).

## The subthreshold current equation and its accuracy

Substitute $`\phi_s-2\phi_f=V_{ov}/m`$. Then replace the prefactor at $`\phi_s=2\phi_f`$:

```math
\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\Big|_{2\phi_f}=\sqrt{\frac{\varepsilon_{si}qN_a}{4\phi_f}}=\frac{\varepsilon_{si}}{W_{dm}}=C_{dm}=(m-1)C_{ox}.
```

```math
\boxed{I_D=\mu_nC_{ox}\frac WL(m-1)\phi_t^2\;e^{V_{ov}/m\phi_t}\big(1-e^{-V_{DS}/\phi_t}\big)}
```

**Physical significance of each factor.**

- $`\mu C_{ox}\frac WL(m-1)\phi_t^2=\mu\frac WLC_{dm}\phi_t^2`$: the current at $`V_{GS}=V_t`$, i.e. a sheet charge $`C_{dm}\phi_t`$ diffusing with $`D_n=\mu\phi_t`$ over length $`L`$. At 300 K this is typically 0.1–1 $`\mu`$A per square.
- $`e^{V_{ov}/m\phi_t}`$: Boltzmann injection over the source barrier, reduced by the gate divider $`1/m`$.
- $`1-e^{-V_{DS}/\phi_t}`$: drain extraction. Once $`V_{DS}\gtrsim4\phi_t\approx0.1`$ V, essentially no electrons diffuse back from the drain.

**Reference model.** We compare a cascade of approximations against the Brews charge-sheet model (drift + diffusion, self-consistent $`\phi_s`$ at both ends; Chapter 14 (MOSFET I–V: Charge-Sheet and GCA) §11):

- (i) notes' $`I_D`$ with the exact $`\phi_s(V_{GS})`$
- (ii) notes' final equation

**Computed output.**

```
 V_GS - V_t |  Brews (A)  | notes, exact phi_s | notes final | final/Brews | diffusion share (Brews)
   -0.40    | 5.843e-13  |  5.843e-13         | 3.588e-13   |   0.614     |  100.0%
   -0.30    | 1.427e-11  |  1.427e-11         | 1.053e-11   |   0.738     |  100.0%
   -0.20    | 3.652e-10  |  3.653e-10         | 3.094e-10   |   0.847     |  100.0%
   -0.10    | 9.689e-09  |  9.713e-09         | 9.085e-09   |   0.938     |  99.8%
   -0.05    | 5.007e-08  |  5.071e-08         | 4.923e-08   |   0.983     |  98.8%
   +0.00    | 2.505e-07  |  2.668e-07         | 2.668e-07   |   1.065     |  94.7%
   +0.10    | 3.660e-06  |  7.532e-06         | 7.834e-06   |   2.140     |  64.2%
```

![Subthreshold Conduction: The subthreshold current equation and its accuracy.](../../figures/mosfet_subthreshold_03.png)

**Reading Figure 16.3.**

- **(a)** The notes' equation reproduces the exponential subthreshold current of the full charge-sheet model, including the $`V_{DS}`$ dependence: 25 mV vs 100 mV vs 1 V.
- **(b)** Before linearisation (green), the notes' diffusion model with the exact $`\phi_s(V_{GS})`$ agrees with Brews to about 0.1% down to $`V_t-0.4`$ V. The charge expansion and the constant-$`\phi_s`$ diffusion picture are essentially exact below threshold.
- All the error of the final equation comes from the two linearisations ($`\phi_s`$ and the prefactor). Using $`m`$ at $`2\phi_f`$ gives a slightly too-steep slope, so the current is low by 6%, 15%, 26% and 39% at 0.1, 0.2, 0.3 and 0.4 V below $`V_t`$.
- Above $`V_t`$ the subthreshold model diverges exponentially (2.1$`\times`$ too high at $`V_t+0.1`$ V), because it ignores drift and the screening by inversion charge. The table shows the diffusion share of the Brews current: 100% deep below threshold, 95% at $`V_t`$, 64% at $`V_t+0.1`$ V.

## Output characteristics: ideal saturation in weak inversion

For $`V_{DS}\gg\phi_t`$, $`1-e^{-V_{DS}/\phi_t}\to1`$:

```math
I_D=\mu C_{ox}\frac WL(m-1)\phi_t^2e^{V_{ov}/m\phi_t}\quad\text{independent of }V_{DS}\ \Rightarrow\ \frac{\partial I_D}{\partial V_{DS}}=0,\quad r_o=\infty.
```

**Physical meaning.** Once the drain density $`n_s(L)\propto e^{-V_{DS}/\phi_t}`$ is negligible, the diffusion gradient is fixed by the source alone, so raising $`V_{DS}`$ changes nothing. The device "saturates" after only about 100 mV, compared with $`V_{Dsat}=(V_{GS}-V_t)/m`$ in strong inversion. This is why subthreshold circuits work at very low supply voltages.

**Real devices.** In a long-channel model $`r_o\to\infty`$. Real devices have finite $`r_o=V_A/I_D`$, set by drain-induced barrier lowering (DIBL) and channel-length modulation, as in the notes' Early-voltage sketch.

**Computed output.**

```
V_GS - V_t = -0.3 V: I_D(4phi_t)/I_D(0.5V) = 0.9817 (notes 0.9817)
V_GS - V_t = -0.2 V: I_D(4phi_t)/I_D(0.5V) = 0.9817 (notes 0.9817)
V_GS - V_t = -0.1 V: I_D(4phi_t)/I_D(0.5V) = 0.9816 (notes 0.9817)
V_GS - V_t = +0.0 V: I_D(4phi_t)/I_D(0.5V) = 0.9805 (notes 0.9817)
```

![Subthreshold Conduction: Output characteristics: ideal saturation in weak inversion.](../../figures/mosfet_subthreshold_04.png)

**Reading Figure 16.4.** All weak-inversion curves collapse onto the notes' universal $`1-e^{-V_{DS}/\phi_t}`$ law and saturate within about 4$`\phi_t`$. Near $`V_t`$ the saturation is slightly slower, as drift starts to contribute. In strong inversion (b) the saturation voltage grows as $`(V_{GS}-V_t)/m`$.

## Subthreshold slope: the $`m\phi_t\ln10`$ limit

From $`\ln I_D=\text{const}+\frac{V_{GS}-V_t}{m\phi_t}`$ and $`\log_{10}I_D=\ln I_D/\ln10`$:

```math
\frac{\partial\log_{10}I_D}{\partial V_{GS}}=\frac{1}{(\ln10)\,m\phi_t}\quad\Rightarrow\quad\boxed{SS\equiv\Big(\frac{\partial\log_{10}I_D}{\partial V_{GS}}\Big)^{-1}=(\ln10)\,m\,\frac{kT}{q}}
```

- With $`m=1`$ at 300 K: $`SS=2.303\times25.85`$ mV = **59.5 mV/dec**. The notes use $`\phi_t=26`$ mV, giving 59.9.
- Since $`m=1+C_{dm}/C_{ox}\ge1`$, **no conventional MOSFET can switch faster than 60 mV/dec at room temperature**.
- This is the "Boltzmann tyranny": current is set by thermionic injection over a barrier, so one decade costs at least $`\phi_t\ln10`$ of surface potential.
- Beating it needs a different injection mechanism, e.g. band-to-band tunnelling (TFETs), or a voltage step-up between gate and channel ($`m<1`$: negative-capacitance FETs).

**Exact local slope.** We compute the true local slope from the Brews model and compare it with $`m\phi_t\ln10`$ using $`m`$ at $`2\phi_f`$ and the local $`m(\phi_s)`$.

**Computed output.**

```
local SS at V_t - 0.3 V: 71.5 mV/dec; minimum local SS = 70.0 mV/dec at V_GS - V_t = -0.10 V
SS at 77 K (m = 1): 15.3 mV/dec; at 400 K: 79.4 mV/dec
```

![Subthreshold Conduction: Subthreshold slope: the $`m\phi_t\ln10`$ limit.](../../figures/mosfet_subthreshold_05.png)

**Reading Figure 16.5.**

- **(a)** The true swing is not constant. Deep below threshold it follows the local $`m(\phi_s)\phi_t\ln10`$, which is larger because $`W_{dep}`$ is thinner and $`C_{dep}`$ bigger (71.5 mV/dec at $`V_t-0.3`$ V). The minimum, 70.0 mV/dec, is at about $`V_t-0.1`$ V, 2 mV/dec above the notes' $`m\phi_t\ln10=68.1`$. Above $`V_t`$ it rises steeply as the device leaves the exponential regime.
- **(b)** A thin oxide and light doping (small $`t_{ox}/W_{dm}`$) push $`SS`$ toward 60 mV/dec.
- **(c)** $`SS`$ is proportional to absolute temperature. At 77 K the limit is 15 mV/dec, which is why cryo-CMOS can use very low $`V_t`$. At 400 K it is 79 mV/dec, which compounds the hot-chip leakage of Chapter 13 (Three-Terminal MOS).

## $`g_m/I_D`$ and intrinsic gain

```math
\frac{g_m}{I_D}=\frac{\partial\ln I_D}{\partial V_{GS}}=\frac{1}{m\phi_t}\quad\text{(weak inversion)},\qquad\frac{g_m}{I_D}=\frac{2}{V_{GS}-V_t}\quad\text{(strong inversion, square law)}.
```

The **transconductance efficiency** $`g_m/I_D`$ is maximal in weak inversion: about $`1/(1.14\times25.9\text{ mV})\approx34`$ V$`^{-1}`$ (the exact maximum here is 32.9 V$`^{-1}`$). This is the basis of the $`g_m/I_D`$ design methodology and of ultra-low-power analogue circuits.

With an Early voltage $`V_A`$, $`r_o=V_A/I_D`$, and the intrinsic gain is

```math
A_{v0}=g_mr_o=\frac{g_m}{I_D}V_A,\qquad\text{maximum }\frac{V_A}{m\phi_t}\text{ in weak inversion}.
```

This is the notes' "max intrinsic gain".

**Computed output.**

```
max g_m/I_D = 32.9 V^-1 (1/(m phi_t) = 33.8); at V_t: 31.4; at V_t+0.5 V: 4.77 (square law 4.0)
```

![Subthreshold Conduction: $`g_m/I_D`$ and intrinsic gain.](../../figures/mosfet_subthreshold_06.png)

**Reading Figure 16.6.**

- $`g_m/I_D`$ sits on a weak-inversion plateau of 31–33 V$`^{-1}`$, just below $`1/m\phi_t=33.8`$ (deep below threshold the local $`m`$ is larger). It peaks near $`V_t-0.05`$ V, then falls through moderate inversion toward the square-law $`2/(V_{GS}-V_t)`$.
- The intrinsic gain follows the same curve scaled by $`V_A`$. It is maximal in weak inversion, as the notes state.
- The price is speed: the unity-gain frequency $`f_T\propto g_m/C_{gs}`$ is low because $`I_D`$ is small. Analogue design trades $`g_m/I_D`$ against $`f_T`$, usually by choosing moderate inversion.

## Off-current: "large" vs "scaled" devices

The notes argue: for large devices $`m\approx1`$, so $`I_{D,sub}\propto(m-1)\approx0`$; for scaled devices $`m>1`$, so subthreshold current cannot be ignored.

**This needs qualification.** The off-current at $`V_{GS}=0`$ is

```math
I_{off}=\mu C_{ox}\frac WL(m-1)\phi_t^2\,e^{-V_t/m\phi_t}.
```

- The prefactor $`(m-1)C_{ox}=C_{dm}`$ depends on doping only weakly (as $`\sqrt{N_a}`$).
- The **exponential** $`e^{-V_t/m\phi_t}`$ changes by many orders of magnitude.

Subthreshold leakage was "negligible" in older, larger devices mainly because their **$`V_t`$ was high** (0.7–1 V at 5 V supply). Scaled devices have $`V_t\approx0.2`$–0.4 V because $`V_{DD}`$ was reduced. Every 60–80 mV of $`V_t`$ reduction costs a decade of leakage. A larger $`m`$ makes this worse by flattening the slope.

Taking $`m\to1`$ in the prefactor is an artefact of using $`(m-1)C_{ox}`$ for $`C_{dm}`$. A device with $`C_{dm}\to0`$, i.e. an intrinsic body, still conducts subthreshold current. Its electron charge is just not given by this depletion-referenced formula, and the model loses validity.

The comparison below uses two representative long-channel devices with the same $`W/L`$.

**Computed output.**

```
large : N_a=1e+16, t_ox=20 nm: phi_f=0.3572 V, gamma=0.334, m=1.1974, V_t=0.8 V, V_FB=-0.196 V, SS(m) = 71.3 mV/dec
scaled: N_a=1e+18, t_ox=2 nm: phi_f=0.4762 V, gamma=0.334, m=1.1710, V_t=0.3 V, V_FB=-0.978 V, SS(m) = 69.7 mV/dec
large device  : I_off(Brews) = 1.19e-17 A, notes 6.81e-19 A; I_on = 1.99 mA; I_on/I_off = 1.7e+14; prefactor mu C_dm W/L phi_t^2 = 1.14e-07 A, exp(-V_t/m phi_t) = 5.97e-12
scaled device : I_off(Brews) = 3.19e-11 A, notes 2.45e-11 A; I_on = 0.60 mA; I_on/I_off = 1.9e+07; prefactor mu C_dm W/L phi_t^2 = 4.93e-07 A, exp(-V_t/m phi_t) = 4.97e-05
```

![Subthreshold Conduction: Off-current: "large" vs "scaled" devices.](../../figures/mosfet_subthreshold_07.png)

**Reading Figure 16.7.**

- **(a)** As the notes' sketch suggests, the large device's off-current is negligible (0.01 fA) and the scaled device's is not (30 pA, about six orders higher).
- The printed factors show why. Both devices have **almost the same $`m`$** (1.20 vs 1.17): the thick oxide of the large device offsets its light doping, so the notes' premise "large ⇒ $`m\approx1`$" does not hold here. The prefactors differ by only a factor of 4. The exponential factors differ by 7 orders of magnitude, entirely because of $`V_t`$ (0.8 V vs 0.3 V).
- Deep below threshold (0.8 V for the large device) the notes' equation underestimates the true $`I_{off}`$ by about 17$`\times`$, from the local-$`m`$ effect of §4.
- **(b)** At fixed $`m`$, each 60–90 mV reduction of $`V_t`$ adds a decade of leakage. This is why $`V_t`$, and with it $`V_{DD}`$, stopped scaling around the 90–65 nm nodes, and why low-SS devices (FinFET, GAA: $`m\to1`$; TFET, NC-FET: $`SS<60`$) are pursued.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | p.1, charge | Keeps $`\phi_s/\phi_t+e^{(\phi_s-2\phi_f-V)/\phi_t}`$, drops the "$`-1`$" | Fine: about 2% error in $`Q_{sub}`$ through weak inversion (§2). |
| 2 | p.1, $`\sqrt{1+\epsilon}\approx1+\epsilon/2`$ | Justified by "$`\phi_s\to2\phi_f+V`$" | The condition is $`\epsilon=(\phi_t/\phi_s)e^{(\phi_s-2\phi_f-V)/\phi_t}\ll1`$. It holds below threshold (error $`\le`$ 3% up to $`2\phi_f`$) and fails through moderate inversion (+25% at $`2\phi_f+4\phi_t`$). |
| 3 | p.1, "$`Q_{dep}=-qN_aW_{dm}`$" | Labelled $`W_{dm}`$ | It is $`W_{dep}(\phi_s)`$; $`W_{dm}`$ only at $`\phi_s=2\phi_f`$. |
| 4 | p.1, current | $`I_D=-\mu W(dV/dx)Q_{sub}`$ | Correct when $`V`$ is the electron quasi-Fermi potential. Since $`\phi_s`$ is constant along the channel, the current is **pure diffusion** (§3). Should be stated explicitly. |
| 5 | p.1, integration | $`\phi_s`$ treated as constant in $`V`$ | Correct in subthreshold: the gate alone sets $`\phi_s`$. |
| 6 | p.1, $`\phi_s-2\phi_f=V_{ov}/m`$ | First-order expansion about $`2\phi_f`$ | Accurate near $`V_t`$. Underestimates $`\phi_s`$ by 5.7 mV at $`V_t-0.4`$ V (current 20% low), because the local $`m(\phi_s)`$ is larger (§4). Together with item 7, the final equation is 6–39% low at 0.1–0.4 V below $`V_t`$. |
| 7 | p.2, $`(m-1)C_{ox}=\sqrt{\varepsilon qN_a/2\phi_s}`$ | Equality | Exact only at $`\phi_s=2\phi_f`$; elsewhere $`C_{dep}(\phi_s)`$. |
| 8 | p.2, "large devices: $`m\approx1\Rightarrow I_{d,sub}\approx0`$" | Prefactor argument | Misleading. Leakage is dominated by $`e^{-V_t/m\phi_t}`$, i.e. by $`V_t`$. In the example, the large and scaled devices have nearly equal $`m`$, yet differ by 6 decades in $`I_{off}`$ because of $`V_t`$ (§9). |
| 9 | p.2, "$`r_o=\infty`$, ideal saturation" | Long-channel result | True in the model; real $`r_o`$ is finite (DIBL, CLM). |
| 10 | p.2, $`SS=59.86`$ mV/dec | $`\phi_t=0.026`$ V | With $`\phi_t=0.02585`$ V at 300 K, $`SS_{min}=59.5`$ mV/dec. |
| 11 | p.2, "for all realistic devices SS > 60 mV/dec" | — | Correct for thermionic MOSFETs at 300 K. TFETs and NC-FETs are designed to break it. |

## Conclusions

1. Below threshold the electron charge is an exponentially small sheet, $`Q_{sub}=-C_{dep}\phi_te^{(\phi_s-2\phi_f-V)/\phi_t}`$, riding on a fixed depletion charge.
2. Because $`\phi_s`$ is uniform along the channel, the current is **diffusion**: $`I_D=qWD_n[n_s(0)-n_s(L)]/L`$. This integrates to $`\mu\frac WLC_{dm}\phi_t^2e^{(\phi_s-2\phi_f)/\phi_t}(1-e^{-V_{DS}/\phi_t})`$.
3. The gate reaches the surface through the divider $`1/m`$, so $`I_D\propto e^{V_{ov}/m\phi_t}`$ and $`SS=m\phi_t\ln10\ge59.5`$ mV/dec at 300 K ($`\propto`$ T). The exact local swing varies slightly with bias, because $`m(\phi_s)`$ does: here 70–72 mV/dec vs 68 from $`m`$ at $`2\phi_f`$. Before linearisation, the notes' diffusion model matches the full charge-sheet model to about 0.1%.
4. Weak inversion saturates after about $`4\phi_t`$ and gives the maximum $`g_m/I_D=1/m\phi_t`$ and intrinsic gain.
5. Off-current is governed by $`e^{-V_t/m\phi_t}`$. Low $`V_t`$, not the $`(m-1)`$ prefactor, is what makes leakage important in scaled technologies.

**Possible extensions:** DIBL ($`V_t`$ falls with $`V_{DS}`$) and finite $`r_o`$; gate-induced drain leakage and junction leakage as other $`I_{off}`$ components; interface traps, which add $`C_{it}`$ to $`m`$; temperature dependence of $`I_{off}`$; FinFET/GAA electrostatics ($`m\to1`$); tunnelling FETs and negative-capacitance FETs beyond 60 mV/dec.
