# PMMD 2022: End-Semester (23 Dec 2022) and Mid-Semester (2 Nov 2022) Derivations

**Sources.**

- The end-semester question paper.
- A graded student answer script for it (65/80). There is no official end-sem solution, so every end-sem answer here is derived independently and the script is checked against it.
- The official mid-semester solution.

**Contents.**

| Part | Question | Derivation |
|---|---|---|
| E1 | Velocity saturation (7 nm planar) | $`I_D`$ and $`V_{DS}(sat)`$ for $`v=\mu F/(1+F/F_{cr})`$ |
| E2 | FinFET cross-section | $`\phi(x,y)`$, $`F_x`$, $`F_y`$, $`\phi_s(x)`$, natural length $`L_n`$ |
| E3a | Scaling | power and power-delay product, $`\mu`$m-scale vs nm-scale, constant field vs constant voltage |
| E3b | Short-channel | Yau $`L'`$ and $`V_t`$ roll-off; shallow, lightly doped extensions |
| E4 | MOSCAP and subthreshold | exact $`Q_{sem}(\phi_s)`$; $`I_D(sub)`$ vs $`\phi_s`$ and vs $`V_{ov}`$ |
| E5 | Long-channel MOSFET | $`Q_{inv}(x)=-C_{ox}[V_{ov}-mV]`$; full $`I_D`$; $`C_{GS}=\frac23WLC_{ox}`$ |
| M2 | Mid-sem | temperature coefficient of intrinsic conductivity |
| M3 | Mid-sem | electron population at $`E_c+5kT`$ vs peak |
| M7 | Mid-sem | steady-state $`n(x)`$ in a constant field |

**Verdict on the material.**

- **Student script:** all derivations are correct. E3(b)(ii) misses the doping half of the argument, and E5(a) gives only the triode branch. E2 was not attempted.
- **Mid-sem solution:** all numbers check. Two physics caveats:
  - M2 ignores $`\mu(T)`$; with lattice scattering the answer is 5.06 %/K, not 5.55 %/K.
  - M7 ignores recombination.

## E1. Velocity saturation in a 7 nm planar nMOSFET

**Model.** $`v_{dr}=\mu_nF/(1+F/F_{cr})`$ with $`|v_{dr}(sat)|=\mu_nF_{cr}`$. The minus sign in the paper only reflects $`F=-dV/dx<0`$ for electrons; we use magnitudes.

### (a) Drain current

**1. Current.** Current = width $`\times`$ inversion charge $`\times`$ velocity:

```math
I_D=W|Q_{inv}|v_{dr}=W|Q_{inv}|\frac{\mu_n\,dV/dx}{1+\frac{\mu_n}{v_{sat}}\frac{dV}{dx}} .
```

**2. Separate variables.** Multiply out the denominator:

```math
I_D\,dx+\frac{\mu_nI_D}{v_{sat}}dV=\mu_nW|Q_{inv}(V)|\,dV .
```

**3. Integrate.** Continuity makes $`I_D`$ the same everywhere. Use the bulk-charge model $`|Q_{inv}|=C_{ox}(V_{ov}-mV)`$:

```math
\boxed{I_D=\frac{\mu_nC_{ox}\frac WL\big(V_{ov}-\frac m2V_{DS}\big)V_{DS}}{1+\dfrac{\mu_nV_{DS}}{Lv_{sat}}}}
```

### (b) Linear/saturation boundary

**1. Condition.** $`\partial I_D/\partial V_{DS}=0`$. With $`a=\mu_n/(Lv_{sat})`$ this simplifies to

```math
\frac{am}{2}V^2+mV-V_{ov}=0 .
```

**2. Root.** Take the positive root and rationalise:

```math
\boxed{V_{DS}(sat)=\frac{2V_{ov}/m}{1+\sqrt{1+\frac{\mu_n}{Lv_{sat}}\frac{2V_{ov}}m}}}
```

**3. Saturation current.** Substitute back:

```math
I_{Dsat}=WC_{ox}v_{sat}(V_{ov}-mV_{DS,sat})=WC_{ox}v_{sat}V_{ov}\frac{\sqrt{1+\xi}-1}{\sqrt{1+\xi}+1},\qquad \xi=\frac{\mu_n}{Lv_{sat}}\frac{2V_{ov}}m .
```

**Physical meaning.** The denominator compares the average channel field $`V_{DS}/L`$ with $`F_{cr}`$. At 7 nm, $`F_{cr}L\approx0.02`$ V, so the device is almost fully velocity-saturated:

- $`V_{DS}(sat)\to\sqrt{2V_{ov}F_{cr}L/m}`$, a small value;
- $`I_D\approx WC_{ox}v_{sat}V_{ov}`$, linear in $`V_{ov}`$ and independent of $`L`$.

**Computed output.**

```
E1(b) Vdsat formula vs argmax Id         =     0.16724 V        numeric     0.16724   OK
E1 Idsat closed form vs max Id           =      2069.5 uA/um    numeric      2069.5   OK
F_cr L at 7 nm = 0.028 V;  long-channel Vov/m = 0.667 V vs Vdsat = 0.167 V
```

![End- and Mid-Semester 2022: (b) Linear/saturation boundary.](../../figures/pmmd_2022_exam_derivations_01.png)

## E2. FinFET horizontal cross-section (symmetric double gate)

The fin has width $`t_{si}`$ along $`y`$, with a gate oxide $`t_{ox}`$ on both sidewalls; $`x`$ runs from source to drain. Write

```math
C\equiv\frac{\varepsilon_{ox}}{\varepsilon_{si}t_{ox}},\qquad G\equiv V_{GS}-V_{fb}-\phi_s .
```

### (a) 2D potential

**1. Ansatz.** $`\phi=\sum a_ny^n`$, truncated at $`y^2`$. This is the parabolic (Young/Suzuki) approximation, valid when the fin is thin compared with $`L`$.

**2. Boundary conditions.**

- Symmetry: $`\phi(x,0)=\phi(x,t_{si})=\phi_s`$.
- Displacement continuity at the front oxide: $`\varepsilon_{si}\partial_y\phi|_0=-\varepsilon_{ox}G/t_{ox}`$.

These give $`a_0=\phi_s`$, $`a_1=-CG`$ and $`a_2=CG/t_{si}`$:

```math
\boxed{\phi(x,y)=\phi_s-Cy\Big(1-\frac y{t_{si}}\Big)\big[V_{GS}-V_{fb}-\phi_s\big]}
```

### (b) Field profiles

**Vertical field.**

```math
F_y=-\partial_y\phi=C\Big(1-\frac{2y}{t_{si}}\Big)G .
```

**Lateral field.** Note that $`\partial_xG=-\phi_s'`$, which contributes a second term:

```math
F_x=-\partial_x\phi=F_s\Big[1+Cy\Big(1-\frac y{t_{si}}\Big)\Big],\qquad F_s=-\phi_s' .
```

So $`F_y=0`$ at mid-fin, while $`F_x`$ is largest there, by $`1+Ct_{si}/4`$. The drain field penetrates most where the gates are farthest away, and leakage flows along the fin centre. The lecture notes print a minus sign here; the 2D solver in Chapter 22 (FinFET Electrostatics) confirms the plus sign.

### (c) 1D surface potential

**1. Reduce Poisson to 1D.** At the surface, $`\partial_xF_x+\partial_yF_y=-qN_a/\varepsilon_{si}`$ becomes

```math
\phi_s''-\frac{\phi_s}{L_n^2}=\frac{qN_a}{\varepsilon_{si}}-\frac{V_{GS}-V_{fb}}{L_n^2},\qquad L_n=\sqrt{\frac{\varepsilon_{si}t_{si}t_{ox}}{2\varepsilon_{ox}}} .
```

**2. Solution.** With $`\phi_\infty=V_{GS}-V_{fb}-qN_aL_n^2/\varepsilon_{si}`$:

```math
\phi_s=\phi_\infty+\frac{[\phi_s(L)-\phi_\infty]\sinh\frac x{L_n}+[\phi_s(0)-\phi_\infty]\sinh\frac{L-x}{L_n}}{\sinh\frac L{L_n}} .
```

**3. Contacts.** Use $`\phi_s(0)=V_{bi}`$ and $`\phi_s(L)=V_{bi}+V_{DS}`$.

**Physical meaning.** $`L_n`$ is the screening length of the source and drain potentials. The SCE-free condition is $`L\gtrsim5`$–$`7L_n`$. A double gate shortens $`L_n`$ by $`\sqrt2`$ compared with a single gate.

The plots use the lecture's 14 nm-node values: $`t_{si}=9`$ nm, $`t_{ox}=1.5`$ nm, $`N_a=10^{16}`$ cm$`^{-3}`$, midgap gate.

**Computed output.**

```
L_n = 4.50 nm;  Fx(centre)/Fx(surface) = 1 + C tsi/4 = 1.500;  V_bi = 0.596 V
L = 10 nm (L/Ln = 2.2): barrier drop with Vds 0.05->0.8 V = 144 mV
L = 20 nm (L/Ln = 4.4): barrier drop with Vds 0.05->0.8 V = 62 mV
L = 40 nm (L/Ln = 8.9): barrier drop with Vds 0.05->0.8 V = 7 mV
```

![End- and Mid-Semester 2022: (c) 1D surface potential.](../../figures/pmmd_2022_exam_derivations_02.png)

## E3(a). Scaling of power and power-delay product: $`\mu`$m-scale vs nm-scale

**Generalised scaling rules.** Dimensions shrink by $`1/\kappa`$ and fields grow by $`\alpha`$:

- voltage $`V\to(\alpha/\kappa)V`$;
- capacitance $`C\propto WL/t_{ox}\to C/\kappa`$;
- $`C_{ox}\to\kappa C_{ox}`$.

**Current** (from E1's two limits):

| | $`\mu`$m-scale (square law) | nm-scale (velocity saturated) |
|---|---|---|
| $`I_D`$ | $`\frac{\mu C_{ox}}{2m}\frac WLV_{ov}^2\to\kappa\cdot\frac{\alpha^2}{\kappa^2}=\frac{\alpha^2}{\kappa}`$ | $`WC_{ox}v_{sat}V_{ov}\to\frac1\kappa\cdot\kappa\cdot\frac\alpha\kappa=\frac{\alpha}{\kappa}`$ |
| $`P=IV`$ | $`\alpha^3/\kappa^2`$ | $`\alpha^2/\kappa^2`$ |
| $`\tau=CV/I`$ | $`\frac{1}{\alpha\kappa}`$ | $`\frac1\kappa`$ |
| PDP $`=P\tau`$ | $`\alpha^2/\kappa^3`$ | $`\alpha^2/\kappa^3`$ |

**(i) Constant-field scaling ($`\alpha=1`$).** $`P\to1/\kappa^2`$ for both. The scaling is the same whatever the transport ✓.

**(ii) Constant-voltage scaling ($`\alpha=\kappa`$).**

- $`\mu`$m-scale: $`P\to\kappa P`$.
- nm-scale: $`P\to P`$.

So $`\mu`$m-scale devices scale **$`\kappa\times`$ more**. A velocity-saturated device cannot turn extra field into extra current.

**(iii) Power-delay product.** $`PDP=VI\cdot CV/I=CV^2`$ is the switching energy. The current cancels, so

```math
PDP'=\frac1\kappa\frac{\alpha^2}{\kappa^2}PDP=\frac{\alpha^2}{\kappa^3}PDP
```

for **any** transport. Constant field gives $`1/\kappa^3`$ and constant voltage gives $`1/\kappa`$, a ratio of $`1/\kappa^2`$ ✓.

**Computed output.**

```
kappa = 2.0: P muCF 0.250, nmCF 0.250, muCV 2.000, nmCV 1.000;  PDP CF 0.1250, CV 0.500, ratio 0.250 = 1/kappa^2
```

![End- and Mid-Semester 2022: E3(a). Scaling of power and power-delay product: $`\mu`$m-scale vs nm-scale.](../../figures/pmmd_2022_exam_derivations_03.png)

## E3(b). Effective channel length and $`V_t`$ roll-off; shallow, lightly doped extensions

### (i) Effective channel length (Yau)

**1. Geometry.** Model each S/D extension as a quarter-cylinder of radius $`r_j`$ centred at A. Its depletion edge has radius $`r_j+W_j`$, where $`W_j`$ is the junction depletion width on the body side. For an n$`^{+}`$ junction, $`W_j\approx W_{dm}`$.

**2. Gate-controlled region.** The gate controls a trapezoid of top width $`L`$ and bottom width $`L'`$:

```math
\frac{L-L'}2=\sqrt{(r_j+W_j)^2-W_{dm}^2}-r_j\ \xrightarrow{W_j=W_{dm}}\ \boxed{L'=L-2r_j\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big)}
```

### (ii) $`V_t`$ roll-off and how to reduce it

**Threshold shift.** Only the fraction $`(L+L')/2L`$ of $`Q_{dm}`$ is gate-controlled:

```math
\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\Big(1-\frac{L+L'}{2L}\Big)=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{L}\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big)\ \xrightarrow{r_j\ll W_{dm}}\ -\frac{qN_aW_{dm}}{C_{ox}}\frac{\sqrt{2r_jW_{dm}}}{L}
```

**Shallow extensions.** A smaller $`r_j`$ reduces the roll-off roughly as $`\sqrt{r_j}`$.

**Low extension doping.** A junction between extension doping $`N_{ext}`$ and body doping $`N_a`$ has

```math
V_{bi}=\phi_t\ln(N_aN_{ext}/n_i^2),\qquad W_j=\sqrt{\frac{2\varepsilon_{si}V_{bi}}q\frac{N_{ext}}{N_a(N_a+N_{ext})}} .
```

As $`N_{ext}`$ falls, $`V_{bi}`$ drops and more of the depletion moves into the extension itself, so $`W_j`$ shrinks. The shared area shrinks with it. This is the half of the argument the student script leaves out.

**Generalised Yau model.** We keep Yau's geometry but use the body-side junction depletion $`W_j`$ for the circle radius:

```math
\frac{L-L'}2=\sqrt{(r_j+W_j)^2-W_{dm}^2}-r_j .
```

This reduces exactly to Yau when $`W_j=W_{dm}`$. When $`r_j+W_j\le W_{dm}`$, the junction depletion never reaches depth $`W_{dm}`$ and charge sharing vanishes to first order. Only the 2D barrier-lowering effects of Chapter 19 (Short-Channel Effects) then remain.

**Device.** $`L=45`$ nm, $`N_a=10^{18}`$ cm$`^{-3}`$, EOT 1.2 nm.

**Computed output.**

```
L' = 0 (two shared triangles meet) at r_j = 20.0 nm: beyond this the Yau trapezoid is undefined
W_dm = 35.1 nm;  W_j(1e20) = 37.1 nm, W_j(1e18) = 24.8 nm, W_j(3e17) = 16.6 nm
generalised (Wj=Wdm) vs Yau, rj=20 nm    =     -97.729 mV       Yau          -97.729   OK
rj = 5 nm: dVt(Next=1e20) = -79 mV, dVt(Next=1e18) = -0 mV, dVt(Next=3e17) = -0 mV
rj = 20 nm: dVt(Next=1e20) = -109 mV, dVt(Next=1e18) = -34 mV, dVt(Next=3e17) = -0 mV
```

![End- and Mid-Semester 2022: (ii) $`V_t`$ roll-off and how to reduce it.](../../figures/pmmd_2022_exam_derivations_04.png)

## E4. MOSCAP charge from Poisson; subthreshold current

### (a) Total semiconductor charge

**1. Carrier densities.** With $`\phi(y)`$ measured from the neutral bulk of a p-substrate:

```math
p=N_ae^{-\phi/\phi_t},\qquad n=\frac{n_i^2}{N_a}e^{\phi/\phi_t}=N_ae^{-2\phi_f/\phi_t}e^{\phi/\phi_t},\qquad \text{using } \frac{n_i^2}{N_a^2}=e^{-2\phi_f/\phi_t}.
```

**2. Poisson's equation.** With $`\rho=q(p-n-N_a+n_0)`$:

```math
\frac{d^2\phi}{dy^2}=-\frac{qN_a}{\varepsilon_{si}}\Big[(e^{-\phi/\phi_t}-1)-e^{-2\phi_f/\phi_t}(e^{\phi/\phi_t}-1)\Big] .
```

**3. First integral.** Multiply by $`2\,d\phi/dy`$, use $`\frac{d}{dy}(\phi')^2=2\phi'\phi''`$, and integrate from the bulk ($`\phi=0`$, $`F=0`$) to the surface ($`\phi_s`$):

```math
F_s^2=\frac{2qN_a\phi_t}{\varepsilon_{si}}\Big[\Big(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\Big)+e^{-2\phi_f/\phi_t}\Big(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\Big)\Big]
```

**4. Gauss's law.** $`Q_{sem}=-\varepsilon_{si}F_s`$:

```math
\boxed{Q_{sem}=\mp\sqrt{2\varepsilon_{si}qN_a\phi_t}\Big[\Big(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\Big)+e^{-2\phi_f/\phi_t}\Big(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\Big)\Big]^{1/2}}
```

**Regimes:**

- accumulation, $`\phi_s<0`$: $`|Q|\propto e^{-\phi_s/2\phi_t}`$;
- depletion and weak inversion: $`|Q|\approx\sqrt{2\varepsilon qN_a\phi_s}`$;
- strong inversion, $`\phi_s>2\phi_f`$: $`|Q|\propto e^{\phi_s/2\phi_t}`$.

### (b) Subthreshold current in terms of $`\phi_s`$

**1. Split the charge.** For $`\phi_f<\phi_s<2\phi_f`$, expand the bracket about the depletion term:

```math
Q_{sem}\approx\underbrace{-\sqrt{2\varepsilon_{si}qN_a\phi_s}}_{Q_{dep}}\;\underbrace{-\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\,\phi_te^{(\phi_s-2\phi_f-V)/\phi_t}}_{Q_{sub}} .
```

In a MOSFET, the electron term carries $`-V`$, the channel quasi-Fermi potential.

**2. Integrate.** The current is pure diffusion: $`I_D=-\mu_nWQ_{sub}\,dV/dx`$, integrated from 0 to $`V_{DS}`$:

```math
\boxed{I_D=\mu_n\frac WL\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_s}}\,\phi_t^2e^{(\phi_s-2\phi_f)/\phi_t}\big(1-e^{-V_{DS}/\phi_t}\big)}
```

### (c) In terms of $`V_{ov}`$

**1. Gate voltage.** Expand $`V_{GS}=V_{fb}+\phi_s+\sqrt{2\varepsilon qN_a\phi_s}/C_{ox}`$ about $`2\phi_f`$: $`V_{GS}-V_t=m(\phi_s-2\phi_f)`$.

**2. Prefactor.** $`\sqrt{\varepsilon qN_a/2\phi_s}=C_{dm}=(m-1)C_{ox}`$. Therefore

```math
\boxed{I_D=\mu_nC_{ox}\frac WL(m-1)\phi_t^2\,e^{V_{ov}/m\phi_t}\big(1-e^{-V_{DS}/\phi_t}\big)},\qquad SS=m\phi_t\ln10 .
```

**Computed output.**

```
At phi_s = 2phi_f - 0.1 V: Q_sub/exact = 0.982;   at phi_s = 2phi_f + 2phi_t: 1.038
```

![End- and Mid-Semester 2022: (c) In terms of $`V_{ov}`$.](../../figures/pmmd_2022_exam_derivations_05.png)

## E5. Inversion charge along the channel; full $`I_D`$; $`C_{GS}=\frac23WLC_{ox}`$

### (a) Inversion charge and drain current

**1. Charge balance.** $`Q_{inv}=-C_{ox}V_{ox}-Q_{dep}`$, with $`V_{ox}=V_{GS}-V_{fb}-2\phi_f-V(x)`$ and $`Q_{dep}=-\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V)}`$.

**2. Linearise.** Expand $`\sqrt{2\phi_f+V}\approx\sqrt{2\phi_f}(1+V/4\phi_f)`$:

```math
Q_{inv}=-C_{ox}\Big[V_{GS}-V_t-V\Big(1+\frac{\varepsilon_{si}/W_{dm}}{C_{ox}}\Big)\Big]=\boxed{-C_{ox}[V_{ov}-mV(x)]}
```

**3. Current, all ON regions.** $`I_D\,dx=\mu_nW|Q_{inv}|\,dV`$ gives

```math
I_D=\begin{cases}\mu_nC_{ox}\frac WL\big(V_{ov}V_{DS}-\frac m2V_{DS}^2\big), & V_{DS}<V_{ov}/m\ \text{(linear)}\\[4pt] \mu_nC_{ox}\frac WL\frac{V_{ov}^2}{2m}, & V_{DS}\ge V_{ov}/m\ \text{(saturation)}\end{cases}
```

The student script gives only the first line.

### (b) $`C_{GS}`$ in deep saturation

**1. Channel potential.** Continuity gives $`V_{ov}V-\frac m2V^2=\frac xL(V_{ov}V_{DS}-\frac m2V_{DS}^2)`$.

**2. Charge profile.** At $`V_{DS}=V_{ov}/m`$: $`Q_{inv}(x)=-C_{ox}V_{ov}\sqrt{1-x/L}`$.

**3. Total charge.** With $`u^2=1-x/L`$: $`Q_{inv}=-WC_{ox}V_{ov}\int_0^L\sqrt{1-x/L}\,dx=-\frac23WLC_{ox}V_{ov}`$.

**4. Capacitance.** $`C_{GS}=\partial|Q|/\partial V_{GS}=\frac23WLC_{ox}`$, and $`C_{GD}=0`$ because the drain no longer controls the channel charge.

**Computed output.**

```
E5(b) integral of sqrt(1-x/L) dx / L     =     0.66664          2/3         0.66667   OK
```

![End- and Mid-Semester 2022: (b) $`C_{GS}`$ in deep saturation.](../../figures/pmmd_2022_exam_derivations_06.png)

## M2. Temperature coefficient of intrinsic conductivity (Ge, 300 K)

**1. Model.** $`\sigma_i=qn_i(\mu_n+\mu_p)`$, with $`n_i=aT^{3/2}e^{-E_g/2kT}`$.

**2. Log-derivative.**

```math
\frac{1}{\sigma}\frac{d\sigma}{dT}=\frac{3}{2T}+\frac{E_g}{2kT^2}\ \ (+\ \text{mobility term}) .
```

**3. Numbers.** With $`E_g=0.785`$ eV at 300 K: $`0.0050+0.0506=5.55\,\%/K`$ (official).

**Mobility.** Lattice-limited mobility goes as $`\mu\propto T^{-3/2}`$, which adds $`-3/2T`$ and cancels the $`T^{3/2}`$ prefactor exactly. The result is then $`E_g/2kT^2=5.06\,\%/K`$. Either way, the exponential in $`n_i`$ dominates. This is why intrinsic semiconductors work as thermistors.

**Computed output.**

```
M2 (1/s)ds/dT, mu const                  =       5.559 %/K      official       5.55   OK
   with mu ~ T^-3/2: 5.06 %/K
```

![End- and Mid-Semester 2022: M2. Temperature coefficient of intrinsic conductivity (Ge, 300 K).](../../figures/pmmd_2022_exam_derivations_07.png)

## M3. Electron population at $`E_c+5kT`$ relative to the peak

**1. Distribution.** Non-degenerate electrons have $`n(E)=g(E)f(E)\propto\sqrt{E-E_c}\,e^{-(E-E_c)/kT}`$.

**2. Peak.** Setting $`dn/dE=0`$ gives $`\frac{1}{2(E-E_c)}=\frac1{kT}`$, so the peak is at $`E_c+kT/2`$.

**3. Ratio.**

```math
\frac{n(E_c+5kT)}{n(E_c+\frac{kT}2)}=\sqrt{\frac{5}{1/2}}\,e^{-(5-\frac12)}=\sqrt{10}\,e^{-4.5}=3.51\,\% .
```

The $`\sqrt{E}`$ density of states grows slowly while the Boltzmann factor falls fast. The average kinetic energy is $`\frac32kT`$, and 99 % of the electrons lie within about $`6kT`$ of $`E_c`$.

**Computed output.**

```
M3 ratio                                 =       3.513 %        official       3.51   OK
99 % of electrons lie below E_c + 5.7 kT
```

![End- and Mid-Semester 2022: M3. Electron population at $`E_c+5kT`$ relative to the peak.](../../figures/pmmd_2022_exam_derivations_08.png)

## M7. Steady-state $`n(x)`$ under a constant field

### Official derivation (no recombination)

**1. Steady state.** $`J_n=qn\mu_nF+qD_n\,dn/dx`$ is constant, so $`dJ_n/dx=0`$:

```math
n''=-\frac{F}{\phi_t}n',\qquad D_n/\mu_n=\phi_t .
```

**2. First integration.** $`n'(x)=n'(0)e^{-Fx/\phi_t}`$.

**3. Second integration.** With the far-field value $`n(\infty)`$:

```math
n(x)-n(\infty)=[n(0)-n(\infty)]\,e^{-xF/\phi_t} .
```

The decay length is $`\phi_t/F`$: the distance over which the field drops the potential by $`kT/q`$.

### With recombination (more complete)

**1. Continuity equation.** $`D_nn''+\mu_nFn'-\frac{n-n_\infty}{\tau_n}=0`$.

**2. Decaying root.** Try $`e^{-x/\lambda}`$:

```math
\frac1\lambda=\frac{F}{2\phi_t}+\sqrt{\Big(\frac{F}{2\phi_t}\Big)^2+\frac1{L_n^2}},\qquad L_n=\sqrt{D_n\tau_n} .
```

**Limits.**

- $`\tau_n\to\infty`$: $`\lambda\to\phi_t/F`$, the official result.
- $`F\to0`$: $`\lambda\to L_n`$, pure diffusion.

The official answer requires $`F>0`$ (field pushing electrons back towards $`x=0`$). For $`F<0`$, only the recombination solution stays bounded.

**Computed output.**

```
D_n = 25.9 cm^2/s, L_n = 16.1 um, phi_t/F at F=10 V/cm: 25.9 um
```

![End- and Mid-Semester 2022: With recombination (more complete).](../../figures/pmmd_2022_exam_derivations_09.png)

## Summary

| Part | Result | Script / official | Note |
|---|---|---|---|
| E1 | $`I_D=\frac{\mu C_{ox}\frac WL(V_{ov}-\frac m2V_{DS})V_{DS}}{1+\mu V_{DS}/Lv_{sat}}`$; $`V_{DS}(sat)=\frac{2V_{ov}/m}{1+\sqrt{1+\xi}}`$ | ✓ (15/15) | At 7 nm, $`V_{DS}(sat)\ll V_{ov}/m`$ and $`I\propto V_{ov}`$ |
| E2 | $`\phi=\phi_s-Cy(1-\frac y{t_{si}})G`$; $`F_x=F_s[1+Cy(1-\frac y{t_{si}})]`$; sinh $`\phi_s(x)`$, $`L_n`$ | not attempted | contacts at $`V_{bi}`$; $`F_x`$ peaks at mid-fin |
| E3a | $`P`$: $`1/\kappa^2`$ (CF, both); CV: $`\mu`$m $`\kappa`$, nm 1; PDP $`=CV^2\to\alpha^2/\kappa^3`$ | ✓ | CF/CV ratio $`1/\kappa^2`$ for any transport |
| E3b | $`L'=L-2r_j(\sqrt{1+2W_{dm}/r_j}-1)`$; $`\Delta V_t\propto\sqrt{r_j}`$ | ✓ / partial | low extension doping shrinks $`W_j`$ $`\rightarrow`$ less sharing |
| E4 | $`Q_{sem}(\phi_s)`$; $`I_D(sub)=\mu C_{ox}\frac WL(m-1)\phi_t^2e^{V_{ov}/m\phi_t}(1-e^{-V_{DS}/\phi_t})`$ | ✓ | expansion valid for $`\phi_f<\phi_s\lesssim2\phi_f`$ |
| E5 | $`Q_{inv}=-C_{ox}[V_{ov}-mV]`$; $`I_D`$ triode + saturation; $`C_{GS}=\frac23WLC_{ox}`$ | ✓ / missing saturation branch | |
| M2 | 5.55 %/K | ✓ | 5.06 %/K with $`\mu\propto T^{-3/2}`$ |
| M3 | 3.51 % | ✓ | |
| M7 | $`n-n_\infty\propto e^{-xF/\phi_t}`$ | ✓ | with recombination: $`1/\lambda=\frac{F}{2\phi_t}+\sqrt{(\frac F{2\phi_t})^2+L_n^{-2}}`$ |
