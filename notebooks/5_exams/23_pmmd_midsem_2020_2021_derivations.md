# PMMD Mid-Semester Exams 2020 (8 Jan 2021) and 2021 (23 Oct 2021): Derivations, Checks and Plots

**Source.** A merged PDF of question papers and official detailed solutions. The 2020 end-sem paper in the same file is covered in Chapter 24 (End-Semester 2020).

**For each question:**

1. a derivation from first principles;
2. its physical meaning;
3. a numerical check against the official solution;
4. a plot.

**Corrections to the official solutions**

| Exam | Q | Official | Correct | Cause |
|---|---|---|---|---|
| 2020 mid | 1(a) | $`t_{soi}\le30.1`$ $`\mu`$m | **301 nm** | $`3.01\times10^{-5}`$ cm read as $`\mu`$m |
| 2020 mid | 2(a) | $`W_{dep,max}=8.875`$ $`\mu`$m | **88.75 nm** | same unit slip |
| 2020 mid | 2(b,c) | $`N_a=4.6\times10^{17}`$ from $`\phi_f`$ | — | inconsistent with $`C_{min}`$: that doping gives $`W_{dm}=50`$ nm, $`C_{min}=0.16`$ $`\mu`$F/cm$`^{2}`$ |
| 2020 mid | 7(b) | $`C`$ drops 20 % | 20 % (p-i-n model) / 50 % (lower doping) | model not stated in the question |
| 2021 mid | 9(b) | $`\lambda`$ = 110 nm | **11 nm** | $`E_1`$ written $`1.79\times10^{-18}`$ J instead of $`10^{-17}`$ J |

Everything else checks.

## Part A: 2020 Mid-Semester

## A1. FDSOI thickness window (7 nm node, 1.5 nm HfO$`_{2}`$, $`N_a=10^{16}`$ cm$`^{-3}`$)

**(a) Maximum thickness.** Full depletion requires the film to be no thicker than the maximum depletion width:

```math
t_{soi}\le W_{dm}=\sqrt{\frac{2\varepsilon_{si}(2\phi_f)}{qN_a}},\qquad\phi_f=\phi_t\ln\frac{N_a}{n_i}.
```

If the film is thicker, a neutral region remains under the channel and the device becomes partially depleted (floating body).

**(b) Minimum thickness for $`\le`$ 1 % body error.** The body couples through $`C_{dep}=\varepsilon_{si}/t_{soi}`$:

```math
\frac{\partial V_t}{\partial V_{sb}}=\frac{C_{dep}}{C_{ox}}=\frac{\varepsilon_{si}}{t_{soi}}\frac{t_{HfO_2}}{\varepsilon_{HfO_2}}\le0.01\ \Rightarrow\ t_{soi}\ge\frac{\varepsilon_{si}}{\varepsilon_{HfO_2}}\frac{t_{HfO_2}}{0.01}.
```

**Caveat.** This treats the body contact as touching the bottom of the film. With a buried oxide (BOX) in series, the real coupling is much weaker.

**Computed output.**

```
A1 phi_f                                   =     0.35045 V         official       0.35   OK
A1(a) t_soi,max (nm)                       =       301.2 nm        official (30.1 um)      30100   DIFFERS
   -> correct: 301 nm = 0.301 um (official 30.1 um is a cm->um slip)
A1(b) t_soi,min                            =      79.773 nm        official      79.77   OK
```

![Mid-Semester 2020 and 2021: A1. FDSOI thickness window (7 nm node, 1.5 nm HfO$`_{2}`$, $`N_a=10^{16}`$ cm$`^{-3}`$).](../../figures/pmmd_midsem_2020_2021_derivations_01.png)

## A2. Reading the MOS capacitor C–V curve ($`C_{max}=0.7`$, $`C_{min}=0.1`$ $`\mu`$F/cm$`^{2}`$)

**Two limits of the curve.**

- **Accumulation:** $`C=C_{ox}=C_{max}`$.
- **Strong inversion** (high frequency): the oxide is in series with the widest depletion layer:

```math
\frac{1}{C_{min}}=\frac{1}{C_{ox}}+\frac{W_{dm}}{\varepsilon_{si}}\ \Rightarrow\ W_{dm}=\varepsilon_{si}\Big(\frac1{C_{min}}-\frac1{C_{max}}\Big).
```

**(b) Debye length.** The shortest distance over which the semiconductor screens a potential change is the Debye length. With $`N_a=n_ie^{\phi_f/\phi_t}`$:

```math
L_D=\sqrt{\frac{\varepsilon_{si}\phi_t}{qN_a}} .
```

**(c) Flat-band capacitance.** Assume $`V_{fb}=0`$, so the $`y`$-intercept is the flat-band point. The semiconductor capacitance there is $`\varepsilon_{si}/L_D`$:

```math
C_{fb}=\Big(\frac1{C_{ox}}+\frac{L_D}{\varepsilon_{si}}\Big)^{-1}.
```

**Plot.** A high-frequency C–V curve from the exact charge expression. Inversion electrons are excluded from the small-signal capacitance; they cannot follow the high-frequency signal.

**Computed output.**

```
A2(a) W_dep,max (nm)                       =      88.753 nm        official (8.875 um)       8875   DIFFERS
   -> correct: 88.75 nm (official 8.875 um is a unit slip)
A2(b) N_a                                  =  4.6001e+17 cm^-3     official    4.6e+17   OK
A2(b) L_Debye                              =       6.048 nm        official          6   OK
A2(c) C_fb                                 =     0.49685 uF/cm2    official      0.498   OK
Consistency: N_a from phi_f gives W_dm = 50.3 nm and C_min = 0.159 uF/cm2 (given 0.1)
```

![Mid-Semester 2020 and 2021: A2. Reading the MOS capacitor C–V curve ($`C_{max}=0.7`$, $`C_{min}=0.1`$ $`\mu`$F/cm$`^{2}`$).](../../figures/pmmd_midsem_2020_2021_derivations_02.png)

## A3. (a) $`dQ_{inv}/dV_{gb}=\dfrac{C_{ox}C_{inv}}{C_{ox}+C_{inv}+C_{dep}}`$; (b) Al-gate pMOS

**(a) Derivation.**

**1. Series and parallel capacitors.** The gate sees the oxide in series with $`C_{inv}\parallel C_{dep}`$:

```math
C_{gb}=\Big|\frac{dQ_{si}}{dV_{gb}}\Big|=\frac{C_{ox}(C_{inv}+C_{dep})}{C_{ox}+C_{inv}+C_{dep}} .
```

**2. Split the silicon charge.** $`Q_{si}=Q_{inv}+Q_{dep}`$, and both depend on $`\phi_s`$:

```math
\frac{dQ_{dep}}{dV_{gb}}=C_{dep}\frac{d\phi_s}{dV_{gb}},\qquad \frac{d\phi_s}{dV_{gb}}=\frac1{C_{inv}}\frac{dQ_{inv}}{dV_{gb}} .
```

**3. Combine.**

```math
C_{gb}=\Big|\frac{dQ_{inv}}{dV_{gb}}\Big|\frac{C_{inv}+C_{dep}}{C_{inv}}\ \Rightarrow\ \Big|\frac{dQ_{inv}}{dV_{gb}}\Big|=\frac{C_{ox}C_{inv}}{C_{ox}+C_{inv}+C_{dep}} .
```

**Limits.**

- Strong inversion ($`C_{inv}\gg C_{ox}`$): the result tends to $`C_{ox}`$, the familiar $`Q_{inv}=-C_{ox}(V_{gs}-V_t)`$.
- Weak inversion: it tends to $`C_{inv}/m`$, so the charge grows exponentially.

We verify the formula against a brute-force derivative of the exact charge.

**(b) Al-gate pMOS on n-Si** ($`N_d=5\times10^{17}`$ cm$`^{-3}`$, 10 nm SiO$`_{2}`$).

- $`W_{dep,max}=\sqrt{2\varepsilon_{si}2\phi_f/qN_d}`$.
- $`V_{fb}=\Phi_{Al}-(\chi+E_g/2q-\phi_f)`$.
- $`V_t=V_{fb}-2\phi_f-|Q_{dep}|/C_{ox}`$.

**Computed output.**

```
A3(a): max relative difference brute-force vs formula = 5.5e-06
A3(b) W_dep,max                            =      48.384 nm        official      48.27   OK
A3(b) V_fb                                 =   -0.057832 V         official      -0.06   OK
A3(b) V_t                                  =     -2.0836 V         official     -2.078   OK
```

![Mid-Semester 2020 and 2021: A3. (a) $`dQ_{inv}/dV_{gb}=\dfrac{C_{ox}C_{inv}}{C_{ox}+C_{inv}+C_{dep}}`$; (b) Al-gate pMOS.](../../figures/pmmd_midsem_2020_2021_derivations_03.png)

## A4. Average kinetic energy of conduction-band electrons

**General form.** Weight the kinetic energy by the electron distribution $`g(E)f(E)`$, with $`g\propto\sqrt{E-E_c}`$:

```math
\langle KE\rangle=\frac{\int_{E_c}^{\infty}(E-E_c)^{3/2}f(E)\,dE}{\int_{E_c}^{\infty}(E-E_c)^{1/2}f(E)\,dE} .
```

**(a) Non-degenerate** ($`f\approx e^{-(E-E_F)/kT}`$). Substitute $`u=(E-E_c)/kT`$; the factor $`e^{E_F/kT}`$ cancels:

```math
\langle KE\rangle=kT\frac{\Gamma(5/2)}{\Gamma(3/2)}=\frac32kT .
```

This is equipartition, $`\frac12kT`$ per degree of freedom, and is independent of doping.

**(b) Degenerate near 0 K** ($`f`$ is a step at $`E_F`$):

```math
\langle KE\rangle=\frac{\frac25(E_F-E_c)^{5/2}}{\frac23(E_F-E_c)^{3/2}}=\frac35(E_F-E_c) .
```

Pauli exclusion fills states up to $`E_F`$; temperature plays no role.

**Crossover.** With the full Fermi–Dirac $`f`$, $`\langle KE\rangle=kT\,F_{3/2}(\eta)/F_{1/2}(\eta)\cdot\frac{\Gamma(5/2)}{\Gamma(3/2)}`$, where $`\eta=(E_F-E_c)/kT`$. This interpolates smoothly between the two limits.

**Computed output.**

```
A4(a) Gamma(5/2)/Gamma(3/2)                =         1.5 kT        official        1.5   OK
<KE>/kT at eta=-5: 1.502;  at eta=40: 24.07 vs 0.6*40 = 24
```

![Mid-Semester 2020 and 2021: A4. Average kinetic energy of conduction-band electrons.](../../figures/pmmd_midsem_2020_2021_derivations_04.png)

## A5. Surface potential vs gate bias; link to body sensitivity

**(a) Depletion and weak inversion.**

**1. Potential balance.** Gate voltage = flat-band + surface potential + oxide drop (depletion charge over $`C_{ox}`$):

```math
V_{gb}-V_{fb}=\phi_s+\gamma\sqrt{\phi_s},\qquad \gamma=\frac{\sqrt{2\varepsilon_{si}qN_a}}{C_{ox}} .
```

**2. Solve.** It is a quadratic in $`\sqrt{\phi_s}`$; keep the positive root:

```math
\phi_s=V_{gb}-V_{fb}+\frac{\gamma^2}{2}-\gamma\sqrt{V_{gb}-V_{fb}+\frac{\gamma^2}4} .
```

**(b) Rate of change.** Differentiate the balance:

```math
\frac{\partial V_{gb}}{\partial\phi_s}=1+\frac{\gamma}{2\sqrt{\phi_s}}=1+\frac{C_{dep}}{C_{ox}}=m .
```

Since $`\partial V_t/\partial V_{sb}=m-1`$:

```math
\frac{\partial\phi_s}{\partial V_{gb}}=\frac{1}{1+\partial V_t/\partial V_{sb}}=\frac1m .
```

**Physical meaning.** The same capacitive divider sets both quantities: a strong body coupling means weak gate control, and $`SS=m\cdot60`$ mV/dec. Beyond $`2\phi_f`$, inversion charge screens the gate and $`\phi_s`$ saturates. The exact curve shows this, while the depletion formula keeps rising.

**Computed output.**

```
A5(a) phi_s closed form at Vgb-Vfb=1 V     =     0.76879 V         exact       0.77169   OK
```

![Mid-Semester 2020 and 2021: A5. Surface potential vs gate bias; link to body sensitivity.](../../figures/pmmd_midsem_2020_2021_derivations_05.png)

## A6. Linearly graded junction ($`N_d-N_a=ax`$)

**1. Charge density.** $`\rho=qax`$ for $`|x|<W_d/2`$.

**2. Field.** Integrate Gauss's law from $`-W_d/2`$, where $`F=0`$:

```math
F(x)=\frac{qa}{2\varepsilon_s}\Big(x^2-\frac{W_d^2}4\Big),\qquad F_{max}=-\frac{qaW_d^2}{8\varepsilon_s} .
```

**3. Potential.** Integrate the field across the depletion region:

```math
\phi_{bi}=\frac{qaW_d^3}{12\varepsilon_s}\ \Rightarrow\ W_d=\Big(\frac{12\varepsilon_s(\phi_{bi}+V_R)}{qa}\Big)^{1/3} .
```

**Signatures of a graded junction.**

- The field is parabolic (triangular for an abrupt junction).
- $`W\propto V^{1/3}`$, so $`C\propto V^{-1/3}`$, and $`1/C^3`$ is linear in $`V`$.

**Built-in potential.** The doping at the depletion edges is $`aW_d/2`$, so $`\phi_{bi}=2\phi_t\ln\frac{aW_d}{2n_i}`$. This couples to $`W_d`$ and is solved by iteration below.

**Computed output.**

```
A6 self-consistent: phi_bi = 0.817 V, W_d = 185.1 nm after 5 iterations;  F_max = 66.2 kV/cm
A6 phi(W/2) = qaW^3/(12 eps)               =     0.81662 V         formula     0.81662   OK
```

![Mid-Semester 2020 and 2021: A6. Linearly graded junction ($`N_d-N_a=ax`$).](../../figures/pmmd_midsem_2020_2021_derivations_06.png)

![Mid-Semester 2020 and 2021: A6. Linearly graded junction ($`N_d-N_a=ax`$).](../../figures/pmmd_midsem_2020_2021_derivations_07.png)

## A7. (a) $`dn_i/dT`$; (b) halving the peak junction field

**(a) Derivation.** With $`n_i=AT^{3/2}e^{-E_g/2kT}`$, take the log and differentiate:

```math
\frac{dn_i}{dT}=\frac{n_i}{2T}\Big(3+\frac{E_g}{kT}\Big) .
```

At 300 K, $`E_g/kT\approx43`$, so $`n_i`$ rises by about 7.7 %/K. The exponential dominates.

**(b) Halving $`F_{max}`$ at fixed bias.** The official solution uses a **p-i-n** model: insert an intrinsic layer of thickness $`d`$.

- Voltage balance: $`V=F_m(d+w/2)`$ with $`F_m=qNw/\varepsilon`$, compared with $`V=qNW_0^2/2\varepsilon`$.
- With $`u=d/W_0`$:

```math
\frac{F_m}{F_{m0}}=\sqrt{1+u^2}-u,\qquad \frac{C}{C_0}=\frac1{\sqrt{1+u^2}} .
```

- Setting $`F_m/F_{m0}=\frac12`$ gives $`u=\frac34`$ and $`C/C_0=0.8`$.

**Alternative.** Lowering the doping of a one-sided abrupt junction instead: $`F_m\propto\sqrt N`$ needs $`N/4`$, so $`W\to2W`$ and $`C/C_0=0.5`$.

**Computed output.**

```
A7(a): max relative error formula vs numeric = 8.9e-04;  (1/ni)dni/dT at 300 K = 7.58 %/K
A7(b) u = d/W0                             =        0.75           official       0.75   OK
A7(b) C/C0 (p-i-n)                         =         0.8           official        0.8   OK
```

![Mid-Semester 2020 and 2021: A7. (a) $`dn_i/dT`$; (b) halving the peak junction field.](../../figures/pmmd_midsem_2020_2021_derivations_08.png)

## Part B: 2021 Mid-Semester

## B1. Fermi–Dirac symmetry

```math
f(E_F+\Delta)+f(E_F-\Delta)=\frac{1}{1+e^{\Delta/kT}}+\frac{e^{\Delta/kT}}{1+e^{\Delta/kT}}=1
```

This holds at any temperature. The occupation probability $`\Delta`$ above $`E_F`$ equals the vacancy probability $`\Delta`$ below it, which is the basis of the electron–hole symmetry about $`E_F`$.

## B2. (a) Zero-current gradient; (b) EOT with HfO$`_{2}`$

**(a)** With $`J=qn\mu F+qD\,dn/dx=0`$ and $`D/\mu=\phi_t`$:

```math
\frac{dn}{dx}=-\frac{nF}{\phi_t} .
```

This is the Boltzmann equilibrium $`n\propto e^{\phi/\phi_t}`$ in differential form.

**(b)** Equal capacitance, $`\varepsilon_{SiO_2}/t_{SiO_2}=\varepsilon_{HfO_2}/t_{HfO_2}`$:

```math
t_{HfO_2}=\frac{22}{3.9}\times6.2\ \text{Å}=3.5\text{ nm} .
```

The electrical thickness is the same, but the film is 5.6$`\times`$ thicker physically, so direct tunnelling falls exponentially.

## B3–B6. Repeats of 2020

- B3 average KE: see A4.
- B4 graded junction: see A6.
- B5 $`dn_i/dT`$: see A7(a).
- B6 Fermi energy of Ag: 5.5 eV (see the 2020 end-sem notebook).

**Computed output.**

```
B1: f(Ef+D) + f(Ef-D) = 1 verified at 10, 300, 1000 K
B2(a) dn/dx                                =  3.8462e+11 cm^-4     official   3.85e+11   OK
B2(b) t_HfO2                               =      34.974 A         official      34.97   OK
```

![Mid-Semester 2020 and 2021: B3–B6. Repeats of 2020.](../../figures/pmmd_midsem_2020_2021_derivations_09.png)

## B7. Fifth energy level from the average energy

In an infinite well, $`E_n=n^2E_1`$, so $`\langle E\rangle=0.64E_1+0.36(4E_1)=2.08E_1=2`$ eV. Hence $`E_1=0.962`$ eV and $`E_5=25E_1=24.0`$ eV.

## B8. Why a 10 g ping-pong ball in a 10 cm box looks classical

**Levels.**

```math
E_n=n^2\frac{h^2}{8mL^2}=n^2\times3.4\times10^{-45}\ \text{eV},\qquad \Delta E_n=(2n+1)\times3.4\times10^{-45}\ \text{eV} .
```

**Stronger argument.** Even a ball moving at only 1 cm/s has $`n=\sqrt{E/E_1}\approx3\times10^{28}`$. The relative spacing is $`\Delta E/E\approx2/n\sim10^{-28}`$, a perfect continuum. This is the correspondence principle.

## B9. Electron in a 1 Å cubic quantum dot

**Levels.** $`E=\frac{h^2}{8mL^2}(n_x^2+n_y^2+n_z^2)`$.

**(a)** Ground state (1,1,1): $`E=3h^2/8mL^2=1.795\times10^{-17}`$ J $`=112`$ eV.

**(b)** First excited state (2,1,1) has a sum of 6, so $`\Delta E=E_1=112`$ eV and

```math
\lambda=\frac{hc}{\Delta E}=11\text{ nm}\quad\text{(extreme UV).}
```

The official 110 nm carries a $`10^{-18}`$ J typo.

A 1 Å box is sub-atomic, so this is an exercise only.

**Computed output.**

```
B7 E5                                      =      24.038 eV        official         24   OK
B8 E1 (ping-pong)                          =  3.4031e-45 eV        official    3.4e-45   OK
   ball at 1 cm/s: n = 3.03e+28, dE/E = 6.6e-29
B9(a) E111                                 =      112.19 eV        official     112.19   OK
B9(b) lambda                               =       11.03 nm        official        110   DIFFERS
   -> correct lambda = 11.0 nm (official uses E = 1.79e-18 J)
```

![Mid-Semester 2020 and 2021: B9. Electron in a 1 Å cubic quantum dot.](../../figures/pmmd_midsem_2020_2021_derivations_10.png)

## B10. MOSFET charges at inversion ($`N_a=10^{16}`$ cm$`^{-3}`$)

**(a) Surface potential.** $`\phi_s=2\phi_f=0.70`$ V.

**(b) Depletion charge.** $`Q_{dep}=-\sqrt{2\varepsilon_{si}qN_a(2\phi_f)}=-48`$ nC/cm$`^{2}`$.

**(c) Inversion charge.** At threshold the surface electron density is about $`N_a`$. With an inversion layer $`0.1L_D`$ thick:

```math
Q_{inv}\approx-qN_a(0.1L_D)=-0.64\text{ nC/cm}^2 .
```

That is about 1 % of $`Q_{dep}`$.

**Check.** The exact charge expression (2022 end-sem E4) gives the inversion charge as $`|Q_{sem}|-|Q_{sem}|_{n=0}`$ at $`\phi_s=2\phi_f`$, which we compare below. Beyond threshold, $`Q_{inv}`$ rises at rate $`C_{ox}`$ per volt (A3) while $`Q_{dep}`$ stays fixed.

**Computed output.**

```
B10(a) phi_s = 2 phi_f                     =     0.69909 V         official        0.7   OK
B10(b) |Q_dep|                             =      48.129 nC/cm2    official         48   OK
B10(c) |Q_inv| (0.1 L_D model)             =     0.65631 nC/cm2    official       0.64   OK
Exact |Q_inv| at phi_s = 2 phi_f: 0.90 nC/cm2 (0.1 L_D model: 0.66)
```

![Mid-Semester 2020 and 2021: B10. MOSFET charges at inversion ($`N_a=10^{16}`$ cm$`^{-3}`$).](../../figures/pmmd_midsem_2020_2021_derivations_11.png)

## Summary

| Q | Key result | Status |
|---|---|---|
| A1 | $`80\ \text{nm}\le t_{soi}\le301`$ nm | (a) unit slip in official (30.1 $`\mu`$m) |
| A2 | $`W_{dm}=88.75`$ nm, $`L_D=6`$ nm, $`C_{fb}=0.50`$ $`\mu`$F/cm$`^{2}`$ | (a) unit slip; data internally inconsistent |
| A3 | $`dQ_{inv}/dV_{gb}=C_{ox}C_{inv}/(C_{ox}+C_{inv}+C_{dep})`$; pMOS $`V_t=-2.08`$ V | ✓ (verified numerically) |
| A4 | $`\frac32kT`$; $`\frac35(E_F-E_c)`$ | ✓ (Fermi–Dirac crossover plotted) |
| A5 | $`\phi_s(V_{gb})`$ closed form; $`\partial\phi_s/\partial V_{gb}=1/m`$ | ✓ (valid up to $`\approx2\phi_f`$) |
| A6 | $`F_{max}=-qaW^2/8\varepsilon`$, $`W=(12\varepsilon\phi_{bi}/qa)^{1/3}`$ | ✓ ($`\phi_{bi}`$ self-consistent) |
| A7 | $`dn_i/dT=\frac{n_i}{2T}(3+E_g/kT)`$; $`C/C_0=0.8`$ (p-i-n) or 0.5 (doping) | model-dependent |
| B1–B2 | $`f`$ symmetry; $`3.85\times10^{11}`$ cm$`^{-4}`$; 3.5 nm HfO$`_{2}`$ | ✓ |
| B7–B8 | $`E_5=24`$ eV; ping-pong $`n\sim10^{28}`$ | ✓ |
| B9 | 112 eV; **$`\lambda`$ = 11 nm** | official 110 nm is a typo carry-over |
| B10 | 0.70 V, −48 nC/cm$`^{2}`$, −0.64 nC/cm$`^{2}`$ | ✓ |
