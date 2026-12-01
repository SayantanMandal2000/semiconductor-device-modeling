# PMMD 2020 End-Semester Exam (MEL G631): Derivation Questions

**Scope.** This notebook covers the questions of the 2020 end-semester paper (18 Feb 2021) whose answers need a derivation: **Q1, Q2, Q3, Q4(a,b), Q5(a), Q6, Q7, Q8, Q9(b)**. Pure plug-in parts — 2(c)(i), 4(c), 5(b), 9(a) — appear only where a derivation needs them.

**For each question:**

1. a derivation from first principles (markdown);
2. a **numerical check** against the official detailed solution (17 Feb 2021);
3. a plot that shows the physics behind the number.

**Summary of the check against the official solution**

| Q | Official answer | This notebook | Status |
|---|---|---|---|
| 1(a) | −0.3647 V | **−36.5 mV** | arithmetic slip: the $`r_j/L=0.1`$ factor was dropped |
| 1(b) | 0.787 nm | 0.787 nm | ✓ |
| 2(a) | 3.57 | 3.57 ($`\lambda`$ non-scaling) / 0.71 ($`\lambda`$ $`\propto`$ 1/L) | ✓, depends on an assumption |
| 2(b) | 17.86 | **7** | inconsistent: mixes the intrinsic gain with an $`R_L`$-limited bandwidth |
| 2(c) | 15.82 nm, 5.98 nm, 0.110 | same | ✓ |
| 3(a) | 0.583 | 0.583 (per $`WL_{ch}C_{ox}`$) / 0.778 (per $`WL_gC_{ox}`$) | ✓, normalisation ambiguous |
| 3(b) | 0.4 V | **$`V_{ov}/m`$ = 0.2 V (m = 1)** | the official condition gives negative channel charge |
| 4(a,b) | 3.16$`\times`$10$`^{19}`$ cm$`^{-3}`$, −0.877 mV/K | same | ✓ |
| 4(c) | 0.415 V | 0.415 V (linear) / $`\approx`$0.54 V (exact $`V_t(T)`$) | ✓ as asked; the linear extrapolation underestimates the shift |
| 5(a) | 1.2416 | 1.2416 (linearised) / 1.2353 (exact) | ✓ |
| 6 | 0.122 mA | 0.122 mA | ✓, but high-level injection ($`\Delta`$p $`\approx`$ 0.46 n) |
| 7 | 5.5 eV | 5.47 eV | ✓ |
| 8 | 10$`^{19}`$ cm$`^{-3}`$ | 1.006$`\times`$10$`^{19}`$ cm$`^{-3}`$ | ✓ |
| 9(b) | 1.87 eV | 1.87 eV (1D) / 1.12 eV (3D cube) | ✓ for a 1D well |

## Exam constants

All values are those given in the paper: $`\varepsilon_{si}=11.7\varepsilon_0`$, $`\varepsilon_{SiO_2}=3.9\varepsilon_0`$, $`\varepsilon_{HfO_2}=22\varepsilon_0`$, $`\varepsilon_0=8.85\times10^{-14}`$ F/cm, $`\phi_t=26`$ mV, $`q=1.6\times10^{-19}`$ C, $`n_i=1.4\times10^{10}`$ cm$`^{-3}`$, $`k_B=1.38\times10^{-23}`$ J/K, $`E_g=1.12`$ eV, $`\chi_{si}=4.05`$ eV, $`dE_g/dT=-0.27`$ meV/K, $`h=6.6\times10^{-34}`$ J$`\cdot`$s, $`m_e=9.1\times10^{-31}`$ kg, $`N_A=6.02\times10^{23}`$.

## Q1. $`V_t`$ roll-off in a fully depleted 7 nm MOSFET (Yau charge sharing)

**Question.** 7 nm planar FD MOSFET; S/D extensions 10 % of $`L`$ (so $`r_j=0.7`$ nm); $`N_a=10^{19}`$ cm$`^{-3}`$; $`t_{si}=10`$ nm; HfO$`_{2}`$ thickness 1 nm.

### Derivation

**1. Long-channel threshold.** $`V_t=V_{fb}+2\phi_f+|Q_{dm}|/C_{ox}`$, with $`Q_{dm}=-qN_aW_{dm}`$ per unit area.

**2. Charge sharing.** Near the source and drain, field lines from part of the depletion charge end on the n$`^{+}`$ junctions instead of the gate. The gate controls only a **trapezoid** of top width $`L`$ and bottom width $`L'`$. Its share of the charge is

```math
\frac{Q_{gate}}{Q_{dm}WL}=\frac{L+L'}{2L}.
```

**3. Geometry.** Model each junction as a quarter-cylinder of radius $`r_j`$ centred at the junction corner. Its depletion edge has radius $`r_j+W_{dm}`$, assuming the same depletion width as the body. The point where that edge reaches depth $`W_{dm}`$ lies a lateral distance $`\sqrt{(r_j+W_{dm})^2-W_{dm}^2}`$ from the centre, so

```math
\frac{L-L'}{2}=\sqrt{(r_j+W_{dm})^2-W_{dm}^2}-r_j=r_j\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big).
```

**4. Threshold shift.** Only the gate-controlled share enters $`V_t`$:

```math
\boxed{\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\Big(1-\frac{L+L'}{2L}\Big)=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{L}\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big)},\qquad
\boxed{L'=L-2r_j\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big)}
```

**5. Fully depleted body.** The bulk maximum depletion width is $`W_{dm}=\sqrt{2\varepsilon_{si}(2\phi_f)/qN_a}`$. If it exceeds $`t_{si}`$, the body thickness limits it, so $`W_{dm}=t_{si}`$.

**Computed output.**

```
phi_f = 0.530 V, bulk W_dm = 11.71 nm > t_si = 10 nm  ->  W_dm = 10 nm (fully depleted)
Cox = 1.9470e-05 F/cm^2,  qNaW/Cox = 0.0822 V,  sqrt(1+2W/rj)-1 = 4.4380
Q1(a) Delta Vt                     this notebook =     -0.03647 V        official =    -0.3647   DIFFERS
Q1(b) L'                           this notebook =      0.78685 nm       official =     0.7868   OK

Official line '160/1947 (1 - 3*sqrt(161)/7)' = -0.3647 V omits rj/L = 0.1;  with it: -36.5 mV
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_01.png)

**Result.** $`\Delta V_t=-36.5`$ mV and $`L'=0.787`$ nm. The official −0.3647 V is 10$`\times`$ too large: its fraction $`160/1947=0.0822`$ V is $`qN_aW_{dm}/C_{ox}`$ without the $`r_j/L=0.1`$ factor.

The header of the official solution writes $`N_a=10^{17}`$, but the arithmetic (correctly) uses $`10^{19}`$.

Since $`W_{dm}/r_j\approx14`$, the "trapezoid" is almost a triangle ($`L'\approx0.11L`$). Yau's model is at the limit of its validity here: a real 7 nm planar device would need a 2D solution.

## Q2. Generalised scaling: intrinsic gain, gain-bandwidth, Debye length, power

**Question.** Dimensions scaled with "a factor of 20 %" while the field rises by 40 %. The official solution reads this as $`x'=0.2x`$, so $`\kappa=5`$ and $`\alpha=1.4`$. We also show $`\kappa=1.25`$ (a 20 % reduction).

### Derivation

**Generalised scaling rules:**

- lengths $`L,W,t_{ox},x_j`$ scale as $`1/\kappa`$;
- voltages scale as $`\alpha/\kappa`$;
- doping scales as $`\alpha\kappa`$;
- $`C_{ox}=\varepsilon_{ox}/t_{ox}`$ scales as $`\kappa`$;
- a capacitance $`C=\varepsilon A/t`$ scales as $`(1/\kappa^2)/(1/\kappa)=1/\kappa`$.

**(a) Intrinsic gain $`A_0=g_mr_o`$.**

- $`I_D=\frac{\mu C_{ox}}{2m}\frac WLV_{ov}^2`$ scales as $`\kappa(\alpha/\kappa)^2=\alpha^2/\kappa`$.
- $`g_m=2I_D/V_{ov}`$ scales as $`(\alpha^2/\kappa)/(\alpha/\kappa)=\alpha`$.
- $`r_o=1/(\lambda I_D)`$:
  - if $`\lambda`$ does not scale (official): $`r_o\to(\kappa/\alpha^2)r_o`$, so $`A_0\to(\kappa/\alpha)A_0`$;
  - if $`\lambda\propto1/L`$: $`r_o\to r_o/(\alpha\kappa)`$, so $`A_0\to A_0/\alpha`$.

**(b) Gain-bandwidth with an $`R_L`$-dominated output ($`R_L\ll r_o`$).**

- The voltage gain is $`g_mR_L`$, which scales as $`\alpha`$.
- The bandwidth is $`1/(2\pi R_LC)`$, which scales as $`\kappa`$.
- So $`\boxed{GBW=g_m/(2\pi C)\to\alpha\kappa\,GBW}`$.

The official $`\kappa^2/\alpha`$ multiplies the *intrinsic* gain (valid only when $`r_o`$ dominates the output) by the *$`R_L`$*-limited bandwidth. Those are two incompatible conditions.

**(c)**

- Doping from the Fermi potential: $`N_a=n_ie^{\phi_f/\phi_t}`$.
- Debye length: $`L_D=\sqrt{\varepsilon_{si}\phi_t/(qN_a)}`$. Since $`N_a'=\alpha\kappa N_a`$ and $`\phi_t`$ is fixed by temperature, $`L_D'=L_D/\sqrt{\alpha\kappa}`$.
- Power $`P=IV`$ scales as $`(\alpha^2/\kappa)(\alpha/\kappa)=\alpha^3/\kappa^2`$.

**Computed output.**

```
Q2(a) gain (lambda fixed)          this notebook =       3.5714          official =       3.57   OK
   Q2(a) gain if lambda ~ 1/L : 0.714
Q2(b) GBW (official kappa^2/alpha) this notebook =       17.857          official =      17.86   OK
   Q2(b) GBW with gain = gm*RL (consistent): alpha*kappa = 7.00
Q2(c)i N_a                         this notebook =   6.7233e+16 cm^-3    official =  6.723e+16   OK
Q2(c)i L_D                         this notebook =        15.82 nm       official =      15.82   OK
Q2(c)ii L_D'                       this notebook =       5.9793 nm       official =      5.979   OK
Q2(c)ii P'/P                       this notebook =      0.10976          official =     0.1097   OK

kappa = 1.25 reading: gain 0.893, GBW 1.75, L_D' 11.96 nm, power 1.756
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_02.png)

## Q3. Gate underlap, $`L_g=0.75L_{ch}`$

### (a) Gate capacitance in saturation

**1. Channel potential.** From the gradual-channel approximation with the body-effect (m) model, current continuity gives

```math
V_{ov}V-\frac m2V^2=\frac{x}{L_{ch}}\Big(V_{ov}V_{ds}-\frac m2V_{ds}^2\Big).
```

**2. Charge profile at pinch-off.** At saturation ($`V_{ds}=V_{ov}/m`$), with $`Q_i=-C_{ox}(V_{ov}-mV)`$:

```math
Q_i(x)=-WC_{ox}V_{ov}\sqrt{1-x/L_{ch}}\quad\text{(per unit length).}
```

**3. Charge under the gate.** Only $`0\le x\le L_g`$ lies under the gate. Substitute $`u^2=1-x/L_{ch}`$:

```math
Q_G=-WC_{ox}V_{ov}\int_0^{L_g}\!\sqrt{1-\frac x{L_{ch}}}\,dx=-\frac23WL_{ch}C_{ox}V_{ov}\Big[1-\Big(1-\frac{L_g}{L_{ch}}\Big)^{3/2}\Big].
```

**4. Capacitance.** $`C_{gs}=-\partial Q_G/\partial V_{GS}`$ and $`C_{gd}\approx0`$ in saturation:

```math
\boxed{\frac{C_g}{WL_{ch}C_{ox}}=\frac23\Big[1-\Big(1-\frac{L_g}{L_{ch}}\Big)^{3/2}\Big]=\frac23\cdot\frac78=\frac7{12}}
```

Normalised to the real gate-oxide capacitance $`WL_gC_{ox}`$, the result is $`0.583/0.75=0.778`$.

### (b) Minimum $`V_{ds}`$ for pinch-off

**Channel potential.** Solving step 1 for $`V`$:

```math
V(x)=\frac{V_{ov}}m-\sqrt{\Big(\frac{V_{ov}}m\Big)^2-\frac{2x}{L_{ch}}\frac{V_{ov}}mV_{ds}+\frac x{L_{ch}}V_{ds}^2}.
```

**Official condition.** $`V(L_g)=V_{ds}`$ gives $`V_{ds}=2V_{ov}/m`$, i.e. 0.4 V for $`m=1`$. But then the charge at the gate edge is $`C_{ox}(V_{ov}-mV_{ds})=-C_{ox}V_{ov}<0`$, which is impossible.

**Consistent condition.** Pinch-off means zero inversion charge, $`V=V_{ov}/m`$, at the last controlled point:

- If the channel continues to $`L_{ch}`$ (the assumption of part a), the GCA charge vanishes first at $`x=L_{ch}`$, at $`V_{ds}=V_{ov}/m`$.
- If the underlap is a low-resistance drain extension, the device is a MOSFET of length $`L_g`$, which again pinches off at $`V_{ds}=V_{ov}/m`$.

So $`V_{ds,min}=V_{ov}/m`$: 0.2 V for $`m=1`$, 0.14 V for $`m=1.4`$.

**Computed output.**

```
Q3(a) Cg/(W Lch Cox)               this notebook =      0.58333          official =      0.583   OK
   Q3(a) Cg/(W Lg Cox) = 0.778
Q3(b) official Vds = 2Vov/m = 0.40 V -> charge at gate edge / (Cox Vov) = -1.00  (negative: unphysical)
Q3(b) consistent Vds,min = Vov/m = 0.20 V (m=1), 0.143 V (m=1.4)
```

![End-Semester 2020: (b) Minimum $`V_{ds}`$ for pinch-off.](../../figures/pmmd_2020_endsem_derivations_03.png)

## Q4. Threshold voltage at high temperature (500 $`^\circ`$C), $`m=1.4`$, $`N_a=10^{18}`$ cm$`^{-3}`$

### (a) Effective density of states
From $`n_i=\sqrt{N_cN_v}\,e^{-E_g/2kT}`$:

```math
\sqrt{N_cN_v}=n_ie^{E_g/2\phi_t}.
```

### (b) Derivation of $`dV_t/dT`$

**1. Depletion term.** $`V_t=V_{fb}+2\phi_f+|Q_{dm}|/C_{ox}`$. Because $`d(|Q_{dm}|/C_{ox})/d\psi_s=C_{dm}/C_{ox}=m-1`$, this term contributes $`2(m-1)\,d\phi_f/dT`$.

**2. Flat-band voltage.** $`V_{fb}=\phi_m-\chi-E_g/2q-\phi_f`$, with $`\phi_m`$ and $`\chi`$ independent of $`T`$. So $`dV_{fb}/dT=-\frac1{2q}\frac{dE_g}{dT}-\frac{d\phi_f}{dT}`$. The same holds for an n$`^{+}`$-poly gate.

**3. Fermi potential.** $`\phi_f=\frac{kT}q\ln\frac{N_a}{n_i}=\frac{kT}q\ln\frac{N_a}{\sqrt{N_cN_v}}+\frac{E_g}{2q}`$, with $`\sqrt{N_cN_v}\propto T^{3/2}`$, so

```math
\frac{d\phi_f}{dT}=-\frac kq\Big[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}\Big]+\frac1{2q}\frac{dE_g}{dT}.
```

**4. Combine.** $`dV_t/dT=dV_{fb}/dT+(2m-1)\,d\phi_f/dT`$:

```math
\boxed{\frac{dV_t}{dT}=\frac{m-1}q\frac{dE_g}{dT}-(2m-1)\frac kq\Big[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}\Big]}
```

**Physical meaning.** Higher $`T`$ means more intrinsic carriers, so $`\phi_f`$ falls and $`V_t`$ falls. The band-gap narrowing adds a smaller contribution.

### Exact $`V_t(T)`$
To check the linear extrapolation in (c), we compute $`V_t(T)`$ directly. We use $`E_g(T)=E_g-0.27\,\text{meV/K}\,(T-300)`$, $`\sqrt{N_cN_v}\propto T^{3/2}`$, and $`C_{ox}`$ chosen so that $`m=1.4`$ at 300 K.

**Computed output.**

```
Q4(a) sqrt(NcNv)                   this notebook =   3.1635e+19 cm^-3    official = 3.1635e+19   OK
Q4(b) dVt/dT                       this notebook =     -0.87715 mV/K     official =     -0.877   OK
Q4(c) |dVt| over 473 K             this notebook =      0.41489 V        official =     0.4148   OK
Exact Vt(500 C) - Vt(27 C) = -537 mV  vs linear -415 mV;  n_i(500 C) = 7.95e+16 cm^-3
```

![End-Semester 2020: Exact $`V_t(T)`$.](../../figures/pmmd_2020_endsem_derivations_04.png)

**Result.** The linear rate $`-0.877`$ mV/K and the 0.415 V margin match the official solution. The exact curve bends downward: $`|dV_t/dT|`$ grows with $`T`$, because the $`\ln(\sqrt{N_cN_v}/N_a)`$ term and $`\sqrt{N_cN_v}\propto T^{3/2}`$ both increase. The true shift at 500 $`^\circ`$C is about **0.54 V**, so a design margin of 0.415 V would be too small by about 0.12 V.

$`n_i(500\,°C)\approx8\times10^{16}`$ cm$`^{-3}`$ is still below $`N_a=10^{18}`$ cm$`^{-3}`$, so the device remains extrinsic and keeps working.

## Q5(a). Subthreshold vs saturation transconductance at $`V_{ov}=0.3\phi_t`$

### Derivation

**Subthreshold** ($`V_{ds}\gg\phi_t`$):

```math
I_D=\mu C_{ox}\frac WL(m-1)\phi_t^2e^{V_{ov}/m\phi_t}\ \Rightarrow\ g_{m,sub}=\frac{I_D}{m\phi_t}=\mu C_{ox}\frac WL\frac{m-1}m\phi_te^{V_{ov}/m\phi_t}.
```

**Saturation (square law):**

```math
I_D=\mu C_{ox}\frac WL\frac{V_{ov}^2}{2m}\ \Rightarrow\ g_{m,sat}=\mu C_{ox}\frac WL\frac{V_{ov}}m.
```

**Equate them.** With $`v=V_{ov}/\phi_t`$, the common factors cancel and leave

```math
(m-1)\,e^{v/m}=v .
```

**Official (linearised) route.** With $`e^{v/m}\approx1+v/m`$:

```math
(m-1)(1+v/m)=v\ \Rightarrow\ m-1=v/m\ \Rightarrow\ m^2-m-v=0\ \Rightarrow\ \boxed{m=\tfrac12+\sqrt{\tfrac14+v}}
```

The other root is below 1, which is impossible since $`m>1`$.

The exact transcendental equation is solved numerically below.

**Computed output.**

```
Q5(a) m (linearised)               this notebook =       1.2416          official =     1.2416   OK
   Q5(a) exact root of (m-1)exp(v/m) = v : m = 1.2353  (linearisation error 0.51 %)
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_05.png)

## Q6. Hole current injected into the n-side of a Ge pn junction

### Derivation

**1. Diffusion equation.** In the neutral n-region (no field, low-level injection), the steady-state hole continuity equation is

```math
D_p\frac{d^2\Delta p}{dx^2}-\frac{\Delta p}{\tau_p}=0\ \Rightarrow\ \Delta p(x)=\Delta p(0)e^{-x/L_p},\quad L_p=\sqrt{D_p\tau_p}
```

This assumes a long n-region.

**2. Law of the junction** (quasi-equilibrium across the depletion region):

```math
p_n(0)=p_{n0}e^{V/\phi_t},\qquad p_{n0}=n_i^2/N_d .
```

**3. Current.** The hole current is pure diffusion:

```math
I_p=-qAD_p\frac{d\Delta p}{dx}\Big|_0=\frac{qAD_p}{L_p}\big[p_n(0)-p_{n0}\big]=\frac{qAD_pn_i^2}{L_pN_d}\big(e^{V/\phi_t}-1\big).
```

**Validity check.** Low-level injection requires $`\Delta p(0)\ll n_{n0}`$. We test it below.

**Computed output.**

```
Q6 L_p                             this notebook =     0.066332 cm       official =     0.0663   OK
Q6 p_n(0)                          this notebook =   1.1703e+14 cm^-3    official =   1.17e+14   OK
Q6 I_p                             this notebook =      0.12155 mA       official =      0.122   OK
Injection level Delta p(0)/n_n0 = 0.46  -> NOT low-level injection (needs << 1)
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_06.png)

## Q7. Fermi energy of silver at 0 K (free-electron gas)

### Derivation

**1. Allowed states.** Periodic boundary conditions in a cube of volume $`V`$ give one $`k`$-state per $`(2\pi)^3/V`$ of $`k`$-space.

**2. Filling at 0 K.** All states with $`|k|\le k_F`$ are filled. Counting two spins:

```math
N=2\cdot\frac{\tfrac43\pi k_F^3}{(2\pi)^3/V}\ \Rightarrow\ n=\frac{k_F^3}{3\pi^2}.
```

**3. Fermi energy.** With $`E_F=\hbar^2k_F^2/2m`$:

```math
\boxed{E_F=\frac{\hbar^2}{2m}(3\pi^2n)^{2/3}=\frac{h^2}{8m}\Big(\frac{3n}{\pi}\Big)^{2/3}}
```

**4. Electron density.** One electron per atom gives $`n=\rho N_A/M`$.

**Computed output.**

```
Q7 n (Ag)                          this notebook =   5.8528e+28 m^-3     official =    5.9e+28   OK
Q7 E_F (Ag)                        this notebook =       5.4667 eV       official =        5.5   OK
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_07.png)

## Q8. Substrate doping from the $`1/C^2`$–$`V`$ plot

### Derivation

**1. Series capacitances.** In depletion, the MOS capacitance is $`C_{ox}`$ in series with the depletion capacitance:

```math
\frac1C=\frac1{C_{ox}}+\frac{W_d}{\varepsilon_{si}},\qquad W_d=\sqrt{2\varepsilon_{si}\psi_s/qN_a}.
```

**2. Gate voltage.** $`V_G-V_{fb}=\psi_s+\sqrt{2q\varepsilon_{si}N_a\psi_s}/C_{ox}`$.

**3. Eliminate $`\psi_s`$.** Square $`1/C`$ and substitute $`\psi_s`$ from step 2:

```math
\frac1{C^2}=\frac1{C_{ox}^2}+\frac{2(V_G-V_{fb})}{q\varepsilon_{si}N_a}\ \Rightarrow\ \boxed{N_a=\frac{2}{q\varepsilon_{si}\,|d(1/C^2)/dV|}}
```

The plot is a straight line whose slope gives the doping directly. It is independent of $`C_{ox}`$ and $`V_{fb}`$.

For the substrate-referenced $`V_{app}`$ in the figure the slope is negative, so we use its magnitude.

**Computed output.**

```
Q8 N_a                             this notebook =    1.006e+19 cm^-3    official =      1e+19   OK
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_08.png)

## Q9(b). Electron in a 1 nm Si quantum dot (infinite square well)

### Derivation

**1. Schrödinger equation.** $`-\frac{\hbar^2}{2m}\psi''=E\psi`$ inside the well, with $`\psi(0)=\psi(L)=0`$.

**2. Solutions.** $`\psi_n=\sqrt{2/L}\,\sin(n\pi x/L)`$, so $`k_n=n\pi/L`$ and

```math
\boxed{E_n=\frac{\hbar^2\pi^2n^2}{2mL^2}=\frac{n^2h^2}{8mL^2}}
```

**3. Lowest two excited states.** These are $`n=2`$ and $`n=3`$, so $`\Delta E=E_3-E_2=5E_1`$.

Energies in a conduction-band dot are measured from $`E_c`$. The official remark "$`E_2>E_g`$" is not needed.

**Variants.**

- 3D cubic dot: $`E=\frac{h^2}{8mL^2}(n_x^2+n_y^2+n_z^2)`$. The first two excited levels are (2,1,1) and (2,2,1), so $`\Delta E=3E_1`$.
- Si effective mass ($`m^*\approx0.26m_0`$ conductivity mass) instead of $`m_0`$ would raise all levels by about 4$`\times`$.

**Q9(a), for completeness.** $`\langle E\rangle=0.64E_1+0.36E_2=(0.64+0.36\cdot4)E_1=2.08E_1`$.

**Computed output.**

```
Q9(b) E1                           this notebook =      0.37397 eV       official =      0.374   OK
Q9(b) E3 - E2 (1D)                 this notebook =       1.8698 eV       official =       1.87   OK
   3D cube: (2,2,1)-(2,1,1) = 3 E1 = 1.12 eV;   with m* = 0.26 m0, 1D: 7.19 eV
   Q9(a) <E>/E1 = 2.08
```

![End-Semester 2020: Derivation.](../../figures/pmmd_2020_endsem_derivations_09.png)

## Summary

| Q | Key formula | Result |
|---|---|---|
| 1 | $`\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{L}\big(\sqrt{1+2W_{dm}/r_j}-1\big)`$ | **−36.5 mV** (official −0.365 V is a $`\times`$10 slip); $`L'=0.787`$ nm |
| 2 | $`g_m\to\alpha`$, $`r_o\to\kappa/\alpha^2`$, $`C\to1/\kappa`$, $`N\to\alpha\kappa`$ | $`A_0`$: 3.57; GBW: **7** (official 17.86 inconsistent); $`L_D`$: 15.82 $`\rightarrow`$ 5.98 nm; $`P`$: 0.110 |
| 3 | $`C_g=\frac23WL_{ch}C_{ox}[1-(1-L_g/L_{ch})^{3/2}]`$ | 7/12 = 0.583; $`V_{ds,min}=V_{ov}/m`$ (official 2$`V_{ov}/m`$ gives negative charge) |
| 4 | $`\frac{dV_t}{dT}=\frac{m-1}{q}\frac{dE_g}{dT}-(2m-1)\frac kq[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}]`$ | 3.16$`\times`$10$`^{19}`$ cm$`^{-3}`$; −0.877 mV/K; 0.415 V (linear) — exact $`V_t(T)`$ gives $`\approx`$0.54 V, so the linear answer underestimates the margin |
| 5(a) | $`(m-1)e^{v/m}=v`$ | 1.2416 (linearised), 1.2353 (exact) |
| 6 | $`I_p=\frac{qAD_pn_i^2}{L_pN_d}(e^{V/\phi_t}-1)`$ | 0.122 mA (injection level 0.46: approximate) |
| 7 | $`E_F=\frac{h^2}{8m}(3n/\pi)^{2/3}`$ | 5.47 eV |
| 8 | $`N_a=2/(q\varepsilon_{si}\lvert d(1/C^2)/dV\rvert)`$ | 1.0$`\times`$10$`^{19}`$ cm$`^{-3}`$ |
| 9(b) | $`E_n=n^2h^2/8mL^2`$ | $`E_3-E_2`$ = 1.87 eV (1D); 1.12 eV (3D cube) |
