# PMMD 2021 End-Semester Exam (MEL G631, 24 Dec 2021): Derivations, Checks and Plots

**Scope.** All six questions in this paper are derivations. For each one, this notebook gives:

1. a derivation from first principles;
2. a numerical check of the official detailed solution (23 Dec 2021);
3. a plot of the physics.

**Summary of the check against the official solution**

| Q | Official | This notebook | Status |
|---|---|---|---|
| 1(a,b) | $`V_{dsat}`$, $`I_{dsat}`$ closed forms | same; also verified with a numerical channel solver | ✓ |
| 1(c) | $`Q_{inv}`$ expression | same; numerical integral agrees to machine precision | ✓ |
| 2(a) | parabolic $`\phi(x,y)`$ | same | ✓ ($`a_{n\ge3}=0`$ is an assumption, not a deduction) |
| 2(b) | sinh solution, $`\phi_s(0)=0`$, $`\phi_s(L)=V_{DS}`$ | needs $`V_{bi}`$ at the contacts | correction |
| 2(c) | $`Q_s=-C_{ox}(1-2y/t_{si})[\dots]`$ | **$`Q_s=-2C_{ox}(V_{GS}-V_{fb}-\phi_s)`$** | correction: the official form is $`\varepsilon_{si}F_y(y)`$, not a charge |
| 3(a,b) | Yau formula; 75 % | same | ✓ |
| 4(a) | $`\partial V_t/\partial T`$ formula | same | ✓ |
| 4(b) | 0.2 V | 0.22 V (linear) / 0.16 V (same model, exact) | rounding; linear extrapolation is crude at 10 K |
| 5(a,b) | $`\frac23WLC_{ox}`$; $`Q_{inv}=-C_{ox}(V_{gs}-V_t-mV)`$ | same | ✓ |
| 5(c) | $`W'_{dm}`$ formula | algebra ✓, but **no physical solution** under its own assumptions | flagged |
| 6(a,b) | $`\gamma`$, $`m-1`$, subthreshold $`I_d`$ | same | ✓ |
| 6(c) | SS −30.3 %, body sensitivity −90.2 % | **−32.6 %, −96.2 %** | correction: the BOX was treated as silicon; $`t_{ox}=2`$ nm assumed (not given) |

## Q1. Velocity saturation (electrons treated like holes, $`n=1`$)

### (a) Pinch-off (saturation) voltage

**1. Velocity–field law.** $`v=\dfrac{\mu F}{1+F/F_c}`$, with $`v_{sat}=\mu F_c`$ and $`F=dV/dx`$.

**2. Current.** With $`|Q_i|=C_{ox}(V_{ov}-mV)`$:

```math
I_d=W|Q_i|v\ \Rightarrow\ I_d\Big(1+\frac{\mu}{v_{sat}}\frac{dV}{dx}\Big)=\mu WC_{ox}(V_{ov}-mV)\frac{dV}{dx}.\quad(1)
```

**3. Integrate.** By continuity $`I_d`$ is the same everywhere, so integrate $`x:0\to L`$ and $`V:0\to V_{ds}`$:

```math
I_d=\frac{\mu C_{ox}(W/L)(V_{ov}-\frac m2V_{ds})V_{ds}}{1+\mu V_{ds}/(Lv_{sat})}.
```

**4. Saturation condition.** $`\partial I_d/\partial V_{ds}=0`$, with $`a=\mu/(Lv_{sat})`$, gives $`\frac{am}{2}V^2+mV-V_{ov}=0`$:

```math
V_{dsat}=\frac{2V_{ov}/m}{1+\sqrt{1+\xi}},\qquad \xi=\frac{\mu}{Lv_{sat}}\frac{2V_{ov}}m .
```

### (b) Saturation current
From the quadratic, $`V_{ov}-\frac m2V_{dsat}=\frac m2V_{dsat}(1+aV_{dsat})`$. Substituting into $`I_d`$:

```math
I_{dsat}=\frac m2\mu C_{ox}\frac WLV_{dsat}^2=WC_{ox}v_{sat}(V_{ov}-mV_{dsat})=WC_{ox}v_{sat}V_{ov}\frac{\sqrt{1+\xi}-1}{\sqrt{1+\xi}+1}.
```

The middle form means the drain-end charge moves at exactly $`v_{sat}`$.

### (c) Total inversion charge
**1. Change variable.** $`Q_{inv}=\int_0^LWQ_i\,dx`$. From (1), $`\dfrac{dx}{dV}=\dfrac{\mu WC_{ox}(V_{ov}-mV)}{I_d}-\dfrac{\mu}{v_{sat}}`$.

**2. Substitute** $`Q_i=-C_{ox}(V_{ov}-mV)`$:

```math
Q_{inv}=\mu WC_{ox}\int_0^{V_{ds}}\Big[\frac{V_{ov}-mV}{v_{sat}}-\frac{WC_{ox}}{I_d}(V_{ov}-mV)^2\Big]dV
```

**3. Integrate:**

```math
\boxed{Q_{inv}=\mu WC_{ox}V_{ds}\Big[\frac1{v_{sat}}\Big(V_{ov}-\frac m2V_{ds}\Big)-\frac{WC_{ox}}{I_d}\Big(V_{ov}^2-mV_{ov}V_{ds}+\frac{m^2}3V_{ds}^2\Big)\Big]}
```

**Check.** For $`v_{sat}\to\infty`$ and $`V_{ds}\to0`$, this tends to $`-WLC_{ox}V_{ov}`$.

**Computed output.**

```
Q1(a) Vdsat formula                    this notebook =      0.32825 V         argmax Id =    0.32825   OK
Q1(b) Idsat formula                    this notebook =         1046 uA        max Id    =       1046   OK
Q1(c) Qinv at Vds=0.050 V              this notebook =     -0.53592 fC        numeric  =   -0.53592   OK
Q1(c) Qinv at Vds=0.200 V              this notebook =     -0.49463 fC        numeric  =   -0.49463   OK
Q1(c) Qinv at Vds=0.328 V              this notebook =     -0.47973 fC        numeric  =   -0.47973   OK
(numerical channel length reproduces L: 32.000 nm)
Small-Vds limit: -W L Cox Vov = -0.552 fC; formula at Vds=1e-6: -0.552 fC
```

**Computed output.**

```
At L = 32 nm, saturation charge = -0.869 x WLCoxVov (long channel: -0.667): velocity saturation keeps charge in the channel
```

![End-Semester 2021: (c) Total inversion charge.](../../figures/pmmd_2021_endsem_derivations_01.png)

## Q2. 14 nm FinFET (symmetric double gate), horizontal cross-section

**(a) 2D potential.**

1. Assume a parabolic profile across the fin: $`\phi=a_0+a_1y+a_2y^2`$. This is the Young/Suzuki approximation, an assumption rather than a deduction.
2. Boundary conditions: $`\phi(x,0)=\phi(x,t_{si})=\phi_s`$, and continuity of displacement at each oxide, $`\varepsilon_{si}\partial_y\phi|_0=-C_{ox}(V_{GS}-V_{fb}-\phi_s)`$.
3. Result:

```math
\phi(x,y)=\phi_s-\frac{\varepsilon_{ox}y}{\varepsilon_{si}t_{ox}}\Big(1-\frac y{t_{si}}\Big)\big[V_{GS}-V_{fb}-\phi_s\big].
```

**(b) 1D surface potential.**

1. Substituting into $`\partial_xF_x+\partial_yF_y=-qN_a/\varepsilon_{si}`$ at the surface gives

```math
\phi_s''-\frac{\phi_s}{L_n^2}=\frac{qN_a}{\varepsilon_{si}}-\frac{V_{GS}-V_{fb}}{L_n^2},\qquad L_n=\sqrt{\frac{\varepsilon_{si}t_{si}t_{ox}}{2\varepsilon_{ox}}}.
```

2. The solution is

```math
\phi_s=\phi_\infty+\frac{b\sinh(x/L_n)+a\sinh((L-x)/L_n)}{\sinh(L/L_n)},
```

where $`\phi_\infty=V_{GS}-V_{fb}-qN_aL_n^2/\varepsilon_{si}`$, $`a=\phi_s(0)-\phi_\infty`$, $`b=\phi_s(L)-\phi_\infty`$.

3. Physical contacts: $`\phi_s(0)=V_{bi}`$ and $`\phi_s(L)=V_{bi}+V_{DS}`$. The official solution uses 0 and $`V_{DS}`$.

**(c) Charge in the semiconductor (charge sheet).**

1. The vertical field is $`F_y=\frac{\varepsilon_{ox}}{\varepsilon_{si}t_{ox}}(1-\frac{2y}{t_{si}})G`$, with $`G=V_{GS}-V_{fb}-\phi_s`$.
2. Gauss's law over the whole fin:

```math
\boxed{Q_s=\varepsilon_{si}\big[F_y(t_{si})-F_y(0)\big]=-2C_{ox}\big[V_{GS}-V_{fb}-\phi_s\big]}
```

Each gate images $`-C_{ox}G`$.

The official $`-C_{ox}(1-2y/t_{si})G`$ is $`\varepsilon_{si}F_y(y)`$, the displacement field at depth $`y`$. It vanishes at mid-fin and changes sign, so it cannot be the semiconductor charge.

The numbers below use the 14 nm-node values from the notes: $`t_{si}=9`$ nm, $`t_{ox}=1.5`$ nm, $`N_a=10^{16}`$ cm$`^{-3}`$, midgap gate, $`V_{bi}=0.595`$ V. A full 2D Poisson verification is in Chapter 22 (FinFET Electrostatics).

**Computed output.**

```
L_n = 4.50 nm,  qNaLn^2/eps_si = 3.13e-04 V,  V_bi = 0.590 V
```

![End-Semester 2021: Q2. 14 nm FinFET (symmetric double gate), horizontal cross-section.](../../figures/pmmd_2021_endsem_derivations_02.png)

## Q3. $`V_t`$ reduction due to scaling (Yau) and the junction-radius comparison

**(a) Yau charge-sharing model.**

1. The gate controls a trapezoid with area $`\frac12(L+L')W_{dm}`$.
2. Geometry: $`AB=\sqrt{(r_j+W_{dm})^2-W_{dm}^2}`$, so $`\frac{L-L'}2=AB-r_j`$.
3. Only the fraction $`(L+L')/2L`$ of the depletion charge counts towards $`V_t`$:

```math
\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\Big(1-\frac{L+L'}{2L}\Big)=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}{L}\Big(\sqrt{1+\frac{2W_{dm}}{r_j}}-1\Big).
```

**(b) FDSOI, so $`W_{dm}=t_{soi}`$.** Write $`r_j=\beta t_{soi}`$. Then

```math
\Delta V_t\propto f(\beta)=\beta\big(\sqrt{1+2/\beta}-1\big).
```

- You: $`f(2/3)=\frac23(\sqrt4-1)=\frac23`$.
- Friend: $`f(1/4)=\frac14(\sqrt9-1)=\frac12`$.
- Ratio: $`0.5/0.667=75\%`$, so your friend's roll-off is **25 % better**.

**Computed output.**

```
Q3(b) friend/you                       this notebook =           75 %         official =         75   OK
```

![End-Semester 2021: Q3. $`V_t`$ reduction due to scaling (Yau) and the junction-radius comparison.](../../figures/pmmd_2021_endsem_derivations_03.png)

## Q4. $`V_t`$ versus temperature; a spacecraft at 10 K

**(a) Derivation.**

1. $`V_t=V_{fb}+2\phi_f+|Q_{dm}|/C_{ox}`$, and $`d(|Q_{dm}|/C_{ox})/d\psi_s=m-1`$.
2. $`V_{fb}=\phi_m-\chi-E_g/2q-\phi_f`$ holds for a metal or an n$`^{+}`$-poly gate, so $`\partial_TV_{fb}=-\frac1{2q}\partial_TE_g-\partial_T\phi_f`$. Together:

```math
\partial_TV_t=-\frac1{2q}\partial_TE_g+(2m-1)\partial_T\phi_f .
```

3. $`\phi_f=\frac{kT}q\ln\frac{N_a}{\sqrt{N_cN_v}}+\frac{E_g}{2q}`$, with $`\sqrt{N_cN_v}\propto T^{3/2}`$, so $`\partial_T\phi_f=\frac kq\ln\frac{N_a}{\sqrt{N_cN_v}}-\frac{3k}{2q}+\frac1{2q}\partial_TE_g`$.
4. Result:

```math
\boxed{\frac{\partial V_t}{\partial T}=\frac{m-1}q\frac{\partial E_g}{\partial T}-(2m-1)\frac kq\Big[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}\Big]}
```

**(b) Spacecraft.** $`m=1.3`$, $`N_a=10^{18}`$ cm$`^{-3}`$, $`\sqrt{N_cN_v}=3\times10^{19}`$ cm$`^{-3}`$ at 300 K, $`\partial E_g/\partial T=-0.27`$ meV/K.

We compare the linear answer with the exact $`V_t(T)`$ from the same model: $`E_g`$ linear in $`T`$, $`\sqrt{N_cN_v}\propto T^{3/2}`$, full ionisation, and the depletion term scaled as $`\sqrt{\phi_f}`$.

Below about 100 K, real silicon departs from this model:

- the band gap saturates (Varshni);
- dopants freeze out (incomplete ionisation).

So both numbers are model estimates.

**Computed output.**

```
Q4(b) dVt/dT (official rounds)         this notebook =     -0.75737 mV/K      official =       -0.7   OK
Q4(b) Vt(10K)-Vt(300K), linear         this notebook =      0.21964 V         official =        0.2   OK
Exact same-model Vt(10 K) - Vt(300 K) = +0.162 V (linear: +0.220 V)
```

![End-Semester 2021: Q4. $`V_t`$ versus temperature; a spacecraft at 10 K.](../../figures/pmmd_2021_endsem_derivations_04.png)

## Q5. Gate capacitance, inversion charge vs channel voltage, and the $`W_{dm}`$ design question

**(a) $`C_{gs}=\frac23WLC_{ox}`$ in saturation.**

1. Channel potential from continuity: $`V_{ov}V-\frac m2V^2=\frac xL(V_{ov}V_{ds}-\frac m2V_{ds}^2)`$.
2. At pinch-off ($`mV_{dsat}=V_{ov}`$): $`Q_i(x)=-C_{ox}V_{ov}\sqrt{1-x/L}`$.
3. Integrate: $`Q_{inv}=-WC_{ox}V_{ov}\int_0^L\sqrt{1-x/L}\,dx=-\frac23WLC_{ox}V_{ov}`$, so $`C_{gs}=\frac23WLC_{ox}`$.

More generally, for any $`V_{ds}\le V_{dsat}`$ (Meyer):

```math
C_{gs}=\tfrac23WLC_{ox}\Big[1-\Big(\frac{V_{ov}-mV_{ds}}{2V_{ov}-mV_{ds}}\Big)^2\Big].
```

**(b) $`Q_{inv}(V)`$.**

1. Charge balance: $`Q_{inv}=-C_{ox}(V_{gb}-V_{fb}-\psi_s)+\sqrt{2\varepsilon_{si}qN_a\psi_s}`$, with $`\psi_s=2\phi_f+V_{sb}+V`$.
2. Expand the square root to first order in $`V`$:

```math
Q_{inv}=-C_{ox}(V_{gs}-V_t-mV),\qquad m=1+\frac{\varepsilon_{si}/W_{dm}}{C_{ox}}\approx1+\frac{3t_{ox}}{W_{dm}}.
```

**(c) Doubling the mid-channel charge.**

1. With $`V(L/2)\approx V_{ds}/2`$, require $`2(V_{ov}-\frac m2V_{ds})=V_{ov}-\frac{m'}2V_{ds}`$.
2. This gives $`m'=2m-2V_{ov}/V_{ds}`$, and hence

```math
W'_{dm}=\frac{3W_{dm}t_{ox}V_{ds}}{(V_{ds}-2V_{ov})W_{dm}+6t_{ox}V_{ds}} .
```

**Feasibility.** A real $`W'_{dm}`$ needs $`m'\ge1`$, i.e. $`V_{ds}\ge2V_{ov}/(2m-1)`$. The approximation $`V(L/2)\approx V_{ds}/2`$ needs the linear region, $`V_{ds}\le V_{ov}/m`$. Both cannot hold, because $`2/(2m-1)>1/m`$ for every $`m`$.

Even with the exact GCA mid-point potential, doubling is reachable only in a narrow window near saturation, as the plot shows.

**Computed output.**

```
W_dm = 10 nm, m = 1.60: doubling needs Vds >= 0.91 Vov, linear region needs Vds <= 0.62 Vov
W_dm = 20 nm, m = 1.30: doubling needs Vds >= 1.25 Vov, linear region needs Vds <= 0.77 Vov
W_dm = 40 nm, m = 1.15: doubling needs Vds >= 1.54 Vov, linear region needs Vds <= 0.87 Vov
```

![End-Semester 2021: Q5. Gate capacitance, inversion charge vs channel voltage, and the $`W_{dm}`$ design question.](../../figures/pmmd_2021_endsem_derivations_05.png)

## Q6. Body effect, subthreshold conduction, FDSOI vs bulk

**(a) Body effect.**

1. Inversion needs $`\psi_s=2\phi_f+V_{sb}`$, so $`W_{dm}=\sqrt{2\varepsilon_{si}(2\phi_f+V_{sb})/qN_a}`$.
2. Potential balance:

```math
V_t=V_{fb}+2\phi_f+\frac{\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V_{sb})}}{C_{ox}}=V_{t0}+\gamma\big(\sqrt{2\phi_f+V_{sb}}-\sqrt{2\phi_f}\big),\qquad\gamma=\frac{\sqrt{2\varepsilon_{si}qN_a}}{C_{ox}}
```

3. Body sensitivity: $`\partial V_t/\partial V_{sb}=\frac{\varepsilon_{si}/W_{dm}}{C_{ox}}=m-1\approx3t_{ox}/W_{dm}`$.

**(b) Subthreshold conduction.**

1. In weak inversion, the electron part of the silicon charge is

```math
Q_{sub}=\sqrt{\frac{\varepsilon_{si}qN_a}{2\psi_s}}\,\phi_te^{(\psi_s-2\phi_f-V)/\phi_t}.
```

2. Diffusion current: $`I_d=-\mu W Q_{sub}\,dV/dx`$. Integrate from $`0`$ to $`V_{ds}`$.
3. Use $`V_{gs}-V_t=m(\psi_s-2\phi_f)`$:

```math
I_d=\mu\frac WL\sqrt{\frac{\varepsilon_{si}qN_a}{2\psi_s}}\,\phi_t^2e^{V_{ov}/m\phi_t}\big(1-e^{-V_{ds}/\phi_t}\big),\qquad SS=m\,\phi_t\ln10 .
```

**(c) FDSOI vs bulk.** $`t_{ox}`$ is not given; the solution assumes 2 nm.

- **Bulk** ($`N_a=10^{19}`$): $`m=1+3t_{ox}/W_{dm}`$.
- **FDSOI** (10 nm undoped film, 100 nm BOX): the silicon film and the buried oxide act in series, so

```math
m-1=\frac{1}{C_{ox}}\Big(\frac{t_{si}}{\varepsilon_{si}}+\frac{t_{box}}{\varepsilon_{ox}}\Big)^{-1}=\frac{t_{ox}}{t_{box}+t_{si}\varepsilon_{ox}/\varepsilon_{si}}.
```

The official $`3t_{ox}/(t_{box}+t_{si})`$ treats the BOX as silicon ($`\times`$3 too large).

**Computed output.**

```
Q6(c) phi_f                            this notebook =      0.53006 V         official =       0.53   OK
Q6(c) W_dm bulk                        this notebook =       11.714 nm        official =       11.7   OK
Q6(c) SS bulk                          this notebook =       90.532 mV/dec    official =      90.57   OK
Q6(c) SS FDSOI (official m)            this notebook =       63.133 mV/dec    official =      63.13   OK
   SS FDSOI (correct series BOX): 61.03 mV/dec;  m-1: bulk 0.5122, FDSOI 0.0194 (official 0.0545)
Q6(c) SS drop (correct)                this notebook =       32.592 %         official =      30.29   DIFFERS
Q6(c) body-sensitivity drop (correct)  this notebook =       96.221 %         official =      90.19   DIFFERS
```

![End-Semester 2021: Q6. Body effect, subthreshold conduction, FDSOI vs bulk.](../../figures/pmmd_2021_endsem_derivations_06.png)

## Summary

| Q | Key result | Note |
|---|---|---|
| 1 | $`V_{dsat}=\frac{2V_{ov}/m}{1+\sqrt{1+\xi}}`$; $`I_{dsat}=WC_{ox}v_{sat}V_{ov}\frac{\sqrt{1+\xi}-1}{\sqrt{1+\xi}+1}`$; $`Q_{inv}`$ formula | All verified numerically. At 32 nm the saturation charge stays well above the long-channel 2/3. |
| 2 | $`\phi(x,y)`$ parabolic; $`L_n=\sqrt{\varepsilon_{si}t_{si}t_{ox}/2\varepsilon_{ox}}`$; $`Q_s=-2C_{ox}(V_{GS}-V_{fb}-\phi_s)`$ | Contacts need $`V_{bi}`$. The official $`Q_s`$ is a field, not a charge. |
| 3 | $`\Delta V_t=-\frac{qN_aW_{dm}}{C_{ox}}\frac{r_j}L(\sqrt{1+2W_{dm}/r_j}-1)`$; friend = 75 % | ✓ |
| 4 | $`\partial_TV_t=\frac{m-1}q\partial_TE_g-(2m-1)\frac kq[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}]`$ = −0.757 mV/K | 10 K: +0.22 V (linear), +0.16 V (exact model); real Si at 10 K differs (freeze-out). |
| 5 | $`C_{gs}=\frac23WLC_{ox}`$; $`Q_{inv}=-C_{ox}(V_{gs}-V_t-mV)`$; $`W'_{dm}`$ formula | The $`W'_{dm}`$ formula has no solution that is both physical and in the linear region. |
| 6 | $`\gamma=\sqrt{2\varepsilon_{si}qN_a}/C_{ox}`$, $`\partial V_t/\partial V_{sb}=m-1`$; $`I_d\propto e^{V_{ov}/m\phi_t}(1-e^{-V_{ds}/\phi_t})`$ | FDSOI: SS −32.6 %, body sensitivity −96.2 % (official −30.3 %, −90.2 %). |
