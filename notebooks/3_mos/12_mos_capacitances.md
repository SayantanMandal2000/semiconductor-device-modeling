# Two-Terminal MOS Capacitances: from the Exact Surface Charge to the C–V Curve

**Abstract.** The gate capacitance of a MOS capacitor is the series combination of the oxide capacitance and the semiconductor capacitance, $`1/C_{gb}=1/C_{ox}+1/C_{si}`$, where $`C_{si}=|dQ_{si}/d\phi_s|`$ is obtained from the exact surface-charge expression derived in the electrostatics notebook. We derive $`C_{si}`$ in closed form, split it into depletion and inversion parts, and then work through the seven operating regions of the notes (accumulation, flat band, depletion, weak inversion, onset of moderate inversion, moderate inversion, strong inversion). Each regional approximation is derived and checked against the exact result. Three of the notes' formulas, for weak inversion, the onset of moderate inversion and moderate inversion, are shown to be incorrect, and corrected versions are derived and verified. We explain where the "$`2\phi_f+(3\text{–}4)\phi_t`$" boundary comes from ($`\phi_t\ln(2\phi_f/\phi_t)\approx3.5\phi_t`$). We compute the low-frequency, high-frequency and deep-depletion C–V curves, verify the series formula against a direct numerical derivative $`dQ_G/dV_{G}`$, show the exact symmetry between accumulation and strong inversion predicted by the notes, and give design charts of $`C_{min}/C_{ox}`$ versus doping and oxide thickness.

**Builds on:** Chapter 11 (Exact MOS Electrostatics) (exact $`F_s`$ and $`Q_s`$) and Chapter 10 (The Two-Terminal MOS Structure) (surface regimes, C–V measurement).

## Setup and the exact surface charge

**Computed output.**

```
N_a = 1e+17 cm^-3, t_ox = 5 nm
phi_t = 25.85 mV   2 phi_t = 51.7 mV   phi_f = 0.4167 V
C_ox = 6.906e-07 F/cm^2   L_D = 12.93 nm   W_dm = 103.8 nm
K = sqrt(2 eps q N_a phi_t) = 2.929e-08 C/cm^2
```

From the electrostatics notes, the total semiconductor charge per unit area at surface potential $`\phi_s`$ is

```math
Q_{si}(\phi_s)=\mp K\sqrt{g(\phi_s)},\qquad K\equiv\sqrt{2\varepsilon_{si}qN_a\phi_t},
```

```math
g(\phi_s)=\underbrace{\Big(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\Big)}_{\text{holes + acceptors}}+\underbrace{e^{-2\phi_f/\phi_t}\Big(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\Big)}_{\text{electrons}}.
```

The upper sign applies for $`\phi_s>0`$, where $`Q_{si}<0`$. The lower sign applies in accumulation, where $`Q_{si}>0`$.

**Computed output.**

```
max |C_si analytic / finite difference - 1| = 1.2e-10
```

## The capacitor network: potential balance and series capacitance

**Potential balance.** Going from the gate metal through the oxide into the neutral bulk, the applied voltage is shared between the work-function difference (absorbed into $`V_{fb}`$), the oxide drop and the band bending in silicon:

```math
\boxed{V_{gb}=V_{fb}+V_{ox}+\phi_s}
```

**Charge balance.** The structure as a whole is neutral, so $`Q_g=-Q_{si}`$. This assumes no oxide or interface charge; such charge is lumped into $`V_{fb}`$. The oxide holds no charge, so it is an ideal parallel-plate capacitor:

```math
V_{ox}=\frac{Q_g}{C_{ox}}=-\frac{Q_{si}}{C_{ox}},\qquad C_{ox}=\frac{\varepsilon_{ox}}{t_{ox}}.
```

**Small-signal capacitance.** The measured quantity is $`C_{gb}=dQ_g/dV_{gb}`$. Differentiating the potential balance with respect to $`Q_g`$:

```math
\frac{dV_{gb}}{dQ_g}=\frac{dV_{ox}}{dQ_g}+\frac{d\phi_s}{dQ_g}=\frac{1}{C_{ox}}+\frac{1}{C_{si}},\qquad C_{si}\equiv\left|\frac{dQ_{si}}{d\phi_s}\right|
```

```math
\boxed{\frac{1}{C_{gb}}=\frac{1}{C_{ox}}+\frac{1}{C_{si}}}
```

**Physical meaning.** A small gate-voltage step $`dV_{gb}`$ must be shared between the oxide (an extra drop $`dQ/C_{ox}`$) and the silicon (an extra band bending $`dQ/C_{si}`$). The two drops add, so the capacitances combine in **series**. The smaller of the two sets $`C_{gb}`$.

**Parallel split of $`C_{si}`$.** The silicon charge has a depletion part (holes plus ionised acceptors) and an inversion part (electrons). Both are functions of the same $`\phi_s`$, so

```math
C_{si}=\left|\frac{dQ_{dep}}{d\phi_s}\right|+\left|\frac{dQ_{inv}}{d\phi_s}\right|=C_{dep}+C_{inv}.
```

They act in **parallel** because the same $`d\phi_s`$ drives both charges. Whichever responds more strongly dominates.

## The exact semiconductor capacitance and its depletion/inversion split

Differentiate $`Q_{si}=\mp K\sqrt{g}`$ using the chain rule:

```math
C_{si}=\left|\frac{dQ_{si}}{d\phi_s}\right|=\frac{K\,|g'(\phi_s)|}{2\sqrt{g(\phi_s)}},\qquad g'(\phi_s)=\frac{1}{\phi_t}\Big[\big(1-e^{-\phi_s/\phi_t}\big)+e^{-2\phi_f/\phi_t}\big(e^{\phi_s/\phi_t}-1\big)\Big].
```

This holds everywhere except exactly at $`\phi_s=0`$, where the ratio is $`0/0`$. That limit is taken in §4.2.

**Two useful identities follow from this formula.**

1. Since $`Q_{si}^2=K^2g`$, we can write $`C_{si}=\dfrac{K^2|g'|}{2|Q_{si}|}=\dfrac{\varepsilon_{si}qN_a\phi_t\,|g'|}{|Q_{si}|}`$.
2. When one exponential dominates both $`g`$ and $`g'`$, then $`g'\approx\pm g/\phi_t`$ and $`C_{si}\approx|Q_{si}|/2\phi_t`$. This is the form the notes use in accumulation and strong inversion.

**Exact depletion/inversion split.** The electron sheet charge is obtained without solving Poisson's equation for $`\phi(y)`$, using the first integral $`dy=d\phi/F(\phi)`$:

```math
Q_{inv}(\phi_s)=-q\int_0^\infty\big(n-n_0\big)\,dy=-q\frac{n_i^2}{N_a}\int_0^{\phi_s}\frac{e^{\phi/\phi_t}-1}{F(\phi)}\,d\phi,\qquad F(\phi)=\sqrt{\tfrac{2qN_a\phi_t}{\varepsilon_{si}}g(\phi)}.
```

Then $`Q_{dep}=Q_{si}-Q_{inv}`$, $`C_{inv}=|dQ_{inv}/d\phi_s|`$ and $`C_{dep}=C_{si}-C_{inv}`$.

The integrand is finite at $`\phi\to0`$, because both numerator and $`F`$ are proportional to $`\phi`$.

**Computed output.**

```
phi_s = 0.417 V: Q_inv (grid) = -3.9068e-16, (quad) = -3.9068e-16
phi_s = 0.833 V: Q_inv (grid) = -2.6437e-09, (quad) = -2.6437e-09
phi_s = 0.937 V: Q_inv (grid) = -1.0512e-07, (quad) = -1.0512e-07

C_inv = C_dep at phi_s = 0.8334 V = 2 phi_f + 0.00 phi_t
at phi_s = 2 phi_f: C_si = 1.9958e-07,  eps/W_dm = 9.9790e-08,  ratio = 2.0000
```

The last line is an exact result worth remembering. At $`\phi_s=2\phi_f`$ we have $`g=2\phi_f/\phi_t`$ and $`g'=2/\phi_t`$, the two terms contributing equally, so

```math
C_{si}(2\phi_f)=\frac{K}{\phi_t}\sqrt{\frac{\phi_t}{2\phi_f}}=\sqrt{\frac{\varepsilon_{si}qN_a}{\phi_f}}=2\,\frac{\varepsilon_{si}}{W_{dm}}.
```

At the threshold condition the **inversion capacitance already equals the depletion capacitance**. Each is $`\varepsilon_{si}/W_{dm}`$ in the $`g'`$ split, and the exact electron-charge split above puts the crossover at $`2\phi_f`$ as well, to grid resolution.

### Figure 12.1: $`Q_{si}(\phi_s)`$, the curve sketched in the notes

The region boundaries used throughout the notebook are $`0`$, $`\phi_f`$, $`2\phi_f`$ and $`2\phi_f+\phi_t\ln(2\phi_f/\phi_t)`$. The last one is derived in §4.6.

![MOS Capacitances and C–V: Figure 12.1: $`Q_{si}(\phi_s)`$, the curve sketched in the notes.](../../figures/mos_capacitances_01.png)

**Reading Figure 12.1.**

- **(a)** reproduces the sketch in the notes: an exponential rise in accumulation, a slow square-root depletion tail, and an exponential "wall" in strong inversion.
- **(b)** shows which term controls the charge in each region. The electron charge (dotted) is negligible until about $`2\phi_f`$. It overtakes the depletion charge only at the end of moderate inversion, so the moderate-inversion band is where both are important.

## Region by region: derivations and checks

Abbreviate $`x=\phi_s/\phi_t`$ and $`E\equiv e^{(\phi_s-2\phi_f)/\phi_t}`$, so that the electron term is $`e^{-2\phi_f/\phi_t}(e^x-x-1)\approx E`$ whenever $`x\gtrsim3`$.

### Accumulation ($`-\infty<\phi_s<0`$)

For $`x\lesssim-3`$, the $`e^{-x}`$ term dominates $`g`$:

```math
Q_{si}\approx+Ke^{-\phi_s/2\phi_t}.
```

Holes pile up exponentially at the surface; only positive charge is present.

```math
C_{si}=\left|\frac{dQ_{si}}{d\phi_s}\right|=\frac{K}{2\phi_t}e^{-\phi_s/2\phi_t}=\frac{|Q_{si}|}{2\phi_t}\equiv C_{acc}.
```

The potential balance gives $`|Q_{si}|=C_{ox}|V_{ox}|=C_{ox}|V_{gb}-V_{fb}-\phi_s|`$, so

```math
C_{acc}=\frac{C_{ox}}{2\phi_t}|V_{gb}-V_{fb}-\phi_s|,\qquad\boxed{\frac{1}{C_{gb}}=\frac{1}{C_{ox}}\left[1+\frac{2\phi_t}{|V_{gb}-V_{fb}-\phi_s|}\right]}
```

**Practical insight (from the notes).** $`2\phi_t\approx52`$ mV at 300 K. Once the oxide drop is a few hundred millivolts, $`C_{gb}\to C_{ox}`$. For example, $`C_{gb}=0.9C_{ox}`$ needs $`|V_{ox}|=9\times2\phi_t\approx0.47`$ V. The accumulation layer behaves like a metal plate placed $`2\phi_t/(|V_{ox}|/t_{ox})`$ behind the interface. That distance is a fraction of a nanometre.

### Flat band ($`\phi_s=0`$)

Expand $`e^{-x}\approx1-x+x^2/2`$. Then $`e^{-x}+x-1\approx x^2/2`$; the electron term is also $`\approx x^2/2`$ but is multiplied by $`e^{-2\phi_f/\phi_t}\sim10^{-14}`$:

```math
Q_{si}\approx-K\frac{|x|}{\sqrt2}\,\text{sgn}(x)=-\sqrt{\frac{\varepsilon_{si}qN_a}{\phi_t}}\,\phi_s=-\frac{\varepsilon_{si}}{L_D}\phi_s,\qquad L_D=\sqrt{\frac{\varepsilon_{si}\phi_t}{qN_a}}
```

```math
\boxed{C_{si}(0)=C_{fb}=\frac{\varepsilon_{si}}{L_D}},\qquad\frac{1}{C_{gb,fb}}=\frac{1}{C_{ox}}+\frac{L_D}{\varepsilon_{si}}
```

**Physical meaning.** Near flat band the charge response is linear, like a dielectric with mobile carriers. A small potential is screened over the **extrinsic Debye length** $`L_D`$. The silicon acts as a capacitor plate a distance $`L_D`$ deep. This is how $`V_{fb}`$ is located on a measured C–V curve: it is the point where $`C_{gb}`$ equals the computed $`C_{fb}`$.

### Depletion ($`0<\phi_s<\phi_f`$)

The linear term $`x-1`$ dominates $`g`$:

```math
Q_{si}\approx-K\sqrt{\frac{\phi_s}{\phi_t}-1}=-\sqrt{2\varepsilon_{si}qN_a(\phi_s-\phi_t)}=-qN_aW_{dep},\qquad W_{dep}=\sqrt{\frac{2\varepsilon_{si}(\phi_s-\phi_t)}{qN_a}}
```

```math
\boxed{C_{si}=C_{dep}=\frac{\varepsilon_{si}}{W_{dep}}}
```

The notes drop the $`-1`$, i.e. they use $`\phi_s`$ in place of $`\phi_s-\phi_t`$. The $`-\phi_t`$ accounts for the Debye tail of holes at the depletion edge.

**Physical meaning.** The charge that responds sits at the *edge* of the depletion layer, a depth $`W_{dep}`$ below the interface. The silicon therefore behaves as a dielectric slab of thickness $`W_{dep}`$. As $`\phi_s`$ grows, the slab thickens and $`C_{dep}`$ falls.

**Computed output.**

```
accumulation: C_si / (|Q_si|/2phi_t)
   phi_s = -0.05 V: 1.48551
   phi_s = -0.10 V: 1.08999
   phi_s = -0.20 V: 1.00339

flat band: C_si(phi_s -> 0) = 8.01253e-07  vs  eps/L_D = 8.01264e-07
           C_gb/C_ox at flat band = 0.5371

depletion: C_si vs eps/W_dep (with -phi_t) and without
   phi_s = 0.100: exact 3.2637e-07, eps/W(phi_s-phi_t) 3.3455e-07 (+2.51%), eps/W(phi_s) 2.8808e-07 (-11.73%)
   phi_s = 0.200: exact 2.1819e-07, eps/W(phi_s-phi_t) 2.1830e-07 (+0.05%), eps/W(phi_s) 2.0370e-07 (-6.64%)
   phi_s = 0.300: exact 1.7398e-07, eps/W(phi_s-phi_t) 1.7399e-07 (+0.00%), eps/W(phi_s) 1.6632e-07 (-4.40%)
   phi_s = 0.417: exact 1.4572e-07, eps/W(phi_s-phi_t) 1.4572e-07 (+0.00%), eps/W(phi_s) 1.4112e-07 (-3.15%)
```

### Weak inversion ($`\phi_f<\phi_s<2\phi_f`$)

The surface is now n-type ($`n_s>p_s`$), but the electron density is still tiny compared with $`N_a`$. In the exact expression the electron term $`E=e^{(\phi_s-2\phi_f)/\phi_t}`$ lies between $`e^{-16}`$ and $`1`$, while the depletion term $`x-1`$ is about $`15`$–$`31`$. **The depletion formula of §4.3 therefore still holds** throughout weak inversion:

```math
Q_{si}=-K\Big[\frac{\phi_s}{\phi_t}-1+E\Big]^{1/2}\approx-\sqrt{2\varepsilon_{si}qN_a(\phi_s-\phi_t)}.
```

**What the notes do, and why it fails.** The notes expand $`E\approx1+(\phi_s-2\phi_f)/\phi_t+(\phi_s-2\phi_f)^2/2\phi_t^2`$ to get

```math
Q_{si}\overset{?}{=}-K\Big[\frac{2(\phi_s-\phi_f)}{\phi_t}+\frac{(\phi_s-2\phi_f)^2}{2\phi_t^2}\Big]^{1/2}.
```

This Taylor series is valid only for $`|\phi_s-2\phi_f|\lesssim\phi_t`$, i.e. at the *top* edge of the region. At $`\phi_s=\phi_f`$ its argument is $`-\phi_f/\phi_t\approx-16`$, and the "correction" $`(16)^2/2=130`$ swamps the true bracket ($`\approx15`$). The formula overestimates $`|Q_{si}|`$ by $`3\times`$ there (§5).

**The capacitance formula.** The notes' $`C_{si}=\sqrt{2\varepsilon_{si}qN_a/\phi_t}\,[2+(\phi_s-2\phi_f)/2\phi_t]`$ is missing the chain-rule factor $`1/(2\sqrt{g})`$ from differentiating a square root, and its bracket passes through zero at $`\phi_s=2\phi_f-4\phi_t`$:

```math
C_{si}=\frac{K}{2\sqrt g}\,g',\qquad\text{not}\qquad K\,g'.
```

The omitted factor is $`1/(2\sqrt{2\phi_f/\phi_t})\approx1/11`$ near $`2\phi_f`$, so the notes' value is $`11\times`$ too large there and 10–50$`\times`$ too large over most of the region (§5).

**Correct weak-inversion inversion charge.** The quantity that *does* need the exponential is the small electron charge. Using $`\sqrt{D+E}-\sqrt D\approx E/(2\sqrt D)`$ for $`E\ll D`$, with $`D=\phi_s/\phi_t-1`$:

```math
\boxed{Q_{inv}\approx-\frac{K}{2\sqrt{\phi_s/\phi_t-1}}\,e^{(\phi_s-2\phi_f)/\phi_t}=-\sqrt{\frac{\varepsilon_{si}qN_a}{2(\phi_s-\phi_t)}}\;\phi_t\,e^{(\phi_s-2\phi_f)/\phi_t}}
```

This is exponential in $`\phi_s`$ with prefactor $`\phi_t\,C_{dep}`$. It is the origin of the **subthreshold exponential current** of the MOSFET ($`I_D\propto Q_{inv}`$ in diffusion-dominated transport).

### Onset of moderate inversion ($`\phi_s=2\phi_f`$, the classical threshold)

Put $`\phi_s=2\phi_f`$, so $`E=1`$ cancels the $`-1`$:

```math
Q_{si}=-K\sqrt{\frac{2\phi_f}{\phi_t}}=-\sqrt{2\varepsilon_{si}qN_a(2\phi_f)}=-qN_aW_{dm}=Q_{dm},\qquad W_{dm}=\sqrt{\frac{2\varepsilon_{si}(2\phi_f)}{qN_a}}
```

This part of the notes is correct: the charge at threshold is the maximum depletion charge.

**Capacitance (corrected).** From §3, $`C_{si}(2\phi_f)=2\varepsilon_{si}/W_{dm}`$, with half from depletion and half from inversion. The notes write $`C_{dep,max}=\sqrt{2\varepsilon_{si}qN_a(2\phi_f)/\phi_t}`$. Dimensional analysis shows this is not a capacitance: it has units of $`\sqrt{\text{F}\cdot\text{C}}/\text{cm}^2`$. The correct maximum-depletion capacitance is

```math
\boxed{C_{dep,max}=\frac{\varepsilon_{si}}{W_{dm}}=\sqrt{\frac{\varepsilon_{si}qN_a}{4\phi_f}}}
```

The circled result $`1/C_{gb,min}=1/C_{ox}+1/C_{dep,max}`$ is then correct as the **high-frequency** minimum capacitance (§6). There the inversion charge cannot follow the AC signal, and the depletion edge is pinned at $`W_{dm}`$. The **low-frequency** minimum is shallower and occurs *before* threshold (§6).

### Moderate inversion ($`2\phi_f<\phi_s<2\phi_f+(3\text{–}4)\phi_t`$)

**Where the boundary comes from.** Strong inversion begins when the electron term overtakes the depletion term in $`g`$:

```math
e^{(\phi_s-2\phi_f)/\phi_t}=\frac{\phi_s}{\phi_t}-1\approx\frac{2\phi_f}{\phi_t}\ \Rightarrow\ \boxed{\phi_s-2\phi_f\approx\phi_t\ln\frac{2\phi_f}{\phi_t}}
```

For $`N_a=10^{15}`$–$`10^{18}`$ cm$`^{-3}`$, $`\ln(2\phi_f/\phi_t)=3.1`$–$`3.6`$. This is precisely the "$`(3\text{–}4)\phi_t`$" of the notes.

**So in moderate inversion neither term dominates.** That is the defining property of the region. The notes instead take the electron term as dominant and Taylor-expand $`e^{\phi_s/\phi_t}`$, whose argument is $`\approx32`$. Both steps are invalid. The resulting $`Q_{si}\overset{?}{=}-\sqrt{2\varepsilon_{si}qN_a/\phi_t}\,\phi_se^{-\phi_f/\phi_t}`$ contains $`n_i/N_a=10^{-7}`$ and is about $`10^{6}`$ times too small (§5).

**Correct treatment.** Keep both terms. No further simplification is accurate:

```math
\boxed{Q_{si}=-K\Big[\frac{\phi_s}{\phi_t}-1+e^{(\phi_s-2\phi_f)/\phi_t}\Big]^{1/2},\qquad Q_{inv}=-K\Big[\sqrt{\tfrac{\phi_s}{\phi_t}-1+E}-\sqrt{\tfrac{\phi_s}{\phi_t}-1}\Big]}
```

This "square-root difference" form of $`Q_{inv}`$ is accurate from weak through strong inversion (checked below). Its weak limit is §4.4 and its strong limit is §4.7. It is the basis of the charge-sheet model (Brews), and the reason modern compact models (EKV, PSP, BSIM) use single, smooth expressions instead of regional ones.

### Strong inversion ($`\phi_s>2\phi_f+(3\text{–}4)\phi_t`$)

The electron term dominates:

```math
Q_{si}\approx-Ke^{(\phi_s-2\phi_f)/2\phi_t},\qquad C_{si}=\frac{K}{2\phi_t}e^{(\phi_s-2\phi_f)/2\phi_t}=\sqrt{\frac{\varepsilon_{si}qN_a}{2\phi_t}}\,e^{(\phi_s-2\phi_f)/2\phi_t}=\frac{|Q_{si}|}{2\phi_t}
```

With $`|Q_{si}|=C_{ox}|V_{gb}-V_{fb}-\phi_s|`$:

```math
\boxed{\frac{1}{C_{gb}}=\frac{1}{C_{ox}}\left[1+\frac{2\phi_t}{|V_{gb}-V_{fb}-\phi_s|}\right]}
```

This is **identical to accumulation**, as the notes point out. In both cases a thin sheet of mobile carriers at the surface, holes or electrons, is controlled by a Boltzmann factor $`e^{\mp\phi_s/2\phi_t}`$ in charge. The approximation $`|Q_{si}|\approx|Q_{inv}|`$ neglects $`Q_{dm}`$, so it becomes accurate only a few $`\phi_t`$ above the moderate-inversion boundary (§7).

**Computed output.**

```
ln(2phi_f/phi_t) for various N_a (end of moderate inversion in units of phi_t):
   N_a = 1e+15: phi_f = 0.298 V, ln(2phi_f/phi_t) = 3.14
   N_a = 1e+16: phi_f = 0.357 V, ln(2phi_f/phi_t) = 3.32
   N_a = 1e+17: phi_f = 0.417 V, ln(2phi_f/phi_t) = 3.47
   N_a = 1e+18: phi_f = 0.476 V, ln(2phi_f/phi_t) = 3.61

Inversion charge: exact (first integral) vs sqrt-difference vs weak-inversion exponential
   phi_s = 2phi_f -8.06 phi_t: exact -9.844e-13  sqrt-diff -9.621e-13 ( -2.3%)  weak-inv -9.621e-13 (   -2.3%)
   phi_s = 2phi_f +0.00 phi_t: exact -2.644e-09  sqrt-diff -2.600e-09 ( -1.7%)  weak-inv -2.621e-09 (   -0.9%)
   phi_s = 2phi_f +2.00 phi_t: exact -1.811e-08  sqrt-diff -1.783e-08 ( -1.5%)  weak-inv -1.877e-08 (   +3.7%)
   phi_s = 2phi_f +3.47 phi_t: exact -6.803e-08  sqrt-diff -6.710e-08 ( -1.4%)  weak-inv -8.014e-08 (  +17.8%)
   phi_s = 2phi_f +6.00 phi_t: exact -4.402e-07  sqrt-diff -4.362e-07 ( -0.9%)  weak-inv -9.684e-07 ( +120.0%)
   phi_s = 2phi_f+10.00 phi_t: exact -4.176e-06  sqrt-diff -4.164e-06 ( -0.3%)  weak-inv -5.024e-05 (+1103.2%)
```

The square-root difference stays within about 2% of the exact electron charge across all of inversion. The small residual comes from the hole term $`e^{-x}`$ and the $`-x-1`$ inside the electron bracket, both dropped. The weak-inversion exponential is excellent below $`2\phi_f`$ and fails above it, as expected.

### Figure 12.2: semiconductor capacitance and its components

![MOS Capacitances and C–V: Figure 12.2: semiconductor capacitance and its components.](../../figures/mos_capacitances_02.png)

**Reading Figure 12.2.**

- **(a)** $`C_{si}`$ has a deep valley through depletion and weak inversion. On the left wall the holes respond; on the right wall the electrons respond.
- $`C_{dep}`$ falls as $`1/W_{dep}`$ until about $`2\phi_f`$. After that it *decreases* further: the depletion charge saturates, so its derivative goes to zero, and the inversion layer screens the bulk.
- $`C_{inv}`$ rises exponentially and crosses $`C_{dep}`$ close to $`2\phi_f`$.
- **(b)** Each corrected regional formula hugs the exact curve inside its region. The square marks the exact threshold result $`2\varepsilon_{si}/W_{dm}`$.

## Accuracy of the notes' regional formulas

The notes' regional formulas are compared below with the exact charge and capacitance: as written, and corrected where they are wrong.

**Computed output.**

```
at phi_s = phi_f: notes weak-inv Q / exact = 2.93, depletion formula / exact = 1.0000
notes moderate-inv Q / exact: 4.1e-07 ... 5.7e-07
notes weak-inv C / exact: 0.1 ... 47.1
notes C_dep,max = 1.034e-06 vs eps/W_dm = 9.979e-08  (ratio 10.4)
```

![MOS Capacitances and C–V: Accuracy of the notes' regional formulas.](../../figures/mos_capacitances_03.png)

**Reading Figure 5.1.**

- **Charge:** the notes' weak-inversion Taylor form is exact only at $`\phi_s=2\phi_f`$, where it was expanded, and is 3$`\times`$ off at $`\phi_f`$. The moderate-inversion form is wrong by a factor of $`\sim10^{-6}`$. The plain depletion formula, by contrast, is within a few percent until the electron term takes over.
- **Capacitance:** the notes' weak-inversion $`C_{si}`$ is 10–50$`\times`$ too large over most of the region (11$`\times`$ at $`2\phi_f`$), because of the missing $`1/(2\sqrt g)`$. It also falls to zero at $`2\phi_f-4\phi_t`$, where its bracket changes sign. The notes' $`C_{dep,max}`$ is about 10$`\times`$ too large. The correct value $`\varepsilon_{si}/W_{dm}`$ is exactly half of $`C_{si}(2\phi_f)`$.
- The depletion capacitance formula starts failing just above $`2\phi_f`$, where $`C_{inv}`$ takes over.

## Gate C–V curves: low frequency, high frequency, deep depletion

**Low frequency (quasi-static).** Minority electrons are generated thermally fast enough to follow the AC signal. Then $`C_{si}`$ is the full $`C_{dep}+C_{inv}`$, and $`V_{gb}(\phi_s)=V_{fb}+\phi_s-Q_{si}/C_{ox}`$ is the exact parametric curve:

```math
C_{gb}^{LF}=\left[\frac{1}{C_{ox}}+\frac{1}{C_{si}(\phi_s)}\right]^{-1}.
```

We verify this against the definition $`C_{gb}=dQ_g/dV_{gb}`$ by numerical differentiation.

**High frequency.** At typical measurement frequencies (≳ 1 kHz–1 MHz) the electrons cannot be generated or recombined within one period. Only majority holes at the depletion edge respond. We use the standard majority-carrier approximation: the DC surface potential is the exact one, but the AC response comes only from the holes-plus-acceptors charge $`Q_{maj}=-K\sqrt{e^{-x}+x-1}`$. Above threshold, $`\phi_s`$ is pinned, $`W\to W_{dm}`$, and

```math
C_{gb,min}^{HF}\approx\left[\frac{1}{C_{ox}}+\frac{W_{dm}}{\varepsilon_{si}}\right]^{-1}
```

This is the circled result in the notes.

**Deep depletion.** If $`V_{gb}`$ is swept faster than electrons can be generated, no inversion layer forms at all. $`\phi_s`$ keeps rising and $`W`$ keeps growing beyond $`W_{dm}`$, so the capacitance keeps dropping below $`C_{min}^{HF}`$. This is the regime used in CCD imagers and in Zerbst generation-lifetime measurements.

**Computed output.**

```
max |series formula / (dQ_g/dV_g) - 1| over the LF curve = 7.3e-08
V_fb = 0.000 V, C_fb/C_ox = 0.537;  threshold V_t (phi_s = 2phi_f) = 1.074 V;  gamma = 0.264 V^0.5
LF minimum: C/C_ox = 0.138 at V_gb = 0.953 V (phi_s = 0.731 V = 1.75 phi_f)
HF minimum (series C_ox, eps/W_dm): C/C_ox = 0.126;  majority-approx HF at V_gb=3 V: 0.116
deep depletion at V_gb = 3 V: C/C_ox = 0.076, phi_s = 2.58 V, W = 182 nm
```

![MOS Capacitances and C–V: Gate C–V curves: low frequency, high frequency, deep depletion.](../../figures/mos_capacitances_04.png)

**Reading Figure 6.1.**

- The numerical derivative $`dQ_g/dV_{gb}`$ (circles) lies on the series formula to about $`10^{-6}`$. This confirms $`1/C_{gb}=1/C_{ox}+1/C_{si}`$ directly from the definition.
- **Accumulation** ($`V_{gb}<V_{fb}`$): $`C\to C_{ox}`$, approached as $`[1+2\phi_t/|V_{ox}|]^{-1}`$.
- **Flat band:** $`C_{fb}/C_{ox}\approx0.54`$ for this device. It is well below $`C_{ox}`$, because $`L_D=13`$ nm is not small compared with $`t_{ox}\varepsilon_{si}/\varepsilon_{ox}=15`$ nm.
- **Low frequency:** the minimum occurs at $`\phi_s\approx1.75\phi_f`$, *before* $`V_t`$. There $`C_{dep}`$ has fallen but $`C_{inv}`$ has not yet risen. The sharp recovery to $`C_{ox}`$ in the notes' sketch is the low-frequency curve.
- **High frequency:** the curve flattens because $`\phi_s`$, and hence $`W`$, is pinned (b). It settles slightly *below* $`[1/C_{ox}+W_{dm}/\varepsilon_{si}]^{-1}`$ (0.116 vs 0.126 of $`C_{ox}`$), since $`\phi_s`$ pins a few $`\phi_t`$ above $`2\phi_f`$, making $`W`$ a little larger than $`W_{dm}`$.
- **Deep depletion:** $`\phi_s`$ is not pinned and keeps rising (b), so $`W`$ grows and $`C`$ keeps falling. This is a non-equilibrium state that decays as thermal generation builds the inversion layer.

## Accumulation and strong inversion: the symmetry in the notes

The notes find the *same* formula, $`C_{gb}/C_{ox}=[1+2\phi_t/|V_{ox}|]^{-1}`$, in accumulation and in strong inversion. We test it on the exact low-frequency curve as a function of the oxide drop $`|V_{ox}|=|V_{gb}-V_{fb}-\phi_s|`$.

In inversion, part of $`V_{ox}`$ supports the fixed depletion charge $`Q_{dm}`$, so the formula should be least accurate just above threshold.

**Computed output.**

```
|V_ox| = 0.2 V: notes 0.7946  exact acc. 0.8161  exact inv. 0.7692
|V_ox| = 0.5 V: notes 0.9063  exact acc. 0.9092  exact inv. 0.8787
|V_ox| = 1.0 V: notes 0.9508  exact acc. 0.9514  exact inv. 0.9476
|V_ox| = 2.0 V: notes 0.9748  exact acc. 0.9749  exact inv. 0.9744
```

![MOS Capacitances and C–V: Accumulation and strong inversion: the symmetry in the notes.](../../figures/mos_capacitances_05.png)

**Reading Figure 7.1.**

- **Accumulation** follows the notes' formula almost exactly, because there is no fixed charge to account for.
- **Strong inversion** follows the same curve once $`|V_{ox}|`$ is large: within 0.5% at 1 V. Close to threshold the plain formula is optimistic, by 3% at $`|V_{ox}|=0.5`$ V. Part of the oxide drop supports the fixed depletion charge ($`|Q_{dm}|=qN_aW_{dm}\approx0.17`$ $`\mu`$C/cm$`^{2}`$ here, i.e. $`|Q_{dm}|/C_{ox}\approx0.24`$ V), and moderate inversion has not fully ended. Simply replacing $`|V_{ox}|`$ with $`|Q_{inv}|/C_{ox}`$ overcorrects. Near threshold only the exact $`C_{si}`$ is reliable.
- **(b)** In both regimes $`1/C_{si}`$ acts as extra series dielectric of thickness $`\varepsilon_{ox}/C_{si}`$. That is a few tenths of a nanometre at 1 V. In a 1–2 nm modern gate stack this is significant; the quantum-mechanical inversion-layer centroid adds to it. It is one reason the "electrical" oxide thickness exceeds the physical one.

## Design charts: doping and oxide thickness

How do $`N_a`$ and $`t_{ox}`$ shape the C–V curve, and what does $`C_{min}/C_{ox}`$ tell us? Inverting the high-frequency minimum is the standard way to extract substrate doping from a measured C–V curve:

```math
\frac{C_{min}^{HF}}{C_{ox}}=\frac{1}{1+\dfrac{\varepsilon_{ox}}{\varepsilon_{si}}\dfrac{W_{dm}(N_a)}{t_{ox}}}.
```

**Computed output.**

```
measured C_min/C_ox = 0.1263 with t_ox = 5 nm  ->  extracted N_a = 1.0000e+17 cm^-3
```

![MOS Capacitances and C–V: Design charts: doping and oxide thickness.](../../figures/mos_capacitances_06.png)

**Reading Figure 8.1.**

- **(a)** Heavier doping makes the valley *shallower*: both the LF and HF minima rise because $`W_{dm}`$ shrinks. It also widens the valley in voltage and shifts $`V_t`$ strongly to the right, since $`|Q_{dm}|/C_{ox}`$ grows.
- **(b)** A thinner oxide raises $`C_{ox}`$, so the silicon capacitance in series becomes relatively more important. The *normalised* valley gets deeper, while the transitions crowd into a smaller voltage range ($`V_t`$ falls, since $`|Q_{dm}|/C_{ox}`$ shrinks).
- **(c)** The chart is monotonic in $`N_a`$, so a single measured $`C_{min}/C_{ox}`$ plus a known $`t_{ox}`$ (from $`C_{ox}`$ in accumulation) gives the doping. The inversion recovers the true $`10^{17}`$ cm$`^{-3}`$.

## Corrections and remarks on the notes

| # | Location in notes | As written | Issue | Correct form |
|---|---|---|---|---|
| 1 | p.1 | (repeat of the electrostatics page) | Correct; derived and verified in Chapter 11 (Exact MOS Electrostatics) | — |
| 2 | Depletion, p.2 | $`Q_{si}\approx-\sqrt{2\varepsilon qN_a\phi_s}`$ | Drops the $`-1`$ ($`-\phi_t`$) term; a few % error at small $`\phi_s`$ | $`-\sqrt{2\varepsilon qN_a(\phi_s-\phi_t)}`$ |
| 3 | Weak inversion, p.3 | Taylor-expands $`e^{(\phi_s-2\phi_f)/\phi_t}`$ to 2nd order | Valid only within $`\sim\phi_t`$ of $`2\phi_f`$; 3$`\times`$ error at $`\phi_f`$ | Depletion formula holds; inversion charge $`-\frac{K}{2\sqrt{\phi_s/\phi_t-1}}e^{(\phi_s-2\phi_f)/\phi_t}`$ |
| 4 | Weak inversion $`C_{si}`$, p.3 | $`\sqrt{2\varepsilon qN_a/\phi_t}\,[2+(\phi_s-2\phi_f)/2\phi_t]`$ | Missing chain-rule factor $`1/(2\sqrt g)`$ (10–50$`\times`$ too large; bracket crosses zero at $`2\phi_f-4\phi_t`$); stray minus sign; $`4\phi_t^2`$ vs $`2\phi_t^2`$ inconsistency | $`C_{si}=Kg'/(2\sqrt g)`$ |
| 5 | Onset of moderate inv., p.3 | $`C_{dep,max}=\sqrt{2\varepsilon qN_a(2\phi_f)/\phi_t}`$ | Not dimensionally a capacitance; ~10$`\times`$ too large numerically | $`C_{dep,max}=\varepsilon_{si}/W_{dm}`$; $`C_{si}(2\phi_f)=2\varepsilon_{si}/W_{dm}`$ |
| 6 | Circled formula | $`1/C_{gb,min}=1/C_{ox}+1/C_{dep,max}`$ | Correct as the **high-frequency** minimum; the LF minimum is shallower and occurs at $`\phi_s\approx1.75\phi_f`$ | — |
| 7 | Moderate inversion, p.3 | Electron term "dominates"; Taylor-expands $`e^{\phi_s/\phi_t}`$ ($`\phi_s/\phi_t\approx32`$) | Both terms comparable by definition; result ~$`10^{6}`$ $`\times`$ too small | Keep full $`[\phi_s/\phi_t-1+E]^{1/2}`$; $`Q_{inv}`$ by square-root difference |
| 8 | Region boundary | $`2\phi_f+(3\text{–}4)\phi_t`$ | Correct; it equals $`\phi_t\ln(2\phi_f/\phi_t)`$ | — |
| 9 | Strong inversion, p.3 | $`1/C_{gb}=\frac{1}{C_{ox}}[1+2\phi_t/|V_{ox}|]`$ | Correct asymptotically; within 0.5% for $`|V_{ox}|\gtrsim1`$ V, but optimistic just above threshold (3% at 0.5 V) because $`V_{ox}`$ also supports $`Q_{dm}`$ | — |
| 10 | C–V sketch, p.2 | Minimum drawn at $`V_t`$, sharp rise | Sketch is the LF curve; its minimum lies before $`V_t`$; HF curve stays at $`C_{min}`$ | Figure 6.1 |
| 11 | C–V sketch, p.2 | $`V_{fb}`$ axis labelled "$`-V_{fb}`$" | $`V_{fb}`$ itself is usually negative for n$`^{+}`$-poly on p-Si, so the point lies at $`V_{gb}=V_{fb}`$ | — |

The accumulation, flat-band, depletion, threshold-charge and strong-inversion derivations are correct, as is the overall structure (series $`C_{ox}`$, parallel $`C_{dep}+C_{inv}`$).

## Conclusions

1. The gate capacitance is $`C_{ox}`$ in series with $`C_{si}=C_{dep}+C_{inv}`$. The exact $`C_{si}=Kg'/(2\sqrt g)`$ follows from the first-integral charge in one line, and it reproduces $`dQ_g/dV_{gb}`$ to about $`10^{-6}`$.
2. Regionally, $`C_{si}`$ equals $`|Q|/2\phi_t`$ for an exponential carrier sheet (accumulation, strong inversion), $`\varepsilon_{si}/L_D`$ at flat band, and $`\varepsilon_{si}/W_{dep}`$ in depletion. At threshold it is exactly $`2\varepsilon_{si}/W_{dm}`$, with depletion and inversion contributing equally.
3. Weak inversion is electrostatically still depletion; the small electron charge is $`\propto e^{\phi_s/\phi_t}`$ (subthreshold conduction). Moderate inversion spans $`\phi_t\ln(2\phi_f/\phi_t)\approx3.5\phi_t`$ above $`2\phi_f`$, where neither charge dominates. The notes' Taylor-series formulas for these regions are invalid and have been replaced.
4. The LF minimum occurs before threshold; the HF minimum $`[1/C_{ox}+W_{dm}/\varepsilon_{si}]^{-1}`$ gives the doping; deep depletion drops below it.
5. Accumulation and strong inversion obey the same $`[1+2\phi_t/|V_{ox}|]^{-1}`$ law, accurate in inversion once the fixed depletion charge is excluded.

**Possible extensions:** interface-trap capacitance $`C_{it}`$ in parallel with $`C_{si}`$ (Terman/high–low method); frequency dispersion from minority-carrier generation (equivalent-circuit model); poly-silicon gate depletion as a third series capacitor; quantum-mechanical inversion-layer correction; Zerbst analysis of deep-depletion recovery.
