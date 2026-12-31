# Process Variation: Why No Two Transistors Are Equal, and What a Circuit Notices

**Abstract.** A chip holds billions of transistors drawn with the same mask, and no two are equal. In this notebook we:

1. Derive how small variations of $`L`$, $`t_{ox}`$, $`N_A`$ and $`\phi_m`$ add up in $`V_t`$, and test it against random devices.
2. Separate **global** variation (the whole chip shifts) from **local** variation (neighbours differ).
3. Derive **Pelgrom's law**, $`\sigma(V_t)=A_{VT}/\sqrt{WL}`$, from one idea: the average of something random over a finite area.
4. Apply it to the **metal grains** of the gate. The gate does not count evenly: we derive which part of it sets $`V_t`$.
5. Apply it to the **roughness of the gate edges**, and add the random dopants of chapter 23.
6. Follow the spread into the **inverter** of chapter 31: switching voltage, noise margins and delay.
7. Ask how many $`\sigma`$ a chip must survive.

**Builds on:** Chapter 16 (Subthreshold Conduction), Chapter 19 (Short-Channel Effects), Chapter 23 (Random Dopant Fluctuation), Chapter 31 (The CMOS Inverter).

## Setup

The device has $`L=60`$ nm, $`t_{ox}=2`$ nm, $`N_A=10^{18}`$ cm⁻³ and a TiN gate ($`\phi_m=4.65`$ eV). $`V_t`$ is the gate voltage where $`I_D=0.1`$ µA/µm at $`V_{DS}=1`$ V.

**Computed output.**

```
V_t = 0.5508 V
```

## How small variations add up

Let $`V_t`$ depend on parameters $`p_1,p_2,\dots`$ (length, oxide, doping, work function), each with a small random deviation $`\delta_i`$ of mean 0 and spread $`\sigma_i`$. Expand around the nominal device:

```math
V_t=V_{t0}+\sum_i\frac{\partial V_t}{\partial p_i}\delta_i+\frac12\sum_{i,j}\frac{\partial^2V_t}{\partial p_i\partial p_j}\delta_i\delta_j+\dots
```

**Variance.** Square the first-order term and take the mean. If the parameters are independent, $`\langle\delta_i\delta_j\rangle=0`$ for $`i\ne j`$, and all mixed terms vanish:

```math
\boxed{\;\sigma^2(V_t)=\sum_i\Big(\frac{\partial V_t}{\partial p_i}\,\sigma_i\Big)^2\;}
```

Squares add, so the largest contribution dominates. Halving a contribution that is one third of the largest changes the total by only 4 %.

**Mean.** The first-order term averages to zero, the second does not:

```math
\langle V_t\rangle-V_{t0}=\frac12\sum_i\frac{\partial^2V_t}{\partial p_i^2}\sigma_i^2 .
```

The *average* device is not the *nominal* one. For $`L`$ the curvature is negative ($`V_t`$ roll-off), so the mean lies lower.

**Test.** We take $`\sigma_L=3\,\%`$, $`\sigma_{tox}=2\,\%`$, $`\sigma_N=5\,\%`$, $`\sigma_\phi=20`$ mV. The derivatives come from devices at $`\pm1\sigma`$; then we solve 40 random devices in full.

![Process Variation: Threshold voltage of 40 random devices, predicted from four derivatives and solved in full.](../../figures/variation_01.png)

**Computed output.**

```
parameter   change of V_t per sigma   share of the variance
  L               14.03 mV                   27 %
  tox              2.27 mV                    1 %
  Na              11.62 mV                   18 %
  phi_m           20.00 mV                   54 %
together: 27.1 mV;  40 random devices 28.7 mV (+-11 %);  Taylor series for the same 40: 28.6 mV
mean shift from the curvature: -0.74 mV
```

## Global and local variation

Write the deviation of transistor $`k`$ as $`\delta_k=G+\ell_k`$. $`G`$ is common to all transistors of the chip (the lithography dose, the oxidation temperature); $`\ell_k`$ is its own.

- One transistor against its design value: $`\sigma^2=\sigma_G^2+\sigma_\ell^2`$.
- Two neighbours against each other: $`\delta_1-\delta_2=\ell_1-\ell_2`$. The global part cancels:

```math
\boxed{\;\sigma(\Delta V_t)=\sqrt2\,\sigma_\ell\;}
```

This is why analog designers use *pairs*: a current mirror or a differential pair feels only the local part.

- A path of $`M`$ gates in series: the global part shifts every gate alike and adds $`M`$ times, the local parts add as squares. The relative spread of the path delay is

```math
\frac{\sigma(t)}{t}=\sqrt{\sigma_G'^2+\frac{\sigma_\ell'^2}{M}} .
```

Long paths average the local variation away; short paths and memory cells do not.

The rest of this chapter is about the local part, because it can be *calculated* from the device.

## The average of something random: Pelgrom's law

Every local source has the same structure. Some quantity $`f(x)`$ varies randomly along the device, with spread $`\sigma_f`$ and a **correlation function** $`r(s)`$: how similar two points a distance $`s`$ apart are ($`r(0)=1`$, $`r(\infty)=0`$). The transistor sees the mean over a length $`X`$:

```math
\bar f=\frac1X\int_0^Xf\,dx .
```

**Its variance.** Square it, and take the mean inside:

```math
\sigma^2(\bar f)=\frac1{X^2}\int_0^X\!\!\int_0^X\langle\delta f(x)\,\delta f(x')\rangle\,dx\,dx'=\frac{\sigma_f^2}{X^2}\int_0^X\!\!\int_0^Xr(|x-x'|)\,dx\,dx' .
```

The integrand depends only on $`s=|x-x'|`$. In the square $`X\times X`$ the two strips with a distance between $`s`$ and $`s+ds`$ have the area $`2(X-s)\,ds`$. So

```math
\boxed{\;\sigma^2(\bar f)=\sigma_f^2\,v(X),\qquad v(X)=\frac2{X^2}\int_0^X(X-s)\,r(s)\,ds\;}
```

**Long lengths.** If $`X`$ is much larger than the range of $`r`$, the term $`s`$ in $`(X-s)`$ is negligible and

```math
v\to\frac{\ell}{X},\qquad\ell=2\int_0^\infty r\,ds .
```

The device behaves like $`X/\ell`$ independent pieces.

**Two directions.** For a gate of $`L\times W`$ the two factors multiply, and

```math
\sigma(V_t)=\sigma_f\sqrt{\frac{\ell_x\ell_z}{WL}}\equiv\boxed{\;\frac{A_{VT}}{\sqrt{WL}}\;}
```

This is **Pelgrom's law** (1989). It needs nothing about the source except that its range is short against the device. $`A_{VT}`$ describes a technology, in mV·µm.

**Two correlation functions we need:**

*Grains* of size $`G`$ at a random position. Two points a distance $`s`$ apart lie in the same grain with the probability $`1-s/G`$ (a boundary falls between them with probability $`s/G`$). So $`r=1-s/G`$ up to $`s=G`$, then 0. With $`u=X/G`$, for $`u\ge1`$:

```math
v=\frac2{X^2}\int_0^G(X-s)\Big(1-\frac sG\Big)ds=\frac2{X^2}\Big[\frac{XG}2-\frac{G^2}6\Big]=\frac1u-\frac1{3u^2},
```

and for $`u\le1`$ the integral stops at $`X`$: $`v=\frac2{X^2}\big[\frac{X^2}2-\frac{X^3}{6G}\big]=1-\frac u3`$. Both give $`2/3`$ at $`u=1`$.

*Edge roughness* with $`r=e^{-s/\Lambda}`$. With $`u=X/\Lambda`$:

```math
v=\frac2{X^2}\Big[X\Lambda-\Lambda^2(1-e^{-X/\Lambda})\Big]=\frac2u-\frac2{u^2}\big(1-e^{-u}\big).
```

We test both by drawing random profiles and averaging them.

![Process Variation: Variance of an average against its length: theory, and random profiles.](../../figures/variation_02.png)

**Computed output.**

```
u               0.1     0.3       1       3      10      30
grains       0.9667  0.9000  0.6667  0.2963  0.0967  0.0330
  drawn      0.9648  0.8896  0.6779  0.2819  0.0973  0.0326
edge         0.9675  0.9071  0.7358  0.4555  0.1800
  drawn      0.9434  0.9274  0.7636  0.4525  0.1730
```

## Metal grains: which part of the gate counts?

A metal gate consists of small crystals. The work function depends on which crystal face touches the oxide. For TiN, two faces occur: about 60 % of the grains have 4.6 eV and 40 % have 4.4 eV (Dadgour et al., 2010). The spread of one grain is that of a coin with unequal sides,

```math
\sigma_\phi=\sqrt{p(1-p)}\,\Delta\phi=\sqrt{0.6\times0.4}\times200\ \text{mV}=98\ \text{mV}.
```

If every point of the gate counted equally, section 4 would give $`\sigma(V_t)=\sigma_\phi\sqrt{v(L/G)\,v(W/G)}`$. But along the channel they do not count equally.

**The weight.** Let the work function vary along the channel, $`\phi_m(x)=\bar\phi+\delta\phi(x)`$. For small $`\delta\phi`$ the shift of $`V_t`$ is linear in it:

```math
\delta V_t=\int w(x)\,\delta\phi(x)\,dx,\qquad\int w\,dx=1 .
```

The integral of $`w`$ is 1, since a constant $`\delta\phi`$ is the same as a shift of $`V_{GS}`$. We can derive the shape of $`w`$ in two steps.

*Step 1: from the gate to the surface potential.* In a short channel the surface potential follows the quasi-2D equation of chapter 19,

```math
\lambda^2\frac{d^2\psi_s}{dx^2}-\psi_s=-\psi_{long}(x),\qquad\lambda=\sqrt{\frac{\varepsilon_{Si}}{\varepsilon_{ox}}t_{ox}W_d} .
```

A change of $`\phi_m`$ at $`x'`$ is a point source on the right side, and the source and drain junctions hold the potential fixed at both ends, $`\delta\psi_s(0)=\delta\psi_s(L)=0`$. So we need the function $`g(x,x')`$ with

```math
g-\lambda^2\frac{d^2g}{dx^2}=\delta(x-x'),\qquad g(0,x')=g(L,x')=0 .
```

Away from $`x'`$ the solutions are $`\sinh`$ functions. The one that vanishes at 0 holds on the left, the one that vanishes at $`L`$ on the right. They must be equal at $`x'`$, and the slope must jump by $`-1/\lambda^2`$ there (integrate the equation across $`x'`$). With $`\sinh a\cosh b+\cosh a\sinh b=\sinh(a+b)`$ this gives

```math
\boxed{\;g(x,x')=\frac{\sinh\frac{x_<}{\lambda}\;\sinh\frac{L-x_>}{\lambda}}{\lambda\,\sinh\frac L\lambda}\;}\qquad x_<=\min(x,x'),\;x_>=\max(x,x').
```

Far from the ends it is $`e^{-|x-x'|/\lambda}/2\lambda`$: the surface feels the gate smeared over $`\pm\lambda`$. Near the ends it is zero.

*Step 2: from the surface potential to the current.* Below threshold the current is limited by the barrier (chapter 16),

```math
I\propto\Big[\int e^{-\psi_s(x)/V_T}dx\Big]^{-1}.
```

Vary $`\psi_s`$ by $`\delta\psi_s`$:

```math
\frac{\delta I}{I}=\frac1{V_T}\int P(x)\,\delta\psi_s(x)\,dx,\qquad P(x)=\frac{e^{-\psi_s(x)/V_T}}{\int e^{-\psi_s/V_T}dx} .
```

$`P`$ is concentrated at the top of the barrier, within about $`V_T`$ of the maximum. Together:

```math
\boxed{\;w(x')\propto\int P(x)\,g(x,x')\,dx\;}
```

**The spread** with a weight follows as in section 4:

```math
\sigma^2(V_t)=\sigma_\phi^2\;v\!\left(\frac WG\right)\iint w(x)\,w(x')\,r(x-x')\,dx\,dx' .
```

**The full calculation.** `pmmd` gets $`w(x)`$ without these approximations, from one linear solve of the adjoint 2D equations (chapter 23): the change of the current for a small change of the potential of each gate node. We compare the two.

![Process Variation: Weight of every part of the gate in the threshold voltage; dotted: a plain average.](../../figures/variation_03.png)

**Computed output.**

```
V_DS = 0.05 V: centre of the weight at 29.6 nm, width (2 sigma) 17.8 nm;  lambda = 14.5 nm
V_DS = 1.00 V: centre of the weight at 24.9 nm, width (2 sigma) 17.4 nm;  lambda = 14.5 nm
```

The simple theory gives the right place and shape: a peak over the barrier, and zero at both ends, where the junctions and not the gate set the surface potential. Its peak is about 1.5 times too wide. The reason is the single length $`\lambda`$: it is an average over the depletion depth, while the surface, close to the gate, also follows changes on a scale of a few $`t_{ox}`$. So for numbers we use the 2D solution. At a high $`V_{DS}`$ the barrier, and with it the weight, moves to the source.

**Consequence.** Fewer grains matter than lie under the gate, so $`\sigma(V_t)`$ is *larger* than the plain average. We check the weight once more by solving the 2D device with random strips of different work function: first a small spread, for which the linear theory must be exact, then the real 98 mV.

![Process Variation: Spread of the threshold voltage against the grain size, L = W = 60 nm; dotted: one grain covers the gate.](../../figures/variation_04.png)

**Computed output.**

```
strips with sigma_phi =   5 mV: sigma(V_t) =   2.68 mV solved in full,   2.69 mV from the weight, correlation 0.9996
strips with sigma_phi =  98 mV: sigma(V_t) =  49.08 mV solved in full,  52.79 mV from the weight, correlation 0.9283

square gate 60 nm x 60 nm, grains of 10 nm:
  every point alike:  sigma(V_t) = 15.4 mV
  with the weight:    sigma(V_t) = 22.4 mV
```

With 98 mV per strip the response is no longer strictly linear: a strip of high work function in the barrier blocks more than one of low work function helps. In a real gate the grains also alternate along the width, which averages; the true value lies near the linear one, but a 3D simulation would be needed to say more.

**The remedy** is a smaller grain, or an amorphous metal with no grains at all.

## Rough gate edges

Resist consists of molecules, so the edge of a line is not straight. Each of the two gate edges wanders by $`\sigma_e`$ (rms) with a correlation length $`\Lambda`$ along the width; typical are $`\sigma_e\approx1`$ nm and $`\Lambda\approx20`$–30 nm.

**Mean length.** The local length is $`L(z)=L+e_2(z)-e_1(z)`$, with two independent edges of variance $`\sigma_e^2`$ each. Averaged over $`W`$:

```math
\boxed{\;\sigma_L^2=2\sigma_e^2\,v\!\left(\frac W\Lambda\right)\;\xrightarrow{W\gg\Lambda}\;\frac{4\sigma_e^2\Lambda}{W}\;}
```

The limit has the factor $`2\Lambda/W`$ of the exponential correlation. A Gaussian correlation $`e^{-s^2/\Lambda^2}`$ would give $`\sqrt\pi\,\Lambda/W`$ instead, 11 % less.

**From $`L`$ to $`V_t`$.** The derivative $`\partial V_t/\partial L`$ is the slope of the $`V_t`$ roll-off. From chapter 19, $`V_t=V_{t,long}-A\,e^{-L/2\lambda'}`$, so

```math
\sigma(V_t)=\frac{V_{t,long}-V_t}{2\lambda'}\,\sigma_L .
```

In a long channel it vanishes, in a short one it grows exponentially. This is why edge roughness, harmless at 100 nm, is a main concern at 20 nm.

![Process Variation: A gate with rough edges, and the threshold voltage and its slope against the gate length.](../../figures/variation_05.png)

**Computed output.**

```
L (nm)  dV_t/dL (mV/nm)  sigma_L (nm)  sigma(V_t) (mV), square gate, sigma_e = 1 nm
   45          25.30           1.09          27.62
   60           7.80           1.02           7.94
   80           3.61           0.94           3.38
  100           1.87           0.87           1.62
  150           0.58           0.75           0.43
  200           0.30           0.66           0.20
```

## All local sources together

The dopants (chapter 23), the grains and the edges are independent, so their variances add. We compute them for square gates ($`W=L`$).

![Process Variation: The three local sources and their sum against the size of a square gate.](../../figures/variation_06.png)

**Computed output.**

```
L = W (nm)   dopants   grains   edges   together (mV)   A_VT (mV um)
     45        48.3     26.4     27.6        61.6           2.77
     60        25.2     22.4      7.9        34.6           2.08
    100        15.0     14.0      1.6        20.6           2.06
    200         6.7      6.1      0.2         9.0           1.81
```

**Reading the figure.** Down to 60 nm, dopants and grains follow Pelgrom's straight line through the origin closely. Then each source leaves it in its own way:

- *Edges* never follow it, because their factor $`\partial V_t/\partial L`$ itself grows.
- *Dopants* rise faster at 45 nm. The channel is close to punch-through, so the current also runs deeper and dopants there count too.
- *Grains* flatten, because the part of the gate that counts is now hardly longer than a grain: $`v(u)`$ is on its way to 1.

A plot that bends upwards for small gates is the sign of short-channel effects in the mismatch.

**Leakage.** Below threshold $`I_{off}\propto10^{-V_t/SS}`$. With a Gaussian $`V_t`$ the logarithm of $`I_{off}`$ is Gaussian with the spread $`s=\ln10\,\sigma(V_t)/SS`$, and the *mean* of such a lognormal quantity is larger than its middle value:

```math
\langle I_{off}\rangle=I_{off}(V_{t0})\,e^{s^2/2}.
```

*Derivation:* $`\langle e^{y}\rangle=\int e^{y}\frac{e^{-y^2/2s^2}}{s\sqrt{2\pi}}dy`$; completing the square, $`y-\frac{y^2}{2s^2}=\frac{s^2}2-\frac{(y-s^2)^2}{2s^2}`$, leaves $`e^{s^2/2}`$. The leakage of a chip is set by its few leaky transistors.

**Computed output.**

```
L = W = 60 nm: sigma(V_t) = 34.6 mV, one sigma in I_off is a factor 2.71
mean leakage / nominal leakage: 1.64 from the formula, 1.65 from 400 000 drawn devices
the leakiest 10 % of the devices carry 39 % of the leakage
```

## What the inverter notices

**Switching voltage.** From chapter 31,

```math
V_M=\frac{V_{tn}+r\,(V_{DD}-|V_{tp}|)}{1+r} .
```

Differentiate: $`\partial V_M/\partial V_{tn}=1/(1+r)`$ and $`\partial V_M/\partial|V_{tp}|=-r/(1+r)`$. The two transistors are independent, so

```math
\boxed{\;\sigma(V_M)=\frac{\sqrt{\sigma_n^2+r^2\sigma_p^2}}{1+r}\;\xrightarrow{r=1}\;\frac{\sqrt{\sigma_n^2+\sigma_p^2}}2\;}
```

Two equal transistors give $`\sigma/\sqrt2`$: the gate averages its two devices.

**Delay.** $`t\propto1/I_{on}`$ and $`\delta I=-g_m\,\delta V_t`$, so

```math
\boxed{\;\frac{\sigma(t)}t=\frac{g_m}{I_{on}}\,\sigma(V_t)\;}
```

Well above threshold $`g_m/I\approx\alpha/(V_{DD}-V_t)`$ is small. Near and below threshold it rises to $`1/(mV_T)\approx30`$ V⁻¹: the same $`\sigma(V_t)`$ that costs a few percent at 1 V makes the delay unpredictable at 0.3 V. **Variation, not function, sets the lowest supply voltage.**

We test both with random inverters. Every transistor gets its own $`\delta V_t`$, which shifts its table by $`\delta V_t`$ along $`V_{GS}`$. Both transistors get $`\sigma=20`$ mV.

![Process Variation: Transfer curves of random inverters, and the spread of the delay against the supply voltage.](../../figures/variation_07.png)

**Computed output.**

```
V_DD = 1 V: sigma(V_M) = 13.9 mV from 400 inverters, 14.1 mV from the formula
noise margins: 424 and 429 mV, sigma 15.7 and 14.6 mV
V_DD (V)                1.0    0.8    0.7    0.6    0.5    0.4    0.3
sigma of ln t (%)       4.7    7.8   10.9   16.9   29.7   48.8   60.0
(g_m/I) sigma (%)       4.9    8.2   11.4   17.5   29.9   49.2   61.4
```

## How many sigma?

The probability that a Gaussian quantity lies more than $`k\sigma`$ away from its mean is

```math
p=\operatorname{erfc}\!\left(\frac k{\sqrt2}\right).
```

A chip with $`N`$ such elements works if *all* are inside: the yield is $`Y=(1-p)^N\approx e^{-Np}`$. For a yield $`Y`$ each element must therefore survive $`k`$ with $`p(k)=-\ln Y/N`$.

**Computed output.**

```
elements N     k for 99 % yield    largest sigma(V_M) for a window of +-100 mV
     1e+00            2.57                        38.8 mV
     1e+03            4.42                        22.6 mV
     1e+06            5.73                        17.5 mV
     1e+09            6.81                        14.7 mV
```

**Design consequence.** For a memory of a billion cells a margin of $`3\sigma`$ is far from enough; it must hold at almost $`7\sigma`$. By Pelgrom's law $`\sigma`$ halves only when the area is made four times larger. That is why memory cells shrink more slowly than logic, and why the channel is no longer doped in a FinFET (chapter 22): it removes the largest source.

## Limits of this model

- **2D cross-section.** Along the width only averages are taken. In 3D the current takes the easiest path between high and low spots, which lowers $`V_t`$ a little and changes the spread.
- **Linear response.** Good for the total; the far tail (6–7 $`\sigma`$) need not be Gaussian.
- **Typical constants.** Grain size, $`\sigma_\phi`$, $`\sigma_e`$ and $`\Lambda`$ depend on the process and have to be measured.
- **Left out:** the thickness and trapped charge of the oxide varying from place to place, and the grains of a poly-silicon gate.
- **The inverter** gets shifted tables; the spread of the slope (SS, mobility) is not in it.

## Conclusions

1. Independent small variations add as squares: $`\sigma^2(V_t)=\sum(\partial V_t/\partial p_i\cdot\sigma_i)^2`$. Curvature shifts the mean.
2. Global variation moves the whole chip, local variation separates neighbours: a pair differs by $`\sqrt2\,\sigma_\ell`$.
3. The average over a length $`X`$ has the variance $`\frac2{X^2}\int(X-s)r(s)ds`$. For large devices this is Pelgrom's law, whatever the source.
4. The gate over the top of the barrier sets $`V_t`$. Fewer grains count than lie under the gate, so their spread is larger than the plain average.
5. Edge roughness acts through the slope of the $`V_t`$ roll-off and explodes in short channels.
6. An inverter averages its two transistors: $`\sigma(V_M)=\sigma/\sqrt2`$. Its delay spreads by $`(g_m/I)\sigma(V_t)`$, which sets the lowest supply voltage.
7. A billion cells need almost $`7\sigma`$.

**Try it:** `pmmd mismatch --gate TiN --show`, `pmmd mismatch --gate TiN --L 60nm --direct 12`, `pmmd variation --gate TiN --vary L=2%,tox=2% --local -n 50 -j 4 --show`, `pmmd inverter --sigma-vt 20mV --show`.

**Possible extensions:** the SRAM cell with random transistors, oxide-thickness roughness, 3D atomistic simulation.
