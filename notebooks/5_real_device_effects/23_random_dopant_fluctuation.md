# Random Dopant Fluctuation: Why Two Identical Transistors Have Different Threshold Voltages

**Abstract.** Doping is not a smooth background: a $`100\times100`$ nm gate has only a few hundred dopant atoms under it, at random places. In this notebook we:

1. Count the atoms. Their number is Poisson distributed, so its spread is $`\sqrt{\bar n}`$.
2. Derive the shift of $`V_t`$ caused by one atom at depth $`y`$ from the depletion approximation:

```math
\Delta V_t=\frac{q}{C_{ox}WL}\Big(1-\frac{y}{W_d}\Big)
```

3. Add up all atoms, which gives the standard result

```math
\sigma(V_t)=\frac{q}{C_{ox}}\sqrt{\frac{N_AW_d}{3WL}}
```

and check it with random devices.
4. Replace the depletion approximation by the 2D drift-diffusion device: the **impedance field method**, one adjoint solve for the effect of an atom at every place. We verify it against devices solved again with an added charge.
5. Show the consequences: which atoms matter, the scaling with gate area (Pelgrom's law), the design levers, matched pairs and off-current.

**Builds on:** Chapter 10 (MOS Capacitor) ($`V_t`$ and depletion charge), Chapter 16 (Subthreshold Conduction) (barrier-controlled current, swing), Chapter 19 (Short-Channel Effects) (2D electrostatics).

## Setup

| Symbol | Value | Meaning |
|---|---|---|
| $`L=W`$ | 100 nm | gate length and width |
| $`t_{ox}`$ | 2 nm | SiO₂ gate oxide |
| $`N_A`$ | 10¹⁸ cm⁻³ | body doping |
| $`T`$ | 300 K | temperature |

At threshold the surface potential is $`2\phi_f`$, so the depletion depth is $`W_d=\sqrt{4\varepsilon_{Si}\phi_f/(qN_A)}`$.

**Computed output.**

```
Cox = 1.73 uF/cm^2, 2 phi_f = 0.952 V, Wd = 35.1 nm
atoms in the depletion layer: 351 +- 19  (5.3 %)
```

## Counting atoms: the Poisson distribution

Every dopant lands independently of the others. Divide the wafer into $`M`$ tiny volumes, each holding an atom with probability $`p\ll1`$. The number in a volume with $`\bar n=Mp`$ is binomial, and for $`M\to\infty`$ it becomes Poisson:

```math
P(n)=\frac{\bar n^{\,n}e^{-\bar n}}{n!},\qquad \langle n\rangle=\bar n,\qquad \sigma^2(n)=Mp(1-p)\to\bar n .
```

**The relative spread is $`1/\sqrt{\bar n}`$.** It is large when the device is small. Two volumes that do not overlap have independent counts; section 4 needs this.

![Random Dopant Fluctuation: Counting atoms: one random device, and the spread of the count for three gate sizes.](../../figures/random_dopants_01.png)

## How one atom shifts $`V_t`$

**Threshold condition.** The surface potential is held at $`2\phi_f`$ and the gate balances the depletion charge:

```math
V_t=V_{FB}+2\phi_f+\frac{Q_d}{C_{ox}},\qquad Q_d=qN_AW_d\quad\text{(per area)}.
```

**Add a thin sheet** of $`\delta N`$ more acceptors per area at depth $`y<W_d`$. Integrating Poisson's equation twice, the surface potential of a charge sheet at depth $`y`$ is (charge) $`\times\,y/\varepsilon_{Si}`$. The total must stay $`2\phi_f`$, so the depletion edge moves:

```math
\frac{qN_AW_d^2}{2\varepsilon_{Si}}+\frac{q\,\delta N\,y}{\varepsilon_{Si}}=2\phi_f
\;\Rightarrow\;N_AW_d\,\delta W_d=-y\,\delta N .
```

**The gate charge changes by** the sheet itself minus the part given back at the depletion edge:

```math
\delta Q_d=q\,\delta N+qN_A\,\delta W_d=q\,\delta N\Big(1-\frac y{W_d}\Big).
```

**One atom** in a gate area $`WL`$ is $`\delta N=1/(WL)`$:

```math
\boxed{\;s(y)=\frac{q}{C_{ox}WL}\Big(1-\frac{y}{W_d}\Big)\;}
```

**Physical meaning.** An atom at the surface counts fully. One at the depletion edge only replaces an atom that would have been uncovered there anyway, so it has no effect.

We check the linear result against the exact solution of the first equation for a finite sheet.

**Computed output.**

```
one atom at the surface: 0.928 mV
 y/Wd   linear (mV)   exact (mV)
 0.00      0.9280      0.9280
 0.25      0.6960      0.6959
 0.50      0.4640      0.4636
 0.75      0.2320      0.2312
```

## Adding up all atoms: $`\sigma(V_t)`$

Split the depletion layer into slices $`dy`$. The count in each slice has the variance $`N_AWL\,dy`$ and is independent of the others, so the **variances** add, each weighted with $`s^2`$:

```math
\sigma^2(V_t)=\int_0^{W_d}s^2(y)\,N_AWL\,dy=\Big(\frac{q}{C_{ox}WL}\Big)^2N_AWL\underbrace{\int_0^{W_d}\Big(1-\frac y{W_d}\Big)^2dy}_{W_d/3}
```

```math
\boxed{\;\sigma(V_t)=\frac{q}{C_{ox}}\sqrt{\frac{N_AW_d}{3WL}}\;}
```

**The factor 1/3** is the depth weighting. Without it ("all atoms count fully") the result would be $`\sqrt3`$ times larger.

**Scaling.** $`W_d\propto N_A^{-1/2}`$, so $`\sigma(V_t)\propto t_{ox}\,N_A^{1/4}/\sqrt{WL}`$. A fit to 3D atomistic simulations (Asenov, IEEE TED 45, 2505, 1998) has a somewhat stronger dependence on doping:

```math
\sigma(V_t)=3.19\times10^{-8}\,\frac{t_{ox}N_A^{0.4}}{\sqrt{L_{eff}W_{eff}}}\ \text{V}\qquad(\text{cm, cm}^{-3}).
```



**Computed output.**

```
formula            : 10.04 mV
20000 random devices: 10.11 mV
3D fit (Asenov)    : 10.11 mV
```

## The real device: the impedance field method

The formula assumes that every atom under the gate matters equally, wherever it is along the channel. In a short channel that is not true: the current is set at the top of the source–drain barrier (chapter 19). So we need $`s(x,y)`$ of the 2D device.

**Brute force** would add one atom at each place and solve the device again: thousands of simulations. There is a better way.

**Linearize.** Write all discrete equations (Poisson and electron continuity) as $`\mathbf R(\mathbf u,\mathbf N)=0`$, with the unknowns $`\mathbf u=(\psi,\phi_n)`$ at every node. A small change of the dopant charge $`\delta\mathbf N`$ gives

```math
\underbrace{\frac{\partial\mathbf R}{\partial\mathbf u}}_{J}\,\delta\mathbf u+\delta\mathbf R=0\;\Rightarrow\;\delta I=\frac{\partial I}{\partial\mathbf u}\cdot\delta\mathbf u=-\frac{\partial I}{\partial\mathbf u}\,J^{-1}\,\delta\mathbf R .
```

**The adjoint trick.** Do not solve for $`\delta\mathbf u`$ (one solve per atom position). Group the product the other way:

```math
\boxed{\;\delta I=-\boldsymbol\lambda\cdot\delta\mathbf R,\qquad J^T\boldsymbol\lambda=\frac{\partial I}{\partial\mathbf u}\;}
```

$`\boldsymbol\lambda`$ is **one** linear solve and holds the answer for *every* position. An acceptor at node $`k`$ changes only the Poisson equation of that node, by $`\delta R_k=-q/W`$ (the 2D cross-section spreads the atom along the width).

**From current to $`V_t`$.** With $`V_t`$ defined at a constant current, a change $`\delta I`$ at fixed $`V_{GS}`$ is undone by $`\delta V_{GS}=-\delta I/g_m`$, so $`s_k=-\delta I_k/g_m`$. Then, with $`\bar n_k`$ the mean number of atoms in cell $`k`$:

```math
\sigma^2(V_t)=\sum_k s_k^2\,\bar n_k,\qquad \bar n_k=(N_D+N_A)_k\,\Delta x\,\Delta y\,W .
```

This is what `pmmd.rdf` does. First the check: adjoint against devices solved again with a little more charge.

**Computed output.**

```
V_t = 0.1104 V at V_DS = 1 V
  x (nm)  y (nm)   adjoint (mV)   solved again (mV)
     50     0.0       2.6933          2.6935
     50     5.0       2.2170          2.2171
     50    20.0       0.8942          0.8943
     20     2.0       0.6601          0.6600
```

## Which atoms matter

The map shows $`s(x,y)`$ for $`V_{DS}=1`$ V, next to the depth profile $`1-y/W_d`$ of section 3.

![Random Dopant Fluctuation: The V_t shift caused by one dopant at every place, and its weight against depth.](../../figures/random_dopants_02.png)

**Computed output.**

```
largest shift: 3.00 mV per atom at x = 46 nm (uniform formula: 0.93 mV everywhere)
sigma(V_t) = 15.03 mV; half of the variance from the top 6.2 nm
```

**Reading the map.** In subthreshold $`I_D\propto1/\int e^{-\psi_s/\phi_t}dx`$: only the region within about $`\phi_t`$ of the barrier top counts. An atom there shifts $`V_t`$ about three times more than the average value of the formula. An atom near the source or drain does almost nothing.

**Why that raises $`\sigma`$.** The *sum* of all shifts is fixed (it is what a uniform change of doping does), but the variance is a sum of *squares*. Concentrating the same total on fewer atoms makes the squares, and $`\sigma`$, larger. This is the same as saying that the effective gate area is smaller than $`WL`$.

## Is a linear method good enough?

One atom is a small change, but all together shift $`V_t`$ by tens of mV. We draw random devices, solve each of them in full, and compare with $`\sum_ks_k(n_k-\bar n_k)`$.

![Random Dopant Fluctuation: Random devices solved in full against the linear sum.](../../figures/random_dopants_03.png)

**Computed output.**

```
30 devices: sigma linear 17.2 mV, in full 17.5 mV, correlation 0.989, mean of full - linear +2.3 mV
```

**The linear sum holds**, except for a rare device well above the line. There, several atoms happen to sit together at the top of the barrier. In this 2D cross-section each atom is a line of charge across the whole width, so the cluster blocks the entire current; in 3D the current would flow around it. The linear sum does not have this artefact, which also raises the mean by about 2 mV.

## Gate area: Pelgrom's law

Every formula above gives $`\sigma\propto1/\sqrt{WL}`$. Designers write it with one number per technology:

```math
\sigma(V_t)=\frac{A_{V_T}}{\sqrt{WL}},\qquad \sigma(\Delta V_t)=\sqrt2\,\frac{A_{V_T}}{\sqrt{WL}}\ \text{(two matched transistors)}.
```

(Many papers include the $`\sqrt2`$ in $`A_{V_T}`$; always check.)

The width scaling is exact here. The length scaling is not: at the same area, a short channel is worse, because of section 6.

![Random Dopant Fluctuation: Spread of V_t against gate size: 2D device and the long-channel formula.](../../figures/random_dopants_04.png)

**Computed output.**

```
  L=W (nm)   2D (mV)   formula (mV)   ratio   A_VT (mV um)
      60      22.68        16.73      1.36       1.36
     100      13.95        10.04      1.39       1.39
     200       6.39         5.02      1.27       1.28
     500       2.32         2.01      1.16       1.16
```

## Design levers

**Oxide.** $`\sigma\propto t_{ox}`$ (EOT): the same charge moves $`V_t`$ less when $`C_{ox}`$ is large.

**Doping.** Lighter doping helps, but short-channel effects need it. This conflict is a main reason for FinFETs and nanosheets, whose channels are undoped (chapter 22).

**Undoped surface layer.** The atoms near the surface weigh most, so remove those. With no doping down to depth $`d`$ and $`N_A`$ below, holding $`2\phi_f`$ gives $`W_d'=\sqrt{W_d^2+d^2}`$ and

```math
\sigma^2(V_t)=\frac{q^2N_A}{C_{ox}^2WL}\int_d^{W_d'}\Big(1-\frac{y}{W_d'}\Big)^2dy
\;\Rightarrow\;\sigma(V_t)=\frac{q}{C_{ox}}\sqrt{\frac{N_AW_d'}{3WL}}\Big(1-\frac{d}{W_d'}\Big)^{3/2}.
```



![Random Dopant Fluctuation: Design levers: oxide thickness, body doping and an undoped surface layer.](../../figures/random_dopants_05.png)

**Computed output.**

```
2D: sigma ~ N^0.25 between 5e17 and 4e18
undoped 5 / 10 / 20 nm: sigma x 0.80, 0.63, 0.38
```

## What the circuit sees

**Off-current.** In subthreshold $`I_{off}\propto10^{-V_t/SS}`$. A Gaussian $`V_t`$ makes $`\ln I_{off}`$ Gaussian, with $`\sigma_{\ln}=\ln10\;\sigma(V_t)/SS`$. The *mean* leakage of a chip is then higher than that of the typical device:

```math
\langle I_{off}\rangle=I_{off,typ}\;e^{\sigma_{\ln}^2/2}.
```

**Many transistors.** With $`10^6`$ devices, the worst is about $`4.9\,\sigma`$ from the mean. This is why SRAM cells, which use the smallest transistors in the largest number, are limited by RDF.

**Computed output.**

```
SS = 72.9 mV/dec
  L=W (nm)   sigma (mV)   I_off 1-sigma factor   mean/typical I_off   worst of 1e6 (mV)
      60        22.7              2.05                  1.29                  111
     100        13.9              1.55                  1.10                   68
     200         6.4              1.22                  1.02                   31
```

## Limits of this model

- **2D cross-section.** An atom is a line of charge along the width. In 3D the current passes *between* the atoms, which lowers the mean $`V_t`$ and changes the spread somewhat.
- **Charge smoothing.** Classical drift-diffusion lets carriers fall into the sharp potential of a single atom; quantum corrections (`--quantum`) smooth it in depth only.
- **Only dopants.** Metal-gate grains, line-edge roughness and oxide charges add their own variance: $`\sigma^2_{total}=\sum_i\sigma_i^2`$. In undoped FinFETs they dominate.
- **Mobility.** The random number of dopants also changes the impurity scattering; this is neglected.

## Conclusions

1. The number of dopants is Poisson distributed: a $`100\times100`$ nm gate at 10¹⁸ cm⁻³ has about 350 of them in the depletion layer, $`\pm5\,\%`$.
2. One atom at depth $`y`$ shifts $`V_t`$ by $`(q/C_{ox}WL)(1-y/W_d)`$. Adding the variances gives $`\sigma(V_t)=(q/C_{ox})\sqrt{N_AW_d/3WL}`$, about 10 mV here.
3. In the 2D device the atoms near the top of the barrier matter most, so $`\sigma`$ is larger than the formula: about 14–15 mV at $`L=100`$ nm. The ratio falls towards 1 for long channels.
4. The adjoint (impedance field) method gives the effect of an atom at every place from one linear solve, and agrees with devices solved in full.
5. $`\sigma\propto\mathrm{EOT}/\sqrt{WL}`$. The levers are a thinner EOT, a lightly doped surface, a larger area, or no channel doping at all (FinFET, nanosheet).

**Try it:** `pmmd rdf --show`, `pmmd rdf --lengths 60nm,200nm --show`, `pmmd rdf --direct 20 --show`.

**Possible extensions:** gate work-function grains, line-edge roughness, static noise margin of an SRAM cell, 3D atomistic simulation.
