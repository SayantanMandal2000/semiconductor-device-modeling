# Free Carrier Statistics in Metals and Semiconductors: Derivations, Numerical Verification and Band-Structure Effects

**Abstract.** We combine the free-electron density of states $`g(E)`$ with Fermi–Dirac statistics $`f(E)`$ to derive the carrier densities that underlie all of solid-state electronics. For metals we obtain the Fermi energy $`E_F = \frac{h^2}{2m}\left(\frac{3n}{8\pi}\right)^{2/3}`$, reproduce tabulated values for six metals, and compute the small temperature shift of the chemical potential, comparing it with the Sommerfeld expansion. For non-degenerate semiconductors we derive $`n = N_c e^{-(E_c-E_F)/kT}`$ and $`p = N_v e^{-(E_F-E_v)/kT}`$ step by step, verify the $`\Gamma(3/2)`$ integral and the effective densities of states numerically, map the error of the Boltzmann approximation, and derive the mass-action law $`np=n_i^2`$. Solving the charge-neutrality equation exactly gives the Fermi level of doped silicon as a function of doping and temperature. We then derive the effective mass from the semiclassical equations of motion, show with a tight-binding band why the top of a band behaves as positively charged holes, simulate Bloch oscillations, derive silicon's density-of-states masses from its valley structure, and quantify why optical transitions are vertical in $`k`$, the origin of the direct/indirect band-gap distinction.

**Builds on:** the statistical-mechanics notebook ($`f_{FD}`$) and the density-of-states notebook ($`g(E)`$).

## Theory overview

Every carrier density in this notebook comes from one expression: the number of states at each energy, times the probability that each is occupied, summed over energy:

```math
n = \int g(E)\,f(E)\,dE,\qquad f(E)=\frac{1}{1+e^{(E-E_F)/kT}}.
```

Holes are empty states, so they use the probability of vacancy $`1-f(E)`$:

```math
p = \int g(E)\,\big[1-f(E)\big]\,dE.
```

For free carriers with effective mass $`m^*`$, the 3D density of states measured from a band edge $`E_0`$ is

```math
g(E) = 4\pi\left(\frac{2m^*}{h^2}\right)^{3/2}\sqrt{|E-E_0|}.
```

Two regimes follow, and the notes treat each:

| Regime | Where $`E_F`$ is | Approximation for $`f`$ | Result |
|---|---|---|---|
| **Metal** (degenerate) | deep inside the band, $`E_F - E_c \gg kT`$ | step function: $`f=1`$ below $`E_F`$, $`0`$ above | $`E_F \propto n^{2/3}`$ |
| **Non-degenerate semiconductor** | in the gap, $`\ge 3kT`$ from both edges | Boltzmann tail: $`f\approx e^{-(E-E_F)/kT}`$ | $`n = N_c e^{-(E_c-E_F)/kT}`$ |

The second half of the notes explains the parameter $`m^*`$ that enters $`g(E)`$: it is set by the curvature of the real band structure, and that same band structure decides whether a material emits light efficiently.

## Setup

**Computed output.**

```
  Si: Eg(300 K) = 1.125 eV,  m_n = 1.08 m0,  m_p = 0.81 m0
GaAs: Eg(300 K) = 1.422 eV,  m_n = 0.067 m0,  m_p = 0.48 m0
  Ge: Eg(300 K) = 0.664 eV,  m_n = 0.55 m0,  m_p = 0.37 m0
```

## Metals: the Fermi energy

### Derivation

In a metal the conduction band is partly filled and $`E_F`$ lies **inside** the band. Take the band bottom as $`E_c=0`$. For a typical metal $`E_F\sim`$ 2–12 eV, while $`kT=0.026`$ eV at 300 K. So for almost every state:

- below $`E_F`$: $`(E-E_F)/kT`$ is large and negative $`\Rightarrow e^{(E-E_F)/kT}\to 0 \Rightarrow f\approx 1`$;
- above $`E_F`$: $`(E-E_F)/kT`$ is large and positive $`\Rightarrow f\approx 0`$.

Only a sliver a few $`kT`$ wide around $`E_F`$ is partly occupied. Treating $`f`$ as a step:

```math
n = \int_0^\infty g(E)f(E)\,dE \approx \int_0^{E_F} 4\pi\left(\frac{2m}{h^2}\right)^{3/2}E^{1/2}\,dE = 4\pi\left(\frac{2m}{h^2}\right)^{3/2}\cdot\frac23 E_F^{3/2}.
```

Solving for $`E_F`$:

```math
E_F^{3/2} = \frac{3n}{8\pi}\left(\frac{h^2}{2m}\right)^{3/2}\quad\Longrightarrow\quad \boxed{E_F = \frac{h^2}{2m}\left(\frac{3n}{8\pi}\right)^{2/3}}
```

With $`h=2\pi\hbar`$ this equals the textbook form $`E_F = \frac{\hbar^2}{2m}(3\pi^2 n)^{2/3}`$, since $`(2\pi)^2(3n/8\pi)^{2/3} = (3\pi^2n)^{2/3}`$.

The Fermi energy is fixed by the electron density alone. It defines a Fermi temperature $`T_F = E_F/k`$, typically $`10^4`$–$`10^5`$ K, so a metal at room temperature satisfies $`T/T_F\sim 10^{-2}`$: it is always in the degenerate, step-like regime.

**Computed output.**

```
h-form: 7.032761 eV   hbar-form: 7.032761 eV

metal   n (cm^-3)  E_F calc (eV)  E_F table   T_F (K)  E_F/kT @300K
    K    1.40e+22           2.12       2.12     24580            82
   Na    2.65e+22           3.24       3.24     37612           125
   Ag    5.86e+22           5.50       5.49     63840           213
   Au    5.90e+22           5.53       5.53     64131           214
   Cu    8.47e+22           7.03       7.00     81612           272
   Al    1.81e+23          11.67      11.70    135399           451
```

The derived formula reproduces every tabulated value to within 0.4%, and $`E_F/kT`$ ranges from about 80 (K) to 450 (Al) at room temperature, which justifies the step-function approximation.

![Free-Carrier Statistics: Derivation.](../../figures/free_carrier_statistics_01.png)

### Beyond the step: temperature dependence of the chemical potential

The step approximation ignores the smearing near $`E_F`$. Holding $`n`$ fixed and solving $`\int g f\,dE = n`$ exactly for the chemical potential $`\mu(T)`$ shows the size of the neglected effect. Because $`g(E)\propto\sqrt E`$ rises with energy, the smearing would put more electrons above $`E_F`$ than it removes below, so $`\mu`$ must fall slightly to keep $`n`$ fixed. The Sommerfeld expansion gives

```math
\mu(T)\approx E_F\left[1-\frac{\pi^2}{12}\left(\frac{kT}{E_F}\right)^2\right].
```

We solve the exact equation in dimensionless units $`x=E/E_F`$, $`t=kT/E_F`$, where the condition becomes $`\int_0^\infty \sqrt x\,f\,dx = \tfrac23`$.

**Computed output.**

```
Cu at 300 K: t = 0.0037,  relative shift of mu = 1.11e-05  (Sommerfeld 1.11e-05),  i.e. 78 micro-eV
t = 0.05: exact 0.99794, Sommerfeld 0.99794
t = 0.10: exact 0.99164, Sommerfeld 0.99178
t = 0.20: exact 0.96458, Sommerfeld 0.96710
```

![Free-Carrier Statistics: Beyond the step: temperature dependence of the chemical potential.](../../figures/free_carrier_statistics_02.png)

For copper at room temperature the chemical potential is lower than $`E_F`$ by about one part in $`10^5`$ (roughly 80 $`\mu`$eV), so writing $`E_F`$ for $`\mu`$ is entirely safe. The Sommerfeld expansion is accurate up to $`t\approx0.2`$, i.e. temperatures far above any metal's melting point. Temperatures this large are shown only to make the effect visible.

## Electrons in a semiconductor: $`n = N_c\,e^{-(E_c-E_F)/kT}`$

### The Boltzmann approximation

In a semiconductor $`E_F`$ lies in the gap, so every conduction-band state has $`E\ge E_c>E_F`$. If $`E_c-E_F\ge 3kT`$ then for all such states

```math
e^{(E-E_F)/kT}\ \ge\ e^{3}\approx 20 \gg 1 \quad\Longrightarrow\quad f(E)=\frac{1}{1+e^{(E-E_F)/kT}}\approx e^{-(E-E_F)/kT}.
```

The relative error of this replacement for a single state is

```math
\frac{e^{-x}-\frac{1}{1+e^x}}{\frac{1}{1+e^x}} = e^{-x},\qquad x=\frac{E-E_F}{kT},
```

which is 5.0% at $`x=3`$ and falls by a factor $`e`$ for every further $`kT`$.

### Derivation step by step

**Step 1: set up the integral.** With the DOS measured from $`E_c`$ and the electron effective mass $`m_n`$:

```math
n=\int_{E_c}^{\infty}g(E)f(E)\,dE = 4\pi\left(\frac{2m_n}{h^2}\right)^{3/2}\int_{E_c}^{\infty}\sqrt{E-E_c}\;e^{-(E-E_F)/kT}\,dE.
```

**Step 2: split the exponent.** Add and subtract $`E_c`$: $`E-E_F = (E-E_c)+(E_c-E_F)`$. The factor $`e^{-(E_c-E_F)/kT}`$ does not depend on $`E`$ and leaves the integral:

```math
n = 4\pi\left(\frac{2m_n}{h^2}\right)^{3/2}e^{-(E_c-E_F)/kT}\int_{E_c}^{\infty}\sqrt{E-E_c}\;e^{-(E-E_c)/kT}\,dE.
```

**Step 3: make it dimensionless.** Let $`u=(E-E_c)/kT`$, so $`\sqrt{E-E_c}=\sqrt{kT}\sqrt u`$ and $`dE = kT\,du`$; the limits $`E_c\to\infty`$ become $`0\to\infty`$:

```math
\int_{E_c}^{\infty}\sqrt{E-E_c}\,e^{-(E-E_c)/kT}dE=(kT)^{3/2}\int_0^\infty u^{1/2}e^{-u}\,du.
```

**Step 4: recognise the gamma function.** $`\Gamma(s)=\int_0^\infty u^{s-1}e^{-u}du`$, so the integral is $`\Gamma(3/2)`$. With $`\Gamma(s+1)=s\Gamma(s)`$ and $`\Gamma(1/2)=\sqrt\pi`$:

```math
\Gamma\!\left(\tfrac32\right)=\tfrac12\Gamma\!\left(\tfrac12\right)=\frac{\sqrt\pi}{2}.
```

**Step 5: collect constants.**

```math
n = 4\pi\left(\frac{2m_nkT}{h^2}\right)^{3/2}\frac{\sqrt\pi}{2}\,e^{-(E_c-E_F)/kT}=2\pi^{3/2}\left(\frac{2m_nkT}{h^2}\right)^{3/2}e^{-(E_c-E_F)/kT}.
```

Moving $`\pi^{3/2}`$ inside the bracket:

```math
\boxed{n = N_c\,e^{-(E_c-E_F)/kT},\qquad N_c = 2\left(\frac{2\pi m_nkT}{h^2}\right)^{3/2}}
```

$`N_c`$ is the **effective density of states in the conduction band**: the band behaves as if all its states were concentrated at $`E_c`$ with density $`N_c`$, each occupied with the Boltzmann probability.

### Numerical checks of each step

**Computed output.**

```
int_0^inf u^(1/2) e^-u du = 0.8862269255
sqrt(pi)/2               = 0.8862269255
scipy gamma(1.5)         = 0.8862269255

Si, 300 K, E_c - E_F = 5 kT:
  n by integrating g(E) e^-(E-EF)/kT = 1.897734e+17 cm^-3
  N_c e^-(Ec-EF)/kT                  = 1.897734e+17 cm^-3
  N_c(Si, 300 K)                     = 2.8165e+19 cm^-3
```

**Computed output.**

```
mean electron kinetic energy above E_c: 1.498 kT (theory 3/2 kT)
```

![Free-Carrier Statistics: Numerical checks of each step.](../../figures/free_carrier_statistics_03.png)

The electrons occupy roughly the first 4$`kT`$ (about 100 meV) above $`E_c`$, peaking at $`kT/2`$. Their mean kinetic energy is $`\tfrac32kT`$, the classical equipartition value, as expected for a Boltzmann gas.

### How large is the Boltzmann error?

The exact density uses the full Fermi–Dirac function and gives the Fermi–Dirac integral of order $`\tfrac12`$:

```math
n = N_c\,\frac{2}{\sqrt\pi}F_{1/2}(\eta),\qquad F_{1/2}(\eta)=\int_0^\infty\frac{u^{1/2}\,du}{1+e^{u-\eta}},\qquad \eta=\frac{E_F-E_c}{kT}.
```

**Computed output.**

```
error at the notes' 3kT condition (eta = -3): 1.74%
error >   1% for eta > -3.5  ->  n > 8.4e+17 cm^-3
error >   5% for eta > -1.9  ->  n > 4.0e+18 cm^-3
error >  10% for eta > -1.2  ->  n > 7.7e+18 cm^-3
```

![Free-Carrier Statistics: How large is the Boltzmann error?.](../../figures/free_carrier_statistics_04.png)

At the notes' $`3kT`$ condition the error in $`n`$ is about 2%, less than the 5% single-state error, because most electrons sit above $`E_c`$ where the approximation is better. The approximation fails badly once $`E_F`$ approaches or enters the band ($`\eta\gtrsim-1`$), which in silicon means electron densities above about $`10^{19}`$ cm$`^{-3}`$: degenerately doped contacts and source/drain regions.

## Holes: $`p = N_v\,e^{-(E_F-E_v)/kT}`$

### Probability of a hole

The valence band is almost full, so we count its **empty** states. The probability that a state is empty is

```math
1-f(E) = 1-\frac{1}{1+e^{(E-E_F)/kT}}=\frac{e^{(E-E_F)/kT}}{1+e^{(E-E_F)/kT}}=\frac{1}{1+e^{(E_F-E)/kT}},
```

where the last step divides numerator and denominator by $`e^{(E-E_F)/kT}`$. This is a Fermi function mirrored about $`E_F`$. If $`E_F-E_v\ge3kT`$, then $`e^{(E_F-E)/kT}\gg1`$ for every valence state and

```math
1-f(E)\approx e^{-(E_F-E)/kT}.
```

### Derivation

With the valence-band DOS $`g(E)=4\pi(2m_p/h^2)^{3/2}\sqrt{E_v-E}`$ (growing *downward* from $`E_v`$):

```math
p=\int_{-\infty}^{E_v}g(E)[1-f(E)]\,dE=4\pi\left(\frac{2m_p}{h^2}\right)^{3/2}\int_{-\infty}^{E_v}\sqrt{E_v-E}\;e^{-(E_F-E)/kT}dE.
```

Split $`E_F-E=(E_F-E_v)+(E_v-E)`$ and take the constant factor outside:

```math
p=4\pi\left(\frac{2m_p}{h^2}\right)^{3/2}e^{-(E_F-E_v)/kT}\int_{-\infty}^{E_v}\sqrt{E_v-E}\;e^{-(E_v-E)/kT}dE.
```

Substitute $`u=(E_v-E)/kT`$, so $`dE=-kT\,du`$, and the limits map as $`E=E_v\to u=0`$, $`E=-\infty\to u=+\infty`$:

```math
\int_{-\infty}^{E_v}(\cdots)\,dE=\int_{+\infty}^{0}\sqrt{kT\,u}\,e^{-u}(-kT\,du)=(kT)^{3/2}\int_0^{\infty}u^{1/2}e^{-u}du=(kT)^{3/2}\frac{\sqrt\pi}{2}.
```

The minus sign from $`dE`$ cancels the reversed limits. The rest is identical to Section 4:

```math
\boxed{p=N_v\,e^{-(E_F-E_v)/kT},\qquad N_v=2\left(\frac{2\pi m_pkT}{h^2}\right)^{3/2}}
```

The electron and hole results are mirror images: swap $`E_c\leftrightarrow E_v`$, $`m_n\leftrightarrow m_p`$, and measure energies downward.

**Computed output.**

```
Si, 300 K, E_F - E_v = 5 kT:
  p by integrating g(E)[1-f(E)] (full FD) = 1.22969e+17 cm^-3
  N_v e^-(EF-Ev)/kT                       = 1.23261e+17 cm^-3
  N_v(Si, 300 K)                          = 1.8294e+19 cm^-3
  difference: 0.24%  (Boltzmann error at 5 kT)
```

## The mass-action law and intrinsic carrier density

### Derivation

Multiplying the two results, the Fermi level cancels:

```math
np = N_cN_v\,e^{-(E_c-E_F)/kT}e^{-(E_F-E_v)/kT}=N_cN_v\,e^{-(E_c-E_v)/kT}=N_cN_v\,e^{-E_g/kT}.
```

In an undoped (intrinsic) crystal every electron in the conduction band left a hole behind, so $`n=p\equiv n_i`$ and

```math
\boxed{np=n_i^2,\qquad n_i=\sqrt{N_cN_v}\;e^{-E_g/2kT}}
```

The product $`np`$ depends only on the material and temperature, **not on doping**. Doping moves $`E_F`$ and trades electrons for holes, but always along the hyperbola $`np=n_i^2`$.

Setting $`n=p`$ also gives the intrinsic Fermi level:

```math
N_ce^{-(E_c-E_i)/kT}=N_ve^{-(E_i-E_v)/kT}\;\Rightarrow\;E_i=\frac{E_c+E_v}{2}+\frac{kT}{2}\ln\frac{N_v}{N_c}=\frac{E_c+E_v}{2}+\frac{3kT}{4}\ln\frac{m_p}{m_n}.
```

$`E_i`$ sits slightly below mid-gap in Si ($`m_p<m_n`$) and above it in GaAs ($`m_p\gg m_n`$).

**Computed output.**

```
       N_c (cm^-3)  N_v (cm^-3)  Eg (eV)  n_i (cm^-3)  E_i - midgap (meV)
   Si    2.816e+19    1.829e+19    1.125    8.137e+09                -5.6
 GaAs    4.352e+17    8.345e+18    1.422    2.147e+06                38.2
   Ge    1.024e+19    5.648e+18    0.664    2.024e+13                -7.7

reference n_i at 300 K: Si ~1e10, GaAs ~2.1e6, Ge ~2.0e13 cm^-3
```

**Computed output.**

```
  Si: gap from Arrhenius slope of n_i/T^1.5 = 1.201 eV (Eg(0 K) extrapolation; Eg0 = 1.170 eV)
GaAs: gap from Arrhenius slope of n_i/T^1.5 = 1.558 eV (Eg(0 K) extrapolation; Eg0 = 1.519 eV)
  Ge: gap from Arrhenius slope of n_i/T^1.5 = 0.779 eV (Eg(0 K) extrapolation; Eg0 = 0.744 eV)
```

![Free-Carrier Statistics: Derivation.](../../figures/free_carrier_statistics_05.png)

The Arrhenius analysis is how band gaps are extracted from measured $`n_i(T)`$. The slope of $`\ln(n_i/T^{3/2})`$ against $`1/T`$ returns the gap linearly extrapolated to 0 K, which is slightly larger than the actual $`E_g(300\,\mathrm{K})`$ because $`E_g`$ itself shrinks with temperature.

### Doping trades electrons for holes

**Computed output.**

```
np / n_i^2 across the scan: min 1.000000, max 1.000000
```

![Free-Carrier Statistics: Doping trades electrons for holes.](../../figures/free_carrier_statistics_06.png)

## Where the Fermi level sits: charge neutrality

The notes give $`n`$ and $`p`$ for a given $`E_F`$. In practice the reverse question matters: given a doping $`N_d`$, where is $`E_F`$? It is fixed by **charge neutrality**: positive charges (holes and ionised donors) must balance negative ones (electrons):

```math
p+N_d^+=n,\qquad N_d^+=\frac{N_d}{1+2\,e^{(E_F-E_d)/kT}},
```

where $`E_d`$ is the donor level (45 meV below $`E_c`$ for phosphorus in Si) and the factor 2 is the spin degeneracy of the neutral donor. When donors are fully ionised and $`N_d\gg n_i`$, $`n\approx N_d`$ and the notes' formula inverts to

```math
E_c-E_F\approx kT\ln\frac{N_c}{N_d}.
```

We solve the full equation numerically, with Fermi–Dirac integrals for $`n`$ and $`p`$, and compare.

**Computed output.**

```
N_d = 1e+15:  Ec-EF exact  264.9 meV,  simple  264.9 meV
N_d = 1e+16:  Ec-EF exact  205.4 meV,  simple  205.3 meV
N_d = 1e+17:  Ec-EF exact  146.8 meV,  simple  145.8 meV
N_d = 1e+18:  Ec-EF exact   93.1 meV,  simple   86.3 meV
N_d = 1e+19:  Ec-EF exact   50.4 meV,  simple   26.8 meV
```

![Free-Carrier Statistics: Where the Fermi level sits: charge neutrality.](../../figures/free_carrier_statistics_07.png)

For moderate doping the simple formula $`E_c-E_F=kT\ln(N_c/N_d)`$ is accurate. Above about $`10^{18}`$ cm$`^{-3}`$ it fails for two reasons: the Boltzmann approximation breaks down as $`E_F`$ nears $`E_c`$, and $`E_F`$ approaches the donor level, so donors are no longer fully ionised. Figure 3.7b shows the three classic regimes: **freeze-out** at low $`T`$ (donors keep their electrons, $`E_F`$ near $`E_d`$), the **extrinsic** plateau where $`n\approx N_d`$, and the **intrinsic** regime at high $`T`$ where thermally generated carriers swamp the doping and $`E_F\to E_i`$.

## Effective mass and holes

### Why mass changes inside a crystal

The notes define mass through **inertia**: it is only seen through how a body responds to a force. An electron in a crystal moves through the periodic potential of the ions. When an external field $`\mathcal{E}`$ pushes it, the lattice also exerts forces, so the electron accelerates as if it had a different mass. Gravity is irrelevant here: for 1 V across 1 cm, $`q\mathcal{E}\approx1.6\times10^{-17}`$ N while $`m_eg\approx9\times10^{-30}`$ N.

### Derivation from the semiclassical equations of motion

**1. Velocity.** An electron is a wave packet; it moves at the group velocity

```math
v=\frac{d\omega}{dk}=\frac1\hbar\frac{\partial E}{\partial k}.
```

For a free electron $`E=\hbar^2k^2/2m`$, giving $`v=\hbar k/m=p/m`$ as expected.

**2. Force.** An external force does work $`F\,v\,dt`$ on the electron, which must equal the change in energy $`dE=\frac{\partial E}{\partial k}dk=\hbar v\,dk`$. Equating:

```math
F\,v\,dt=\hbar v\,dk\quad\Longrightarrow\quad F=\hbar\frac{dk}{dt}.
```

**3. Acceleration.** Differentiate the velocity in time using the chain rule:

```math
a=\frac{dv}{dt}=\frac1\hbar\frac{\partial^2E}{\partial k^2}\frac{dk}{dt}=\frac{1}{\hbar^2}\frac{\partial^2E}{\partial k^2}\,F.
```

**4. Compare with Newton's law** $`a=F/m^*`$:

```math
\boxed{m_n^*=\frac{\hbar^2}{\partial^2E/\partial k^2}}
```

The effective mass is set by the **curvature** of the band: a sharply curved band gives a light carrier; a flat band gives a heavy one. For the parabola $`E=\hbar^2k^2/2m_n^*`$ used in the notes, $`\partial^2E/\partial k^2=\hbar^2/m_n^*`$ and the formula returns $`m_n^*`$ exactly.

### A real band and the origin of holes

Real bands are not parabolas over the whole Brillouin zone. The simplest realistic model, a 1D crystal of lattice constant $`a`$ with nearest-neighbour coupling $`t`$ (tight binding), gives

```math
E(k)=-2t\cos(ka),\qquad \frac{\partial^2E}{\partial k^2}=2ta^2\cos(ka),\qquad m^*(k)=\frac{\hbar^2}{2ta^2\cos(ka)}.
```

Near the band bottom ($`ka\approx0`$) the band is parabolic and $`m^*>0`$. Near the band top ($`|ka|\approx\pi`$) it curves downward and $`m^*<0`$: an electron there accelerates **against** the applied force. Rather than track the many electrons of a nearly full band, each with negative mass, we track the few **missing** electrons. An empty state at the top of a band responds to fields like a particle of charge $`+q`$ and positive mass

```math
\boxed{m_h^*=-\frac{\hbar^2}{\partial^2E/\partial k^2}>0}
```

This is the hole of the notes. Hole energy increases **downward** on an $`E`$–$`k`$ diagram, because a hole deeper in the band corresponds to a missing electron of lower energy.

**Computed output.**

```
m* at band bottom = 0.1524 m0;  formula hbar^2/(2 t a^2) = 0.1524 m0
m* at band top    = -0.1524 m0  ->  hole mass m_h* = 0.1524 m0
```

![Free-Carrier Statistics: A real band and the origin of holes.](../../figures/free_carrier_statistics_08.png)

### Testing the equations of motion: Bloch oscillations

The two semiclassical equations, $`\hbar\dot k=-q\mathcal{E}`$ and $`v=\hbar^{-1}\partial E/\partial k`$, make a striking prediction for a cosine band. Under a constant field, $`k`$ grows linearly; the electron passes the inflection point, enters the negative-mass region, **decelerates while still being pushed**, reverses, and returns. In real space it oscillates rather than drifting away. The period is $`T_B = h/(q\mathcal{E}a)`$.

In bulk crystals scattering (every ~0.1 ps) interrupts the motion long before a period completes, which is why a constant mass and steady drift work for devices. Bloch oscillations have been observed in semiconductor superlattices, whose large period $`a`$ shortens $`T_B`$. We integrate the equations without scattering to show the effect of a negative effective mass directly.

**Computed output.**

```
Bloch period T_B = h/(qEa) = 0.827 ps;  oscillation amplitude 4t/(qE) = 400 nm (simulated 400 nm)
```

![Free-Carrier Statistics: Testing the equations of motion: Bloch oscillations.](../../figures/free_carrier_statistics_09.png)

## Heavy holes, light holes and density-of-states masses

### Two valence bands, two masses

In Si, Ge and GaAs two valence bands touch at $`k=0`$ (bottom sketch of the notes). The broader band has the smaller $`|\partial^2E/\partial k^2|`$ and hence the larger mass, the **heavy holes**; the narrower band holds the **light holes**:

```math
\left|\frac{\partial^2E_1}{\partial k^2}\right|<\left|\frac{\partial^2E_2}{\partial k^2}\right|\;\Rightarrow\;\frac{\hbar^2}{|\partial^2E_1/\partial k^2|}>\frac{\hbar^2}{|\partial^2E_2/\partial k^2|}\;\Rightarrow\;m^*_{hh}>m^*_{lh}.
```

A third band, the **split-off** band, sits $`\Delta_{so}`$ lower because of spin–orbit coupling (0.044 eV in Si, 0.34 eV in GaAs).

### Which mass goes into $`N_v`$?

Holes fill both bands, and their DOS add. Since $`g\propto m^{3/2}`$:

```math
g_v(E)\propto m_{hh}^{3/2}+m_{lh}^{3/2}\equiv m_{p,\mathrm{dos}}^{3/2}\quad\Rightarrow\quad m_{p,\mathrm{dos}}=\left(m_{hh}^{3/2}+m_{lh}^{3/2}\right)^{2/3}.
```

### Silicon's conduction band: six ellipsoidal valleys

Silicon's conduction-band minimum lies near the X point along each of the six $`\langle100\rangle`$ directions (right diagram in the notes). Each valley is an ellipsoid with a longitudinal mass $`m_l`$ along its axis and two transverse masses $`m_t`$. The DOS of one ellipsoid equals that of a sphere with the geometric-mean mass $`(m_lm_t^2)^{1/3}`$, and the six valleys add:

```math
m_{n,\mathrm{dos}}^{3/2}=6\,(m_lm_t^2)^{1/2}\quad\Rightarrow\quad m_{n,\mathrm{dos}}=6^{2/3}(m_lm_t^2)^{1/3}.
```

This is where the 1.08 $`m_0`$ used for silicon's $`N_c`$ comes from.

**Computed output.**

```
Si electrons: m_l = 0.98, m_t = 0.19, 6 valleys -> m_dos = 6^(2/3)(m_l m_t^2)^(1/3) = 1.084 m0  (used: 1.08)
  Si holes: m_hh = 0.49, m_lh = 0.16 -> m_dos = 0.549 m0  (light holes add 16% of states; value used: 0.81)
GaAs holes: m_hh = 0.51, m_lh = 0.082 -> m_dos = 0.532 m0  (light holes add 6% of states; value used: 0.48)
  Ge holes: m_hh = 0.28, m_lh = 0.044 -> m_dos = 0.292 m0  (light holes add 6% of states; value used: 0.37)
```

The six-valley formula reproduces silicon's 1.08 $`m_0`$ exactly. For holes the simple sum gives 0.55 $`m_0`$ for Si, below the 0.81 $`m_0`$ commonly used at 300 K. The difference comes from the strong **non-parabolicity** and warping of silicon's valence bands: at room temperature holes sample energies where the bands flatten, raising the effective DOS mass. This is a real effect, which is why $`N_v`$ for Si is quoted between $`1.0`$ and $`1.8\times10^{19}`$ cm$`^{-3}`$ in different sources depending on the mass model.

## Direct and indirect band gaps

### Conservation laws

An electron moving between bands by absorbing or emitting light must conserve both energy and crystal momentum:

```math
\Delta E = E_g = h\nu_{\text{photon}},\qquad \hbar\Delta k = p_{\text{photon}}+p_{\text{phonon}}.
```

### Photons carry almost no crystal momentum

A photon has zero mass but nonzero momentum $`p=h/\lambda`$, i.e. wavevector $`k_{\text{photon}}=2\pi/\lambda`$. The Brillouin zone extends to $`k\sim2\pi/a`$ with $`a\approx0.5`$ nm. The ratio

**Computed output.**

```
material  Eg (eV)  lambda (nm)  k_photon (1/m)  k_zone=2pi/a (1/m)     ratio
    GaAs     1.42          873        7.20e+06            1.11e+10   6.5e-04
      Si     1.12         1107        5.68e+06            1.16e+10   4.9e-04
     GaN     3.40          365        1.72e+07            1.39e+10   1.2e-03

Si indirect transition needs dk ~ 9.83e+09 1/m, ~1733x a photon's k;
a TO/LA phonon supplies it with only ~50-60 meV of energy, while the photon supplies ~E_g.
```

Optical transitions are therefore **vertical** on an $`E`$–$`k`$ diagram. In a **direct-gap** material (GaAs) the conduction-band minimum and valence-band maximum are both at $`k=0`$, so a single photon connects them. In an **indirect-gap** material (Si) the minimum lies near X; a phonon must supply the large $`\Delta k`$. A process needing two particles at once is far less probable, so silicon emits light very inefficiently and absorbs weakly near its gap.

![Free-Carrier Statistics: Photons carry almost no crystal momentum.](../../figures/free_carrier_statistics_10.png)

### Consequence: the absorption edge

Near the gap, the absorption coefficient follows the joint density of states of the transition. For an allowed **direct** transition every photon above $`E_g`$ connects a vertical pair of states and $`\alpha\propto\sqrt{h\nu-E_g}`$. For an **indirect** transition the phonon frees the momentum constraint, so any initial state can pair with any final state; the integral over both DOS gives $`\alpha\propto(h\nu-E_g\mp E_{ph})^2`$, and the prefactor is roughly 100–1000$`\times`$ smaller. The shapes below use these standard forms with illustrative prefactors.

**Computed output.**

```
1/alpha = absorption depth: at 0.2 eV above the gap, direct ~ 0.22 um, indirect ~ 109 um (illustrative)
```

![Free-Carrier Statistics: Consequence: the absorption edge.](../../figures/free_carrier_statistics_11.png)

The steep direct edge absorbs light within about a micrometre, while the indirect edge needs tens to hundreds of micrometres. This is why GaAs solar cells are a few $`\mu`$m thick but silicon cells are around 150–200 $`\mu`$m, and why LEDs and lasers are made from direct-gap materials.

## Corrections to the handwritten notes

| Item | Notes | Correct form | Effect |
|---|---|---|---|
| Mass in $`g(E)`$ | free-electron $`m`$ in the integrals, $`m_n`$, $`m_p`$ only in the final boxes | effective masses $`m_n^*`$, $`m_p^*`$ (DOS masses) from the start | final boxed results unchanged |
| "f $`\approx`$ 1 for all practical purposes" (metals) | stated generally | exact at $`T=0`$; at 300 K a band ~4kT wide around $`E_F`$ is smeared | negligible: $`\mu`$ shifts by ~$`10^{-5}E_F`$ (Section 3.2) |
| 3kT condition | sufficient for Boltzmann | gives ~2% error in $`n`$; degenerate doping needs $`F_{1/2}`$ | Section 4.4 |
| Photons "practically massless, $`\Delta`$p = 0 = mv" | | massless but with momentum $`h/\lambda`$, negligible vs zone size ($`\sim10^{-3}`$) | conclusion $`\Delta`$k $`\approx`$ 0 correct |
| Si: "$`\Delta`$E = E_g = h$`\nu`$_phonons", "$`\Delta`$p = ħ$`\Delta`$k = m v_phonons" | phonon supplies the energy | the **photon** supplies $`\approx`$ $`E_g`$; the **phonon** supplies $`\hbar\Delta k`$ and only ~50 meV; phonon momentum is $`\hbar q`$ | physics of indirect transitions |

## Conclusions

1. **Metals.** Treating $`f`$ as a step gives $`E_F=\frac{h^2}{2m}\left(\frac{3n}{8\pi}\right)^{2/3}`$, matching tabulated values for six metals to within 0.4%. The neglected thermal shift of the chemical potential is about $`10^{-5}E_F`$ for Cu at 300 K and follows the Sommerfeld expansion.
2. **Semiconductors.** With the Boltzmann approximation, splitting the exponent and substituting $`u=(E-E_c)/kT`$ reduce the carrier integral to $`\Gamma(3/2)=\sqrt\pi/2`$, giving $`n=N_ce^{-(E_c-E_F)/kT}`$ and the mirror result for holes. Numerical integration confirms each step; at the notes' $`3kT`$ condition the error is about 2%.
3. **Mass action.** $`np=N_cN_ve^{-E_g/kT}=n_i^2`$ is independent of doping. It gives $`n_i\approx8\times10^9`$ (Si), $`2\times10^6`$ (GaAs) and $`2\times10^{13}`$ cm$`^{-3}`$ (Ge) at 300 K, and its Arrhenius slope recovers the band gap.
4. **Fermi level.** Solving charge neutrality exactly validates $`E_c-E_F=kT\ln(N_c/N_d)`$ up to about $`10^{18}`$ cm$`^{-3}`$ and reproduces freeze-out, extrinsic and intrinsic regimes.
5. **Effective mass.** From $`v=\hbar^{-1}\partial E/\partial k`$ and $`F=\hbar\dot k`$ follows $`m^*=\hbar^2/(\partial^2E/\partial k^2)`$. A tight-binding band shows negative mass at the band top, the origin of holes, and Bloch-oscillation simulations confirm the equations of motion. Silicon's $`m_n=1.08\,m_0`$ follows from six ellipsoidal valleys.
6. **Band gaps.** A photon's wavevector is about $`10^{-3}`$ of the zone size, so optical transitions are vertical. Indirect gaps need a phonon for momentum, which explains silicon's weak light emission and absorption.

**Possible extensions:** Fermi–Dirac integrals with band-gap narrowing for heavily doped Si; non-parabolic ($`E(1+\alpha E)`$) bands; acceptor-doped and compensated material; temperature-dependent DOS masses; real band structures from $`k\cdot p`$ or tight-binding models.
