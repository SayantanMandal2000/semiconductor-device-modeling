# Two-Terminal MOS Electrostatics: the Exact Surface Field and Semiconductor Charge

**Abstract.** We derive, step by step, the exact relation between the surface potential $`\phi_s`$ of a MOS structure and the electric field $`F_s`$ and total charge $`Q_s`$ in the semiconductor. Starting from Boltzmann statistics and Poisson's equation under the long-channel assumption, the charge density is written as a function of the local band bending $`\phi`$ alone; multiplying Poisson's equation by $`2\,d\phi/dy`$ turns it into an exact differential that integrates in closed form (the "first integral"), giving

```math
F_s=\pm\sqrt{\tfrac{2qN_a\phi_t}{\varepsilon_s}}\Big[\big(e^{-\phi_s/\phi_t}+\tfrac{\phi_s}{\phi_t}-1\big)+e^{-2\phi_f/\phi_t}\big(e^{\phi_s/\phi_t}-\tfrac{\phi_s}{\phi_t}-1\big)\Big]^{1/2},\qquad Q_s=-\varepsilon_sF_s.
```

We verify every step numerically: the field–potential relation is checked against full finite-difference solutions of Poisson's equation (whose trajectories lie exactly on the analytic curve), and Gauss's law against direct integration of the charge density. We compute potential, carrier and charge profiles, the thickness of the inversion layer, the accuracy of the depletion and regional approximations, and solve the implicit gate-voltage equation for $`\phi_s`$ by Newton iteration, as surface-potential compact models used in circuit simulators do. Finally we quantify the long-channel assumption and the channel length below which it fails.

**Builds on:** the MOS capacitor notebook (surface regimes, $`V_G=V_{FB}+\phi_s-Q_s/C_{ox}`$).

## Setup

**Computed output.**

```
N_a = 1e+17: phi_f = 0.4167 V, e^(-2phi_f/phi_t) = (n_i/N_a)^2 = 1.000e-14, Debye length = 12.93 nm
```

## Potential and carrier densities in the substrate

Define the band bending at depth $`y`$ (oxide interface at $`y=0`$, bulk at $`y\to\infty`$):

```math
\phi(y)\equiv\frac{E_i(\infty)-E_i(y)}{q}\quad\Rightarrow\quad\phi(\infty)=0,\quad\phi(0)=\phi_s.
```

The Fermi level is flat (no current flows through the oxide). Splitting the exponent of the Boltzmann expression,

```math
p(y)=n_ie^{(E_i(y)-E_F)/kT}=n_ie^{(E_i(\infty)-E_F)/kT}\cdot e^{-(E_i(\infty)-E_i(y))/kT}=\boxed{N_ae^{-\phi/\phi_t}},
```

using $`N_a=n_ie^{(E_i(\infty)-E_F)/kT}=n_ie^{\phi_f/\phi_t}`$, i.e.

```math
\boxed{\frac{n_i}{N_a}=e^{-\phi_f/\phi_t}}.
```

The mass-action law gives the electrons:

```math
n(y)=\frac{n_i^2}{p(y)}=\boxed{\frac{n_i^2}{N_a}e^{\phi/\phi_t}}.
```

**Significance.** Every carrier density in the substrate is fixed by one local quantity, the band bending $`\phi(y)`$. This is what makes an exact solution possible.

## Charge density as a function of potential

The local charge density counts holes, electrons and ionised acceptors. Deep in the bulk the material is neutral, $`p(\infty)-n(\infty)-N_a=0`$, so $`N_a=p(\infty)-n(\infty)`$ and the charge density can be written as the departure from the bulk:

```math
\rho_v(y)=q\left[p(y)-n(y)-\{p(\infty)-n(\infty)\}\right]=q\left[N_ae^{-\phi/\phi_t}-\frac{n_i^2}{N_a}e^{\phi/\phi_t}-\left\{N_a-\frac{n_i^2}{N_a}\right\}\right].
```

Factoring out $`qN_a`$ and using $`(n_i/N_a)^2=e^{-2\phi_f/\phi_t}`$:

```math
\boxed{\rho_v(\phi)=qN_a\left[\left(e^{-\phi/\phi_t}-1\right)-e^{-2\phi_f/\phi_t}\left(e^{\phi/\phi_t}-1\right)\right]}
```

The first bracket is holes plus acceptors; the second is the electrons. The tiny prefactor $`e^{-2\phi_f/\phi_t}=(n_i/N_a)^2\approx10^{-14}`$ means the electron term matters only when $`e^{\phi/\phi_t}`$ is enormous, i.e. $`\phi\gtrsim2\phi_f`$.

![Exact MOS Electrostatics: Charge density as a function of potential.](../../figures/mos_electrostatics_01.png)

Between about $`3\phi_t`$ and $`2\phi_f`$ the charge density is flat at $`-qN_a`$: this plateau is exactly what the depletion approximation assumes. Below it, holes neutralise the acceptors; above $`2\phi_f`$, electrons add negative charge exponentially.

## Poisson's equation and the long-channel assumption

Gauss's law $`\nabla\cdot\vec F=\rho_v/\varepsilon_s`$ with $`\vec F=-\nabla\phi`$ gives Poisson's equation $`\nabla^2\phi=-\rho_v/\varepsilon_s`$. (With the notes' sign convention $`\phi`$ is the band bending; the field is $`F_y=-d\phi/dy`$.)

In a MOSFET the potential also varies along the channel ($`x`$, from source to drain). The **long-channel assumption** is that the vertical field changes much faster with depth than the lateral field changes along the channel:

```math
\frac{\partial F_y}{\partial y}\gg\frac{\partial F_x}{\partial x}\quad\Rightarrow\quad\nabla\cdot\vec F\approx\frac{dF_y}{dy}=-\frac{d^2\phi}{dy^2}.
```

This reduces the problem to one dimension at each point along the channel (the **gradual-channel approximation**). For a two-terminal MOS capacitor it is exact; Section 10 quantifies when it holds in a transistor. The equation to solve is

```math
\boxed{\frac{d^2\phi}{dy^2}=-\frac{qN_a}{\varepsilon_s}\left[\left(e^{-\phi/\phi_t}-1\right)-e^{-2\phi_f/\phi_t}\left(e^{\phi/\phi_t}-1\right)\right]}
```

It is nonlinear: the charge depends exponentially on the potential, and the potential depends on the charge.

## The first integral: surface field and semiconductor charge

### The trick

Multiply both sides by $`2\,d\phi/dy`$. The left side becomes an exact derivative,

```math
2\frac{d\phi}{dy}\frac{d^2\phi}{dy^2}=\frac{d}{dy}\left(\frac{d\phi}{dy}\right)^2=\frac{d}{dy}F_y^2,
```

and on the right, $`\frac{d\phi}{dy}dy=d\phi`$, so the right side becomes an integral over $`\phi`$ instead of $`y`$:

```math
d\left(F_y^2\right)=-\frac{2qN_a}{\varepsilon_s}\left[\left(e^{-\phi/\phi_t}-1\right)-e^{-2\phi_f/\phi_t}\left(e^{\phi/\phi_t}-1\right)\right]d\phi.
```

The position $`y`$ has disappeared: the field at any point depends only on the potential there.

### Integrating from the bulk to the surface

| $`y`$ | $`\phi`$ | $`F`$ |
|---|---|---|
| $`\infty`$ (bulk) | 0 | 0 |
| 0 (surface) | $`\phi_s`$ | $`F_s`$ |

```math
\int_0^{F_s^2}d\left(F^2\right)=-\frac{2qN_a}{\varepsilon_s}\left[\int_0^{\phi_s}\left(e^{-\phi/\phi_t}-1\right)d\phi-e^{-2\phi_f/\phi_t}\int_0^{\phi_s}\left(e^{\phi/\phi_t}-1\right)d\phi\right].
```

The two elementary integrals are

```math
\int_0^{\phi_s}\left(e^{-\phi/\phi_t}-1\right)d\phi=\left[-\phi_te^{-\phi/\phi_t}-\phi\right]_0^{\phi_s}=-\phi_te^{-\phi_s/\phi_t}-\phi_s+\phi_t,
```

```math
\int_0^{\phi_s}\left(e^{\phi/\phi_t}-1\right)d\phi=\left[\phi_te^{\phi/\phi_t}-\phi\right]_0^{\phi_s}=\phi_te^{\phi_s/\phi_t}-\phi_s-\phi_t.
```

Substituting and taking $`-\phi_t`$ out of each bracket (which flips the overall sign):

```math
F_s^2=\frac{2qN_a\phi_t}{\varepsilon_s}\left[\left(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\right)+e^{-2\phi_f/\phi_t}\left(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\right)\right]
```

```math
\boxed{F_s=\pm\sqrt{\frac{2qN_a\phi_t}{\varepsilon_s}\left[\left(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\right)+e^{-2\phi_f/\phi_t}\left(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\right)\right]}}
```

with $`+`$ for $`\phi_s>0`$ (field pointing into the substrate) and $`-`$ for $`\phi_s<0`$. Both brackets are non-negative for any $`\phi_s`$ (since $`e^u\ge1+u`$), so the square root is always real.

### Total semiconductor charge (Gauss's law)

Integrate $`dF_y/dy=\rho_v/\varepsilon_s`$ from the surface to the bulk:

```math
\varepsilon_s\left[F(\infty)-F(0)\right]=\int_0^\infty\rho_v\,dy\equiv Q_s\quad\Rightarrow\quad\boxed{Q_s=-\varepsilon_sF_s}
```

```math
\boxed{Q_s=\mp\sqrt{2\varepsilon_sqN_a\phi_t}\left[\left(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\right)+e^{-2\phi_f/\phi_t}\left(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\right)\right]^{1/2}}
```

The total charge per unit area in the semiconductor is set by the field at the surface: all field lines from the gate charge end on charges in the silicon.

**Significance.** This single closed-form expression gives the exact semiconductor charge in every regime, from accumulation to strong inversion, without dividing into regions. It is the foundation of the **surface-potential-based compact models** (e.g. PSP, an industry-standard model in circuit simulators), which compute transistor currents from $`\phi_s`$ and this charge.

**Computed output.**

```
phi_s = -0.15: integral 1 numeric -8.382364e+00 closed -8.382364e+00;  integral 2 numeric +1.242261e-01 closed +1.242261e-01
phi_s = +0.30: integral 1 numeric -2.741482e-01 closed -2.741482e-01;  integral 2 numeric +2.832842e+03 closed +2.832842e+03
phi_s = +0.90: integral 1 numeric -8.741480e-01 closed -8.741480e-01;  integral 2 numeric +3.402739e+13 closed +3.402739e+13
phi_s = -0.15: F_s^2 closed form 2.592820e+11,  -2qNa/eps * int rho dphi = 2.592820e+11
phi_s = +0.30: F_s^2 closed form 8.479910e+09,  -2qNa/eps * int rho dphi = 8.479910e+09
phi_s = +0.90: F_s^2 closed form 3.756431e+10,  -2qNa/eps * int rho dphi = 3.756431e+10
```

## Numerical verification

### The field–potential trajectory

The first integral says that, at every depth, $`(d\phi/dy)^2`$ is a fixed function of $`\phi`$. We test this by solving Poisson's equation directly as a boundary-value problem (Newton's method, 0.05 nm grid, $`\phi(0)=\phi_s`$, $`\phi=0`$ deep in the substrate) for several surface potentials, and plotting $`|F(y)|`$ against $`\phi(y)`$ along each solution. If the derivation is right, every trajectory lies on the single analytic curve $`|F|=\sqrt{\tfrac{2qN_a\phi_t}{\varepsilon_s}H(\phi)}`$.

### Gauss's law

We also integrate the computed charge density $`\int_0^\infty\rho_v\,dy`$ and compare with $`-\varepsilon_sF_s`$.

**Computed output.**

```
case                phi_s  max |traj/analytic - 1|    int rho dy      -eps F_s  rel diff
accumulation       -0.150                  3.3e-04    5.2777e-07    5.2750e-07   5.2e-04
depletion           0.200                  1.9e-06   -7.6035e-08   -7.6035e-08   3.5e-06
weak inversion      0.600                  1.9e-06   -1.3806e-07   -1.3805e-07   5.7e-06
2φ$_f$              0.833                  1.9e-06   -1.6633e-07   -1.6632e-07   7.8e-06
strong inversion    0.963                  1.6e-04   -3.9816e-07   -3.9807e-07   2.3e-04
```

![Exact MOS Electrostatics: Gauss's law.](../../figures/mos_electrostatics_02.png)

The independent Newton solutions fall exactly on the analytic $`|F(\phi)|`$ curve (deviations of order $`10^{-3}`$ or less, set by the finite grid), and the integrated charge equals $`-\varepsilon_sF_s`$. Both the first integral and the Gauss's-law step are confirmed.

## Profiles inside the semiconductor

The first integral also gives the full profile without solving a differential equation: from $`F=-d\phi/dy`$,

```math
y(\phi)=\int_\phi^{\phi_s}\frac{d\phi'}{|F(\phi')|},
```

which can be inverted to $`\phi(y)`$. From $`\phi(y)`$ follow $`n(y)`$, $`p(y)`$ and $`\rho_v(y)`$. A useful derived quantity is the **inversion-layer centroid**, the mean depth of the inversion electrons,

```math
\bar y_i=\frac{\int y\,n(y)\,dy}{\int n(y)\,dy},
```

which adds an effective series thickness to the oxide and reduces the gate's control over the channel in thin-oxide devices.

**Computed output.**

```
phi_s = 2phi_f +  -2.0 phi_t: centroid =  1.75 nm; equivalent extra oxide = 0.58 nm (t_ox = 5 nm)
phi_s = 2phi_f +  +1.0 phi_t: centroid =  1.65 nm; equivalent extra oxide = 0.55 nm (t_ox = 5 nm)
phi_s = 2phi_f +  +4.0 phi_t: centroid =  1.39 nm; equivalent extra oxide = 0.46 nm (t_ox = 5 nm)
phi_s = 2phi_f +  +7.0 phi_t: centroid =  0.80 nm; equivalent extra oxide = 0.27 nm (t_ox = 5 nm)
phi_s = 2phi_f + +10.0 phi_t: centroid =  0.33 nm; equivalent extra oxide = 0.11 nm (t_ox = 5 nm)
```

![Exact MOS Electrostatics: Profiles inside the semiconductor.](../../figures/mos_electrostatics_03.png)

In accumulation the holes are packed within a few nanometres of the surface. The inversion electrons are confined even more tightly: their centroid is about 1.7 nm deep near threshold and moves toward the surface as the charge grows (below 1 nm in very strong inversion). Because this centroid sits inside the silicon ($`\varepsilon_s=3\varepsilon_{ox}`$), it acts like an extra oxide thickness of about one third of its depth (0.1–0.6 nm here), a significant fraction of a 1–2 nm modern gate oxide. (Quantum confinement pushes the real centroid somewhat deeper still; the classical result here is a lower bound.)

## Approximations and their accuracy

Hand analysis usually replaces the exact bracket by its dominant term in each region:

| Region | Dominant term | Approximate $`|Q_s|`$ |
|---|---|---|
| accumulation, $`\phi_s\ll-\phi_t`$ | $`e^{-\phi_s/\phi_t}`$ | $`\sqrt{2\varepsilon_sqN_a\phi_t}\,e^{-\phi_s/2\phi_t}`$ |
| depletion, $`3\phi_t<\phi_s<2\phi_f`$ | $`\phi_s/\phi_t-1`$ | $`\sqrt{2\varepsilon_sqN_a(\phi_s-\phi_t)}`$ |
| depletion (textbook) | $`\phi_s/\phi_t`$ | $`\sqrt{2\varepsilon_sqN_a\phi_s}`$ |
| strong inversion | $`e^{(\phi_s-2\phi_f)/\phi_t}`$ | $`\sqrt{2\varepsilon_sqN_a\phi_t}\,e^{(\phi_s-2\phi_f)/2\phi_t}`$ |

The plain depletion approximation $`\sqrt{2\varepsilon_sqN_a\phi_s}`$ omits the $`-\phi_t`$ correction from the hole tail at the depletion edge.

**Computed output.**

```
phi_s = 0.2: depletion sqrt(phi_s - phi_t) error 0.00%, sqrt(phi_s) error 7.17%
phi_s = 0.5: depletion sqrt(phi_s - phi_t) error 0.00%, sqrt(phi_s) error 2.69%
phi_s = 0.8: depletion sqrt(phi_s - phi_t) error 0.45%, sqrt(phi_s) error 1.20%
```

![Exact MOS Electrostatics: Approximations and their accuracy.](../../figures/mos_electrostatics_04.png)

With the $`-\phi_t`$ correction the depletion formula is accurate to well under 1% across depletion; without it the error is several per cent at small band bending. Each regional formula fails near the region boundaries, which is precisely where real transistors often operate (moderate inversion). The exact expression avoids the problem.

## Solving for the surface potential: what circuit simulators do

In practice the gate voltage is known and $`\phi_s`$ is not. Combining the oxide drop with the exact charge gives an **implicit** equation:

```math
V_G=V_{FB}+\phi_s-\frac{Q_s(\phi_s)}{C_{ox}}=V_{FB}+\phi_s+\gamma\sqrt{\phi_t}\,\operatorname{sgn}(\phi_s)\sqrt{H(\phi_s)},\qquad\gamma=\frac{\sqrt{2\varepsilon_sqN_a}}{C_{ox}},
```

where $`\gamma`$ is the **body-effect coefficient** and $`H`$ is the bracket. It has no closed-form solution for $`\phi_s`$. Surface-potential compact models solve it numerically for every transistor at every time step. We use Newton's method,

```math
\phi_s^{(k+1)}=\phi_s^{(k)}-\frac{f(\phi_s^{(k)})}{f'(\phi_s^{(k)})},\qquad f(\phi_s)=V_{FB}+\phi_s-\frac{Q_s(\phi_s)}{C_{ox}}-V_G,
```

with $`f'=1+C_s/C_{ox}`$ and a damped step, and check the result against bisection.

**Computed output.**

```
body-effect coefficient gamma = 0.264 V^0.5
max |Newton - bisection| = 2.2e-16 V;  Newton iterations: mean 6.8, max 9
```

![Exact MOS Electrostatics: Solving for the surface potential: what circuit simulators do.](../../figures/mos_electrostatics_05.png)

Newton's method converges in a handful of iterations everywhere and agrees with bisection to machine precision. Production compact models use cleverer starting guesses and one or two iterations, since this equation is solved billions of times in a circuit simulation.

## When is the long-channel assumption valid?

The derivation used $`\partial F_y/\partial y\gg\partial F_x/\partial x`$. Order-of-magnitude estimates:

- vertical: in depletion $`\partial F_y/\partial y=\rho_v/\varepsilon_s\approx qN_a/\varepsilon_s`$;
- lateral: a drain voltage $`V_{DS}`$ across channel length $`L`$ gives a lateral field $`\sim V_{DS}/L`$ varying over $`L`$, so $`\partial F_x/\partial x\sim V_{DS}/L^2`$ (more sharply near the drain, where the drain depletion region extends over $`\sim W_d`$).

The ratio

```math
\frac{\partial F_x/\partial x}{\partial F_y/\partial y}\sim\frac{\varepsilon_sV_{DS}}{qN_aL^2}=\frac{1}{2}\left(\frac{W_{V}}{L}\right)^2,\qquad W_V=\sqrt{\frac{2\varepsilon_sV_{DS}}{qN_a}},
```

is small only when $`L`$ is much longer than the depletion-width scale $`W_V`$. A second requirement is that the source and drain depletion regions (each of order $`W_d`$) occupy a small fraction of the channel. When these fail, the lateral field shares control of the channel charge with the gate: the threshold voltage falls with $`L`$ (**$`V_t`$ roll-off**) and with $`V_{DS}`$ (**drain-induced barrier lowering, DIBL**). These **short-channel effects** are why modern transistors use very high doping, ultra-thin oxides, and FinFET or gate-all-around geometries that improve gate control.

**Computed output.**

```
N_a = 1e+16: L for ratio 0.1 at V_DS = 1 V: 804 nm;  max depletion width 304 nm
N_a = 1e+17: L for ratio 0.1 at V_DS = 1 V: 254 nm;  max depletion width 104 nm
N_a = 1e+18: L for ratio 0.1 at V_DS = 1 V: 80 nm;  max depletion width 35 nm
```

![Exact MOS Electrostatics: When is the long-channel assumption valid?.](../../figures/mos_electrostatics_06.png)

At $`N_a=10^{17}`$ cm$`^{-3}`$ and 1 V, the 1D treatment is reasonable for channels longer than roughly 0.3 $`\mu`$m; heavier doping shortens this, which is one reason substrate doping rose as transistors shrank (until mobility degradation and leakage forced the move to fully depleted thin-body devices).

## Corrections and remarks on the notes

| Item | Notes | Remark |
|---|---|---|
| Limits of $`\int dF^2`$ | "from 0 to $`F_s`$" | the integration runs from the bulk ($`y=\infty`$: $`\phi=0`$, $`F=0`$) to the surface ($`y=0`$: $`\phi_s`$, $`F_s`$); the table in the notes states this correctly |
| $`d/dy`$ cancellation | crossed-out $`dy`$ | the step is $`\frac{d}{dy}(F^2)\,dy=d(F^2)`$ and $`\frac{d\phi}{dy}dy=d\phi`$: a change of variable from $`y`$ to $`\phi`$, valid because $`\phi(y)`$ is monotonic |
| Sign of $`F_s`$, $`Q_s`$ | $`\pm`$, $`\mp`$ | upper sign for $`\phi_s>0`$ (depletion/inversion: $`F_s>0`$, $`Q_s<0`$), lower for accumulation |
| Long-channel assumption | stated | exact for a two-terminal MOS capacitor; for a MOSFET valid only when $`L\gg W_d`$ (Section 10) |
| Statistics | Boltzmann | valid unless the surface becomes degenerate (very strong accumulation or inversion, $`n(0)\gtrsim10^{19}`$ cm$`^{-3}`$); then Fermi–Dirac statistics and quantum confinement are needed |
| Incomplete ionisation | not included | acceptors assumed fully ionised; fine at room temperature |

## Conclusions

1. In the substrate every carrier density depends only on the local band bending: $`p=N_ae^{-\phi/\phi_t}`$, $`n=\frac{n_i^2}{N_a}e^{\phi/\phi_t}`$, and the charge density is $`\rho_v=qN_a[(e^{-\phi/\phi_t}-1)-e^{-2\phi_f/\phi_t}(e^{\phi/\phi_t}-1)]`$.
2. Under the long-channel assumption Poisson's equation is one-dimensional; multiplying by $`2\,d\phi/dy`$ makes it an exact differential, and integrating from the bulk to the surface gives the closed-form surface field $`F_s`$ and, by Gauss's law, the total charge $`Q_s=-\varepsilon_sF_s`$.
3. Finite-difference solutions of Poisson's equation lie exactly on the analytic $`F(\phi)`$ curve and satisfy $`\int\rho\,dy=-\varepsilon_sF_s`$, confirming every step.
4. The same first integral yields complete profiles; the inversion-layer centroid is 0.3–1.8 nm deep (classically) and acts as 0.1–0.6 nm of extra series oxide.
5. Regional approximations are accurate inside their regions (the depletion formula needs the $`-\phi_t`$ term) but fail at region boundaries; the exact expression covers all regimes and underlies surface-potential compact models, which solve the implicit $`V_G(\phi_s)`$ equation by Newton iteration.
6. The one-dimensional treatment requires $`L\gg W_d`$; shorter channels show short-channel effects ($`V_t`$ roll-off, DIBL).

**Possible extensions:** quantum-mechanical correction of the inversion layer (Schrödinger–Poisson); Fermi–Dirac statistics at the surface; 2D Poisson solution of a short-channel MOSFET to compute $`V_t`$ roll-off and DIBL; interface-trap charge in $`Q_s`$.
