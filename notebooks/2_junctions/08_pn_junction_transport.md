# Transport in p–n Junctions: the Diode Equation, Diffusion Capacitance, Transit Time, Switching, and the MOSFET Fluid Analogy

**Abstract.** We derive the current–voltage characteristic of a p–n junction by solving the steady-state minority-carrier continuity equation in each neutral region, with boundary values fixed by the law of the junction at the depletion edge and by an ohmic contact. The general solution has a hyperbolic profile and yields the Shockley equation $`I=I_0(e^{V/\phi_t}-1)`$ with saturation current $`I_0\propto n_i^2\,D/[N\,L\tanh(W/L)]`$, which reduces to wide-base and narrow-base forms. A finite-difference solution confirms the analytic currents, and a decomposition into minority and majority components shows how recombination converts one into the other while the total current stays constant. We extend the ideal model with depletion-region recombination current, extracting the ideality factor versus bias, and compute the temperature dependence of $`I_0`$ and of the forward voltage. From the stored minority charge we derive the diffusion capacitance and the base transit time $`t_B=W^2/2D`$, unify the wide- and narrow-base results into a single storage-time formula, and show by an exact small-signal analysis that the true low-frequency capacitance is $`\tfrac12`$ (wide) and $`\tfrac23`$ (narrow) of the charge-control value. The transit time is linked to the current gain and frequency limit of a bipolar transistor. A time-dependent simulation of a diode switched from forward to reverse reproduces Kingston's storage-time law. Finally, we explain the notes' fluid-dynamical analogy of the MOSFET and derive the square-law characteristic it represents.

**Builds on:** the continuity equation, diffusion length and mass-action law under bias (generation–recombination notebook) and the depletion-region electrostatics (homojunction notebook).

## Setup

**Computed output.**

```
D_n = 30.60, D_p = 11.10 cm^2/s;  L_n = 55.3, L_p = 33.3 um;  n_p0 = p_n0 = 1e+04 cm^-3
```

## The minority-carrier continuity equation and boundary conditions

### Reduction to a diffusion equation

For minority electrons in the neutral p region (from the generation–recombination notebook),

```math
\frac{\partial n_p}{\partial t}=\frac1q\frac{\partial J_n}{\partial x}+\frac{n_{p0}-n_p}{\tau_n},\qquad J_n=qn_p\mu_nF+qD_n\frac{\partial n_p}{\partial x}.
```

Differentiating the current with the product rule,

```math
\frac{\partial J_n}{\partial x}=q\mu_nF\frac{\partial n_p}{\partial x}+q\mu_nn_p\frac{\partial F}{\partial x}+qD_n\frac{\partial^2n_p}{\partial x^2}.
```

Outside the depletion region the material is quasi-neutral and, at low injection, the field acting on the minority carriers is negligible: $`F\approx0`$ and $`\partial F/\partial x\approx0`$. Then

```math
\frac{\partial n_p}{\partial t}=D_n\frac{\partial^2n_p}{\partial x^2}-\frac{n_p-n_{p0}}{\tau_n}.
```

In steady state, with $`\Delta n_p=n_p-n_{p0}`$ and $`L_n=\sqrt{D_n\tau_n}`$,

```math
\boxed{\frac{d^2\Delta n_p}{dx^2}=\frac{\Delta n_p}{L_n^2}}
```

### Boundary conditions

Place $`x=0`$ at the p-side depletion edge and the ohmic contact at $`x=W_p`$.

- **Law of the junction.** Across the thin depletion region the quasi-Fermi levels are flat and split by $`qV`$, so $`np=n_i^2e^{V/\phi_t}`$ at the edge. With $`p\approx N_a`$ (low injection), $`n_p(0)=n_{p0}e^{V/\phi_t}`$:

```math
\Delta n_p(0)=n_{p0}\left(e^{V/\phi_t}-1\right).
```

- **Ohmic contact.** A metal contact recombines excess carriers instantly: $`\Delta n_p(W_p)=0`$.

Here $`V>0`$ is **forward bias** (p side positive), the opposite of the sign convention in the electrostatics notes.

## The general solution and the diode equation

### Profile

The general solution is $`\Delta n_p=Ae^{x/L_n}+Be^{-x/L_n}`$. The two boundary conditions form the linear system

```math
\begin{bmatrix}e^{W_p/L_n}&e^{-W_p/L_n}\\1&1\end{bmatrix}\begin{bmatrix}A\\B\end{bmatrix}=\begin{bmatrix}0\\n_{p0}(e^{V/\phi_t}-1)\end{bmatrix},
```

with solution

```math
A=-\frac{n_{p0}(e^{V/\phi_t}-1)\,e^{-W_p/L_n}}{e^{W_p/L_n}-e^{-W_p/L_n}},\qquad B=\frac{n_{p0}(e^{V/\phi_t}-1)\,e^{W_p/L_n}}{e^{W_p/L_n}-e^{-W_p/L_n}}.
```

Substituting and using $`e^z-e^{-z}=2\sinh z`$:

```math
\boxed{\Delta n_p(x)=n_{p0}\frac{\sinh\left(\frac{W_p-x}{L_n}\right)}{\sinh\left(\frac{W_p}{L_n}\right)}\left(e^{V/\phi_t}-1\right)}
```

### Current

$`J_n=qD_n\,d\Delta n_p/dx`$, and $`\frac{d}{dx}\sinh\frac{W_p-x}{L_n}=-\frac{1}{L_n}\cosh\frac{W_p-x}{L_n}`$:

```math
J_n(x)=-\frac{qD_nn_{p0}}{L_n}\frac{\cosh\left(\frac{W_p-x}{L_n}\right)}{\sinh\left(\frac{W_p}{L_n}\right)}\left(e^{V/\phi_t}-1\right),\qquad I_n(0)=-\frac{AqD_nn_{p0}}{L_n\tanh(W_p/L_n)}\left(e^{V/\phi_t}-1\right).
```

The sign is negative because electrons diffuse toward $`+x`$. The hole current injected into the n side follows identically (with $`x`$ measured into the n side). Both currents cross the thin depletion region essentially unchanged (negligible recombination there, revisited in Section 5), so the total is the sum of magnitudes, $`I=I_p(0)-I_n(0)`$. Using $`n_{p0}=n_i^2/N_a`$, $`p_{n0}=n_i^2/N_d`$:

```math
\boxed{I=I_0\left(e^{V/\phi_t}-1\right),\qquad I_0=Aqn_i^2\left[\frac{D_p}{N_dL_p\tanh(W_n/L_p)}+\frac{D_n}{N_aL_n\tanh(W_p/L_n)}\right]}
```

### Numerical verification

We solve the boundary-value problem by finite differences and compare the current at the depletion edge with the formula over a wide range of $`W/L`$.

**Computed output.**

```
   W/L  FD  D|du/dx| (cm/s)   D/(L tanh(W/L))  rel. error
  0.05          1.10733e+05       1.10733e+05     3.3e-10
   0.2          2.80279e+04       2.80279e+04     3.6e-09
   0.5          1.19710e+04       1.19710e+04     2.1e-08
     1          7.26373e+03       7.26373e+03     8.8e-08
     2          5.73844e+03       5.73844e+03     3.7e-07
     5          5.53251e+03       5.53252e+03     2.3e-06
```

### Minority and majority current

The minority current falls with distance as $`\cosh[(W_p-x)/L_n]`$ because electrons recombine. Each recombination consumes a majority hole, which must be supplied by a hole current flowing in from the contact. Since the total current is the same at every cross-section, the majority-hole current is $`I_p^{maj}(x)=I-I_n^{min}(x)`$. The minority current reaching the contact is the fraction $`1/\cosh(W_p/L_n)`$ of the injected current.

**Computed output.**

```
I_total = 24.06 uA; hole share 26.8%, electron share 73.2%
W/L = 0.2: fraction of injected minority current reaching the contact = 1/cosh = 0.980
W/L = 0.7: fraction of injected minority current reaching the contact = 1/cosh = 0.797
W/L = 1: fraction of injected minority current reaching the contact = 1/cosh = 0.648
W/L = 3: fraction of injected minority current reaching the contact = 1/cosh = 0.099
W/L = 5: fraction of injected minority current reaching the contact = 1/cosh = 0.013
```

![p–n Junction Transport: Minority and majority current.](../../figures/pn_junction_transport_01.png)

## Forward and reverse bias; wide- and narrow-base limits

**Forward bias** ($`V\gg\phi_t`$): $`I\approx I_0e^{V/\phi_t}`$, a decade per $`\phi_t\ln10=59.5`$ mV at 300 K.

**Reverse bias** ($`-V\gg\phi_t`$): $`I\approx-I_0`$. The saturation current consists of minority carriers generated thermally within about a diffusion length of the junction (or within the region width, if narrower) that diffuse to the depletion edge and are swept across.

**Wide base** ($`W\gtrsim2L`$): $`\tanh(W/L)\to1`$ (tanh 1 = 0.76, tanh 2 = 0.96, tanh 3 = 0.995):

```math
I=Aqn_i^2\left[\frac{D_p}{N_dL_p}+\frac{D_n}{N_aL_n}\right]\left(e^{V/\phi_t}-1\right).
```

**Narrow base** ($`W\lesssim L/2`$): $`L\tanh(W/L)\to W`$ (tanh 0.1 = 0.0997, tanh 0.5 = 0.462):

```math
I=Aqn_i^2\left[\frac{D_p}{N_dW_n}+\frac{D_n}{N_aW_p}\right]\left(e^{V/\phi_t}-1\right).
```

In a wide region the diffusion length (lifetime) controls the current; in a narrow one the width does, and the lifetime drops out. The errors of the two approximations are $`1-\tanh(W/L)`$ and $`1-\tanh(W/L)/(W/L)`$.

**Computed output.**

```
W/L = 0.2: wide-base error 80.3%, narrow-base error 1.3%
W/L = 0.5: wide-base error 53.8%, narrow-base error 7.6%
W/L = 2: wide-base error 3.6%, narrow-base error 51.8%
W/L = 3: wide-base error 0.5%, narrow-base error 66.8%
```

![p–n Junction Transport: Forward and reverse bias; wide- and narrow-base limits.](../../figures/pn_junction_transport_02.png)

The notes' thresholds ($`W\ge2L`$ wide, $`W\le L/2`$ narrow) give errors of 3.6% and 7.6%; for 1% accuracy use $`W\ge2.65L`$ or $`W\le L/6`$. The narrow-base diode has a larger $`I_0`$ (47$`\times`$ here) because its steeper minority profile carries carriers away faster.

## Beyond the ideal diode: recombination current, ideality factor, temperature

### Recombination in the depletion region

The ideal derivation neglected recombination inside the depletion region. There $`np=n_i^2e^{V/\phi_t}`$ throughout, and the SRH rate (mid-gap trap, $`\tau_n=\tau_p=\tau`$) is largest where $`n=p=n_ie^{V/2\phi_t}`$:

```math
U_{max}=\frac{np-n_i^2}{\tau(n+p+2n_i)}\approx\frac{n_i}{2\tau}e^{V/2\phi_t}.
```

Integrating over the depletion width gives the recombination current, commonly approximated as

```math
I_{rec}\approx\frac{qAn_iW_{dep}}{2\tau}\left(e^{V/2\phi_t}-1\right).
```

It is proportional to $`n_i`$, not $`n_i^2`$, so it dominates at low forward bias, and its exponent has a factor 2. The measured characteristic is written $`I\propto e^{V/\eta\phi_t}`$ with an **ideality factor** $`\eta`$ between 1 (diffusion) and 2 (recombination):

```math
\eta(V)=\frac{1}{\phi_t}\left(\frac{d\ln I}{dV}\right)^{-1}.
```

**Computed output.**

```
tau = 1e-06 s: eta at 0.2 V = 2.01, at 0.6 V = 1.01
tau = 1e-08 s: eta at 0.2 V = 2.06, at 0.6 V = 1.40
```

![p–n Junction Transport: Recombination in the depletion region.](../../figures/pn_junction_transport_03.png)

### Temperature dependence

$`I_0\propto n_i^2\propto T^3e^{-E_g/kT}`$ (ignoring the weaker temperature dependence of $`D`$ and $`\tau`$). At constant forward current $`V=\phi_t\ln(I/I_0)`$, so the forward voltage **falls** as temperature rises, by about 2 mV/K. This is the basis of on-chip temperature sensors and band-gap references.

**Computed output.**

```
I = 1e-06 A: V(25 C) = 0.533 V, dV/dT = -2.50 mV/K
I = 1e-04 A: V(25 C) = 0.651 V, dV/dT = -2.10 mV/K
I_0 doubles every 4.2 K near 300 K
```

![p–n Junction Transport: Temperature dependence.](../../figures/pn_junction_transport_04.png)

## Diffusion capacitance and transit time

### Stored minority charge

Under forward bias the neutral regions hold an excess minority charge equal to $`q`$ times the area under the $`\Delta n`$ profile. When $`V`$ changes this charge changes, giving a capacitance distinct from the depletion capacitance. It matters only for time-varying signals ("for AC only" in the notes).

**Narrow base** ($`W_p\ll L_n`$). With $`\sinh z\approx z`$ the profile is linear, $`\Delta n_p=n_{p0}(e^{V/\phi_t}-1)(1-x/W_p)`$, so

```math
J_n(0)=-\frac{qD_nn_{p0}}{W_p}(e^{V/\phi_t}-1),\qquad Q_n=-q\int_0^{W_p}\Delta n_p\,dx=-qn_{p0}(e^{V/\phi_t}-1)\frac{W_p}{2},
```

```math
\boxed{t_B=\frac{Q_n}{J_n(0)}=\frac{W_p^2}{2D_n}}
```

the **base transit time**: the stored charge is the current multiplied by the time a carrier takes to diffuse across.

**Wide base** ($`W_n\gg L_p`$). The profile is $`p_{n0}(e^{V/\phi_t}-1)e^{-x/L_p}`$, so $`Q_p=qp_{n0}(\ldots)L_p`$ and $`J_p=qD_pp_{n0}(\ldots)/L_p`$, giving $`Q_p/J_p=L_p^2/D_p=\tau_p`$: charge is stored for one lifetime.

### Diffusion capacitance (charge-control)

With $`|Q|=J\,t`$ and, in forward bias, $`dI/dV\approx I/\phi_t`$:

```math
\boxed{C_{diff}=\frac{dQ}{dV}=\frac{I_p}{\phi_t}\frac{L_p^2}{D_p}+\frac{I_n}{\phi_t}\frac{W_p^2}{2D_n}}\qquad\text{(wide n side, narrow p side)}
```

### One formula for all widths

Integrating the exact sinh profile, $`Q=qn_{p0}(\ldots)L\,\frac{\cosh(W/L)-1}{\sinh(W/L)}=qn_{p0}(\ldots)L\tanh\frac{W}{2L}`$, and dividing by $`J=qDn_{p0}(\ldots)/[L\tanh(W/L)]`$:

```math
\boxed{\frac{Q}{J}=\tau\tanh\frac{W}{2L}\tanh\frac{W}{L}}\;\to\;\begin{cases}\tau & W\gg L\\ W^2/2D & W\ll L\end{cases}
```

### Exact small-signal capacitance

The charge-control result assumes all the stored charge flows back through the junction when $`V`$ changes. A small-signal analysis does not make that assumption. With $`\Delta n=\overline{\Delta n}+\tilde n e^{j\omega t}`$, the AC part obeys

```math
\frac{d^2\tilde n}{dx^2}=\frac{1+j\omega\tau}{L^2}\tilde n\equiv k^2\tilde n,\qquad\tilde n(0)=\frac{n_{p0}e^{V/\phi_t}}{\phi_t}\tilde v,\quad\tilde n(W)=0,
```

so the admittance is $`Y\propto k\coth(kW)`$. Expanding at low frequency:

- wide ($`W\gg L`$): $`k\coth kW\to k=\frac1L\sqrt{1+j\omega\tau}\approx\frac1L(1+\tfrac{j\omega\tau}{2})`$, so $`C=G\tau/2`$, **half** the charge-control value;
- narrow ($`W\ll L`$): $`k\coth kW\approx\frac1W+\frac{k^2W}{3}`$, so $`C=G\frac{W^2}{3D}`$, **two-thirds** of $`G\frac{W^2}{2D}`$.

Part of the stored charge recombines or exits through the contact instead of returning through the junction.

**Computed output.**

```
C_dep = C_diff at V = 0.495 V;  AC/charge-control ratio: narrow 0.6667, wide 0.5000
```

![p–n Junction Transport: Exact small-signal capacitance.](../../figures/pn_junction_transport_05.png)

### Transit time in a bipolar transistor

In an n–p–n transistor the base is a narrow p region. Of the electrons injected from the emitter, the fraction reaching the collector is the **base transport factor**

```math
\alpha_T=\frac{J_n(W)}{J_n(0)}=\frac{1}{\cosh(W/L_n)}\approx1-\frac{W^2}{2L_n^2},
```

so the current gain (limited by base recombination) is

```math
\beta=\frac{\alpha_T}{1-\alpha_T}\approx\frac{2L_n^2}{W^2}=\frac{\tau_n}{t_B}.
```

The gain is the ratio of how long a carrier could live to how long it takes to cross. The transit time also sets a frequency limit $`f\approx1/(2\pi t_B)`$; since $`t_B\propto W^2`$, halving the base width quadruples the speed.

**Computed output.**

```
base 200 nm, N_a = 1e18 (D = 7.2): t_B =  27.93 ps, f =    5.7 GHz
base 100 nm, N_a = 1e18 (D = 7.2): t_B =   6.98 ps, f =   22.8 GHz
base  50 nm, N_a = 1e18 (D = 7.2): t_B =   1.75 ps, f =   91.2 GHz
```

![p–n Junction Transport: Transit time in a bipolar transistor.](../../figures/pn_junction_transport_06.png)

Real transistor gains (~100) are usually limited by emitter injection efficiency and recombination rather than base transport alone, and practical cut-off frequencies include depletion-capacitance charging and collector transit; the base transit time is nevertheless the dominant term in well-designed devices. Base widths of tens of nanometres in SiGe heterojunction bipolar transistors give the 100+ GHz devices used in RF and optical-communication front ends.

## Switching: reverse recovery

Because a forward-biased diode stores minority charge, it cannot switch off instantly. If the current is suddenly reversed from $`I_F`$ to $`-I_R`$, the stored holes are pulled back across the junction. The junction voltage stays forward (the diode keeps conducting $`-I_R`$) until the excess density at the depletion edge reaches zero; this **storage time** $`t_s`$ is followed by a recovery as the depletion region re-forms.

During the storage phase the hole excess in a long n region obeys the time-dependent continuity equation with a fixed-gradient boundary condition (the constant reverse current):

```math
\frac{\partial\Delta p}{\partial t}=D_p\frac{\partial^2\Delta p}{\partial x^2}-\frac{\Delta p}{\tau_p},\qquad qAD_p\frac{\partial\Delta p}{\partial x}\Big|_{x=0}=+I_R,
```

starting from the forward steady state $`\Delta p=\Delta p(0)e^{-x/L_p}`$ with $`I_F=qAD_p\Delta p(0)/L_p`$. Kingston's analytic solution gives

```math
\boxed{\operatorname{erf}\sqrt{\frac{t_s}{\tau_p}}=\frac{I_F}{I_F+I_R}}
```

We solve the equation numerically (dimensionless $`x/L_p`$, $`t/\tau_p`$) and compare.

**Computed output.**

```
 I_R/I_F  t_s/tau numerical  Kingston  rel. diff
    0.25             0.8212    0.8212    1.6e-05
     0.5             0.4680    0.4680    1.7e-05
     1.0             0.2275    0.2275    5.2e-05
     2.0             0.0928    0.0928    4.0e-04
     4.0             0.0321    0.0321    8.6e-04
```

![p–n Junction Transport: Switching: reverse recovery.](../../figures/pn_junction_transport_07.png)

The numerical solution of the continuity equation reproduces Kingston's law. A larger reverse current extracts the stored charge faster, but the storage time scales with the lifetime: fast-recovery rectifiers are made by deliberately lowering $`\tau`$ (gold or platinum doping, or electron irradiation), and Schottky diodes, which store almost no minority charge, avoid the problem altogether.

## The MOSFET fluid analogy

### The picture

The notes model a MOSFET as two water reservoirs (source and drain) separated by a movable piston (the gate):

| Element | Analogy |
|---|---|
| electrons | water |
| quasi-Fermi level | water surface |
| gate voltage $`V_{GS}`$ | how far the piston is lowered |
| threshold $`V_t`$ | piston top level with the water surface |
| overdrive $`V_{ov}=V_{GS}-V_t`$ | depth of water over the piston (channel charge) |
| $`V_{DS}`$ | lowering of the drain reservoir |

**Sequence (from the notes):**

1. $`V_{GS}<V_t`$: the piston blocks the path; $`I_D=0`$ even with $`V_{DS}>0`$ (off state).
2. $`V_{GS}=V_t`$: the piston top reaches the surface (threshold).
3. $`V_{GS}>V_t`$, $`V_{DS}=0`$: water stands over the piston to depth $`V_{ov}`$, but both levels are equal: equilibrium, $`I_D=0`$.
4. $`V_{DS}<V_{ov}`$: the drain level is slightly lower, water flows in proportion to the level difference: **linear region**, $`I_D\propto V_{DS}`$.
5. $`V_{DS}\ge V_{ov}`$: the drain level falls below the piston top and water spills over the edge like a waterfall; lowering the drain further does not increase the flow: **saturation** (pinch-off).

The notes summarise this as $`I_D\propto\min(V_{ov},V_{DS})`$, with saturation beginning at $`V_{DS,sat}=V_{ov}`$.

### The square law behind the picture

The depth of water at position $`y`$ along the channel corresponds to the inversion charge, $`Q_i(y)=-C_{ox}[V_{ov}-V(y)]`$, where $`V(y)`$ is the channel potential (0 at the source, $`V_{DS}`$ at the drain). The drift current is

```math
I_D=-WQ_i(y)\,\mu\frac{dV}{dy}=\mu C_{ox}W\,[V_{ov}-V(y)]\frac{dV}{dy}.
```

$`I_D`$ is constant along the channel, so integrating from source to drain,

```math
I_DL=\mu C_{ox}W\int_0^{V_{DS}}(V_{ov}-V)\,dV\quad\Longrightarrow\quad\boxed{I_D=\mu C_{ox}\frac WL\left(V_{ov}V_{DS}-\frac{V_{DS}^2}{2}\right)}\quad(V_{DS}<V_{ov}).
```

At $`V_{DS}=V_{ov}`$ the charge (water depth) at the drain end reaches zero: pinch-off. Beyond it the current stays at

```math
\boxed{I_{D,sat}=\frac{\mu C_{ox}}{2}\frac WLV_{ov}^2}.
```

The channel-depth profile follows from $`I_D`$ constant: $`[V_{ov}-V(y)]^2=V_{ov}^2-\frac{2I_Dy}{\mu C_{ox}W}`$, a square-root shape that thins toward the drain, as drawn in Figure 8.8a.

In short-channel devices the lateral field exceeds the critical field of the carrier-transport notes, carriers reach $`v_{sat}`$, and $`I_{D,sat}\approx WC_{ox}v_{sat}V_{ov}`$ becomes nearly **linear** in $`V_{ov}`$, closer to the notes' $`I_D\propto V_{ov}`$.

![p–n Junction Transport: The square law behind the picture.](../../figures/pn_junction_transport_08.png)

The fluid picture captures the essential behaviour: no flow without a channel, flow proportional to the level difference for small $`V_{DS}`$, and a saturated flow once the drain end is pinched off. The square law makes it quantitative, and velocity saturation explains why short-channel transistors depart from it.

## Corrections to the handwritten notes

| Item | Notes | More precise statement |
|---|---|---|
| Sign convention | $`V>0`$ forward | opposite to the electrostatics notes ($`+V`$ on n side = reverse); the physics is unchanged |
| "For $`V>0`$, $`I=I_0e^{V/\phi_t}`$"; "for $`V<0`$, $`I=-I_0`$" | | valid for $`|V|\gg\phi_t`$ (≳100 mV); keep the $`-1`$ near zero bias |
| $`I=I_p(0)-I_n(0)`$ | | mixes coordinates (x into each side); the result, the sum of magnitudes, is correct |
| Narrow-base threshold $`W\lesssim L/2`$ | | 7.6% error; $`W\le L/6`$ for 1% |
| Diffusion capacitance | $`\frac{I}{\phi_t}\tau`$, $`\frac{I}{\phi_t}\frac{W^2}{2D}`$ | charge-control (switching) values; the small-signal capacitance is $`\tfrac12`$ (wide) and $`\tfrac23`$ (narrow) of these; $`dI/dV\approx I/\phi_t`$ needs forward bias |
| Ideal diode | | neglects depletion-region recombination, which dominates at low bias (ideality factor $`\rightarrow`$ 2) |
| MOSFET analogy $`I_D\propto\min(V_{ov},V_{DS})`$ | | qualitative; long-channel $`I_{D,sat}\propto V_{ov}^2`$, short-channel $`\approx`$ $`\propto V_{ov}`$ |

## Conclusions

1. **Diode equation.** Solving the minority-carrier continuity equation with the law of the junction and an ohmic contact gives a sinh profile and $`I=I_0(e^{V/\phi_t}-1)`$ with $`I_0=Aqn_i^2\sum D/[N L\tanh(W/L)]`$; a finite-difference solution agrees to about $`10^{-6}`$. Recombination converts minority to majority current while the total stays constant.
2. **Limits.** Wide base ($`W\ge2L`$, 3.6% error): the lifetime controls the current. Narrow base ($`W\le L/2`$, 7.6%): the width controls it and the lifetime drops out.
3. **Non-ideal behaviour.** Depletion-region recombination ($`\propto n_ie^{V/2\phi_t}`$) gives an ideality factor near 2 at low bias. $`I_0\propto n_i^2`$ doubles every few kelvin, and the forward voltage falls by about 2 mV/K.
4. **Stored charge.** Charge = current $`\times`$ storage time, with storage time $`\tau\tanh\frac{W}{2L}\tanh\frac{W}{L}`$, which reduces to $`\tau`$ (wide) and $`t_B=W^2/2D`$ (narrow). Diffusion capacitance overtakes depletion capacitance near 0.5 V forward. The exact small-signal capacitance is $`\tfrac12`$ and $`\tfrac23`$ of the charge-control values.
5. **Transistors.** $`\beta\approx\tau/t_B`$ and $`f\approx1/2\pi t_B`$: tens-of-nm bases give tens to hundreds of GHz.
6. **Switching.** A time-dependent continuity solution reproduces Kingston's storage-time law $`\operatorname{erf}\sqrt{t_s/\tau}=I_F/(I_F+I_R)`$.
7. **MOSFET analogy.** The water picture maps onto the gradual-channel square law, with pinch-off at $`V_{DS}=V_{ov}`$; velocity saturation makes short-channel saturation current nearly linear in $`V_{ov}`$.

**Possible extensions:** high-level injection (ideality $`\rightarrow`$ 2 at high current) and series resistance; the full bipolar transistor (emitter efficiency, Early effect); avalanche breakdown; the photodiode and solar-cell I–V under illumination; a full drift–diffusion–Poisson device simulation of a biased diode.
