# Generation, Recombination and the Continuity Equation: Carrier Lifetimes, Diffusion Lengths, Dielectric Relaxation and the Diode Law

**Abstract.** The transport equations of the previous notebook move carriers; this notebook adds the processes that create and destroy them, and combines both into the continuity equation. We derive optical generation from the Beer–Lambert law and relate thermal generation to $`n_i(T)`$. We derive the Shockley–Read–Hall (SRH) recombination rate from the capture and emission kinetics of a trap level, show that it reduces to the lifetime form $`R=\Delta n/\tau`$ only for minority carriers at low injection, and combine SRH, radiative and Auger processes into an effective lifetime versus doping. The continuity equation is derived from a carrier balance on a slab; a numerical Haynes–Shockley experiment solves it in space and time and recovers mobility, diffusivity and lifetime from the simulated pulse. In steady state the equation yields the diffusion length $`L=\sqrt{D\tau}`$, verified against a finite-difference boundary-value solution for long and short regions. Coupling the continuity equation to Gauss's law gives the dielectric relaxation time $`\tau_{di}=\rho\varepsilon`$; a self-consistent simulation recovers both $`\tau_{di}`$ and $`D`$ from the decay of a charge perturbation. Finally, quasi-Fermi levels give the mass-action law under bias, $`np=n_i^2e^{V/\phi_t}`$, which, combined with the steady-state continuity equation, yields the ideal diode equation; a numerical solution of the minority-carrier problem confirms it.

**Builds on:** the carrier-transport notebook (drift–diffusion currents, Einstein relation) and the extrinsic-semiconductor notebook ($`np=n_i^2`$, quasi-neutrality).

## Setup

**Computed output.**

```
kT/q = 25.85 mV,  eps_Si = 1.036e-12 F/cm
```

## Generation

Generation creates an electron–hole pair by lifting an electron from the valence to the conduction band. The energy (at least $`E_g`$) can come from:

| Mechanism | Energy source | Significance |
|---|---|---|
| **Thermal** | lattice vibrations | balances recombination in equilibrium; sets $`n_i(T)`$ and leakage currents |
| **Optical** | photons with $`h\nu\ge E_g`$ | photodetectors, solar cells, image sensors |
| **High-field: tunnelling** | strong fields bending the bands (band-to-band, Zener) | Zener diodes, gate-induced drain leakage |
| **High-field: impact ionisation** | energetic carriers knocking out bonded electrons | avalanche breakdown, avalanche photodiodes |
| **Ionising radiation** | particles, X-rays, $`\gamma`$-rays | soft errors; radiation-hardened ("rad-hard") design |

### Optical generation: Beer–Lambert law

A photon flux $`\Phi(x)`$ (photons cm$`^{-2}`$s$`^{-1}`$) entering the surface at $`x=0`$ is absorbed with probability $`\alpha\,dx`$ in a thin layer $`dx`$, where $`\alpha`$ is the absorption coefficient:

```math
\frac{d\Phi}{dx}=-\alpha\Phi\quad\Longrightarrow\quad\Phi(x)=\Phi_0e^{-\alpha x}.
```

Each absorbed photon creates one pair, so the generation rate per unit volume is the photon loss per unit depth:

```math
\boxed{G(x)=-\frac{d\Phi}{dx}=\alpha\Phi_0e^{-\alpha x}}
```

$`1/\alpha`$ is the **absorption depth**. In an indirect-gap material like Si it varies by four orders of magnitude across the visible and near-infrared.

**Computed output.**

```
wavelength  1/alpha (um)  absorbed in 180 um  absorbed in 2 um
    400 nm         0.105              100.0%            100.0%
    500 nm         0.909              100.0%             88.9%
    700 nm          5.26              100.0%             31.6%
    900 nm          32.3               99.6%              6.0%
   1050 nm           625               25.0%              0.3%
```

![Generation and Recombination: Optical generation: Beer–Lambert law.](../../figures/generation_recombination_01.png)

Blue light is absorbed in the top 0.1 $`\mu`$m, near the surface where defects are abundant; near-infrared light penetrates hundreds of micrometres and is only partly absorbed even by a 180 $`\mu`$m wafer. Generated carriers must then reach the junction before recombining, which is why the diffusion length (Section 5) governs solar-cell efficiency.

**Thermal generation** is always present. In equilibrium it is exactly balanced by recombination; the balance point is the equilibrium density, $`n_0p_0=n_i^2`$. Its strong temperature dependence ($`n_i`$ grows by four orders of magnitude from 300 to 500 K) is the origin of the steep temperature dependence of leakage currents.

## Recombination and the Shockley–Read–Hall model

### The lifetime model of the notes

The notes assume the recombination rate is proportional to the carrier density. If an electron survives on average for a time $`\tau_n`$, then $`n`$ electrons per cm$`^{3}`$ recombine in $`\tau_n`$ seconds, so

```math
R_n=\frac{n}{\tau_n}\qquad(\mathrm{cm^{-3}s^{-1}}).
```

Recombination physically needs **both** an electron and a hole, so it cannot depend on $`n`$ alone. The rest of this section derives the proper rate and shows when the notes' form is correct.

### Derivation of the SRH rate

In silicon (indirect gap) most recombination proceeds through **trap** levels at energy $`E_t`$ in the gap, of density $`N_t`$, created by defects or impurities such as Fe and Au. A trap occupied with probability $`f_t`$ takes part in four processes:

| Process | Rate (cm$`^{-3}`$s$`^{-1}`$) |
|---|---|
| (a) electron capture from conduction band | $`r_a=c_n\,n\,N_t(1-f_t)`$ |
| (b) electron emission to conduction band | $`r_b=e_n\,N_tf_t`$ |
| (c) hole capture (electron drops to valence band) | $`r_c=c_p\,p\,N_tf_t`$ |
| (d) hole emission | $`r_d=e_p\,N_t(1-f_t)`$ |

**Emission coefficients from detailed balance.** In equilibrium $`r_a=r_b`$ and $`r_c=r_d`$ separately, with $`f_t`$ the Fermi function at $`E_t`$. This gives

```math
e_n=c_nn_1,\quad n_1=n_ie^{(E_t-E_i)/kT};\qquad e_p=c_pp_1,\quad p_1=n_ie^{(E_i-E_t)/kT},
```

where $`n_1`$ and $`p_1`$ are the electron and hole densities that would exist if $`E_F`$ were at $`E_t`$. Note $`n_1p_1=n_i^2`$.

**Steady state of the trap.** The trap population is constant, so electrons enter and leave at equal rates: $`r_a-r_b=r_c-r_d`$, i.e.

```math
c_nnN_t(1-f_t)-c_nn_1N_tf_t=c_ppN_tf_t-c_pp_1N_t(1-f_t)\;\Longrightarrow\;f_t=\frac{c_nn+c_pp_1}{c_n(n+n_1)+c_p(p+p_1)}.
```

**Net recombination** is $`U=r_a-r_b`$. Substituting $`f_t`$ and simplifying (the $`n_1p_1=n_i^2`$ identity collects the terms):

```math
\boxed{U=\frac{np-n_i^2}{\tau_p(n+n_1)+\tau_n(p+p_1)}},\qquad\tau_n=\frac{1}{c_nN_t},\quad\tau_p=\frac{1}{c_pN_t}.
```

**Physical content.**

- $`U\propto np-n_i^2`$: positive (net recombination) when $`np>n_i^2`$, negative (net generation) when $`np<n_i^2`$, zero in equilibrium. This is the same driving force that appears in the mass-action law under bias (Section 7).
- The denominator is smallest when $`n_1\approx p_1`$, i.e. $`E_t\approx E_i`$: **mid-gap traps are the most effective recombination centres.** That is why Au, Fe and Cu, which have mid-gap levels, are harmful in Si.

### Recovering the notes' $`R=\Delta n/\tau`$

Take p-type material ($`p_0=N_a`$) with a mid-gap trap ($`n_1=p_1=n_i`$) and a small excess $`\Delta n=\Delta p\ll N_a`$ (**low-level injection**). Then $`np-n_i^2=(n_0+\Delta n)(p_0+\Delta n)-n_0p_0\approx p_0\,\Delta n`$, and the denominator is $`\approx\tau_np_0`$:

```math
U\approx\frac{p_0\,\Delta n}{\tau_np_0}=\boxed{\frac{\Delta n}{\tau_n}}=\frac{n-n_0}{\tau_n}.
```

This is the form used in the notes, valid for **minority carriers at low injection**, with $`\tau_n`$ the minority-carrier lifetime. At high injection ($`\Delta n\gg N_a`$) the rate becomes $`\Delta n/(\tau_n+\tau_p)`$.

**Computed output.**

```
dn = 1e+10: U / (dn/tau_n) = 1.0000
dn = 1e+14: U / (dn/tau_n) = 0.9902
dn = 1e+16: U / (dn/tau_n) = 0.6667
dn = 1e+18: U / (dn/tau_n) = 0.5025
trap at E_t - E_i = +0.30 eV: lifetime 1.1x that of a mid-gap trap
trap at E_t - E_i = +0.45 eV: lifetime 37.0x that of a mid-gap trap
trap at E_t - E_i = -0.45 eV: lifetime 37.0x that of a mid-gap trap
```

![Generation and Recombination: Recovering the notes' $`R=\Delta n/\tau`$.](../../figures/generation_recombination_02.png)

### Other recombination channels and the effective lifetime

Two further processes act in parallel with SRH, and their rates add:

- **Radiative** (band-to-band, emitting a photon): $`U_{rad}=B(np-n_i^2)`$. Strong in direct-gap GaAs ($`B\approx10^{-10}`$ cm$`^{3}`$/s), weak in Si ($`B\approx4.7\times10^{-15}`$ cm$`^{3}`$/s). At low injection in p-type material, $`\tau_{rad}=1/(BN_a)`$.
- **Auger** (the recombination energy is given to a third carrier): $`U_{Aug}=(C_nn+C_pp)(np-n_i^2)`$. It scales with the square of the doping and dominates in heavily doped regions: $`\tau_{Aug}\approx1/(C_pN_a^2)`$.

Since rates add and each is $`\Delta n/\tau_i`$ at low injection,

```math
\frac{1}{\tau_{eff}}=\frac1{\tau_{SRH}}+\frac1{\tau_{rad}}+\frac1{\tau_{Aug}}.
```

**Computed output.**

```
N_a = 1e+15: tau_rad = 2.1e-01 s, tau_Auger = 1.0e+01 s
N_a = 1e+17: tau_rad = 2.1e-03 s, tau_Auger = 1.0e-03 s
N_a = 1e+19: tau_rad = 2.1e-05 s, tau_Auger = 1.0e-07 s
```

![Generation and Recombination: Other recombination channels and the effective lifetime.](../../figures/generation_recombination_03.png)

In lightly doped silicon the lifetime is limited by defects (SRH) and can reach milliseconds in very pure material. Above about $`10^{17}`$–$`10^{18}`$ cm$`^{-3}`$ (depending on defect content) Auger recombination takes over and the lifetime falls as $`N^{-2}`$: about 100 ns at $`10^{19}`$ and 1 ns at $`10^{20}`$ cm$`^{-3}`$. Radiative recombination is negligible in Si, which is why silicon is a poor light emitter.

## The continuity equation

### Derivation

Consider a slab of cross-section $`A`$ between $`x`$ and $`x+\Delta x`$. Electron current $`I_n`$ crosses the face at $`x`$ and $`I_n+\Delta I_n`$ the face at $`x+\Delta x`$. The electron particle flux is $`-I_n/(qA)`$ per unit area (negative charge), so the net number of electrons entering per unit time is

```math
\frac{-I_n(x)}{q}-\frac{-I_n(x+\Delta x)}{q}=\frac{\Delta I_n}{q}.
```

Dividing by the volume $`A\Delta x`$ and adding generation and recombination inside the slab:

```math
\frac{\Delta n}{\Delta t}=\frac{(I_n+\Delta I_n)-I_n}{q(A\Delta x)}+G_n-R_n.
```

Taking $`\Delta t\to0`$, $`\Delta x\to0`$ and writing $`J_n=I_n/A`$:

```math
\frac{\partial n}{\partial t}=\frac1q\frac{\partial J_n}{\partial x}+G_n-R_n.
```

**Thermal generation from equilibrium.** In equilibrium $`\partial n/\partial t=0`$ and $`\partial J_n/\partial x=0`$, so $`G_n=R_n=n_0/\tau_n`$. Thermal generation does not depend on the excess carriers, so this value holds out of equilibrium too, and $`G_n-R_n=(n_0-n)/\tau_n`$ (any additional external generation $`G_L`$ is added separately):

```math
\boxed{\frac{\partial n}{\partial t}=\frac1q\frac{\partial J_n}{\partial x}+\frac{n_0-n}{\tau_n}+G_L},\qquad\boxed{\frac{\partial p}{\partial t}=-\frac1q\frac{\partial J_p}{\partial x}+\frac{p_0-p}{\tau_p}+G_L}
```

The current term changes sign for holes because their charge is $`+q`$.

### Minority-carrier transport equation

For minority holes in uniform n-type material in a constant field $`F`$, $`J_p=qp\mu_pF-qD_p\,\partial p/\partial x`$, and with $`\Delta p=p-p_0`$:

```math
\frac{\partial\Delta p}{\partial t}=-\mu_pF\frac{\partial\Delta p}{\partial x}+D_p\frac{\partial^2\Delta p}{\partial x^2}-\frac{\Delta p}{\tau_p}+G_L.
```

The three terms on the right are **drift** (translation), **diffusion** (spreading) and **recombination** (decay). For an initial pulse of $`N_0`$ holes per cm$`^{2}`$ at $`x=0`$, the exact solution is

```math
\Delta p(x,t)=\frac{N_0}{\sqrt{4\pi D_pt}}\exp\!\left[-\frac{(x-\mu_pFt)^2}{4D_pt}\right]e^{-t/\tau_p}.
```

### A numerical Haynes–Shockley experiment

In the classic Haynes–Shockley experiment (1951) a short light pulse injects minority carriers into a bar under a field, and a probe downstream records the arriving pulse. From the arrival time, width and area one obtains $`\mu`$, $`D`$ and $`\tau`$ independently, a direct test of the continuity equation and of the Einstein relation. We solve the equation by finite differences, then "measure" the pulse as an experimentalist would.

**Computed output.**

```
                  input  extracted
    mobility      462.0      462.0   cm^2/V s
         D_p     11.942     11.915   cm^2/s
       tau_p     10.000      9.999   us
        D/mu      25.85      25.79   mV (Einstein)
max deviation of numerical pulse from exact solution: 9.0e-04
```

![Generation and Recombination: A numerical Haynes–Shockley experiment.](../../figures/generation_recombination_04.png)

The finite-difference solution matches the analytic one, and the moments of the simulated pulse return the input $`\mu_p`$, $`D_p`$ and $`\tau_p`$, with $`D/\mu=kT/q`$. Drift and diffusion only redistribute carriers; the pulse area, the total number of excess holes, falls solely through recombination, as the continuity equation requires.

## Steady state: the diffusion length

### Derivation

Under steady conditions (DC bias or constant illumination elsewhere), $`\partial n/\partial t=0`$. In a field-free region diffusion dominates, $`J_n=qD_n\partial n/\partial x`$, so $`\frac1q\frac{\partial J_n}{\partial x}=D_n\frac{\partial^2n}{\partial x^2}`$ and

```math
0=D_n\frac{\partial^2n}{\partial x^2}+\frac{n_0-n}{\tau_n}.
```

With the excess density $`\Delta n=n-n_0`$ (and $`\partial^2\Delta n/\partial x^2=\partial^2n/\partial x^2`$ since $`n_0`$ is constant):

```math
\frac{\partial^2\Delta n}{\partial x^2}=\frac{\Delta n}{D_n\tau_n}=\frac{\Delta n}{L_n^2},\qquad\boxed{L_n=\sqrt{D_n\tau_n}}
```

The general solution is $`\Delta n(x)=Ae^{x/L_n}+Be^{-x/L_n}`$.

**Long region** ($`\Delta n(\infty)=0`$): $`A=0`$, $`B=\Delta n(0)`$:

```math
\boxed{\Delta n(x)=\Delta n(0)\,e^{-x/L_n}},\qquad n(x)=n_0+[n(0)-n_0]e^{-x/L_n}.
```

**Region of finite width $`W`$** ending at an ohmic contact, where excess carriers recombine instantly ($`\Delta n(W)=0`$):

```math
\Delta n(x)=\Delta n(0)\frac{\sinh[(W-x)/L_n]}{\sinh(W/L_n)}.
```

The diffusion current entering at $`x=0`$ is

```math
J_n(0)=qD_n\left|\frac{d\Delta n}{dx}\right|_0=\frac{qD_n\Delta n(0)}{L_n\tanh(W/L_n)}\;\to\;\begin{cases}qD_n\Delta n(0)/L_n & W\gg L_n\\ qD_n\Delta n(0)/W & W\ll L_n\end{cases}
```

A short region has an almost linear profile and carries a larger current, because carriers reach the contact before recombining.

### Numerical check

We solve $`D\Delta n''-\Delta n/\tau=0`$ as a finite-difference boundary-value problem and compare with the analytic profiles and currents.

**Computed output.**

```
D_n = 30.6 cm^2/s, tau = 1 us, L_n = 55.3 um

 W (um)    W/L  J(0) numeric (A/cm2)  J(0) analytic   qD dn/L   qD dn/W
     10   0.18            4.9565e-02     4.9565e-02  8.86e-03  4.90e-02
     50   0.90            1.2342e-02     1.2342e-02  8.86e-03  9.81e-03
    200   3.62            8.8760e-03     8.8761e-03  8.86e-03  2.45e-03
   1000  18.08            8.8616e-03     8.8633e-03  8.86e-03  4.90e-04
```

![Generation and Recombination: Numerical check.](../../figures/generation_recombination_05.png)

The numerical and analytic solutions agree. A solar cell collects carriers generated within about one diffusion length of the junction, so a 180 $`\mu`$m wafer needs $`L_n\gtrsim200`$ $`\mu`$m, i.e. minority lifetimes above roughly 10 $`\mu`$s. Conversely, a bipolar transistor's base must be much thinner than $`L_n`$ so that injected carriers cross it without recombining; there, the short-region formula $`J\approx qD\Delta n/W`$ applies.

## Dielectric relaxation

### Derivation

Excess **majority** carriers behave very differently from minority carriers. Suppose excess electrons $`\Delta n`$ appear in n-type material. On the short timescale of interest recombination is negligible, so the continuity equation reduces to

```math
\frac{\partial\Delta n}{\partial t}=\frac1q\frac{\partial J_n}{\partial x}.
```

The majority current is drift, $`J_n=\sigma_nF`$, so $`\partial J_n/\partial x=\sigma_n\,\partial F/\partial x`$. The excess electrons are an unbalanced charge density $`-q\Delta n`$, which by Gauss's law (Maxwell's first equation, $`\nabla\cdot\vec F=\rho/\varepsilon`$) gives

```math
\frac{\partial F}{\partial x}=\frac{-q\Delta n}{\varepsilon_{Si}}.
```

Combining,

```math
\frac{\partial\Delta n}{\partial t}=\frac1q\sigma_n\frac{-q\Delta n}{\varepsilon_{Si}}=-\frac{\sigma_n}{\varepsilon_{Si}}\Delta n\;\Longrightarrow\;\int_{\Delta n(0)}^{\Delta n(t)}\frac{d\Delta n}{\Delta n}=-\frac{\sigma_n}{\varepsilon_{Si}}\int_0^tdt,
```

```math
\boxed{\Delta n(t)=\Delta n(0)e^{-t/\tau_{di}}},\qquad\boxed{\tau_{di}=\frac{\varepsilon_{Si}}{\sigma_n}=\rho_n\varepsilon_{Si}}
```

An excess of charge creates a field that drives a current that removes the excess: the RC time of a capacitor discharging through its own dielectric. It is the response time of the majority carriers.

### Including diffusion

The full majority current also has a diffusion term. For a sinusoidal charge perturbation $`\Delta n\propto\cos kx`$, $`J_n=\sigma F+qD_n\partial n/\partial x`$ gives

```math
\frac{\partial\Delta n}{\partial t}=-\left(\frac1{\tau_{di}}+D_nk^2\right)\Delta n.
```

Long-wavelength perturbations decay at the dielectric rate; short ones decay faster, by diffusion. The two are equal at $`k=1/L_D`$, where $`L_D=\sqrt{\varepsilon kT/(q^2N)}`$ is the **Debye length**, the shortest distance over which a charge imbalance can exist in equilibrium.

### Self-consistent simulation

We solve the coupled continuity–drift–diffusion–Poisson problem for majority electrons in n-type Si, with periodic boundaries, starting from a small sinusoidal perturbation, and measure the decay rate for several wavelengths. Plotting the rate against $`k^2`$ should give a straight line with intercept $`1/\tau_{di}`$ and slope $`D_n`$.

**Computed output.**

```
N_d = 1e+14: rho = 44.5 ohm cm, tau_di = 46.07 ps, Debye length = 0.409 um

fit: intercept 1/tau_di -> tau_di = 46.02 ps (theory 46.07 ps)
     slope -> D_n = 36.21 cm^2/s (theory 36.29)
```

**Computed output.**

```
notes' example: rho = 6 kOhm cm -> tau_di = 6.22 ns;  1 Ohm cm -> 1.04 ps
```

![Generation and Recombination: Self-consistent simulation.](../../figures/generation_recombination_06.png)

The self-consistent simulation recovers both the dielectric relaxation time and the diffusion coefficient from the dispersion relation of the decay rate. The physical consequences:

1. **Quasi-neutrality.** Wherever majority carriers are plentiful, net charge disappears within $`\tau_{di}`$ (about a picosecond in a 1 $`\Omega\cdot`$cm wafer) over distances longer than the Debye length. Outside depletion regions one can set the net charge to zero and $`\Delta n\approx\Delta p`$: injected minority carriers are immediately accompanied by an equal majority excess, and the pair then decays with the minority lifetime.
2. **Two separate timescales.** Majority response (ps) is about $`10^6`$ times faster than minority recombination ($`\mu`$s). Majority-carrier devices (MOSFETs, Schottky diodes) are fast; minority-carrier devices (p–n diodes, BJTs) are slowed by stored minority charge.

## The mass-action law under bias and the diode equation

### Boltzmann relation between two points

If two points have Fermi levels $`E_{F1}`$ and $`E_{F2}`$, then with $`n=n_ie^{(E_F-E_i)/kT}`$ at each,

```math
\frac{n_1}{n_2}=e^{(E_{F1}-E_{F2})/kT}.
```

A potential difference $`V`$ shifts electron energies by $`-qV`$, so $`E_{F1}-E_{F2}=(-q)(-V)=qV`$ and

```math
\boxed{\frac{n_1}{n_2}=e^{V/\phi_t}},\qquad\phi_t=\frac{kT}{q}.
```

Carrier densities depend **exponentially** on voltage: a factor $`e`$ per 25.9 mV, or 10 per 59.5 mV at 300 K.

### Quasi-Fermi levels

Out of equilibrium electrons and holes are each in equilibrium among themselves (intraband scattering takes ~ps) but not with each other (recombination takes ~$`\mu`$s). Each population is described by its own **quasi-Fermi level**:

```math
n=n_ie^{(F_n-E_i)/kT},\qquad p=n_ie^{(E_i-F_p)/kT}\quad\Longrightarrow\quad np=n_i^2e^{(F_n-F_p)/kT}.
```

In a p–n junction under forward bias $`V`$, the quasi-Fermi levels are flat across the thin depletion region and separated by the applied voltage, $`F_n-F_p=qV`$, so at the depletion-region edges

```math
\boxed{np=n_i^2e^{V/\phi_t}}
```

This is the **law of the junction**. Since the majority density is unchanged at low injection ($`p\approx N_a`$ on the p side), the minority density at the edge is

```math
n_p(\text{edge})=\frac{n_i^2}{N_a}e^{V/\phi_t}=n_{p0}e^{V/\phi_t},\qquad\Delta n_p(\text{edge})=n_{p0}\left(e^{V/\phi_t}-1\right).
```

### Derivation of the ideal diode equation

The injected minority electrons diffuse into the neutral p region and recombine: this is exactly the steady-state problem of Section 5, with boundary value $`\Delta n(0)=n_{p0}(e^{V/\phi_t}-1)`$. For a long region the current is

```math
J_n=\frac{qD_n}{L_n}\Delta n(0)=\frac{qD_nn_{p0}}{L_n}\left(e^{V/\phi_t}-1\right),
```

and similarly for holes injected into the n side. The total current (both carrier currents are continuous across the thin depletion region) is

```math
\boxed{I=I_s\left(e^{V/\phi_t}-1\right),\qquad I_s=qAn_i^2\left(\frac{D_n}{L_nN_a}+\frac{D_p}{L_pN_d}\right)}
```

Every ingredient comes from this set of notes: generation and recombination (lifetime), the continuity equation, the diffusion length and the mass-action law under bias.

### Numerical verification

We solve the minority-carrier continuity equations on each neutral side numerically (Section 5 solver, now with long regions) using the boundary values from the law of the junction, compute the diffusion currents at the depletion edges, and compare with the Shockley formula over the whole bias range.

**Computed output.**

```
D_n = 30.6, D_p = 11.1 cm^2/s; L_n = 55.3, L_p = 33.3 um; I_s = 1.420e-15 A
max |I_num/I_shockley - 1| over -0.3..0.7 V: 3.7e-05
I(0.6 V) = 17.1 uA,  I(0.7 V) = 0.82 mA
```

**Computed output.**

```
I_s doubles every 4.1 K near room temperature (n_i^2 thermal generation)
```

![Generation and Recombination: Numerical verification.](../../figures/generation_recombination_07.png)

The numerical solution of the minority-carrier continuity equations reproduces the Shockley diode equation over the whole bias range. The saturation current $`I_s\propto n_i^2`$ inherits the temperature dependence of thermal generation and doubles about every 4 K near room temperature, which is why diode leakage and the forward-voltage drop are so temperature-sensitive (a forward-biased diode is a common on-chip thermometer).

## Corrections to the handwritten notes

| Item | Notes | More precise statement |
|---|---|---|
| "Tunnelling generation $`\rightarrow`$ avalanche/breakdown, Zener, band-to-band" | avalanche listed as tunnelling | Zener and band-to-band generation are tunnelling; **avalanche is impact ionisation** by energetic carriers |
| $`R_n=n/\tau_n`$ | for any electrons | recombination needs both carriers ($`U\propto np-n_i^2`$, SRH); $`\Delta n/\tau`$ holds for **minority** carriers at **low injection** (Section 3.3) |
| "$`n_0`$ $`\rightarrow`$ generated carrier concentration" | | $`n_0`$ is the **equilibrium** density; thermal generation is the rate $`G=n_0/\tau_n`$ |
| Dielectric relaxation "when $`G_n=R_n`$" | | the actual assumption is that recombination is **negligible** on the ps timescale |
| Quasi-Fermi split in a uniformly biased bar ("under higher voltage") | sketch | a resistor carries current without injection; $`F_n`$ and $`F_p`$ tilt together. Splitting needs injection (junction, injecting contact, light); $`np=n_i^2e^{V/\phi_t}`$ holds at the depletion edges of a junction |
| $`\Delta n(x)=\Delta n(0)e^{-x/L_n}`$ | general | for regions much longer than $`L_n`$; short regions give a sinh (nearly linear) profile (Section 5) |

## Conclusions

1. **Generation.** Optical generation follows $`G=\alpha\Phi_0e^{-\alpha x}`$, with absorption depths in Si from 0.1 $`\mu`$m (400 nm) to 600 $`\mu`$m (1050 nm). Thermal generation sets $`n_i(T)`$.
2. **Recombination.** The SRH rate $`U=(np-n_i^2)/[\tau_p(n+n_1)+\tau_n(p+p_1)]`$ follows from trap kinetics and detailed balance. It reduces to the notes' $`\Delta n/\tau`$ for minority carriers at low injection (to 0.01% at $`\Delta n=10^{10}`$) and halves at high injection. Mid-gap traps are the most effective. Auger recombination limits the lifetime above about $`10^{18}`$ cm$`^{-3}`$.
3. **Continuity.** A carrier balance gives $`\partial n/\partial t=\frac1q\partial J_n/\partial x+(n_0-n)/\tau_n`$. A numerical Haynes–Shockley experiment solves it and recovers $`\mu`$, $`D`$, $`\tau`$ and the Einstein relation from the pulse moments.
4. **Diffusion length.** Steady state gives $`L=\sqrt{D\tau}`$ and exponential (long) or sinh (short) profiles, confirmed by a boundary-value solution; $`L\approx55`$ $`\mu`$m for $`\tau=1`$ $`\mu`$s at $`10^{16}`$ cm$`^{-3}`$.
5. **Dielectric relaxation.** Gauss's law in the continuity equation gives $`\tau_{di}=\rho\varepsilon`$ (6.2 ns at 6 k$`\Omega\cdot`$cm, 1 ps at 1 $`\Omega\cdot`$cm). A self-consistent drift–diffusion–Poisson simulation recovers $`\tau_{di}`$ and $`D`$ from the decay rate $`1/\tau_{di}+Dk^2`$, explaining quasi-neutrality.
6. **Bias.** Quasi-Fermi levels give $`np=n_i^2e^{V/\phi_t}`$. Combined with the steady-state continuity equation this yields the Shockley diode equation, verified numerically, with $`I_s\propto n_i^2`$ doubling about every 4 K.

**Possible extensions:** generation–recombination current in the depletion region (ideality factor 2); surface recombination velocity as a boundary condition; high-injection effects; photocurrent and the solar-cell I–V curve; transient switching of a diode (stored charge and reverse recovery).
