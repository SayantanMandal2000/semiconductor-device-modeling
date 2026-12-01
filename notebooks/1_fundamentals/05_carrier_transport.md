# Carrier Transport in Semiconductors: Drift, Diffusion, Velocity Saturation, Fermi-Level Invariance and the Einstein Relation

**Abstract.** Carriers in a semiconductor move in response to gradients: of electrostatic potential (drift) and of concentration (diffusion). We derive the mobility from a momentum-relaxation (Drude) model, $`\mu=q\tau/m^*`$, including its transient response and its temperature and doping dependence through Matthiessen's rule. We analyse the empirical velocity–field relations used in the notes, derive their low- and high-field limits and the critical field $`F_c=v_{sat}/\mu`$, and show their consequence for the current–voltage characteristic of short conductors. We derive the drift current and conductivity, and obtain Fick's law and the diffusion equation from a random walk, verifying the analytic solution by finite differences. A Monte Carlo simulation of 40 000 scattering electrons measures mobility and diffusivity from the same particles and recovers the Einstein relation $`D/\mu=kT/q`$ to better than 1%. We prove that the Fermi level is constant in equilibrium by detailed balance, show that the electron current is $`J_n=\mu_n n\,\partial E_F/\partial x`$, demonstrate the exact cancellation of drift and diffusion in a graded and a p–n structure, and extend the Einstein relation to degenerate doping, where it exceeds $`kT/q`$.

**Builds on:** the free-carrier and extrinsic-semiconductor notebooks ($`n = n_ie^{(E_F-E_i)/kT}`$, $`np=n_i^2`$).

## Theory overview: motion driven by gradients

The notes state that any classical motion of carriers is driven by a gradient:

| Gradient | Transport | Current |
|---|---|---|
| electrostatic potential $`\phi`$ (field $`\vec F=-\nabla\phi`$) | **drift** | $`J=\sigma F`$ |
| carrier concentration $`n`$, $`p`$ | **diffusion** | $`J\propto\nabla n`$ |
| temperature $`T`$ | thermoelectric (Seebeck, Peltier) | $`J\propto\nabla T`$ |

The first two combine into the **drift–diffusion equations**, the basis of almost all device modelling:

```math
\vec J_n = qn\mu_n\vec F+qD_n\nabla n,\qquad \vec J_p = qp\mu_p\vec F-qD_p\nabla p.
```

They contain four material parameters, $`\mu_n,\mu_p,D_n,D_p`$. This notebook derives where each comes from, when the linear relation $`v=\mu F`$ fails, and why $`D`$ and $`\mu`$ are not independent.

## Setup

**Computed output.**

```
kT/q at 300 K = 25.85 mV
```

## Mobility: the Drude model

### Momentum relaxation

An electron in a crystal is accelerated by an applied force and repeatedly scattered by phonons and ionised impurities. If the mean time between momentum-randomising collisions is $`\tau`$, collisions remove momentum at an average rate $`m^*v/\tau`$. Newton's law for the average (drift) velocity is

```math
m^*\frac{dv}{dt}=qF-\frac{m^*v}{\tau}.
```

(We write $`qF`$ for a carrier of charge $`q`$; for electrons replace $`q\to-q`$.)

**Steady state** ($`dv/dt=0`$):

```math
v_d=\frac{q\tau}{m^*}F\equiv\mu F,\qquad\boxed{\mu=\frac{q\tau}{m^*}}
```

Mobility is large when collisions are rare (large $`\tau`$) and the carrier is light (small $`m^*`$).

**Transient.** Solving the linear ODE with $`v(0)=0`$:

```math
v(t)=\mu F\left(1-e^{-t/\tau}\right).
```

The drift velocity reaches its steady value within a few $`\tau`$, which in silicon is a fraction of a picosecond. This is why $`v=\mu F`$ can be used instantaneously in all but the fastest devices.

### Numbers for silicon

**Computed output.**

```
electron momentum relaxation time tau = mu m*/q = 0.207 ps
rms thermal speed sqrt(3kT/m*)        = 2.29e+07 cm/s
mean free path v_th * tau            = 47.4 nm
drift speed at 1 kV/cm                = 1.40e+06 cm/s  (6.1% of thermal speed)
```

![Carrier Transport: Numbers for silicon.](../../figures/carrier_transport_01.png)

The random thermal motion (about $`2\times10^7`$ cm/s) is roughly ten times faster than the drift at typical fields. Drift is a small bias superimposed on fast random motion, and the mean free path between collisions is only a few tens of nanometres.

### Temperature and doping: Matthiessen's rule

Independent scattering mechanisms add their scattering **rates**: $`1/\tau=1/\tau_L+1/\tau_I`$. Since $`\mu\propto\tau`$,

```math
\boxed{\frac1\mu=\frac1{\mu_L}+\frac1{\mu_I}}
```

- **Lattice (phonon) scattering**: more phonons at higher $`T`$, so $`\mu_L`$ falls, roughly as $`T^{-3/2}`$ (measured exponent about $`-2.4`$ for Si electrons).
- **Ionised-impurity scattering**: fast carriers are deflected less by the Coulomb field of an ion, so $`\mu_I\propto T^{3/2}/N_I`$; it dominates at low $`T`$ and high doping.

The total mobility therefore has a maximum at an intermediate temperature that moves upward with doping.

**Computed output.**

```
N = 1e+14: mobility peaks at T = 50 K (below plotted range)
N = 1e+16: mobility peaks at T = 138 K
N = 1e+17: mobility peaks at T = 249 K
N = 1e+18: mobility peaks at T = 447 K
```

![Carrier Transport: Temperature and doping: Matthiessen's rule.](../../figures/carrier_transport_02.png)

At low doping the lattice term dominates over the whole range and mobility simply falls with temperature. At $`10^{17}`$–$`10^{18}`$ cm$`^{-3}`$ impurity scattering takes over at low $`T`$, producing the characteristic peak. (The model is a simple two-term illustration calibrated at one point; the 300 K doping dependence in Figure 5.2b uses the standard empirical fit.)

## Velocity saturation at high fields

### The empirical model in the notes

Measured velocity–field curves in Si are fitted by (Caughey–Thomas form)

```math
|v_{dn}|=\frac{(F/F_c)\,v_{n,sat}}{\left[1+(F/F_c)^2\right]^{1/2}},\qquad |v_{dp}|=\frac{(F/F_c)\,v_{p,sat}}{1+F/F_c}.
```

**Low-field limit** ($`F\ll F_c`$): the denominators tend to 1:

```math
|v_d|\approx\frac{v_{sat}}{F_c}F=\mu F\quad\Longrightarrow\quad\boxed{F_c=\frac{v_{sat}}{\mu}}
```

so the critical field is not an independent parameter: it is where the ohmic line $`\mu F`$ would reach $`v_{sat}`$. Because $`\mu_p<\mu_n`$, holes have a larger $`F_c`$.

**High-field limit** ($`F\gg F_c`$): electrons, $`\sqrt{1+(F/F_c)^2}\to F/F_c`$; holes, $`1+F/F_c\to F/F_c`$; both give $`|v_d|\to v_{sat}`$. The effective mobility $`\mu_{\text{eff}}=v_d/F\to v_{sat}/F`$ falls inversely with field.

**At $`F=F_c`$**: electrons reach $`v_{sat}/\sqrt2=71\%`$, holes $`v_{sat}/2=50\%`$. The exponent ($`\beta=2`$ vs 1) sets how sharply each carrier bends into saturation.

### Physical origin

Above $`F_c`$ carriers gain energy from the field faster than acoustic phonons can remove it. Once their energy reaches the **optical-phonon energy** $`\hbar\omega_{op}`$ (63 meV in Si), they emit optical phonons, each removing a large quantum of energy. A simple estimate that balances this emission against the energy supplied by the field gives

```math
v_{sat}\approx\sqrt{\frac{8\hbar\omega_{op}}{3\pi m^*}},
```

independent of the field.

**Computed output.**

```
F_c (electrons) = v_sat/mu = 7.1 kV/cm,  F_c (holes) = 18.7 kV/cm
optical-phonon estimate: v_sat ~ 1.9e+07 cm/s (measured 1.0e+07; the simple model is an upper bound)
at F = F_c: v_n/v_sat = 0.707, v_p/v_sat = 0.500
```

**Computed output.**

```
saturated current q n A v_sat = 1.60 mA, independent of L
```

![Carrier Transport: Physical origin.](../../figures/carrier_transport_03.png)

For a long bar the I–V curve is ohmic over the whole voltage range; for a short one, the current saturates at $`qnAv_{sat}`$, **independent of length**. Shrinking a device beyond this point no longer increases its current. In modern transistors with 10–50 nm channels, 1 V produces 200–1000 kV/cm, far above $`F_c`$, so velocity saturation, not mobility, limits the drive current. At around 1 MV/cm a different process takes over: tunnelling through the band gap or thin barriers.

## Drift current and conductivity

### Derivation

Consider a bar of cross-section $`A`$ with electron density $`n`$ and field $`F=-\partial\phi/\partial x`$.

**1.** A slice of length $`dx`$ contains $`n\,A\,dx`$ electrons, of total charge $`-qnA\,dx`$.

**2.** This charge passes a cross-section in time $`dt`$, so the current is

```math
I=\frac{-qnA\,dx}{dt}=-qnA\,v_{dn}.
```

**3.** Dividing by the area: $`J_n=I/A=-qn\,v_{dn}`$.

**4.** Electrons move **against** the field, $`v_{dn}=-\mu_nF`$ (negative charge), so

```math
J_n=-qn(-\mu_nF)=\boxed{qn\mu_nF}.
```

The two signs cancel: electrons move opposite to $`F`$ but carry negative charge, so their current flows along $`F`$.

**5.** Holes (charge $`+q`$, $`v_{dp}=+\mu_pF`$): $`J_p=\boxed{qp\mu_pF}`$.

Both point along $`F`$, so they add:

```math
J_{drift}=q(n\mu_n+p\mu_p)F=\sigma F,\qquad\boxed{\sigma=q(n\mu_n+p\mu_p),\quad\rho=\frac1\sigma,\quad R=\rho\frac{L}{A}}
```

This is Ohm's law derived from carrier motion.

**Computed output.**

```
 N (cm^-3)    mu_n  rho n-type (ohm cm)    mu_p  rho p-type (ohm cm)
     1e+14    1404                44.47     469                133.1
     1e+15    1362                4.582     462                13.51
     1e+16    1184               0.5273     429                1.454
     1e+17     721              0.08653     317               0.1966
     1e+18     277              0.02254     153              0.04083
     1e+19     115             0.005435      71              0.00881
a 1 ohm cm n-type wafer has N_d = 4.94e+15 cm^-3
a 10 ohm cm n-type wafer has N_d = 4.51e+14 cm^-3
```

![Carrier Transport: Derivation.](../../figures/carrier_transport_04.png)

The minority carriers contribute negligibly once $`N\gg n_i`$, so $`\rho\approx1/(qN\mu)`$. A 10$`^{16}`$ cm$`^{-3}`$ n-type wafer has $`\rho\approx0.5`$ $`\Omega\cdot`$cm, about $`6\times10^5`$ times lower than intrinsic silicon. Holes give about 2.5$`\times`$ higher resistivity than electrons at the same doping because of their lower mobility.

## Diffusion: from random walk to Fick's law

### Deriving Fick's law

Carriers move randomly with thermal speed and change direction at each collision. Consider a plane at $`x`$. In one mean free time $`\tau`$, carriers within one mean free path $`\ell=v_x\tau`$ on either side can cross it, half moving each way. The net number crossing per unit area per unit time is

```math
\Phi=\frac{1}{2}\frac{n(x-\ell)\,\ell}{\tau}-\frac12\frac{n(x+\ell)\,\ell}{\tau}\approx\frac{\ell}{2\tau}\left[-2\ell\frac{\partial n}{\partial x}\right]=-\frac{\ell^2}{\tau}\frac{\partial n}{\partial x}.
```

Defining the **diffusion coefficient** $`D=\ell^2/\tau=\langle v_x^2\rangle\tau`$ gives **Fick's law**:

```math
\boxed{\Phi=-D\frac{\partial n}{\partial x}}
```

The minus sign (the notes' "why −ve?") is because carriers flow **down** the concentration gradient: more of them start on the crowded side.

### Diffusion currents

Current density is charge times flux. Electrons ($`-q`$):

```math
J_n=(-q)\left(-D_n\frac{\partial n}{\partial x}\right)=\boxed{qD_n\frac{\partial n}{\partial x}}
```

Holes ($`+q`$):

```math
J_p=(+q)\left(-D_p\frac{\partial p}{\partial x}\right)=\boxed{-qD_p\frac{\partial p}{\partial x}}
```

Electron current points **up** the gradient (negative charge flowing down it); hole current points down it.

### The diffusion equation

Carriers are conserved: the change of $`n`$ in a slab equals the net inflow, $`\partial n/\partial t=-\partial\Phi/\partial x`$. With Fick's law,

```math
\boxed{\frac{\partial n}{\partial t}=D\frac{\partial^2n}{\partial x^2}}
```

For $`N_0`$ carriers per unit area released at $`x=0`$, the solution is a spreading Gaussian:

```math
n(x,t)=\frac{N_0}{\sqrt{4\pi Dt}}\,e^{-x^2/4Dt},\qquad\langle x^2\rangle=2Dt.
```

The width grows as $`\sqrt t`$, not $`t`$: diffusion is slow over long distances. We check this solution against a direct finite-difference integration of the diffusion equation.

**Computed output.**

```
t =   0.5 ns: max FD error 3.9e-04,  rms width 1.902 um  (sqrt(2Dt) = 1.902 um)
t =   2.0 ns: max FD error 1.1e-04,  rms width 3.805 um  (sqrt(2Dt) = 3.805 um)
t =   8.0 ns: max FD error 3.0e-05,  rms width 7.610 um  (sqrt(2Dt) = 7.610 um)
t =  30.0 ns: max FD error 8.0e-06,  rms width 14.736 um  (sqrt(2Dt) = 14.736 um)
```

![Carrier Transport: The diffusion equation.](../../figures/carrier_transport_05.png)

### Diffusion with recombination: the diffusion length

Injected minority carriers also recombine with lifetime $`\tau_r`$. In steady state, $`D\,d^2\Delta n/dx^2=\Delta n/\tau_r`$, whose decaying solution is

```math
\Delta n(x)=\Delta n(0)\,e^{-x/L},\qquad L=\sqrt{D\tau_r}.
```

$`L`$, the **diffusion length**, is the typical distance a minority carrier travels before recombining. It sets the useful thickness of solar cells and the base width of bipolar transistors.

**Computed output.**

```
tau_r = 1e-09 s:  L_n = sqrt(D_n tau) =     1.9 um,   L_p =     1.1 um
tau_r = 1e-07 s:  L_n = sqrt(D_n tau) =    19.0 um,   L_p =    10.8 um
tau_r = 1e-06 s:  L_n = sqrt(D_n tau) =    60.2 um,   L_p =    34.1 um
tau_r = 1e-05 s:  L_n = sqrt(D_n tau) =   190.2 um,   L_p =   107.9 um
```

## Monte Carlo: drift, diffusion and the Einstein relation from one simulation

Drift and diffusion both arise from the same random scattering. We simulate this directly: 40 000 electrons ($`m^*=0.26\,m_0`$, $`\tau=0.2`$ ps) move in one dimension. At each time step $`\delta t=\tau/100`$ an electron scatters with probability $`\delta t/\tau`$, and its velocity is redrawn from the thermal (Maxwell) distribution with variance $`kT/m^*`$; between collisions the field accelerates it. From the **same** particles we measure:

- the mean velocity at several fields $`\rightarrow`$ mobility $`\mu`$;
- the growth of $`\langle x^2\rangle`$ at zero field $`\rightarrow`$ diffusion coefficient $`D`$;
- their ratio, to compare with $`kT/q`$.

Theory for this model: $`\mu=q\tau/m^*`$ and $`D=\langle v_x^2\rangle\tau=kT\tau/m^*`$, so $`D/\mu=kT/q`$ exactly.

**Computed output.**

```
mobility : theory 1352.9, Monte Carlo 1356.9 cm^2/V s  (+0.30%)
diffusion: theory 34.976, Monte Carlo 34.865 cm^2/s   (-0.32%)
D/mu     : kT/q = 25.85 mV, Monte Carlo 25.69 mV   (-0.61%)
```

![Carrier Transport: Monte Carlo: drift, diffusion and the Einstein relation from one simulation.](../../figures/carrier_transport_06.png)

The simulation reproduces $`\mu=q\tau/m^*`$, the $`\langle x^2\rangle=2Dt`$ law with a Gaussian distribution of positions, and $`D/\mu=kT/q`$, all to within statistical error (below 1%). Both transport coefficients come from the same two ingredients, the collision time $`\tau`$ and the carrier mass; their ratio cancels both and leaves only temperature. This is the physical content of the Einstein relation derived formally in Section 9.

## Invariance of the Fermi level in equilibrium

### Proof by detailed balance

Two materials (or two regions of one material) with densities of states $`g_1,g_2`$ and occupancies $`f_1,f_2`$ exchange electrons at energy $`E`$. A transfer from 1 to 2 needs a filled state in 1 and an empty state in 2:

```math
R_{1\to2}\propto g_1f_1\cdot g_2(1-f_2),\qquad R_{2\to1}\propto g_2f_2\cdot g_1(1-f_1).
```

In equilibrium there is no net motion, so $`R_{1\to2}=R_{2\to1}`$. Cancelling $`g_1g_2`$:

```math
f_1(1-f_2)=f_2(1-f_1)\;\Longrightarrow\;f_1-f_1f_2=f_2-f_1f_2\;\Longrightarrow\;f_1=f_2.
```

Equality of the two Fermi functions at every energy requires

```math
\boxed{E_{F1}=E_{F2}},\qquad\text{and within one material}\qquad\boxed{\frac{\partial E_F}{\partial x}=0}.
```

The net transfer rate per pair of states is proportional to $`f_1-f_2`$, which vanishes at all energies only when the Fermi levels coincide.

### Current is driven by the slope of the Fermi level

Out of equilibrium the electron population has its own **quasi-Fermi level** $`F_n`$, with $`n=n_ie^{(F_n-E_i)/kT}`$. Differentiating, and using $`\partial E_i/\partial x=qF`$ (Section 9.1):

```math
\frac{\partial n}{\partial x}=\frac{n}{kT}\left(\frac{\partial F_n}{\partial x}-qF\right).
```

Substituting into the drift–diffusion equation with $`D_n=\mu_nkT/q`$:

```math
J_n=qn\mu_nF+qD_n\frac{\partial n}{\partial x}=qn\mu_nF+\mu_nn\left(\frac{\partial F_n}{\partial x}-qF\right)=\boxed{\mu_n\,n\,\frac{\partial F_n}{\partial x}}
```

The drift and the field-induced part of diffusion cancel identically; **all** current is proportional to the gradient of the quasi-Fermi level. A flat $`E_F`$ means zero current, which is the content of the invariance theorem; a tilted $`F_n`$ means current flows. (Similarly $`J_p=\mu_pp\,\partial F_p/\partial x`$.)

**Computed output.**

```
graded doping: theory field kT/(q lambda) = 517.0 V/cm; |J_drift|max = 1.16e+05 A/cm^2, |J_total|max = 2.9e-11 A/cm^2
p-n junction: V_bi = kT/q ln(NaNd/ni^2) = 0.714 V = (E_F,n - E_F,p) before contact = 0.714 eV
```

![Carrier Transport: Current is driven by the slope of the Fermi level.](../../figures/carrier_transport_07.png)

In both structures the bands bend while $`E_F`$ stays flat. In the graded region, drift and diffusion currents of about $`10^5`$ A/cm$`^{2}`$ cancel to numerical precision. In the junction, the band bending $`qV_{bi}`$ equals exactly the difference between the two Fermi levels before contact: the electrons that flow across to equalise $`E_F`$ leave behind the ionised dopants whose field bends the bands.

## The Einstein relation

### The field as a slope of the bands

An electron at electrostatic potential $`\phi`$ has potential energy $`-q\phi`$, so every band energy, including $`E_i`$, shifts by $`-q\phi`$: $`E_i=-q\phi+\text{const}`$. Therefore

```math
F=-\frac{\partial\phi}{\partial x}=-\frac{\partial}{\partial x}\left(-\frac{E_i}{q}\right)=\frac1q\frac{\partial E_i}{\partial x}\quad\Longrightarrow\quad\boxed{\frac{\partial E_i}{\partial x}=qF}
```

An electric field appears on a band diagram as a slope of the bands.

### Derivation (non-degenerate)

**Electrons.** With $`n=n_ie^{(E_F-E_i)/kT}`$ and $`\partial E_F/\partial x=0`$ in equilibrium,

```math
\frac{\partial n}{\partial x}=\frac{n}{kT}\left(\frac{\partial E_F}{\partial x}-\frac{\partial E_i}{\partial x}\right)=-\frac{n}{kT}\,qF.
```

Zero total current in equilibrium:

```math
J_n=qn\mu_nF+qD_n\left(-\frac{nqF}{kT}\right)=qnF\left(\mu_n-\frac{qD_n}{kT}\right)=0\;\Longrightarrow\;\boxed{\frac{D_n}{\mu_n}=\frac{kT}{q}}
```

**Holes.** With $`p=n_ie^{(E_i-E_F)/kT}`$, $`\partial p/\partial x=+pqF/kT`$, and

```math
J_p=qp\mu_pF-qD_p\frac{pqF}{kT}=0\;\Longrightarrow\;\boxed{\frac{D_p}{\mu_p}=\frac{D_n}{\mu_n}=\phi_t=\frac{kT}{q}}
```

$`\phi_t=kT/q`$ is the **thermal voltage**, 25.85 mV at 300 K. Although derived in equilibrium, it relates two properties of the material and holds in biased devices as well, provided the carriers are non-degenerate and near thermal equilibrium with the lattice (not at fields near saturation).

### Degenerate carriers

The derivation used $`n\propto e^{E_F/kT}`$, valid only for Boltzmann statistics. In general $`n=N_c\,\mathcal F_{1/2}(\eta)`$ with $`\eta=(E_F-E_c)/kT`$. Repeating the argument with $`\partial n/\partial x=(\partial n/\partial\eta)(\partial\eta/\partial x)`$ gives

```math
\boxed{\frac{D}{\mu}=\frac{kT}{q}\,\frac{\mathcal F_{1/2}(\eta)}{\mathcal F_{1/2}'(\eta)}}
```

For $`\eta\ll0`$, $`\mathcal F_{1/2}\approx e^\eta`$ and the ratio is 1. For degenerate carriers it rises above 1: deep in the band it approaches $`\tfrac23(E_F-E_c)/q`$, the metallic limit.

**Computed output.**

```
n = 1e+17: eta = -5.63,  D/mu = 25.88 mV  (+0.1% vs kT/q)
n = 1e+18: eta = -3.32,  D/mu = 26.18 mV  (+1.3% vs kT/q)
n = 1e+19: eta = -0.90,  D/mu = 29.08 mV  (+12.5% vs kT/q)
n = 1e+20: eta = +2.48,  D/mu = 55.69 mV  (+115.4% vs kT/q)
```

![Carrier Transport: Degenerate carriers.](../../figures/carrier_transport_08.png)

![Carrier Transport: Degenerate carriers.](../../figures/carrier_transport_09.png)

Up to about $`10^{18}`$ cm$`^{-3}`$ the non-degenerate relation is accurate to about 1%; at $`10^{19}`$ cm$`^{-3}`$ it underestimates $`D/\mu`$ by about 12%, and at $`10^{20}`$ cm$`^{-3}`$ by a factor of about 2. Device simulators therefore use the generalised form in heavily doped source, drain and emitter regions.

## Corrections to the handwritten notes

| Item | Notes | More precise statement |
|---|---|---|
| "Velocity saturation **or** ballistic transport regime" | treated as the same | Different physics: saturation is optical-phonon scattering in long samples at high field; ballistic transport occurs when a device is shorter than the mean free path (~tens of nm), and carriers can then *exceed* $`v_{sat}`$ (velocity overshoot) |
| Single $`F_c`$ | one value, ~10 kV/cm | $`F_c=v_{sat}/\mu`$ differs: ~7 kV/cm (electrons), ~19 kV/cm (holes) in Si |
| "Concentration gradient $`\propto`$ −$`\partial`$n/$`\partial`$x" | | It is the particle **flux** that is $`-D\,\partial n/\partial x`$ (Fick's law) |
| Mobility | treated as constant | depends on doping (Figure 5.2b) and temperature (Figure 5.2a) through Matthiessen's rule, and on field above $`F_c`$ |
| Einstein relation | $`D/\mu=kT/q`$ | holds for non-degenerate carriers; exceeds $`kT/q`$ above ~10$`^{18}`$ cm$`^{-3}`$ (Section 9.3) |
| $`x`$-axis of diffusion sketch | nm | diffusion profiles usually span $`\mu`$m (diffusion lengths 1–1000 $`\mu`$m) |

## Conclusions

1. **Mobility.** Momentum relaxation gives $`\mu=q\tau/m^*`$ with $`\tau\approx0.2`$ ps and a mean free path of a few tens of nm for Si electrons; drift responds within a fraction of a picosecond. Matthiessen's rule combines lattice and impurity scattering and produces a mobility peak versus temperature at high doping.
2. **Velocity saturation.** The empirical model gives $`F_c=v_{sat}/\mu`$ (7 and 19 kV/cm for electrons and holes). Above $`F_c`$ the current of a short conductor saturates at $`qnAv_{sat}`$, independent of length, which limits modern short-channel transistors.
3. **Drift.** Counting charge through a cross-section gives $`J=q(n\mu_n+p\mu_p)F`$, Ohm's law; doping to $`10^{16}`$ cm$`^{-3}`$ lowers the resistivity of Si by about $`6\times10^5`$.
4. **Diffusion.** A random-walk argument gives Fick's law with $`D=\langle v_x^2\rangle\tau`$; the diffusion equation's Gaussian solution matches a finite-difference integration, and recombination sets the diffusion length $`L=\sqrt{D\tau_r}`$.
5. **Monte Carlo.** One simulation of scattering electrons yields $`\mu`$, $`D`$ and $`D/\mu=kT/q`$ to better than 1%, showing that drift and diffusion share one microscopic origin.
6. **Fermi-level invariance.** Detailed balance proves $`\partial E_F/\partial x=0`$ in equilibrium; more generally $`J_n=\mu_nn\,\partial F_n/\partial x`$. Drift and diffusion cancel exactly in graded and p–n structures, whose band bending equals the initial Fermi-level difference.
7. **Einstein relation.** $`D/\mu=kT/q`$ (25.85 mV at 300 K) for non-degenerate carriers, generalising to $`\frac{kT}{q}\mathcal F_{1/2}/\mathcal F_{1/2}'`$ under degeneracy.

**Possible extensions:** the continuity equations with generation and recombination; the Hall effect for measuring $`n`$ and $`\mu`$; hot-carrier energy-balance models; high-field Monte Carlo with optical-phonon scattering to reproduce saturation; solving the full drift–diffusion–Poisson system for a biased p–n diode.
