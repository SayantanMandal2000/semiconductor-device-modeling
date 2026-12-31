# GIDL and SRH: Leakage Generated Inside the Silicon

**Abstract.** Below threshold the current of the channel falls ten times for every 60–80 mV. Yet the measured off-current stops falling and rises again for negative gate voltages. In this notebook we:

1. Derive **band-to-band tunnelling**: an electron jumps from the valence to the conduction band where the bands bend steeply. Under the gate at the drain this is *gate-induced drain leakage* (GIDL).
2. Show why the *length* of the tunnelling path must be used, not the local field.
3. Derive **Shockley–Read–Hall** (SRH) generation through defects, and how a strong field speeds it up.
4. Compute both in the 2D device, and split the off-current into its mechanisms at 300 K and 400 K.

**Builds on:** Chapter 16 (Subthreshold Conduction), Chapter 19 (Short-Channel Effects) (first look at GIDL), Chapter 26 (Gate Leakage) (WKB).

## Setup

**Computed output.**

```
EOT = 1.92 nm
```

## Band-to-band tunnelling

**The picture.** In a field $`F`$ the bands are tilted. Moving a distance $`L_t=E_g/(qF)`$ along the field, the conduction band has come down to the level where the valence band was. An electron can tunnel through the gap over this distance and leave a hole behind.

**The barrier.** In the gap the electron wave decays. Near the valence band it behaves like a hole, near the conduction band like an electron, so the decay is zero at both edges and largest in the middle (Kane's two-band relation, reduced mass $`m_r`$):

```math
\kappa=\frac{\sqrt{2m_r}}\hbar\sqrt{\frac{E(E_g-E)}{E_g}} .
```

With $`dy=dE/(qF)`$ and $`\int_0^{E_g}\sqrt{E(E_g-E)}\,dE=\frac\pi8E_g^2`$ the WKB exponent is

```math
2\int\kappa\,dy=\frac{\pi\sqrt{2m_r}\,E_g^{3/2}}{4\,q\hbar F}\equiv\frac BF .
```

**The rate.** Multiplying by the number of electrons that try gives, for silicon (where a phonon has to help, because its gap is indirect):

```math
\boxed{\;G=A\,F^{5/2}\,e^{-B/F},\qquad A=4\times10^{14},\quad B=1.9\times10^7\ \text{V/cm}\;}
```

($`F`$ in V/cm, $`G`$ in cm⁻³s⁻¹.) $`B\propto E_g^{3/2}`$, so a material with a smaller gap leaks far more.

**Computed output.**

```
B = 4.77e+07 V/cm x sqrt(m_r/m0): the measured 1.9e7 means m_r = 0.16 m0
   F (MV/cm)   path E_g/qF (nm)   G (cm^-3 s^-1)
      0.5             22.4            2.2e+12
      1.0             11.2            2.2e+21
      1.5              7.5            3.5e+24
      2.0              5.6            1.7e+26
      3.0              3.7            1.1e+28
```

A reduced mass of $`0.16\,m_0`$ is close to that of silicon's bands, so the formula makes sense. The rate changes by a factor of $`10^9`$ between 0.5 and 1 MV/cm: **GIDL is a matter of the peak field.**

## The path, not the local field

The formula assumes the same field over the whole path of 5–10 nm. In a real device the field changes over that distance, and the bands may not even bend by $`E_g`$ in total. Using the *local* field then gives a current where none is possible, for example at zero bias.

**The rule used here.** From each point follow the field line until the potential has risen by $`E_g/q`$. Its length $`L_t`$ gives the mean field $`F=E_g/(qL_t)`$ for the rate. If the bands never bend that much, there is no tunnelling. The rate is also multiplied with $`(f_v-f_c)`$: the start must be occupied and the end empty.

![GIDL and SRH: Where electron–hole pairs are generated: GIDL at the drain surface, SRH along the junction.](../../figures/gidl_srh_01.png)

**Computed output.**

```
 V_GS   V_DS    GIDL, path (uA/um)   with the local field
 -1.0    1.0            4.0e-07              7.6e-04
 -0.5    1.0            5.9e-09              4.1e-05
  0.0    1.0            1.1e-09              3.6e-07
  0.0    0.5            3.8e-14              1.2e-09
  0.0    0.0            0.0e+00              1.1e-12
strongest GIDL: 94 nm from the source junction, 0.0 nm deep, mean field 1.37 MV/cm at most
```

The electrons flow to the drain, the holes to the body. That is the signature of GIDL in a measurement: the drain and body currents are equal, and the source current is not affected.

## SRH: generation through defects

A defect (trap) near the middle of the gap is a stepping stone: the electron makes two jumps of half the gap instead of one of the full gap. Four processes compete: capture and emission of electrons and of holes. With the capture rates $`n/\tau_n`$ and $`p/\tau_p`$, and emission rates that must balance them in equilibrium, the occupation $`f`$ of a midgap trap follows from

```math
\underbrace{\frac{n(1-f)-n_if}{\tau_n}}_{\text{net electron capture}}=\underbrace{\frac{pf-n_i(1-f)}{\tau_p}}_{\text{net hole capture}} .
```

Solving for $`f`$ and inserting it gives the net generation rate:

```math
\boxed{\;G=\frac{n_i^2-np}{\tau_p(n+n_i)+\tau_n(p+n_i)}\;}
```

- In equilibrium $`np=n_i^2`$ and $`G=0`$.
- In the depletion layer of a reverse-biased junction $`n,p\ll n_i`$, and $`G\approx n_i/(\tau_n+\tau_p)`$, the largest value.

**Temperature.** $`G\propto n_i\propto e^{-E_g/2kT}`$: it grows about ten times for every 30–45 K. Tunnelling hardly changes with temperature. That is how the two are told apart.

**Strong field.** A carrier in the trap can leave it by tunnelling through part of the barrier and thermally climb the rest. Hurkx's factor $`1+\Gamma(F)`$ divides the lifetimes (trap-assisted tunnelling).

![GIDL and SRH: Enhancement of SRH generation by trap-assisted tunnelling.](../../figures/gidl_srh_02.png)

**Computed output.**

```
T (K):               300      325      350      375      400
n_i / n_i(300 K):     1.0      6.7     35.1    148.2    527.8
```

## The off-current, split into its mechanisms

Now everything together: the subthreshold current of the channel (chapter 16), the gate current (chapter 26), GIDL and SRH, for $`V_{DS}=1`$ V at two temperatures.

![GIDL and SRH: Off-current by mechanism at 300 K and 400 K.](../../figures/gidl_srh_03.png)

**Computed output.**

```
300 K: I_D at V_GS = 0: 4.7e-03; least 2.7e-08 uA/um at -0.5 V; at -1 V 7.0e-07, mostly GIDL (57 %)
400 K: I_D at V_GS = 0: 1.1e-01; least 5.8e-07 uA/um at -0.6 V; at -1 V 2.9e-06, mostly SRH (79 %)
```

**Reading the figure.** The gate current of this high-k stack is below the scale.

- To the right the channel leaks, to the left the junction generates. Between them is the least possible off-current.
- **Hot:** the subthreshold current and SRH both rise strongly, GIDL barely moves. A chip that is limited by GIDL at room temperature can be limited by SRH at 125 °C.
- More negative gate voltages do not help below the minimum. This limits DRAM cells, which keep their charge through an off transistor.

## Design levers

| Lever | GIDL | SRH | Price |
|---|---|---|---|
| Softer drain edge (larger lateral grading, LDD) | much lower | lower | more series resistance, worse DIBL |
| Less gate–drain overlap | lower | – | higher resistance at the drain edge |
| Lower $`V_{DD}`$ | much lower | lower | less on-current |
| Fewer defects (cleaner process) | – | lower | – |
| Lower doping in the channel | lower | lower | worse short-channel effects |

**Computed output.**

```
sigma of the drain edge (nm)   GIDL at V_GS = -0.5 V, V_DS = 1 V (uA/um)
              2                          1.3e-08
              3                          5.9e-09
              4                          2.8e-09
              6                          6.8e-10
```

## Limits of this model

- **Calibration.** $`A`$, $`B`$ and the lifetimes are literature values. GIDL depends exponentially on the drain profile, and the lifetimes depend on the process.
- **No feedback.** The generated carriers do not change the solution, and there is no impact ionization that would multiply them.
- **No interface traps.** Defects at the oxide under the gate add generation there, and grow with aging (chapter 24).

## Conclusions

1. Where the bands bend by $`E_g`$ within a few nm, electrons tunnel from band to band: $`G=AF^{5/2}e^{-B/F}`$. At the drain under a negative gate this is GIDL.
2. The mean field along the tunnelling path must be used. The local field gives a current even where tunnelling is impossible.
3. SRH generation needs defects and heat, $`G\approx n_i/(\tau_n+\tau_p)`$ in a depletion layer, and is raised by a strong field.
4. The off-current has a minimum. To its right the channel leaks, to its left GIDL and SRH do.

**Try it:** `pmmd leakage --show`, `pmmd leakage --gate-stack SiO2:0.5nm,HfO2:8nm --show`, `pmmd leakage --T 400 --show`.

**Possible extensions:** impact ionization and breakdown, interface traps in SRH, tunnel FETs (band-to-band tunnelling as the on-current).
