# Channel Mobility and the p-MOSFET: Why the Gate Slows Its Own Carriers, and Holes More

**Abstract.** So far the mobility was a number. In a real channel it depends on the gate voltage: the stronger the gate pulls the carriers to the oxide, the more they are scattered. In this notebook we:

1. Add up the scattering mechanisms (Matthiessen's rule).
2. Derive the **effective field** $`E_{eff}=(Q_{dep}+\eta Q_{inv})/\varepsilon_{Si}`$, in which the mobility of all devices falls on one **universal curve**.
3. Measure $`\mu_{eff}(E_{eff})`$ of simulated transistors, as in the laboratory, and compare with a reference model.
4. See what this costs in drain current and transconductance.
5. Turn to the **p-MOSFET**: why holes are slower, how the simulator solves it as a mirror image, and why the gap to the n-MOSFET shrinks in short channels.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 21 (Velocity Saturation), Chapter 29 (How the Simulator Works).

## Setup

**Computed output.**

```
channel parameters:  mu0 (cm^2/Vs)   v_sat (cm/s)   E_c (MV/cm)
  electrons             300          1.0e+07         1.50
  holes                 125          8.0e+06         0.85
```

## What scatters a carrier in the channel

Between two collisions a carrier is accelerated for the mean time $`\tau`$. Its mobility is $`\mu=q\tau/m^*`$. If several mechanisms scatter independently, their *rates* add, $`1/\tau=\sum1/\tau_i`$, so

```math
\boxed{\;\frac1\mu=\frac1{\mu_{bulk}}+\frac1{\mu_{ac}}+\frac1{\mu_{sr}}\;}\qquad\text{(Matthiessen's rule)}
```

| Mechanism | What it is | Depends on the field as |
|---|---|---|
| bulk | phonons and dopants, as deep in the silicon | – |
| $`\mu_{ac}`$ | acoustic phonons at the surface; a stronger field squeezes the carriers into a thinner layer, where they scatter more | $`E^{-1/3}`$ to $`E^{-1}`$ |
| $`\mu_{sr}`$ | roughness: the interface has atomic steps, and the field presses the carriers against them | $`E^{-2}`$ |

The lowest mobility decides. At a small field these are the dopants and phonons, at a large field the roughness.

The parameters below are those of Lombardi's model (IEEE Trans. CAD 7, 1164, 1988), widely used in device simulators.

![Mobility and the p-MOSFET: The three contributions to the channel mobility of electrons and holes.](../../figures/mobility_01.png)

**Computed output.**

```
E (MV/cm):            0.1     0.3     0.5     1.0     1.5
electrons             535     434     364     231     150
holes                 158     111      90      59      41
```

## The effective field

The carriers of the inversion layer do not all feel the same field. At the oxide it is the full surface field; behind the layer, only that of the depletion charge is left. By Gauss's law, at a depth where the fraction $`f`$ of the inversion charge is still below:

```math
E(f)=\frac{Q_{dep}+f\,Q_{inv}}{\varepsilon_{Si}} .
```

Averaged over all carriers, $`f`$ runs evenly from 1 to 0:

```math
\boxed{\;E_{eff}=\int_0^1E(f)\,df=\frac{Q_{dep}+\eta\,Q_{inv}}{\varepsilon_{Si}},\qquad\eta=\frac12\;}
```

**The universal curve.** Plotted against $`E_{eff}`$, the measured mobility of devices with different doping, oxide and body bias falls on one curve (Sabnis and Clemens 1979; Takagi et al. 1994). Doping and gate voltage matter only through the field they create. For holes this works best with $`\eta=1/3`$, an empirical value: the holes are not spread like the classical charge.

**The simulator's model** (`--mobility field`) uses the local vertical field at every grid edge,

```math
\mu=\frac{\mu_0}{1+(E_\perp/E_c)^{\nu}},\qquad\nu=1.5,
```

one simple formula for all three mechanisms.

**The measurement.** As in the laboratory: a long channel, a small $`V_{DS}`$, and

```math
\mu_{eff}=\frac{I_D}{W}\,\frac{L}{Q_{inv}V_{DS}} .
```



![Mobility and the p-MOSFET: Effective mobility of simulated n- and p-MOSFETs against the effective field.](../../figures/mobility_02.png)

**Computed output.**

```
mu_eff at E_eff =      0.5     0.8     1.0 MV/cm
  nMOS, 1e+17:       258     228     212
  nMOS, 5e+17:        –      226     209
  nMOS, 2e+18:        –       –      205
  pMOS, 1e+17:        80      62      54
  pMOS, 5e+17:        86      63      54
  pMOS, 2e+18:        –       –       55
  n reference:           364     277     231
  p reference:            90      69      59
```

**Reading the figure.** The points of devices whose doping differs by 20 times lie on one curve for each carrier. That is the universal behaviour, and the simulator was not told about it: it follows from using the *local* field. The holes agree with the reference, because their parameters were fitted to it. The electrons lie below it: the default $`\mu_0=300`$ cm²/Vs is a cautious value for a heavily doped short device. For a clean long channel use a larger one (`--mu0`).

## What it costs

With a constant mobility the current of a long channel rises linearly with the overdrive in the linear region. With the falling mobility it bends over, and the transconductance has a **maximum**.

![Mobility and the p-MOSFET: Drain current and transconductance with constant and field-dependent mobility.](../../figures/mobility_03.png)

**Computed output.**

```
at V_GS = 1.6 V the field-dependent mobility costs 38 % of the current; g_m falls to 59 % of its peak (at 0.5 V)
with constant mobility it falls to 93 %, by the resistance of source and drain alone
```

## The p-MOSFET as a mirror image

The channel of a p-MOSFET consists of holes in an n-type body. No new solver is needed. Take the equations for holes and flip the sign of every potential and exchange donors with acceptors:

```math
\psi\to-\psi,\quad\phi_p\to-\phi_n,\quad N_D\leftrightarrow N_A,\quad V\to-V .
```

They turn into the equations for electrons, term by term. So the p-MOSFET *is* an n-MOSFET with other numbers: the mobility and saturation velocity of holes, and the mirrored work function

```math
\phi_m'=2\chi+E_g-\phi_m .
```

A p⁺ poly gate (5.17 eV) becomes an n⁺ gate (4.05 eV). All results are given as positive source-referenced values: $`V_{SG}`$, $`V_{SD}`$, $`I_{SD}`$.

**Test.** A p-MOSFET with the *electron* parameters must give exactly the current of the n-MOSFET.

**Computed output.**

```
V (V)     nMOS      pMOS with electron parameters     pMOS with hole parameters   (uA/um)
 0.0     0.002976                 0.002976                     0.001134
 0.3        15.91                    15.91                        6.087
 0.6        219.3                    219.3                        88.37
 0.9        548.8                    548.8                        234.6
 1.2        928.9                    928.9                        415.6
```

## Why holes are slower, and when it matters less

**Origin.** The valence band of silicon is made of two bands that touch and push each other apart. The holes are therefore heavier, and scatter easily from one band to the other. At a low field their mobility is about 40 % of that of electrons (125 against 300 cm²/Vs here). In the channel it is less, 25–30 % in the figure of section 3, because the gate field hurts them more ($`E_c`$ is smaller).

**Consequence.** The p-MOSFET has to be made wider to carry the same current. In a *long* channel $`I\propto\mu`$. In a *short* one the current is limited by the saturation velocity, which is nearly equal for both ($`10^7`$ against $`8\times10^6`$ cm/s). The gap closes. We compare the on-currents at $`|V_{GS}|=|V_{DS}|=1`$ V; both devices have the same $`|V_t|`$ by symmetry.

![Mobility and the p-MOSFET: On-current of n- and p-MOSFETs against gate length, and their ratio.](../../figures/mobility_04.png)

**Computed output.**

```
L =    60 nm: n  883.9, p  360.0 uA/um, ratio 2.46
L =   100 nm: n  581.9, p  199.1 uA/um, ratio 2.92
L =   200 nm: n  321.2, p   95.5 uA/um, ratio 3.36
L =   500 nm: n  132.1, p   37.6 uA/um, ratio 3.51
L =  1000 nm: n   65.1, p   18.7 uA/um, ratio 3.48
```

The ratio falls with the gate length, but does not reach the ratio of the velocities: holes approach saturation only slowly ($`\beta=1`$ in the velocity law of chapter 21, against 2 for electrons).

**In modern processes** the gap is closed on purpose. *Strain*, compressing the channel with SiGe in the source and drain, separates the two hole bands and makes the holes lighter. This can double the hole mobility.

## Limits of this model

- **One formula for three mechanisms.** `--mobility field` has no separate temperature law for each of them, and no extra scattering by dopants or traps at small fields (the *roll-off* of measured curves at low $`E_{eff}`$).
- **Default electrons are cautious.** See section 3.
- **No crystal direction, no strain.** The values are for (100) silicon with the current along ⟨110⟩.
- **Quantum levels.** Each has its own mobility; the simulator uses one average.

## Conclusions

1. Scattering rates add. At a small field phonons and dopants limit the mobility, at a high field the roughness of the oxide interface.
2. The mean field of the carriers is $`E_{eff}=(Q_{dep}+\eta Q_{inv})/\varepsilon_{Si}`$. Against it, all devices fall on one universal curve.
3. The falling mobility bends the $`I_D`$–$`V_{GS}`$ curve and gives $`g_m`$ a maximum.
4. A p-MOSFET is the exact mirror image of an n-MOSFET with the parameters of holes.
5. In the channel, holes have about 25–30 % of the electrons' mobility. The on-current ratio is therefore large in long channels and shrinks in short ones, where the saturation velocity decides.

**Try it:** `pmmd mueff --L 1um --mobility field --show`, `pmmd mueff --type p --L 1um --mobility field --show`, `pmmd idvd --type p --show`.

**Possible extensions:** Lombardi's three terms in the simulator, strain, mobility from split C–V data.
