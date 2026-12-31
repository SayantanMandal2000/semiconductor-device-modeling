# Gate Leakage: Tunnelling Through the Oxide and Why High-k Helps

**Abstract.** An oxide of 2 nm is only about seven atomic layers thick. Electrons go through it by quantum tunnelling, and the gate draws a current. In this notebook we:

1. Derive the transmission of a barrier (WKB) and check it against the exact solution.
2. Count the electrons that hit the barrier (Tsu–Esaki), which gives the current density.
3. Show that $`J_G`$ rises about ten times for every 0.2 nm of oxide removed.
4. Derive why a thicker layer of a **high-k** material leaks far less at the same capacitance, and what it costs.
5. Follow the leakage through the transistor: on the channel in the on state, at the drain edge in the off state.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 25 (Quantum Confinement and Poly-Gate Depletion).

## Setup

**Computed output.**

```
SiO2: barrier 3.15 eV, mass 0.4 m0 -> decay length 1/(2 kappa) = 0.087 nm
a flat barrier passes 10 times less for every 0.20 nm
```

## Transmission of a barrier

Inside the oxide the electron has less energy than the barrier. Its wave does not oscillate but decays, with

```math
\kappa(y)=\frac{\sqrt{2m_{ox}\,[E_c(y)-E]}}{\hbar}.
```

The probability to find it on the other side is the square of what is left of the wave. For a barrier that changes slowly (WKB):

```math
\boxed{\;T(E)\approx\exp\Big(-2\int_0^{t}\kappa(y)\,dy\Big)\;}
```

**With a voltage** $`V_{ox}`$ the top of the barrier is a slope from $`\phi_B`$ to $`\phi_B-V_{ox}`$. The integral gives

```math
T=\exp\Big(-\frac{4\sqrt{2m_{ox}q}}{3\hbar F_{ox}}\Big[\phi_B^{3/2}-(\phi_B-V_{ox})^{3/2}\Big]\Big),\qquad F_{ox}=\frac{V_{ox}}{t_{ox}}.
```

- $`V_{ox}<\phi_B`$: **direct tunnelling** through the whole oxide. Thin oxides at normal voltages.
- $`V_{ox}>\phi_B`$: the second term is zero and the electron enters the conduction band of the oxide half-way: **Fowler–Nordheim** tunnelling, $`T=e^{-B/F_{ox}}`$, independent of $`t_{ox}`$.

We compare with the exact transmission, from matching the wave at 400 thin slices.

![Gate Leakage: Transmission of the oxide: exact and WKB, against thickness and voltage.](../../figures/gate_leakage_01.png)

**Computed output.**

```
t_ox = 1 nm, 1 V: exact 6.48e-05, WKB 3.26e-05, ratio 1.99
t_ox = 2 nm, 1 V: exact 2.10e-09, WKB 1.06e-09, ratio 1.97
t_ox = 3 nm, 1 V: exact 6.82e-14, WKB 3.46e-14, ratio 1.97
```

**Reading the figure.** In direct tunnelling WKB misses a factor of about 2 (the wave is partly reflected at the two edges), but follows the exact result over many decades. Around $`V_{ox}=\phi_B`$ and above, the difference is several times, because the barrier ends inside the oxide. The small waves above $`\phi_B`$ in (b) are interference inside the oxide. Since $`J_G`$ varies over ten decades, this factor hardly matters; it can be absorbed in a calibration factor.

## From transmission to current

**Supply.** Count the electrons that run against the barrier with the energy $`E`$ normal to it, and subtract those coming back from the gate. In each valley with the in-plane mass $`m_d`$ and degeneracy $`g`$, summing over the motion along the interface gives (Tsu and Esaki):

```math
\boxed{\;J_G=\frac{q\,g\,m_d\,kT}{2\pi^2\hbar^3}\int T(E)\,\ln\frac{1+e^{(E_{F,Si}-E)/kT}}{1+e^{(E_{F,G}-E)/kT}}\,dE\;}
```

The logarithm is the difference of the two *supply functions*; it vanishes when both sides have the same Fermi level, so there is no current at zero bias.

As a check of the magnitude, we compare with the independent, measurement-based formula of the BSIM4 compact model.

![Gate Leakage: Gate current density against voltage and oxide thickness.](../../figures/gate_leakage_02.png)

**Computed output.**

```
one decade more current for every 0.21 nm less oxide
  1.2 nm: J_G = 4.6e+02 A/cm^2, BSIM4 7.2e+02
  1.5 nm: J_G = 1.6e+01 A/cm^2, BSIM4 2.1e+01
  2.0 nm: J_G = 6.4e-02 A/cm^2, BSIM4 7.5e-02
  2.5 nm: J_G = 2.6e-04 A/cm^2, BSIM4 3.3e-04
  3.0 nm: J_G = 1.1e-06 A/cm^2, BSIM4 1.6e-06
```

**Why this ended SiO₂ scaling.** From 3 nm to 1.2 nm the leakage rises by many decades. A chip with 1 cm² of gate area that is on would draw this current all the time, whether it computes or not.

## High-k: thicker, with the same capacitance

The gate only cares about $`C_{ox}=\varepsilon_0k/t`$. A material with a larger $`k`$ can be thicker by the same factor:

```math
t=\frac k{3.9}\,\mathrm{EOT}.
```

Tunnelling cares about the real thickness and the barrier. For a flat barrier:

```math
\ln T\approx-2\kappa t\;\propto\;-\,k\sqrt{m\,\phi_B}\;\cdot\mathrm{EOT}.
```

```math
\boxed{\;\text{figure of merit}=k\sqrt{m\,\phi_B}\;}
```

**The conflict.** Materials with a large $`k`$ tend to have a small band gap, hence a small barrier. HfO₂ is the compromise. TiO₂ has a huge $`k`$, but no barrier for electrons at all.

**The interlayer.** A thin SiO₂ layer always forms (or is kept) at the silicon, because its interface is far better. It uses up EOT.

![Gate Leakage: Gate leakage at the same EOT: SiO2 and an HfO2 stack.](../../figures/gate_leakage_03.png)

**Computed output.**

```
 material     k   barrier   mass   k sqrt(m phi)
 SiO2       3.9     3.15   0.40          4.4
 Si3N4      7.5     2.10   0.50          7.7
 Al2O3      9.0     2.80   0.28          8.0
 HfSiO     11.0     1.80   0.25          7.4
 Y2O3      15.0     2.30   0.25         11.4
 HfO2      22.0     1.50   0.18         11.4
 ZrO2      25.0     1.40   0.20         13.2
 La2O3     27.0     2.30   0.26         20.9
 TiO2      80.0     0.05   0.30          9.8
EOT 0.9 nm: SiO2 1.3e+04, with HfO2 (2.3 nm) 1.6e+02 A/cm^2 -> 8e+01 times less
EOT 1.2 nm: SiO2 4.6e+02, with HfO2 (3.9 nm) 1.3e-01 A/cm^2 -> 3e+03 times less
EOT 1.5 nm: SiO2 1.6e+01, with HfO2 (5.6 nm) 1.0e-04 A/cm^2 -> 2e+05 times less
EOT 2.0 nm: SiO2 6.4e-02, with HfO2 (8.5 nm) 6.9e-10 A/cm^2 -> 9e+07 times less
```

## Where it flows in the transistor

The current density depends on the local oxide voltage, so it differs along the gate:
- **On state:** electrons tunnel from the channel and from the source and drain overlaps into the gate.
- **Off state** ($`V_{GS}=0`$, high $`V_{DS}`$): the oxide voltage is largest at the *drain side*, and electrons tunnel the other way, from the gate into the drain end of the channel and into the drain (edge direct tunnelling). This adds to the off-current.

![Gate Leakage: Gate current density along the gate in the on and off state.](../../figures/gate_leakage_04.png)

**Computed output.**

```
on  state: source overlap +1.9e-04, channel +1.6e-02, drain overlap +1.7e-04, total I_G +1.6e-02 uA/um;  I_D = 2.36e+02 uA/um
off state: source overlap -2.4e-11, channel -1.8e-04, drain overlap -2.2e-05, total I_G -2.0e-04 uA/um;  I_D = 2.15e-02 uA/um
```

## Limits of this model

- **High-k parameters.** Barrier and mass of high-k films vary with deposition; the built-in values are typical, so the absolute currents can be off by orders of magnitude.
- **No traps.** Current through defects (stress-induced leakage) dominates in poor or aged films.
- **No valence-band electrons**, which add a body current above about 1.2 V.
- **No feedback.** The gate current does not change the solution. This is fine as long as $`I_G\ll I_D`$.
- The figures here use the classical charge. With the quantum correction (`--quantum`) the electrons start from discrete levels.

## Conclusions

1. Tunnelling falls exponentially with thickness: $`T=\exp(-2\int\kappa\,dy)`$. In SiO₂ every 0.2 nm or so costs a decade of leakage.
2. The current is transmission times supply (Tsu–Esaki). It agrees in magnitude and trend with the BSIM4 formula.
3. At the same capacitance a high-k layer is thicker, and the leakage falls by orders of magnitude. The figure of merit is $`k\sqrt{m\phi_B}`$, not $`k`$ alone.
4. In the off state the leakage runs from the gate to the drain side of the device and adds to $`I_{off}`$.

**Try it:** `pmmd ig --show`, `pmmd ig --eot-list 1.2nm,1.5nm,2nm --show`, `pmmd ig --gate-stack SiO2:0.5nm,HfO2:4nm --vs-sio2 --show`.

**Possible extensions:** trap-assisted tunnelling, image-force lowering, oxide breakdown and its statistics.
