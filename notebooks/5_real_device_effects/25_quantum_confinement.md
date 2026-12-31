# Quantum Confinement and Poly-Gate Depletion: Why the Gate Oxide Looks Thicker Than It Is

**Abstract.** The classical MOS theory of chapters 10–12 puts the inversion charge exactly at the oxide and treats the gate as a perfect metal. Neither is true. In this notebook we:

1. Show that the inversion layer is a quantum well only a few nm wide, and compute its energy levels.
2. Solve Schrödinger's and Poisson's equations together: the charge peaks about 1 nm *below* the oxide.
3. Derive the **density-gradient** correction, which gives nearly the same answer without solving Schrödinger's equation, and is what `pmmd --quantum` uses.
4. Derive the depletion of a poly-silicon gate.
5. Show the consequences: a higher $`|V_t|`$, a smaller gate capacitance, and less current.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 11 (Exact MOS Electrostatics), Chapter 12 (MOS Capacitances).

## Setup

An n-channel MOS gate with $`t_{ox}=2`$ nm and $`N_A=10^{18}`$ cm⁻³ at 300 K, unless stated otherwise. The tested 1D solver `pmmd.cv.MOSCap` gives the classical and the density-gradient solution.

**Computed output.**

```
thermal wavelength h/sqrt(2 m kT): 8.0 nm (m = 0.916), 17.5 nm (m = 0.19)
```

## The inversion layer is a quantum well

In strong inversion the surface field is about $`F=1`$ MV/cm. Classically, the carriers sit within $`kT/qF\approx0.26`$ nm of the oxide. Their wavelength is many times larger, so they cannot be squeezed in there.

**Triangular well.** Take an infinite wall at the oxide and the potential energy $`qFy`$ in the silicon:

```math
-\frac{\hbar^2}{2m}\frac{d^2\psi}{dy^2}+qFy\,\psi=E\psi .
```

With $`\ell=(\hbar^2/2mqF)^{1/3}`$ this is Airy's equation, and $`\psi(0)=0`$ fixes the levels at its zeros $`-a_n`$:

```math
\boxed{\;E_n=a_n\Big(\frac{\hbar^2}{2m}\Big)^{1/3}(qF)^{2/3},\qquad a_n\approx\Big[\frac{3\pi}{2}\Big(n-\frac14\Big)\Big]^{2/3}\;}
```

**Two families of levels.** For a (100) surface, two of the six valleys of silicon have the heavy mass $`0.916\,m_0`$ normal to the oxide, and four have $`0.19\,m_0`$. The heavy ones have the lower levels, so most electrons are there.

**Computed output.**

```
levels in a 1 MV/cm triangular well (meV):   numerical   Airy zeros   formula
   heavy, n = 1:                    174.5        174.5      173.2
   heavy, n = 2:                    305.1        305.2      304.7
   heavy, n = 3:                    412.1        412.1      411.8
   light, n = 1:                    294.8        294.8      292.6
   light, n = 2:                    515.5        515.5      514.7
   light, n = 3:                    696.2        696.2      695.7
kT = 25.9 meV
```

The first level lies several $`kT`$ above the band edge. The band has to bend by that much more before electrons can enter: **$`V_t`$ rises**.

## Schrödinger and Poisson together

The charge changes the potential, and the potential changes the levels, so both equations are solved in turn until they agree. Each level $`E_j`$ holds electrons that move freely along the interface:

```math
n(y)=\sum_{\text{valleys}}\sum_jN_j\,|\psi_j(y)|^2,\qquad N_j\propto g\,m_d\,e^{-E_j/kT}.
```



![Quantum Confinement and Poly Depletion: Electron density in the inversion layer: classical, density gradient and Schrödinger–Poisson.](../../figures/quantum_confinement_01.png)

**Computed output.**

```
classical           : V_G = 0.854 V, mean depth of the charge 0.35 nm, density at the oxide 1.8e+20 cm^-3
density gradient    : V_G = 1.005 V, mean depth of the charge 1.39 nm, density at the oxide 8.3e+17 cm^-3
Schrödinger–Poisson : V_G = 1.013 V, mean depth of the charge 1.33 nm, density at the oxide 5.5e-08 cm^-3
```

## The density-gradient method

Solving Schrödinger's equation at every bias of a 2D device is slow. There is a shortcut. Take one state, $`n=\psi^2`$, and divide Schrödinger's equation by $`\psi=\sqrt n`$:

```math
E-V(y)=-\frac{\hbar^2}{2m}\frac{(\sqrt n)''}{\sqrt n}.
```

The right side acts like an extra potential that depends only on the *shape* of the density. Add it to the classical relation between potential and density:

```math
\boxed{\;V_T\ln\frac n{n_i}=\psi-\phi_n+\Lambda,\qquad \Lambda=\frac{\hbar^2}{2mq}\frac{(\sqrt n)''}{\sqrt n}\;}
```

- At the oxide $`n`$ must drop to nearly zero, so $`\Lambda<0`$: carriers are pushed away.
- In the bulk $`n`$ is flat and $`\Lambda=0`$: classical.

**The price.** Many levels are replaced by one function, so the mass is no longer that of the crystal. One fitted value ($`m=0.70\,m_0`$ for electrons, 0.25 for holes) reproduces the Schrödinger–Poisson results over the whole range of doping and voltage used here.

## Threshold shift and capacitance

**Threshold.** The shift follows from the extra band bending, multiplied by the body factor $`m=1+C_{dep}/C_{ox}`$. A higher doping means a stronger field, a narrower well and a larger shift.

**Capacitance.** The charge sits at the mean depth $`\bar y`$, so its capacitor has an extra layer of silicon in series:

```math
\frac1{C}=\frac{t_{ox}}{\varepsilon_{ox}}+\frac{\bar y}{\varepsilon_{Si}}\;\Rightarrow\;\Delta t_{ox}=\frac{\varepsilon_{ox}}{\varepsilon_{Si}}\,\bar y\approx\frac{\bar y}3 .
```

One nm of silicon costs a third of a nm of oxide. That did not matter at $`t_{ox}=10`$ nm; at 1 nm it is a lot.

![Quantum Confinement and Poly Depletion: Quantum shift of the threshold against doping, and the C–V curve.](../../figures/quantum_confinement_02.png)

**Computed output.**

```
N_A = 1e+17: V_t shift    26 mV (density gradient),    31 mV (Schrödinger–Poisson)
N_A = 3e+17: V_t shift    46 mV (density gradient),    54 mV (Schrödinger–Poisson)
N_A = 1e+18: V_t shift    87 mV (density gradient),    96 mV (Schrödinger–Poisson)
N_A = 3e+18: V_t shift   157 mV (density gradient),   164 mV (Schrödinger–Poisson)
N_A = 5e+18: V_t shift   208 mV (density gradient),   212 mV (Schrödinger–Poisson)
```

## Poly-silicon gate depletion

An n⁺ poly gate is a semiconductor with $`N_P\sim10^{20}`$ cm⁻³. In inversion the gate carries positive charge, and it can only get it by *depleting*: donors without electrons over a width $`W_P`$. Gauss's law and the depletion approximation give

```math
qN_PW_P=Q_G=C_{ox}V_{ox},\qquad V_P=\frac{qN_PW_P^2}{2\varepsilon_{Si}}=\frac{Q_G^2}{2q\varepsilon_{Si}N_P}.
```

With $`V'=V_G-V_{FB}-\psi_s=V_P+V_{ox}`$ and $`a=C_{ox}^2/(2q\varepsilon_{Si}N_P)`$ this is $`aV_{ox}^2+V_{ox}=V'`$:

```math
\boxed{\;V_P=V'-\frac{\sqrt{1+4aV'}-1}{2a}\;}
```

**Scaling.** $`V_P\propto Q_G^2/N_P`$: it matters more for thin oxides (large $`Q_G`$). A metal gate has $`N_P\to\infty`$ and no depletion, which is one reason why metal gates came back together with high-k oxides.

![Quantum Confinement and Poly Depletion: Electrical thickness added by confinement and poly depletion against the oxide thickness.](../../figures/quantum_confinement_03.png)

**Computed output.**

```
lost in the poly at V_G = V_t + 1 V (classical silicon):
  N_P (cm^-3)   solver (mV)   formula (mV)
      3e+19        292.2          275.8
      1e+20        128.6          107.2
      3e+20         61.2           39.3
T_inv - t_ox (nm) at V_t + 1 V:
  classical, metal     0.05  0.08  0.10  0.13
  quantum, metal       0.27  0.31  0.34  0.39
  quantum, poly 1e20   0.80  0.75  0.72  0.71
```

**The formula** is about 20 mV too low, close to $`kT/q=26`$ mV: the edge of the depletion layer is not sharp, and its soft tail costs about one thermal voltage more. **The total:** with a poly gate the oxide looks 0.7–0.8 nm thicker, whatever its real thickness. At $`t_{ox}=1`$ nm that is 80 %.

## The whole transistor

In the 2D simulator the density-gradient equation is solved along every vertical grid line, together with Poisson's and the current equation, and the poly charge sits at the top of the oxide.

![Quantum Confinement and Poly Depletion: Transfer curve of the 2D transistor: classical, quantum, and with a poly gate.](../../figures/quantum_confinement_04.png)

**Computed output.**

```
classical           : V_t =  134 mV, I_D at 1.2 V = 213 uA/um (+0 %)
quantum             : V_t =  213 mV, I_D at 1.2 V = 174 uA/um (-18 %)
quantum + poly 1e20 : V_t =  235 mV, I_D at 1.2 V = 155 uA/um (-27 %)
```

## Limits of this model

- **One mass for all levels.** The density gradient gives the total charge and its place, not the levels or the mobility of each valley.
- **Only across the channel.** Confinement is included normal to the oxide. Tunnelling from source to drain, important below about 10 nm, is not.
- **Boltzmann statistics.** In very strong inversion the lowest level is degenerate, which spreads the charge a little more.
- **Mobility.** It is not changed by the correction itself; use `--mobility field` for the effect of the vertical field.

## Conclusions

1. The inversion layer is a well narrower than the electron wavelength. Its first level lies several $`kT`$ above the band edge.
2. The charge peaks about 1 nm below the oxide. This raises $`V_t`$, more for higher doping, and makes the oxide look 0.3–0.4 nm thicker, of which the classical charge already gave about 0.1 nm.
3. The density gradient replaces Schrödinger's equation by one extra potential, $`\Lambda=(\hbar^2/2mq)(\sqrt n)''/\sqrt n`$, and agrees with it closely after fitting one mass.
4. A poly gate depletes: $`V_P=Q_G^2/(2q\varepsilon_{Si}N_P)`$. A metal gate removes this loss, but not the quantum one.

**Try it:** `pmmd quantum --show`, `pmmd quantum --poly-doping 1e20 --show`, `pmmd cv --quantum --show`.

**Possible extensions:** Fermi–Dirac occupation, strained silicon (split valleys), confinement from both sides in a FinFET.
