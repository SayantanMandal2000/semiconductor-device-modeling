# Extrinsic Semiconductors: Doping, Ionisation Statistics, Fermi-Level Control and the Limits of Doping

**Abstract.** Doping changes the conductivity of silicon by more than ten orders of magnitude with impurity fractions below one part per million. We develop the theory of extrinsic semiconductors from first principles and test each result numerically. A hydrogenic model of the donor predicts ionisation energies and orbit sizes from the effective mass and dielectric constant, explaining why group-V and group-III atoms are shallow dopants. Counting the occupancy states of a donor gives the ionised fraction $`N_d^+ = N_d/(1+2e^{(E_F-E_d)/kT})`$ and shows why donors are almost fully ionised at 300 K even though their ionisation energy exceeds $`kT`$. Charge neutrality combined with the mass-action law gives closed-form carrier densities, including compensated material, which we verify against an exact solver with Fermi–Dirac statistics and incomplete ionisation. We derive the freeze-out, extrinsic and intrinsic regimes and their asymptotic forms, recover the donor ionisation energy from a simulated Arrhenius plot, derive the intrinsic Fermi level and the logarithmic dependence of $`E_F`$ on doping, and quantify five physical limits on doping, including the Mott metal–insulator transition. Finally, a carrier rate-equation simulation distinguishes thermal equilibrium ($`np=n_i^2`$) from a non-equilibrium steady state under illumination.

**Builds on:** the free-carrier statistics notebook ($`n = N_ce^{-(E_c-E_F)/kT}`$, $`np = n_i^2`$).

## Impurities in a crystal: interstitial and substitutional

A foreign atom can sit in the silicon lattice in two ways.

**Interstitial** impurities occupy the open spaces between lattice sites. Many transition metals (Fe, Cu, Ni) sit there and create energy levels deep in the gap. These act as **recombination traps**: an electron and a hole meet at the trap and annihilate. They are usually unwanted contaminants, though some deep impurities (Au, Pt) are introduced deliberately to shorten carrier lifetime in fast-switching power diodes.

**Substitutional** impurities replace a silicon atom at a lattice site and must form its four covalent bonds.

- A **group-V** atom (P, As, Sb) has five valence electrons. Four form bonds; the fifth is bound only by the weak Coulomb attraction of the remaining positive ion and is easily freed: $`\mathrm{P}\rightleftharpoons\mathrm{P}^+ + e^-`$. The impurity is a **donor**; the ion is fixed in the lattice while the electron conducts.
- A **group-III** atom (B, Al, Ga) has three. One bond is missing an electron; a neighbouring electron can fill it, leaving a mobile **hole** and a fixed negative ion: $`\mathrm{B}\rightleftharpoons\mathrm{B}^- + h^+`$. The impurity is an **acceptor**.

On the band diagram, a donor contributes a level $`E_d`$ just below $`E_c`$ and an acceptor a level $`E_a`$ just above $`E_v`$. The energy differences $`E_c-E_d`$ and $`E_a-E_v`$ are the **ionisation energies**. The rest of this notebook asks how large they are, what fraction of dopants ionise, and how many carriers result.

## Setup

**Computed output.**

```
Si, 300 K: Eg = 1.125 eV, Nc = 2.816e+19, Nv = 1.829e+19, n_i = 8.137e+09 cm^-3
```

## Why donors are shallow: the hydrogenic model

### Derivation

After donating its fifth electron, a phosphorus atom is a $`+q`$ ion embedded in silicon. The bound electron orbits it like the electron in a hydrogen atom, with two differences:

1. It moves through the crystal, so it has the **effective mass** $`m^*`$ instead of $`m_0`$.
2. The Coulomb attraction is screened by the surrounding silicon, so $`\varepsilon_0\to\varepsilon_r\varepsilon_0`$.

The hydrogen energy levels and Bohr radius are

```math
E_H = \frac{m_0q^4}{2(4\pi\varepsilon_0)^2\hbar^2}=13.6\ \text{eV},\qquad a_0 = \frac{4\pi\varepsilon_0\hbar^2}{m_0q^2}=0.0529\ \text{nm}.
```

Making the two substitutions:

```math
\boxed{E_c-E_d = 13.6\ \text{eV}\times\frac{m^*/m_0}{\varepsilon_r^2}},\qquad \boxed{a^* = 0.0529\ \text{nm}\times\frac{\varepsilon_r}{m^*/m_0}}
```

Because $`\varepsilon_r\approx12`$ in Si and GaAs, the binding energy drops by a factor of about 100–1000 and the orbit grows to several nanometres, spanning hundreds of lattice sites. This is the reason the extra electron is so weakly held. The appropriate mass is the **conductivity effective mass** (0.26 $`m_0`$ in Si for electrons, about 0.37 $`m_0`$ for holes); the DOS mass from the previous notebook is a different average.

**Computed output.**

```
       model donor            measured donors (meV)  Bohr radius  lattice sites in orbit
Si         25.8 meV               P 45, As 54, Sb 43      2.38 nm                    2826
Ge          6.4 meV          P 12.0, As 12.7, Sb 9.6      7.06 nm                   64915
GaAs        5.5 meV           Si 5.8, Se 5.8, Te 5.8     10.19 nm                  196508

Si    acceptor model   36.8 meV   measured: B 45, Al 57, Ga 65, In 160
Ge    acceptor model   11.2 meV   measured: B 10.4, Al 10.2, Ga 10.8
GaAs  acceptor model   40.9 meV   measured: Zn 31, C 26, Be 28
```

![Extrinsic Semiconductors: Derivation.](../../figures/extrinsic_semiconductors_01.png)

The model predicts 26 meV for Si, 6 meV for Ge and 5.5 meV for GaAs. It is excellent for GaAs (measured 5.8 meV), where the orbit is so large (10 nm) that the electron barely sees the impurity atom itself. For Ge and Si the measured energies (10–13 meV and 43–54 meV) are roughly twice the prediction, and they differ between P, As and Sb. The deviation, called the **central-cell correction**, arises because the smaller orbit (2.4 nm in Si) overlaps the impurity core, where the simple screened Coulomb potential fails. The model nevertheless explains the key fact: donor and acceptor energies are tens of meV, not eV, so dopants are shallow.

## Ionisation statistics of donors and acceptors

### Why the occupancy is not just a Fermi function

A donor site can be in three states: **empty** (ionised, $`\mathrm{P}^+`$), occupied by a **spin-up** electron, or occupied by a **spin-down** electron. It cannot hold two electrons, because the second would be repelled by the first (Coulomb energy far above $`E_d`$). In a grand-canonical ensemble each state has weight $`e^{-(E-\mu N)/kT}`$ with $`\mu=E_F`$:

| State | Electrons $`N`$ | Energy | Weight |
|---|---|---|---|
| empty | 0 | 0 | 1 |
| spin up | 1 | $`E_d`$ | $`e^{-(E_d-E_F)/kT}`$ |
| spin down | 1 | $`E_d`$ | $`e^{-(E_d-E_F)/kT}`$ |

The probability that the donor is **empty** (ionised) is the weight of that state divided by the sum:

```math
P(\mathrm{empty}) = \frac{1}{1+2e^{-(E_d-E_F)/kT}}\quad\Longrightarrow\quad\boxed{N_d^+ = \frac{N_d}{1+2\,e^{(E_F-E_d)/kT}}}
```

The factor 2 is the **donor degeneracy factor** $`g_d`$. It differs from the ordinary Fermi function because single occupancy is enforced. For acceptors in Si, Ge and GaAs the two degenerate valence bands (heavy and light holes) together with spin give $`g_a=4`$:

```math
N_a^- = \frac{N_a}{1+4\,e^{(E_a-E_F)/kT}}.
```

### Why donors ionise even though $`E_c-E_d > kT`$

The notes state that shallow dopants satisfy $`E_c-E_d\lesssim kT`$. For phosphorus the energy is 45 meV, about $`1.7kT`$, yet nearly every donor is ionised. Dividing the neutral fraction by the ionised fraction and using $`n=N_ce^{-(E_c-E_F)/kT}`$:

```math
\frac{N_d^0}{N_d^+} = 2e^{(E_F-E_d)/kT} = 2e^{(E_F-E_c)/kT}e^{(E_c-E_d)/kT}=\frac{2n}{N_c}\,e^{(E_c-E_d)/kT}.
```

The Boltzmann factor $`e^{(E_c-E_d)/kT}`$ favours the bound state, but it is multiplied by $`n/N_c`$, which is tiny: the conduction band offers about $`3\times10^{19}`$ states per cm$`^3`$ against only $`10^{16}`$ electrons. An electron is far more likely to be found among the enormous number of band states than on one of the few donor sites. This is an **entropy** effect, and it is what really makes shallow dopants ionise.

**Computed output.**

```
 N_d (cm^-3)  E_c - E_F (meV)  ionised (%)   n (cm^-3)  2n/Nc e^(Eion/kT)  N0/N+ exact
       1e+14            324.4       100.00   1.000e+14             0.0000       0.0000
       1e+15            264.9        99.96   9.996e+14             0.0004       0.0004
       1e+16            205.4        99.60   9.960e+15             0.0040       0.0040
       1e+17            146.8        96.25   9.625e+16             0.0390       0.0390
       1e+18             93.1        76.24   7.624e+17             0.3087       0.3116
       1e+19             50.4        38.16   3.816e+18             1.5449       1.6205
```

The entropy argument (column 5) agrees with the exact neutral-to-ionised ratio (column 6) while the material is non-degenerate. At $`10^{16}`$ cm$`^{-3}`$ only 0.4% of donors are neutral; at $`10^{18}`$ cm$`^{-3}`$, $`n/N_c`$ is large enough that about a quarter of the donors keep their electrons. The deviation at $`10^{19}`$ reflects the breakdown of Boltzmann statistics.

![Extrinsic Semiconductors: Why donors ionise even though $`E_c-E_d > kT`$.](../../figures/extrinsic_semiconductors_02.png)

A deep level near mid-gap stays almost entirely neutral and contributes essentially no carriers, which is why deep impurities are useless as dopants but effective as recombination centres. This is the "choice of doping materials" in the notes: dopants are chosen for shallow levels, high solubility and suitable diffusion behaviour.

## Carrier densities from charge neutrality

### Derivation

A uniformly doped crystal carries no net charge. Negative charge comes from electrons and ionised acceptors; positive from holes and ionised donors:

```math
n+N_a^- = p+N_d^+. \tag{1}
```

In equilibrium the mass-action law $`np=n_i^2`$ holds (no bias, no illumination), so $`p = n_i^2/n`$:

```math
n+N_a^-=\frac{n_i^2}{n}+N_d^+.
```

Multiplying by $`n`$ and rearranging gives a quadratic in $`n`$:

```math
n^2-(N_d^+-N_a^-)\,n-n_i^2=0. \tag{2}
```

The quadratic formula gives

```math
n=\frac{N_d^+-N_a^-}{2}\pm\frac{\sqrt{(N_d^+-N_a^-)^2+4n_i^2}}{2}.
```

The square root always exceeds $`|N_d^+-N_a^-|`$, so the minus sign would make $`n<0`$; only the plus root is physical. Bringing the 2 inside the root:

```math
\boxed{n=\frac{N_d^+-N_a^-}{2}+\sqrt{\left(\frac{N_d^+-N_a^-}{2}\right)^2+n_i^2}}
```

From (1), $`p = n+(N_a^--N_d^+)`$, which gives the mirror-image result:

```math
\boxed{p=\frac{N_a^--N_d^+}{2}+\sqrt{\left(\frac{N_a^--N_d^+}{2}\right)^2+n_i^2}}
```

### Limiting cases

**Intrinsic** ($`N_d=N_a=0`$): $`n=p=n_i`$.

**Ordinary n-type doping** ($`N_a=0`$, $`N_d\gg n_i`$): expand the root with $`\sqrt{x^2+\epsilon}\approx x+\epsilon/2x`$:

```math
n=\frac{N_d}{2}+\frac{N_d}{2}\sqrt{1+\frac{4n_i^2}{N_d^2}}\approx N_d+\frac{n_i^2}{N_d}\approx N_d,\qquad p=\frac{n_i^2}{n}\approx\frac{n_i^2}{N_d}.
```

The correction $`n_i^2/N_d`$ is $`10^4`$ cm$`^{-3}`$ for $`N_d=10^{16}`$: negligible beside $`10^{16}`$. Electrons are **majority carriers**, holes **minority carriers**.

**Compensated** ($`N_d`$ and $`N_a`$ both present): only the net doping $`|N_d-N_a|`$ matters. This is how an n-well is made in a p-type substrate in CMOS: enough donors are implanted to outnumber the substrate acceptors.

**Numerical caution.** For p-type material ($`N_a>N_d`$), evaluating $`n`$ from the formula subtracts two nearly equal numbers. The stable form is $`n=n_i^2/p`$ with $`p`$ from its own formula.

**Computed output.**

```
     N_d      N_a  n closed form   n numerical  p = ni^2/n
   0e+00    0e+00    8.13688e+09   8.13688e+09   8.137e+09
   1e+16    0e+00    1.00000e+16   1.00000e+16   6.621e+03
   1e+16    4e+15    6.00000e+15   6.00000e+15   1.103e+04
   1e+16    1e+16    8.13688e+09   8.13688e+09   8.137e+09
   1e+15    1e+17    6.68776e+02   6.68776e+02   9.900e+16
   1e+10    0e+00    1.45503e+10   1.45503e+10   4.550e+09

1e16 cm^-3 is 0.20 ppm of the silicon atoms
```

![Extrinsic Semiconductors: Limiting cases.](../../figures/extrinsic_semiconductors_03.png)

## Temperature dependence: freeze-out, extrinsic and intrinsic regimes

Solving the full neutrality equation over temperature reveals three regimes. Each has a simple asymptotic form.

**Freeze-out (low $`T`$).** Most donors are neutral. With $`N_d^+\approx n`$ (no holes) and $`N_d^+\approx N_d\cdot\frac{1}{2}e^{-(E_F-E_d)/kT}`$ when $`E_F`$ is above $`E_d`$:

```math
n=\frac{N_d}{2}e^{(E_d-E_F)/kT},\qquad n = N_ce^{(E_F-E_c)/kT}.
```

Multiplying the two eliminates $`E_F`$: $`n^2=\tfrac12N_cN_de^{-(E_c-E_d)/kT}`$, so

```math
\boxed{n\approx\sqrt{\frac{N_cN_d}{2}}\;e^{-(E_c-E_d)/2kT}}\qquad\text{(freeze-out)}.
```

**Extrinsic (middle).** Donors fully ionised and $`N_d\gg n_i`$: $`\boxed{n\approx N_d}`$, independent of temperature. Devices are designed to operate here.

**Intrinsic (high $`T`$).** $`n_i`$ grows as $`T^{3/2}e^{-E_g/2kT}`$ and eventually exceeds $`N_d`$: $`\boxed{n\approx n_i}`$. The doping no longer controls the material.

The freeze-out slope gives a practical measurement: plotting $`\ln(n/T^{3/4})`$ against $`1/T`$ yields a straight line of slope $`-(E_c-E_d)/2k`$, which is how donor ionisation energies are extracted from Hall-effect data.

**Computed output.**

```
N_d = 1e+14: intrinsic takeover (n_i = N_d) at 478 K
N_d = 1e+15: intrinsic takeover (n_i = N_d) at 555 K
N_d = 1e+16: intrinsic takeover (n_i = N_d) at 659 K
N_d = 1e+17: intrinsic takeover (n_i = N_d) at 805 K
```

![Extrinsic Semiconductors: Temperature dependence: freeze-out, extrinsic and intrinsic regimes.](../../figures/extrinsic_semiconductors_04.png)

**Computed output.**

```
input donor ionisation energy 45.0 meV, extracted 44.6 meV
```

![Extrinsic Semiconductors: Temperature dependence: freeze-out, extrinsic and intrinsic regimes.](../../figures/extrinsic_semiconductors_05.png)

The fit recovers the 45 meV ionisation energy from the simulated data, confirming the freeze-out asymptote. (The fit uses Boltzmann statistics for the bands, as is standard for this analysis; in freeze-out the material is strongly non-degenerate.)

## The intrinsic Fermi level

In undoped material every conduction electron leaves a hole, so $`n=p`$ and $`E_F=E_i`$:

```math
N_ce^{-(E_c-E_i)/kT}=N_ve^{-(E_i-E_v)/kT}.
```

Moving both exponentials to the left:

```math
e^{[-(E_c-E_i)+(E_i-E_v)]/kT}=e^{(2E_i-E_c-E_v)/kT}=\frac{N_v}{N_c}.
```

Taking logarithms:

```math
E_i=\frac{E_c+E_v}{2}+\frac{kT}{2}\ln\frac{N_v}{N_c}.
```

Since $`N_c\propto(m_n^*)^{3/2}`$ and $`N_v\propto(m_p^*)^{3/2}`$, the constants cancel in the ratio, $`N_v/N_c=(m_p^*/m_n^*)^{3/2}`$, and the exponent leaves the logarithm:

```math
\boxed{E_i=\frac{E_c+E_v}{2}+\frac{3kT}{4}\ln\frac{m_p^*}{m_n^*}}
```

$`E_i`$ is pulled toward the band with fewer states (the lighter mass).

**Computed output.**

```
       m_p/m_n   E_i - midgap @300K (meV)  in units of kT
Si        0.75                       -5.6           -0.22
GaAs      7.16                       38.2            1.48
Ge        0.67                       -7.7           -0.30
```

![Extrinsic Semiconductors: The intrinsic Fermi level.](../../figures/extrinsic_semiconductors_06.png)

For Si and Ge the offset is a fraction of $`kT`$ and "$`E_i\approx`$ mid-gap" is safe. For GaAs, with its very light electrons, $`E_i`$ sits 38 meV ($`1.5kT`$) above mid-gap at room temperature, enough to matter in quantitative work.

## How doping sets the Fermi level

### Derivation

Write $`n`$ in terms of $`E_F`$ and $`n_i`$ in terms of $`E_i`$, both with the same $`N_c`$:

```math
n=N_ce^{-(E_c-E_F)/kT},\qquad n_i=N_ce^{-(E_c-E_i)/kT}.
```

Dividing, $`N_c`$ and $`E_c`$ cancel:

```math
\frac{n}{n_i}=e^{(E_F-E_i)/kT}\quad\Longrightarrow\quad\boxed{n=n_ie^{(E_F-E_i)/kT},\qquad p=n_ie^{(E_i-E_F)/kT}}
```

These forms need only $`n_i`$ and $`E_i`$, not $`N_c`$ and $`N_v`$. With $`n\approx N_d`$ (n-type) or $`p\approx N_a`$ (p-type):

```math
\boxed{E_F-E_i=kT\ln\frac{N_d}{n_i}}\qquad\qquad E_i-E_F=kT\ln\frac{N_a}{n_i}.
```

Doping moves the Fermi level **logarithmically**: each factor of 10 shifts it by $`kT\ln10\approx60`$ meV at 300 K. Raising doping from $`10^{14}`$ to $`10^{18}`$ cm$`^{-3}`$, a factor of $`10^4`$, moves $`E_F`$ by only 0.24 eV.

**Computed output.**

```
     N_d  E_F-E_i simple    exact  E_c-E_F exact             regime
   1e+13           0.184    0.184          0.384     non-degenerate
   1e+14           0.243    0.243          0.324     non-degenerate
   1e+15           0.303    0.303          0.265     non-degenerate
   1e+16           0.362    0.362          0.205     non-degenerate
   1e+17           0.422    0.421          0.147     non-degenerate
   1e+18           0.482    0.475          0.093     non-degenerate
   1e+19           0.541    0.517          0.050    near-degenerate
```

![Extrinsic Semiconductors: Derivation.](../../figures/extrinsic_semiconductors_07.png)

The simple logarithm is accurate to about 1 meV up to $`10^{17}`$ cm$`^{-3}`$. Above $`10^{18}`$ it fails: it pushes $`E_F`$ past $`E_c`$, whereas the exact solution keeps $`E_F`$ pinned near the donor level, because incomplete ionisation limits how many electrons the donors supply.

## The limits of doping

The notes give a working range of about $`10^{11}`$ to $`10^{21}`$ cm$`^{-3}`$, with $`10^{19}`$ cm$`^{-3}`$ typical of state-of-the-art heavily doped regions. Five distinct physical limits explain these numbers.

**1. Lower limit: crystal purity.** Unintentional impurities (residual B and P, oxygen, carbon) in the best float-zone silicon are around $`10^{11}`$–$`10^{12}`$ cm$`^{-3}`$. Doping below this level cannot be controlled.

**2. Incomplete ionisation.** From Section 4, the neutral fraction is $`\approx(2N_d/N_c)e^{(E_c-E_d)/kT}`$. Setting it to 10% gives the doping above which $`n\approx N_d`$ fails by more than 10%.

**3. Degeneracy.** The Boltzmann formulas require $`E_c-E_F\ge3kT`$. With $`n=N_ce^{-(E_c-E_F)/kT}`$, this fails once $`N_d\gtrsim N_ce^{-3}\approx0.05N_c`$.

**4. Mott metal–insulator transition.** Each donor electron occupies an orbit of radius $`a^*`$ (Section 3). When the orbits of neighbouring donors overlap, electrons no longer belong to individual donors: the donor levels merge into an impurity band joined to the conduction band, and the material conducts like a metal even at 0 K. Mott's criterion is

```math
N_c^{1/3}a^*\approx0.26\quad\Longrightarrow\quad N_{\text{Mott}}\approx\left(\frac{0.26}{a^*}\right)^3.
```

**5. Solid solubility.** The maximum concentration of dopant that dissolves substitutionally in Si at the processing temperature. Beyond it dopants form clusters or precipitates and stop being electrically active.

**Computed output.**

```
incomplete ionisation (>10% neutral) above  3.04e+17 cm^-3
degeneracy (E_c - E_F < 3kT) above           2.16e+18 cm^-3   (Nc e^-3 = 1.40e+18)
Mott criterion: hydrogenic a* = 2.38 nm -> 1.3e+18;  a* from 45 meV = 1.37 nm -> 6.9e+18
measured metal-insulator transition for Si:P ~ 3.7e18 cm^-3
```

![Extrinsic Semiconductors: The limits of doping.](../../figures/extrinsic_semiconductors_08.png)

The limits arrive in a clear sequence. Simple formulas ($`n=N_d`$, Boltzmann statistics) are reliable to about $`10^{17}`$ cm$`^{-3}`$. More than 10% of donors stay neutral above $`3\times10^{17}`$, and $`E_F`$ comes within $`3kT`$ of $`E_c`$ above $`2\times10^{18}`$ cm$`^{-3}`$. Above about $`4\times10^{18}`$ cm$`^{-3}`$ silicon becomes metallic. The Mott estimate brackets the experiment: the hydrogenic radius (2.4 nm) gives $`1.3\times10^{18}`$, and the smaller radius implied by the measured 45 meV (1.4 nm) gives $`6.9\times10^{18}`$, either side of the measured $`3.7\times10^{18}`$ cm$`^{-3}`$. The ultimate ceiling, around $`10^{21}`$ cm$`^{-3}`$, is solid solubility. The $`10^{19}`$–$`10^{20}`$ cm$`^{-3}`$ used in modern source/drain and contact regions is deliberately beyond the Mott limit: there the aim is metallic conduction and low contact resistance, not a controlled Fermi level.

## Thermal equilibrium and steady state

### Definitions

**Thermal equilibrium**: no applied bias, no illumination, uniform temperature. Particles move randomly but there is no net flow of anything in any direction. A constant, uniform temperature does not disturb it: heat sets the conditions, it does not drive a flow.

**Steady state**: nothing changes with time, $`\partial/\partial t=0`$. Flows are allowed provided they are constant.

Hence **every equilibrium is a steady state, but not every steady state is equilibrium**. A resistor carrying a constant DC current is the standard counter-example.

### Why $`np=n_i^2`$ holds only in equilibrium: detailed balance

Electron–hole pairs are continuously generated by thermal excitation (rate $`G_{th}`$) and destroyed by recombination. Recombination needs an electron and a hole, so its rate is $`R=Bnp`$. In equilibrium, **detailed balance** requires every process to be balanced by its reverse:

```math
G_{th}=Bn_0p_0\quad\Longrightarrow\quad n_0p_0=\frac{G_{th}}{B}=\text{const}=n_i^2.
```

The constant depends only on the material and temperature, which is the physical origin of the mass-action law. If light generates extra pairs at rate $`G_L`$, the steady state satisfies

```math
\frac{dn}{dt}=G_{th}+G_L-Bnp=0\quad\Longrightarrow\quad np=n_i^2+\frac{G_L}{B}>n_i^2.
```

The carrier populations no longer share one Fermi level; they are described by separate quasi-Fermi levels $`F_n`$ and $`F_p`$ with $`np=n_i^2e^{(F_n-F_p)/kT}`$.

### Simulation

We simulate a $`10^{16}`$ cm$`^{-3}`$ n-type wafer. For holes (the minority carrier) the rate equation is

```math
\frac{d\,\Delta p}{dt}=G_L-\frac{\Delta p}{\tau},
```

with lifetime $`\tau=1`$ $`\mu`$s, and $`\Delta n=\Delta p`$ by charge neutrality. Light is switched on at $`t=2`$ $`\mu`$s and off at $`t=10`$ $`\mu`$s, and we follow the wafer for 40 $`\mu`$s.

**Computed output.**

```
max |numerical - analytic| / (G tau) = 3.6e-11
dark equilibrium: n0 = 1.00e+16, p0 = 6.62e+03, np/ni^2 = 1.000
illuminated steady state: dp = 9.99e+13 (G tau = 1.0e+14),  np/ni^2 = 1.52e+10,  F_n - F_p = 606 meV
d(dp)/dt at 9 us = G - dp/tau = 9.06e+16 cm^-3/s, i.e. 0.09% of G  (steady)
```

![Extrinsic Semiconductors: Simulation.](../../figures/extrinsic_semiconductors_09.png)

Under constant illumination the wafer reaches a **steady state** within a few lifetimes: nothing changes with time. Yet $`np`$ is $`10^{10}`$ times larger than $`n_i^2`$, and the quasi-Fermi levels split by about 0.6 eV. It is **not** in equilibrium: light continuously creates pairs and recombination continuously removes them. When the light is switched off the wafer relaxes back to equilibrium, with a time constant $`\tau`$. Note that the majority-carrier density barely changes, while the minority density rises by over 10 orders of magnitude; this is the basis of photoconductors and the reason minority carriers dominate device behaviour under injection. A forward-biased diode is the electrical analogue, with $`F_n-F_p=qV`$.

## Corrections to the handwritten notes

| Item | Notes | More precise statement |
|---|---|---|
| Shallow dopants | $`E_c-E_d\lesssim kT`$ | P and B have 45 meV $`\approx1.7kT`$. They ionise because $`n\ll N_c`$ (entropy, Section 4.2), not because $`E_{ion}<kT`$. Ionisation falls to ~76% at $`10^{18}`$ cm$`^{-3}`$. |
| Ionised donors | $`N_d^+`$ used directly | $`N_d^+=N_d/(1+2e^{(E_F-E_d)/kT})`$; degeneracy factor 2 (donors), 4 (acceptors) |
| Doping fraction | $`10^{16}`$ cm$`^{-3}`$ $`\approx`$ 1 ppm | $`10^{16}/5\times10^{22}`$ = 0.2 ppm |
| Interstitial $`\rightarrow`$ traps, substitutional $`\rightarrow`$ doping | stated as a rule | a tendency: interstitial Li in Si is a donor; substitutional Au is a deep trap |
| $`E_i\approx`$ mid-gap | "for all practical purposes" | true for Si (−5.6 meV), Ge; not for GaAs (+38 meV $`\approx`$ 1.5kT) |
| $`n=n_ie^{(E_F-E_i)/kT}`$ | used without derivation | follows from dividing $`n`$ by $`n_i`$ (Section 8.1) |
| $`n`$, $`p`$ formulas | general | assume equilibrium ($`np=n_i^2`$) and non-degenerate doping (below ~$`10^{18}`$ cm$`^{-3}`$ in Si) |
| "Heat does not disturb equilibrium" | general | true for constant, uniform temperature; a temperature gradient drives a net flow |

## Conclusions

1. **Shallow levels.** The hydrogenic model, $`E_{ion}=13.6\,\text{eV}\,(m^*/m_0)/\varepsilon_r^2`$, explains why dopant ionisation energies are tens of meV. It is accurate for donors in GaAs; in Ge and Si the central-cell correction roughly doubles the energy.
2. **Ionisation.** The occupancy of a donor site gives $`N_d^+=N_d/(1+2e^{(E_F-E_d)/kT})`$. Donors ionise almost completely at 300 K, despite $`E_{ion}>kT`$, because $`n/N_c\ll1`$: 99.6% at $`10^{16}`$ cm$`^{-3}`$, falling to 76% at $`10^{18}`$ cm$`^{-3}`$.
3. **Carrier densities.** Charge neutrality and $`np=n_i^2`$ give a quadratic whose positive root yields $`n`$ and $`p`$ for any doping and compensation, confirmed to numerical precision. For ordinary doping $`n\approx N_d`$ and $`p\approx n_i^2/N_d`$, a majority-to-minority ratio of about $`10^{12}`$ at $`10^{16}`$ cm$`^{-3}`$.
4. **Temperature.** Freeze-out ($`n\propto e^{-E_{ion}/2kT}`$), extrinsic ($`n=N_d`$) and intrinsic ($`n=n_i`$) regimes follow from the same equation. A simulated Arrhenius fit recovers the 45 meV donor energy. $`10^{15}`$ cm$`^{-3}`$ Si turns intrinsic at about 555 K.
5. **Fermi level.** $`E_i`$ lies within a fraction of $`kT`$ of mid-gap in Si and Ge but 38 meV above it in GaAs. Doping moves $`E_F`$ by $`kT\ln(N/n_i)`$, 60 meV per decade, accurate below about $`10^{17}`$ cm$`^{-3}`$.
6. **Limits.** Purity ($`\sim10^{11}`$), incomplete ionisation ($`3\times10^{17}`$) and degeneracy ($`2\times10^{18}`$), the Mott transition ($`\sim4\times10^{18}`$, bracketed by the hydrogenic estimate) and solid solubility ($`\sim10^{21}`$ cm$`^{-3}`$) bound the useful range.
7. **Equilibrium.** Detailed balance explains $`np=n_i^2`$. Under illumination a steady state with $`np\gg n_i^2`$ and split quasi-Fermi levels forms; it is not equilibrium.

**Possible extensions:** band-gap narrowing at heavy doping; dopant diffusion profiles ($`\text{erfc}`$ and Gaussian) and the junctions they form; mobility versus doping and resistivity charts; Shockley–Read–Hall recombination through deep levels; carrier freeze-out in cryogenic CMOS.
