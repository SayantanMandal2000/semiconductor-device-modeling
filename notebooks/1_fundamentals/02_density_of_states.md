# Density of States in 3, 2, 1 and 0 Dimensions: Derivation, Numerical Verification and Applications

**Abstract.** The electronic density of states (DOS) $`g(E)`$ — the number of available electron states per unit energy per unit volume — controls carrier concentrations, optical absorption, heat capacity and transport in solids. We derive $`g(E)`$ for free electrons in $`d = 3, 2, 1, 0`$ dimensions by counting allowed wavevectors in $`k`$-space, and show that all cases follow one formula, $`g_d(E)\propto E^{d/2-1}`$. We then (i) verify each analytic result by brute-force enumeration of the allowed $`k`$-states of a finite crystal, which also exposes a missing factor of 2 in the handwritten 1D result; (ii) build the DOS of real quantum wells, wires and dots from their confined subbands and prove that the quantum-well staircase meets the bulk curve exactly at each subband edge; (iii) quantify how confinement energies scale with structure size and when they exceed $`k_BT`$; and (iv) combine $`g(E)`$ with Fermi–Dirac statistics to compute carrier concentrations, recovering the effective density of states $`N_c`$ of silicon and measuring where the common Boltzmann approximation fails.

## Theory

### Free electrons and allowed wavevectors

A free electron of effective mass $`m`$ has plane-wave states $`\psi = A e^{i\mathbf{k}\cdot\mathbf{r}}`$ with energy

```math
E = \frac{\hbar^2 k^2}{2m}. \tag{1}
```

Consider a crystal of side $`L`$ and impose **periodic (Born–von Kármán) boundary conditions**, $`\psi(x+L)=\psi(x)`$. Then

```math
e^{ik_xL}=1=e^{i2\pi n_x}\quad\Rightarrow\quad k_x=\frac{2\pi n_x}{L},\qquad n_x = 0,\pm1,\pm2,\dots \tag{2}
```

Here $`L`$ is the size of the **whole crystal**, not the lattice constant: a macroscopic $`L`$ gives a very fine grid of allowed $`k`$. In $`d`$ dimensions each allowed $`\mathbf{k}`$ occupies a cell of volume $`(2\pi/L)^d`$ in $`k`$-space, and holds **two** electrons (spin up and down).

### The counting argument

The number of states with wavevector magnitude between $`k`$ and $`k+dk`$ is

```math
dN = 2 \times \frac{\text{volume of the }k\text{-shell}}{(2\pi/L)^d}.
```

The shell is a spherical shell $`4\pi k^2dk`$ in 3D, a ring $`2\pi k\,dk`$ in 2D, and in 1D two segments of length $`dk`$ (one at $`+k`$ and one at $`-k`$), i.e. $`2\,dk`$. Writing the shell as $`S_d\,k^{d-1}dk`$, with $`S_d = 2\pi^{d/2}/\Gamma(d/2)`$ the "surface area" of a unit sphere ($`S_3=4\pi`$, $`S_2=2\pi`$, $`S_1=2`$), and dividing by the sample volume $`L^d`$:

```math
g(k)\,dk = \frac{2\,S_d\,k^{d-1}}{(2\pi)^d}\,dk. \tag{3}
```

The factors of $`L`$ cancel: the DOS per unit volume is an intrinsic property.

### From $`k`$ to $`E`$

From (1), $`k=\sqrt{2mE}/\hbar`$ and

```math
k\,dk = \frac{m}{\hbar^2}\,dE \quad\Longleftrightarrow\quad dk = \frac{m}{\hbar^2 k}\,dE. \tag{4}
```

Substituting into (3) gives the general result

```math
\boxed{\,g_d(E) = \frac{2\,S_d}{(2\pi)^d}\,\frac{m}{\hbar^2}\left(\frac{2mE}{\hbar^2}\right)^{\frac{d}{2}-1}\;\propto\;E^{\frac{d}{2}-1}\,} \tag{5}
```

### Each dimension

**3D.** $`g(k)\,dk = \dfrac{2\cdot4\pi k^2}{(2\pi)^3}dk=\dfrac{k^2}{\pi^2}dk`$. Writing $`k^2dk = k\cdot(k\,dk)`$:

```math
g_{3D}(E) = \frac{1}{\pi^2}\cdot\frac{\sqrt{2mE}}{\hbar}\cdot\frac{m}{\hbar^2}=\frac{1}{2\pi^2}\left(\frac{2m}{\hbar^2}\right)^{3/2}\sqrt{E} = 4\pi\left(\frac{2m}{h^2}\right)^{3/2}\sqrt{E}.
```

**2D.** $`g(k)\,dk = \dfrac{2\cdot2\pi k}{(2\pi)^2}dk = \dfrac{k}{\pi}dk`$, and $`k\,dk`$ converts directly:

```math
g_{2D}(E) = \frac{m}{\pi\hbar^2} = \frac{4\pi m}{h^2}\quad(\text{independent of }E).
```

**1D.** $`g(k)\,dk = \dfrac{2\cdot 2\,dk}{2\pi} = \dfrac{2}{\pi}dk`$ (spin $`\times`$ both signs of $`k`$), so

```math
g_{1D}(E) = \frac{2}{\pi}\cdot\frac{m}{\hbar^2k} = \frac{1}{\pi\hbar}\sqrt{\frac{2m}{E}} = \frac{2}{h}\sqrt{\frac{2m}{E}}.
```

**0D.** With confinement in all three directions no continuous $`k`$ remains. Only discrete levels $`E_n`$ exist, each holding two electrons:

```math
g_{0D}(E) = \sum_n 2\,\delta(E-E_n).
```

| $`d`$ | $`k`$-shell | $`g(E)`$ | Shape | Physical system |
|---|---|---|---|---|
| 3 | $`4\pi k^2dk`$ | $`\frac{1}{2\pi^2}\left(\frac{2m}{\hbar^2}\right)^{3/2}\sqrt E`$ | $`\sqrt E`$ | bulk crystal |
| 2 | $`2\pi k\,dk`$ | $`\frac{m}{\pi\hbar^2}`$ | constant | quantum well, 2DEG |
| 1 | $`2\,dk`$ | $`\frac{1}{\pi\hbar}\sqrt{\frac{2m}{E}}`$ | $`1/\sqrt E`$ | quantum wire, nanotube |
| 0 | — | $`\sum_n 2\delta(E-E_n)`$ | spikes | quantum dot |

### Confined structures

A real quantum well is a 3D slab of thickness $`L_z`$ that is small in one direction. Motion along $`z`$ is quantised into levels $`E_n`$ (for an infinite well $`E_n = n^2E_1`$, $`E_1=\hbar^2\pi^2/2mL_z^2`$); motion in $`x,y`$ stays free. Each level $`E_n`$ therefore starts a **2D subband**, and per unit volume

```math
g_{\text{well}}(E) = \frac{1}{L_z}\sum_n \frac{m}{\pi\hbar^2}\,\Theta(E-E_n).
```

Similarly a wire is a sum of 1D subbands (divided by its cross-section), and a dot a sum of delta functions (divided by its volume). These are the forms used in Section 5.

## Setup and a general-dimension DOS function

Equation (5) is implemented once for any dimension $`d`$. The output is converted from SI (per J per m$`^d`$) to the units used in device work: per eV per cm$`^d`$.

**Computed output.**

```
3D at 0.1 eV:  general = 3.73592e+19   closed form = 3.73592e+19  eV^-1 cm^-3   ratio = 1.0000000000
2D at 0.1 eV:  general = 2.79880e+13   closed form = 2.79880e+13  eV^-1 cm^-2   ratio = 1.0000000000
1D at 0.1 eV:  general = 1.33483e+07   closed form = 1.33483e+07  eV^-1 cm^-1   ratio = 1.0000000000
```

The general formula reproduces each closed-form result exactly, so one function covers all continuous dimensions.

## Numerical verification by counting $`k`$-states

The derivation replaces a sum over discrete $`k`$-points by an integral over a smooth shell. We can test this directly: take a crystal of side $`L`$ (400 nm in 3D, 4 $`\mu`$m in 2D, 100 $`\mu`$m in 1D, so that each case has $`10^5`$–$`10^6`$ $`k`$-points), list **every** allowed $`\mathbf{k} = (2\pi/L)(n_x, n_y, n_z)`$ with integer $`n_i`$ (eq. 2), compute each energy from eq. (1), give each point 2 spin states, and build a histogram of states per energy interval per unit volume. No approximation is made except the finite bin width.

If the theory is right, the histogram must follow $`g_d(E)`$. This is also an independent test of the factor of 2 in 1D, which the handwritten notes omit.

**Computed output.**

```
Mean ratio counted/analytic over 0.05-0.3 eV:
  3D: 0.999
  2D: 1.000
  1D: 1.000
```

![Density of States: Numerical verification by counting $`k`$-states.](../../figures/density_of_states_01.png)

The counted histograms follow the analytic curves in all three dimensions, with ratios close to 1. In 1D the counted states sit on the full formula, **not** on the notes' result (red dashed line), confirming that both $`+k`$ and $`-k`$ must be counted. The remaining scatter comes from the discreteness of the grid and shrinks as $`L`$ grows.

## The ideal density of states in each dimension

We now plot the four ideal cases for GaAs ($`m^* = 0.067\,m_0`$). For 0D we take a 10 nm cubic dot with infinite walls, whose levels are $`E = E_1(n_x^2+n_y^2+n_z^2)`$.

**Computed output.**

```
Ground confinement energy of a 10 nm GaAs box: E1 = 56.1 meV
```

![Density of States: The ideal density of states in each dimension.](../../figures/density_of_states_02.png)

The exponent $`d/2-1`$ moves from $`+\tfrac12`$ to $`0`$ to $`-\tfrac12`$ as $`d`$ drops, and at $`d=0`$ the continuum collapses into discrete levels. In the dot, the first level at $`3E_1`$ is non-degenerate, and the second at $`6E_1`$ is threefold degenerate: $`(1,1,2)`$, $`(1,2,1)`$ and $`(2,1,1)`$.

## Real confined structures: wells, wires and dots

Using Section 1.5 we build the DOS per unit volume of a 10 nm GaAs well, a 10 nm $`\times`$ 10 nm wire and a 10 nm cubic dot, and compare each with bulk. The dot's delta functions are drawn as Gaussians of width 4 meV; only their area (the number of states) is physical.

**Computed output.**

```
Subband / level edges (meV, degeneracy):
  well: [(np.float64(56.1), 1), (np.float64(224.5), 1)]
  wire: [(np.float64(112.2), 1), (np.float64(280.6), 2), (np.float64(449.0), 1)]
  dot:  [(np.float64(168.4), 1), (np.float64(336.7), 3)]
```

![Density of States: Real confined structures: wells, wires and dots.](../../figures/density_of_states_03.png)

### Why the well's staircase meets the bulk curve

Each step of the well's DOS lands exactly on the bulk $`\sqrt E`$ curve. This is an exact identity, not a coincidence. After the $`n`$-th subband edge the staircase height is $`n\,m/(\pi\hbar^2L)`$. The bulk DOS at that energy, $`E_n = n^2\hbar^2\pi^2/(2mL^2)`$, where $`\sqrt{E_n} = n\pi\hbar/(\sqrt{2m}\,L)`$, is

```math
g_{3D}(E_n) = \frac{1}{2\pi^2}\left(\frac{2m}{\hbar^2}\right)^{3/2}\frac{n\pi\hbar}{\sqrt{2m}\,L} = n\,\frac{m}{\pi\hbar^2L}.
```

The two agree for every $`n`$. Because the identity contains every constant in the calculation, it is a strong check on the code: a wrong factor of 2, $`\pi`$ or unit conversion would break it.

**Computed output.**

```
 n  E_n (meV)     staircase          bulk      ratio
 1       56.1   2.79880e+19   2.79880e+19   1.000000
 2      224.5   5.59760e+19   5.59760e+19   1.000000
 3      505.1   8.39640e+19   8.39640e+19   1.000000
 4      898.0   1.11952e+20   1.11952e+20   1.000000
 5     1403.1   1.39940e+20   1.39940e+20   1.000000
```

### Total number of states: confinement removes states at low energy

Comparing the **cumulative** number of states $`N(E)=\int_0^E g\,dE'`$ shows how confinement redistributes states. Confined structures start at $`E_1`$ rather than 0 and have fewer states below any given energy, approaching bulk only when the electron wavelength becomes much shorter than $`L`$.

**Computed output.**

```
 E (eV)    well    wire     dot
   0.10    0.49    0.00    0.00
   0.25    0.62    0.32    0.20
   0.50    0.72    0.54    0.29
   1.00    0.82    0.66    0.51
   2.00    0.87    0.76    0.67
   3.00    0.90    0.81    0.71
```

![Density of States: Total number of states: confinement removes states at low energy.](../../figures/density_of_states_04.png)

Every confined structure has fewer states than bulk below a given energy, and the deficit is largest for the most strongly confined system (the dot). This is the well-known **surface correction** to Weyl's law for hard-wall boxes: the states with any $`n_i = 0`$ that exist under periodic boundary conditions are absent. The ratio rises towards 1 as energy increases.

## Quantum size effects

The confinement energy scales as $`E_1 = \hbar^2\pi^2/(2mL^2)\propto L^{-2}`$. Confinement only changes measurable properties when the level spacing exceeds the thermal energy $`k_BT`$; otherwise thermal smearing hides the discrete structure. Setting $`E_1 = k_BT`$ gives a critical size

```math
L^* = \frac{\pi\hbar}{\sqrt{2mk_BT}}.
```

**Computed output.**

```
T =   4 K:  kT =   0.34 meV,  critical size L* =  127.6 nm
T =  77 K:  kT =   6.64 meV,  critical size L* =   29.1 nm
T = 300 K:  kT =  25.85 meV,  critical size L* =   14.7 nm
fitted slope of log E1 vs log L: -2.000  (theory: -2)
```

![Density of States: Quantum size effects.](../../figures/density_of_states_05.png)

For GaAs, confinement exceeds $`k_BT`$ below about 15 nm at room temperature and below about 30 nm at 77 K, which is why practical quantum wells are typically 5–15 nm thick. Light effective mass helps: the same calculation for a heavier material gives a smaller $`L^*`$, which is why confinement effects are strongest in low-mass semiconductors such as GaAs and InAs.

## Application: carrier concentrations

The DOS counts available states and the Fermi–Dirac function $`f(E)`$ gives the probability each is occupied (see the statistical mechanics notebook). The electron concentration in a band with edge $`E_c`$ is

```math
n = \int_{E_c}^{\infty} g_{3D}(E-E_c)\,f_{FD}(E)\,dE,\qquad f_{FD}(E) = \frac{1}{1+e^{(E-E_F)/k_BT}}.
```

Substituting $`x = (E-E_c)/k_BT`$ and $`\eta = (E_F-E_c)/k_BT`$:

```math
n = N_c\,\frac{2}{\sqrt\pi}\,F_{1/2}(\eta),\qquad N_c = 2\left(\frac{2\pi m k_BT}{h^2}\right)^{3/2},\qquad F_{1/2}(\eta) = \int_0^\infty\frac{\sqrt x\,dx}{1+e^{x-\eta}}.
```

When $`E_F`$ lies several $`k_BT`$ below $`E_c`$ ($`\eta \ll 0`$), $`f_{FD}\approx e^{-(E-E_F)/k_BT}`$ and $`n \approx N_c\,e^{\eta}`$, the **Boltzmann approximation** used throughout device textbooks. We compute $`n`$ by direct numerical integration of $`g\cdot f`$, recover $`N_c`$, and measure where the approximation breaks down.

### Effective density of states of silicon

**Computed output.**

```
Silicon, T = 300 K, m* = 1.08 m0
  N_c analytic         = 2.8165e+19 cm^-3
  N_c from integral    = 2.8165e+19 cm^-3
  textbook value       ≈ 2.8e19 cm^-3
```

Integrating the derived $`g_{3D}`$ against $`f_{FD}`$ recovers the standard $`N_c\approx2.8\times10^{19}`$ cm$`^{-3}`$ for silicon, linking the two sets of notes quantitatively.

### Where the Boltzmann approximation fails

**Computed output.**

```
Boltzmann error exceeds    1% for eta > -3.50  (E_F - E_c > -90 meV),  n > 8.42e+17 cm^-3
Boltzmann error exceeds    5% for eta > -1.90  (E_F - E_c > -49 meV),  n > 4.01e+18 cm^-3
Boltzmann error exceeds   10% for eta > -1.20  (E_F - E_c > -31 meV),  n > 7.70e+18 cm^-3
```

![Density of States: Where the Boltzmann approximation fails.](../../figures/density_of_states_06.png)

The Boltzmann approximation overestimates $`n`$ and becomes unreliable once the Fermi level comes within a couple of $`k_BT`$ of the band edge. In silicon this corresponds to electron densities of order $`10^{18}`$–$`10^{19}`$ cm$`^{-3}`$, exactly the range of heavily doped source/drain regions and contacts. There, device models must use the full Fermi–Dirac integral that the DOS calculation provides.

### Sheet density of a quantum well

For a single 2D subband the constant DOS makes the integral analytic:

```math
n_s = \frac{m}{\pi\hbar^2}\,k_BT\,\ln\!\left(1+e^{(E_F-E_1)/k_BT}\right).
```

We check this against numerical integration for a GaAs well, the configuration used in HEMTs.

**Computed output.**

```
 E_F - E_1 (meV)  numeric (cm^-2)  analytic (cm^-2)    ratio
             -50       9.7691e+10        9.7691e+10  1.00000
             -20       2.7448e+11        2.7448e+11  1.00000
               0       5.0152e+11        5.0152e+11  1.00000
              20       8.3424e+11        8.3424e+11  1.00000
              50       1.4971e+12        1.4971e+12  1.00000
             100       2.8138e+12        2.8138e+12  1.00000
```

A Fermi level 50–100 meV above the first subband gives sheet densities of $`10^{12}`$ cm$`^{-2}`$, typical of GaAs/AlGaAs HEMT channels.

## Corrections to the handwritten notes

| Item | Notes | Correct form | Effect |
|---|---|---|---|
| Meaning of $`L`$ | "size of the primitive cell / lattice constant", with $`n=1`$ for a single cell | size of the **whole crystal**; $`n`$ runs over all integers | none on the result ($`L`$ cancels), but the reasoning was wrong |
| 1D DOS | $`\frac{1}{h}\sqrt{\frac{2m}{E}}`$ | $`\frac{2}{h}\sqrt{\frac{2m}{E}}`$ | factor 2 too small; confirmed by counting (Figure 2.1c) |
| 0D DOS | $`\delta(k-\Delta)`$ | $`\sum_n 2\,\delta(E-E_n)`$ | the notes stop before an energy DOS |
| 3D, 2D results | as boxed | unchanged | verified (Sections 2–3) |

## Conclusions

1. Counting periodic $`k`$-states gives one formula for every dimension, $`g_d(E)\propto E^{d/2-1}`$: $`\sqrt E`$ in 3D, constant in 2D, $`1/\sqrt E`$ in 1D, and discrete delta functions in 0D.
2. Brute-force enumeration of up to ~10$`^{6}`$ $`k`$-points reproduces the analytic DOS in 1D, 2D and 3D, and shows that the 1D result in the notes is too small by a factor of 2.
3. Real quantum wells, wires and dots are sums of lower-dimensional subbands. The well's staircase meets the bulk curve exactly at each subband edge, an identity that also validates every constant in the code.
4. Confined structures have fewer states than bulk below any energy, by up to ~70% for a 10 nm dot at 0.5 eV, approaching bulk at high energy.
5. Confinement energy scales as $`L^{-2}`$ (fitted slope −2.000) and exceeds $`k_BT`$ at 300 K below about 15 nm in GaAs (30 nm at 77 K).
6. Combining $`g(E)`$ with Fermi–Dirac statistics recovers $`N_c = 2.8\times10^{19}`$ cm$`^{-3}`$ for silicon and shows the Boltzmann approximation exceeds 1% error once $`E_F`$ is within 3.5 $`k_BT`$ of the band edge and 10% within 1.2 $`k_BT`$ (about $`8\times10^{18}`$ cm$`^{-3}`$ in Si).

**Possible extensions:** non-parabolic bands (e.g. $`E(1+\alpha E) = \hbar^2k^2/2m`$); finite-barrier wells, where levels must be found numerically; anisotropic and multi-valley effective masses; the DOS from a real band structure (tight-binding or DFT); and optical absorption from the joint density of states.
