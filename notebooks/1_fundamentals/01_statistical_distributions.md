# Quantum and Classical Occupation Statistics: Maxwell–Boltzmann, Bose–Einstein and Fermi–Dirac

**Abstract.** We derive the three equilibrium occupation functions of statistical mechanics from a common variational principle — maximising the number of microstates $`W`$ subject to fixed particle number and energy — and study them numerically. We (i) verify the accuracy of Stirling's approximation used in the derivation, (ii) confirm the analytic results by directly maximising $`\ln W`$ for a finite system with constrained optimisation, (iii) compare the three distributions and quantify where quantum statistics reduce to the classical limit, and (iv) characterise the thermal broadening of the Fermi–Dirac distribution, recovering the known width $`\approx 3.53\,k_BT`$.

## Theory

Consider energy levels $`\varepsilon_i`$, each with $`g_i`$ degenerate states occupied by $`n_i`$ particles. The number of microstates $`W`$ depends on the particle type:

| Statistics | Particles | Microstates $`W`$ |
|---|---|---|
| Maxwell–Boltzmann | distinguishable, classical | $`\displaystyle\prod_i \frac{g_i^{\,n_i}}{n_i!}`$ |
| Bose–Einstein | indistinguishable, integer spin | $`\displaystyle\prod_i \frac{(g_i+n_i-1)!}{n_i!\,(g_i-1)!}`$ |
| Fermi–Dirac | indistinguishable, half-integer spin (Pauli) | $`\displaystyle\prod_i \frac{g_i!}{n_i!\,(g_i-n_i)!}`$ |

The equilibrium distribution maximises $`\ln W`$ subject to

```math
\sum_i n_i = N, \qquad \sum_i \varepsilon_i n_i = E .
```

With Lagrange multipliers $`\alpha,\beta`$ and Stirling's approximation $`\ln x! \approx x\ln x - x`$, the condition $`\delta\!\left[\ln W - \alpha N - \beta E\right]=0`$ gives, level by level,

```math
\ln\frac{g_i}{n_i} = \alpha+\beta\varepsilon_i,\qquad
\ln\frac{g_i+n_i}{n_i} = \alpha+\beta\varepsilon_i,\qquad
\ln\frac{g_i-n_i}{n_i} = \alpha+\beta\varepsilon_i
```

for MB, BE and FD respectively. Thermodynamics identifies $`\beta = 1/k_BT`$ and $`\alpha = -\mu/k_BT`$, where $`\mu`$ is the chemical potential ($`=E_F`$ for electrons at low $`T`$). The mean occupancy per state $`f(E)=n/g`$ is therefore

```math
f_{MB}(E) = e^{-(E-\mu)/k_BT},\qquad
f_{BE}(E) = \frac{1}{e^{(E-\mu)/k_BT}-1},\qquad
f_{FD}(E) = \frac{1}{e^{(E-\mu)/k_BT}+1}.
```

The three differ only by the constant $`0,\,-1,\,+1`$ in the denominator.

> **Note on $`\alpha`$ for bosons.** For photons and phonons the particle number is not conserved, so the constraint $`\sum n_i=N`$ does not apply and $`\alpha=0`$ ($`\mu=0`$) at every temperature — not only as $`T\to 0`$.

## Setup

## Stirling's approximation

The derivation relies on $`\ln x! \approx x\ln x - x`$. We measure its relative error against the exact $`\ln x! = \ln\Gamma(x+1)`$, and also the refined form $`x\ln x - x + \tfrac12\ln(2\pi x)`$.

**Computed output.**

```
x =        10   relative error = 1.38e-01
x =       100   relative error = 8.86e-03
x =     10000   relative error = 6.73e-05
x =   1000000   relative error = 6.11e-07
```

![Occupation Statistics: Stirling's approximation.](../../figures/statistical_distributions_01.png)

The simple form is already accurate to about 1% at $`x\sim 100`$ and improves steadily. Real systems have $`n_i \sim 10^{20}`$ or more, so the approximation is excellent there.

## Numerical verification of the derived distributions

Instead of trusting the Lagrange-multiplier algebra, we can maximise $`\ln W`$ **directly** for a finite system. We take 30 levels $`\varepsilon_i\in[0,1]`$ (arbitrary units), each with $`g_i=10^4`$ states, and fix $`N`$ and $`E`$. We maximise the exact $`\ln W`$ (using $`\ln\Gamma`$, no Stirling) over the continuous occupations $`n_i`$ under both constraints.

If the theory is right, the quantity $`y_i`$ in Section 1 ($`\ln(g/n)`$, $`\ln((g+n)/n)`$ or $`\ln((g-n)/n)`$) must be a **straight line** in $`\varepsilon_i`$, with intercept $`\alpha`$ and slope $`\beta`$.

**Computed output.**

```
stats converged     alpha     beta    R^2 of linear fit
MB    True          0.119    2.481           0.99999999
BE    True          0.709    1.824           1.00000000
FD    True         -1.117    4.079           0.99999999
```

![Occupation Statistics: Numerical verification of the derived distributions.](../../figures/statistical_distributions_02.png)

For all three statistics the brute-force maximum of $`\ln W`$ lies on a straight line in $`\varepsilon`$ ($`R^2\approx1`$), and the occupancies match the analytic distribution functions. This confirms the derivation independently of the Lagrange-multiplier algebra and of Stirling's approximation.

## Comparison of the three distributions

We now use physical units, with $`\mu = E_F = 4.0`$ eV, and compare the three functions at one temperature.

![Occupation Statistics: Comparison of the three distributions.](../../figures/statistical_distributions_03.png)

**Observations**

- $`f_{FD}\le 1`$ everywhere (Pauli exclusion), and $`f_{FD}(E_F)=\tfrac12`$ exactly.
- $`f_{BE}`$ diverges as $`E\to\mu^+`$: bosons pile into the lowest available states, which is the precursor of Bose–Einstein condensation.
- For $`E-\mu \gg k_BT`$ all three curves coincide.

## The classical limit

With $`x=(E-\mu)/k_BT`$, both quantum distributions approach $`e^{-x}`$ when $`x\gg1`$. Their relative deviation from MB is

```math
\frac{f_{MB}-f_{FD}}{f_{MB}} = \frac{1}{e^{x}+1}\approx e^{-x},
\qquad
\frac{f_{BE}-f_{MB}}{f_{MB}} = \frac{1}{e^{x}-1}\approx e^{-x}.
```

We find where each deviation falls below 1%.

**Computed output.**

```
FD within 1% of MB for x > 4.60
BE within 1% of MB for x > 4.62
  at T = 300 K this is E - mu > 119 meV
  at T = 800 K this is E - mu > 318 meV
```

![Occupation Statistics: The classical limit.](../../figures/statistical_distributions_04.png)

Quantum statistics matter only within a few $`k_BT`$ of $`\mu`$ (about 4.6 $`k_BT`$ for 1% accuracy). This is why classical statistics describe dilute gases, where $`\mu`$ lies far below the occupied energies, but fail for conduction electrons in metals, where $`E_F \gg k_BT`$.

## Temperature dependence of the Fermi–Dirac distribution

![Occupation Statistics: Temperature dependence of the Fermi–Dirac distribution.](../../figures/statistical_distributions_05.png)

The derivative $`-\partial f/\partial E`$ marks the energy window where occupancy changes. Only electrons in this window take part in conduction, heat capacity and thermionic emission. Analytically its full width at half maximum is $`2\ln(3+2\sqrt2)\,k_BT \approx 3.525\,k_BT`$. We check this against the numerical curves.

**Computed output.**

```
 T (°C)  kT (meV)  FWHM (meV)  FWHM / kT
   -100     14.92       52.60      3.525
      0     23.54       82.98      3.525
    100     32.16      113.36      3.525
    200     40.77      143.74      3.525
    300     49.39      174.12      3.525
    400     58.01      204.50      3.525

analytic FWHM / kT = 3.525
```

## Conclusions

1. All three distributions come from one principle, maximising $`\ln W`$ at fixed $`N`$ and $`E`$. They differ only in how microstates are counted, which shows up as the constant $`0, -1, +1`$ in the denominator.
2. Directly maximising the exact $`\ln W`$ for a finite system reproduces the analytic forms with $`R^2\approx1`$. Stirling's approximation is not needed for the final shape when the $`g_i`$ are large.
3. Quantum and classical statistics agree to within 1% once $`E-\mu \gtrsim 4.6\,k_BT`$, so quantum effects are confined to a few $`k_BT`$ around $`\mu`$.
4. The Fermi–Dirac step broadens linearly with temperature. Its smearing window has FWHM $`\approx 3.53\,k_BT`$ (about 91 meV at room temperature), while $`f_{FD}(E_F)=\tfrac12`$ at every temperature.

**Possible extensions:** multiply by a density of states $`g(E)\propto\sqrt{E}`$ to obtain the actual electron energy distribution $`n(E)`$. Solve for $`\mu(T)`$ at fixed $`N`$ to show the temperature shift of the chemical potential. Plot Planck's law as the $`\mu=0`$ BE case for photons.
