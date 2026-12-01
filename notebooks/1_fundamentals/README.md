# Part I: Semiconductor Fundamentals

The statistics, densities of states, carrier concentrations, transport and generation–recombination that every later model builds on.

Each chapter below has a summary and its key figure. The linked page has the **complete step-by-step derivation, the computed results and every plot**; the notebook reproduces them.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 01 | [Quantum and Classical Occupation Statistics](01_statistical_distributions.md) | 5 | [`01_statistical_distributions.ipynb`](01_statistical_distributions.ipynb) |
| 02 | [Density of States in 3, 2, 1 and 0 Dimensions](02_density_of_states.md) | 6 | [`02_density_of_states.ipynb`](02_density_of_states.ipynb) |
| 03 | [Free Carrier Statistics in Metals and Semiconductors](03_free_carrier_statistics.md) | 11 | [`03_free_carrier_statistics.ipynb`](03_free_carrier_statistics.ipynb) |
| 04 | [Extrinsic Semiconductors](04_extrinsic_semiconductors.md) | 9 | [`04_extrinsic_semiconductors.ipynb`](04_extrinsic_semiconductors.ipynb) |
| 05 | [Carrier Transport in Semiconductors](05_carrier_transport.md) | 9 | [`05_carrier_transport.ipynb`](05_carrier_transport.ipynb) |
| 06 | [Generation, Recombination and the Continuity Equation](06_generation_recombination.md) | 7 | [`06_generation_recombination.ipynb`](06_generation_recombination.ipynb) |

---

## 01. Quantum and Classical Occupation Statistics: Maxwell–Boltzmann, Bose–Einstein and Fermi–Dirac

We derive the three equilibrium occupation functions of statistical mechanics from a common variational principle — maximising the number of microstates $`W`$ subject to fixed particle number and energy — and study them numerically. We (i) verify the accuracy of Stirling's approximation used in the derivation, (ii) confirm the analytic results by directly maximising $`\ln W`$ for a finite system with constrained optimisation, (iii) compare the three distributions and quantify where quantum statistics reduce to the classical limit, and (iv) characterise the thermal broadening of the Fermi–Dirac distribution, recovering the known width $`\approx 3.53\,k_BT`$.

![Quantum and Classical Occupation Statistics: Maxwell–Boltzmann, Bose–Einstein and Fermi–Dirac](../../figures/statistical_distributions_01.png)

**[Full derivation with all 5 figures →](01_statistical_distributions.md)**  ·  [Notebook](01_statistical_distributions.ipynb)

---

## 02. Density of States in 3, 2, 1 and 0 Dimensions: Derivation, Numerical Verification and Applications

The electronic density of states (DOS) $`g(E)`$ — the number of available electron states per unit energy per unit volume — controls carrier concentrations, optical absorption, heat capacity and transport in solids. We derive $`g(E)`$ for free electrons in $`d = 3, 2, 1, 0`$ dimensions by counting allowed wavevectors in $`k`$-space, and show that all cases follow one formula, $`g_d(E)\propto E^{d/2-1}`$. We then (i) verify each analytic result by brute-force enumeration of the allowed $`k`$-states of a finite crystal, which also exposes a missing factor of 2 in the handwritten 1D result; (ii) build the DOS of real quantum wells, wires and dots from their confined subbands and prove that the quantum-well staircase meets the bulk curve exactly at each subband edge; (iii) quantify how confinement energies scale with structure size and when they exceed $`k_BT`$; and (iv) combine $`g(E)`$ with Fermi–Dirac statistics to compute carrier concentrations, recovering the effective density of states $`N_c`$ of silicon and measuring where the common Boltzmann approximation fails.

![Density of States in 3, 2, 1 and 0 Dimensions: Derivation, Numerical Verification and Applications](../../figures/density_of_states_01.png)

**[Full derivation with all 6 figures →](02_density_of_states.md)**  ·  [Notebook](02_density_of_states.ipynb)

---

## 03. Free Carrier Statistics in Metals and Semiconductors: Derivations, Numerical Verification and Band-Structure Effects

We combine the free-electron density of states $`g(E)`$ with Fermi–Dirac statistics $`f(E)`$ to derive the carrier densities that underlie all of solid-state electronics. For metals we obtain the Fermi energy $`E_F = \frac{h^2}{2m}\left(\frac{3n}{8\pi}\right)^{2/3}`$, reproduce tabulated values for six metals, and compute the small temperature shift of the chemical potential, comparing it with the Sommerfeld expansion. For non-degenerate semiconductors we derive $`n = N_c e^{-(E_c-E_F)/kT}`$ and $`p = N_v e^{-(E_F-E_v)/kT}`$ step by step, verify the $`\Gamma(3/2)`$ integral and the effective densities of states numerically, map the error of the Boltzmann approximation, and derive the mass-action law $`np=n_i^2`$. Solving the charge-neutrality equation exactly gives the Fermi level of doped silicon as a function of doping and temperature. We then derive the effective mass from the semiclassical equations of motion, show with a tight-binding band why the top of a band behaves as positively charged holes, simulate Bloch oscillations, derive silicon's density-of-states masses from its valley structure, and quantify why optical transitions are vertical in $`k`$, the origin of the direct/indirect band-gap distinction.

**Builds on:** the statistical-mechanics notebook ($`f_{FD}`$) and the density-of-states notebook ($`g(E)`$).

![Free Carrier Statistics in Metals and Semiconductors: Derivations, Numerical Verification and Band-Structure Effects](../../figures/free_carrier_statistics_01.png)

**[Full derivation with all 11 figures →](03_free_carrier_statistics.md)**  ·  [Notebook](03_free_carrier_statistics.ipynb)

---

## 04. Extrinsic Semiconductors: Doping, Ionisation Statistics, Fermi-Level Control and the Limits of Doping

Doping changes the conductivity of silicon by more than ten orders of magnitude with impurity fractions below one part per million. We develop the theory of extrinsic semiconductors from first principles and test each result numerically. A hydrogenic model of the donor predicts ionisation energies and orbit sizes from the effective mass and dielectric constant, explaining why group-V and group-III atoms are shallow dopants. Counting the occupancy states of a donor gives the ionised fraction $`N_d^+ = N_d/(1+2e^{(E_F-E_d)/kT})`$ and shows why donors are almost fully ionised at 300 K even though their ionisation energy exceeds $`kT`$. Charge neutrality combined with the mass-action law gives closed-form carrier densities, including compensated material, which we verify against an exact solver with Fermi–Dirac statistics and incomplete ionisation. We derive the freeze-out, extrinsic and intrinsic regimes and their asymptotic forms, recover the donor ionisation energy from a simulated Arrhenius plot, derive the intrinsic Fermi level and the logarithmic dependence of $`E_F`$ on doping, and quantify five physical limits on doping, including the Mott metal–insulator transition. Finally, a carrier rate-equation simulation distinguishes thermal equilibrium ($`np=n_i^2`$) from a non-equilibrium steady state under illumination.

**Builds on:** the free-carrier statistics notebook ($`n = N_ce^{-(E_c-E_F)/kT}`$, $`np = n_i^2`$).

![Extrinsic Semiconductors: Doping, Ionisation Statistics, Fermi-Level Control and the Limits of Doping](../../figures/extrinsic_semiconductors_01.png)

**[Full derivation with all 9 figures →](04_extrinsic_semiconductors.md)**  ·  [Notebook](04_extrinsic_semiconductors.ipynb)

---

## 05. Carrier Transport in Semiconductors: Drift, Diffusion, Velocity Saturation, Fermi-Level Invariance and the Einstein Relation

Carriers in a semiconductor move in response to gradients: of electrostatic potential (drift) and of concentration (diffusion). We derive the mobility from a momentum-relaxation (Drude) model, $`\mu=q\tau/m^*`$, including its transient response and its temperature and doping dependence through Matthiessen's rule. We analyse the empirical velocity–field relations used in the notes, derive their low- and high-field limits and the critical field $`F_c=v_{sat}/\mu`$, and show their consequence for the current–voltage characteristic of short conductors. We derive the drift current and conductivity, and obtain Fick's law and the diffusion equation from a random walk, verifying the analytic solution by finite differences. A Monte Carlo simulation of 40 000 scattering electrons measures mobility and diffusivity from the same particles and recovers the Einstein relation $`D/\mu=kT/q`$ to better than 1%. We prove that the Fermi level is constant in equilibrium by detailed balance, show that the electron current is $`J_n=\mu_n n\,\partial E_F/\partial x`$, demonstrate the exact cancellation of drift and diffusion in a graded and a p–n structure, and extend the Einstein relation to degenerate doping, where it exceeds $`kT/q`$.

**Builds on:** the free-carrier and extrinsic-semiconductor notebooks ($`n = n_ie^{(E_F-E_i)/kT}`$, $`np=n_i^2`$).

![Carrier Transport in Semiconductors: Drift, Diffusion, Velocity Saturation, Fermi-Level Invariance and the Einstein Relation](../../figures/carrier_transport_01.png)

**[Full derivation with all 9 figures →](05_carrier_transport.md)**  ·  [Notebook](05_carrier_transport.ipynb)

---

## 06. Generation, Recombination and the Continuity Equation: Carrier Lifetimes, Diffusion Lengths, Dielectric Relaxation and the Diode Law

The transport equations of the previous notebook move carriers; this notebook adds the processes that create and destroy them, and combines both into the continuity equation. We derive optical generation from the Beer–Lambert law and relate thermal generation to $`n_i(T)`$. We derive the Shockley–Read–Hall (SRH) recombination rate from the capture and emission kinetics of a trap level, show that it reduces to the lifetime form $`R=\Delta n/\tau`$ only for minority carriers at low injection, and combine SRH, radiative and Auger processes into an effective lifetime versus doping. The continuity equation is derived from a carrier balance on a slab; a numerical Haynes–Shockley experiment solves it in space and time and recovers mobility, diffusivity and lifetime from the simulated pulse. In steady state the equation yields the diffusion length $`L=\sqrt{D\tau}`$, verified against a finite-difference boundary-value solution for long and short regions. Coupling the continuity equation to Gauss's law gives the dielectric relaxation time $`\tau_{di}=\rho\varepsilon`$; a self-consistent simulation recovers both $`\tau_{di}`$ and $`D`$ from the decay of a charge perturbation. Finally, quasi-Fermi levels give the mass-action law under bias, $`np=n_i^2e^{V/\phi_t}`$, which, combined with the steady-state continuity equation, yields the ideal diode equation; a numerical solution of the minority-carrier problem confirms it.

**Builds on:** the carrier-transport notebook (drift–diffusion currents, Einstein relation) and the extrinsic-semiconductor notebook ($`np=n_i^2`$, quasi-neutrality).

![Generation, Recombination and the Continuity Equation: Carrier Lifetimes, Diffusion Lengths, Dielectric Relaxation and the Diode Law](../../figures/generation_recombination_01.png)

**[Full derivation with all 7 figures →](06_generation_recombination.md)**  ·  [Notebook](06_generation_recombination.ipynb)


Run the whole part: `python scripts/run_notebooks.py 1_fundamentals`
