# Part II: Junctions

Electrostatics and transport of p–n homojunctions and metal–semiconductor contacts.

Each chapter below has a summary and its key figure. The linked page has the **complete step-by-step derivation, the computed results and every plot**; the notebook reproduces them.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 07 | [Homojunction Electrostatics](07_homojunction_electrostatics.md) | 6 | [`07_homojunction_electrostatics.ipynb`](07_homojunction_electrostatics.ipynb) |
| 08 | [Transport in p–n Junctions](08_pn_junction_transport.md) | 8 | [`08_pn_junction_transport.ipynb`](08_pn_junction_transport.ipynb) |
| 09 | [Metal–Semiconductor Junctions](09_metal_semiconductor.md) | 7 | [`09_metal_semiconductor.ipynb`](09_metal_semiconductor.ipynb) |

---

## 07. Homojunction Electrostatics: Built-in Potential, Depletion Region, Capacitance, One-Sided and p–i–n Junctions

The p–n junction is the building block of diodes, bipolar and MOS transistors, solar cells and photodetectors. We derive its equilibrium and biased electrostatics from the results of the previous notebooks: Fermi-level invariance fixes the built-in potential $`\phi_{bi}=\phi_t\ln(N_aN_d/n_i^2)`$, and bias adds directly to it. Within the depletion approximation, charge neutrality and Poisson's equation give the triangular field, the parabolic potential, the depletion width $`W=\sqrt{(2\varepsilon\phi_{max}/q)(1/N_a+1/N_d)}`$ and the parallel-plate capacitance $`C=\varepsilon/W`$. Every result is tested against an exact numerical solution of the nonlinear Poisson–Boltzmann equation; the comparison quantifies the error of the depletion approximation and confirms the known $`2kT/q`$ correction from the carrier tails. We show how capacitance–voltage measurements recover a non-uniform doping profile, derive the one-sided junction (including the correction needed when the heavy side is not degenerate), and derive the p–i–n structure, whose wider depletion region lowers both capacitance and peak field. As an application to optical communication, we compute the bandwidth of a p–i–n photodiode versus i-layer thickness and find the optimum set by the trade-off between transit time and RC time. Finally we answer the four conceptual questions posed in the notes.

**Builds on:** Fermi-level invariance and Gauss's law (carrier-transport notebook), carrier densities and $`n_i`$ (extrinsic-semiconductor notebook).

![Homojunction Electrostatics: Built-in Potential, Depletion Region, Capacitance, One-Sided and p–i–n Junctions](../../figures/homojunction_electrostatics_01.png)

**[Full derivation with all 6 figures →](07_homojunction_electrostatics.md)**  ·  [Notebook](07_homojunction_electrostatics.ipynb)

---

## 08. Transport in p–n Junctions: the Diode Equation, Diffusion Capacitance, Transit Time, Switching, and the MOSFET Fluid Analogy

We derive the current–voltage characteristic of a p–n junction by solving the steady-state minority-carrier continuity equation in each neutral region, with boundary values fixed by the law of the junction at the depletion edge and by an ohmic contact. The general solution has a hyperbolic profile and yields the Shockley equation $`I=I_0(e^{V/\phi_t}-1)`$ with saturation current $`I_0\propto n_i^2\,D/[N\,L\tanh(W/L)]`$, which reduces to wide-base and narrow-base forms. A finite-difference solution confirms the analytic currents, and a decomposition into minority and majority components shows how recombination converts one into the other while the total current stays constant. We extend the ideal model with depletion-region recombination current, extracting the ideality factor versus bias, and compute the temperature dependence of $`I_0`$ and of the forward voltage. From the stored minority charge we derive the diffusion capacitance and the base transit time $`t_B=W^2/2D`$, unify the wide- and narrow-base results into a single storage-time formula, and show by an exact small-signal analysis that the true low-frequency capacitance is $`\tfrac12`$ (wide) and $`\tfrac23`$ (narrow) of the charge-control value. The transit time is linked to the current gain and frequency limit of a bipolar transistor. A time-dependent simulation of a diode switched from forward to reverse reproduces Kingston's storage-time law. Finally, we explain the notes' fluid-dynamical analogy of the MOSFET and derive the square-law characteristic it represents.

**Builds on:** the continuity equation, diffusion length and mass-action law under bias (generation–recombination notebook) and the depletion-region electrostatics (homojunction notebook).

![Transport in p–n Junctions: the Diode Equation, Diffusion Capacitance, Transit Time, Switching, and the MOSFET Fluid Analogy](../../figures/pn_junction_transport_01.png)

**[Full derivation with all 8 figures →](08_pn_junction_transport.md)**  ·  [Notebook](08_pn_junction_transport.ipynb)

---

## 09. Metal–Semiconductor Junctions: Schottky Barriers, Fermi-Level Pinning and Ohmic Contacts

We develop the physics of metal/n-Si contacts from the band diagrams in the notes, verifying each step numerically.

1. **Electrostatics.** Schottky–Mott theory gives $`V_{bi}=\Phi_m-\Phi_{si}`$ and $`\Phi_B=\Phi_m-\chi_{si}`$. We compute exact band profiles from the Poisson first integral: depletion (rectifying), accumulation (ohmic) and the thin barrier of a heavily doped contact, at equilibrium and under bias.
2. **Barrier heights.** Measured barrier heights on Si depend only weakly on the metal work function. We fit the pinning factor $`S`$ and show why choosing the metal by work function rarely gives an ohmic contact on Si.
3. **Rectifying contacts.** Thermionic-emission current, comparison with a p–n diode, Richardson-plot and $`1/C^2`$ extraction of $`\Phi_B`$, $`V_{bi}`$ and $`N_d`$, and image-force lowering with its non-saturating reverse current.
4. **Ohmic contacts.** We compute the specific contact resistivity $`\rho_c`$ from first principles: WKB tunnelling through the actual parabolic barrier, integrated over energy with the Tsu–Esaki formula. This reproduces the thermionic (TE), thermionic-field (TFE) and field-emission (FE) regimes, the $`E_{00}`$ criterion and the exponential fall of $`\rho_c`$ with doping, and shows where in energy the electrons cross.

**Builds on:** Chapter 7 (Homojunction Electrostatics) (one-sided junction), Chapter 11 (Exact MOS Electrostatics) (first integral), Chapter 5 (Carrier Transport) (thermionic emission and Richardson constant).

![Metal–Semiconductor Junctions: Schottky Barriers, Fermi-Level Pinning and Ohmic Contacts](../../figures/metal_semiconductor_01.png)

**[Full derivation with all 7 figures →](09_metal_semiconductor.md)**  ·  [Notebook](09_metal_semiconductor.ipynb)


Run the whole part: `python scripts/run_notebooks.py 2_junctions`
