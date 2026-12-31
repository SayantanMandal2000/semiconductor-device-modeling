# Part 5: Real-Device Effects

What the ideal transistor leaves out. The dopants are atoms at random places, so no two transistors are the same; and bonds at the oxide break, so every transistor ages. Carriers are confined at the oxide, tunnel through it, are generated at the drain, and heat the device. The gate field itself slows the carriers, and holes more than electrons. Series resistance will be added here.

Each chapter below has a summary and its key figure. The linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 23 | [Random Dopant Fluctuation](23_random_dopant_fluctuation.md) | 5 | [`23_random_dopant_fluctuation.ipynb`](23_random_dopant_fluctuation.ipynb) |
| 24 | [Transistor Aging: BTI and Hot Carriers](24_transistor_aging.md) | 6 | [`24_transistor_aging.ipynb`](24_transistor_aging.ipynb) |
| 25 | [Quantum Confinement and Poly-Gate Depletion](25_quantum_confinement.md) | 4 | [`25_quantum_confinement.ipynb`](25_quantum_confinement.ipynb) |
| 26 | [Gate Leakage: Tunnelling Through the Oxide and Why High-k Helps](26_gate_leakage.md) | 4 | [`26_gate_leakage.ipynb`](26_gate_leakage.ipynb) |
| 27 | [GIDL and SRH: Leakage Generated Inside the Silicon](27_gidl_srh.md) | 3 | [`27_gidl_srh.ipynb`](27_gidl_srh.ipynb) |
| 28 | [Self-Heating: the Transistor Warms Itself](28_self_heating.md) | 3 | [`28_self_heating.ipynb`](28_self_heating.ipynb) |
| 30 | [Channel Mobility and the p-MOSFET: Why the Gate Slows Its Own Carriers, and Holes More](30_mobility_pmos.md) | 4 | [`30_mobility_pmos.ipynb`](30_mobility_pmos.ipynb) |

---

## 23. Random Dopant Fluctuation: Why Two Identical Transistors Have Different Threshold Voltages

A gate of 100 × 100 nm has only about 350 dopants in its depletion layer. Their number and places are random, and one atom at depth $`y`$ shifts the threshold voltage by $`(q/C_{ox}WL)(1-y/W_d)`$. Adding the variances of all atoms:

```math
\sigma(V_t)=\frac{q}{C_{ox}}\sqrt{\frac{N_AW_d}{3WL}}\approx10\ \text{mV}
```

In the 2D device, the atoms at the top of the source-drain barrier matter most, which raises this to 14-15 mV at $`L=100`$ nm. The chapter derives both, with the impedance field method (one adjoint solve gives the effect of an atom at every place), and checks them against random devices solved in full.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 16 (Subthreshold Conduction), Chapter 19 (Short-Channel Effects).

![Random Dopant Fluctuation](../../figures/random_dopants_02.png)

**[Full derivation with all 5 figures →](23_random_dopant_fluctuation.md)**  ·  [Notebook](23_random_dopant_fluctuation.ipynb)

---

## 24. Transistor Aging: Bias Temperature Instability and Hot Carriers

Si-H bonds at the interface break during operation. The traps hold charge, $`\Delta V_t=qN_{it}/C_{ox}`$, and scatter carriers. Two mechanisms do it:

- **BTI**, driven by the oxide field and heat, over the whole channel. The hydrogen has to diffuse away, which gives $`N_{it}\propto t^{1/6}`$.
- **Hot carriers**, driven by the energy the carriers gain on their way to the drain, $`N_{it}\propto t^{1/2}`$, at the drain end only.

The chapter derives both laws, checks the first by solving the diffusion equation (with recovery), puts the traps into the 2D device, and extrapolates to a 10-year lifetime against the supply voltage. A worked example designs a pMOS that lasts 10 years. The magnitudes are typical constants, to be calibrated to stress data.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 21 (Velocity Saturation), Chapter 23 (Random Dopant Fluctuation).

![Transistor Aging](../../figures/transistor_aging_02.png)

**[Full derivation with all 6 figures →](24_transistor_aging.md)**  ·  [Notebook](24_transistor_aging.ipynb)

---

## 25. Quantum Confinement and Poly-Gate Depletion

The inversion layer is a well only a few nm wide, so its electrons have discrete levels and sit about 1 nm below the oxide. $`|V_t|`$ rises and the oxide looks thicker. The chapter solves Schrödinger's and Poisson's equations together, derives the density-gradient correction $`\Lambda=(\hbar^2/2mq)(\sqrt n)''/\sqrt n`$ that `pmmd --quantum` uses, and the depletion of a poly-silicon gate.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 11 (Exact MOS Electrostatics), Chapter 12 (MOS Capacitances).

![Quantum Confinement and Poly-Gate Depletion](../../figures/quantum_confinement_01.png)

**[Full derivation with all 4 figures →](25_quantum_confinement.md)**  ·  [Notebook](25_quantum_confinement.ipynb)

---

## 26. Gate Leakage: Tunnelling Through the Oxide and Why High-k Helps

Electrons tunnel through a thin oxide: $`T=\exp(-2\int\kappa\,dy)`$, about ten times more for every 0.2 nm less. The chapter derives the transmission and checks it against the exact solution, counts the electrons (Tsu–Esaki), compares with the BSIM4 formula, and shows why a high-k layer leaks far less at the same capacitance.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 25.

![Gate Leakage: Tunnelling Through the Oxide and Why High-k Helps](../../figures/gate_leakage_02.png)

**[Full derivation with all 4 figures →](26_gate_leakage.md)**  ·  [Notebook](26_gate_leakage.ipynb)

---

## 27. GIDL and SRH: Leakage Generated Inside the Silicon

The off-current has a minimum: to its right the channel leaks, to its left the drain junction generates carriers. The chapter derives band-to-band tunnelling, $`G=AF^{5/2}e^{-B/F}`$, and Shockley–Read–Hall generation, and splits the off-current into its mechanisms at 300 K and 400 K.

**Builds on:** Chapter 16 (Subthreshold Conduction), Chapter 19 (Short-Channel Effects), Chapter 26.

![GIDL and SRH: Leakage Generated Inside the Silicon](../../figures/gidl_srh_03.png)

**[Full derivation with all 3 figures →](27_gidl_srh.md)**  ·  [Notebook](27_gidl_srh.ipynb)

---

## 28. Self-Heating: the Transistor Warms Itself

The power $`I_DV_{DS}`$ heats the channel and the current falls. The chapter derives the thermal resistance of a wafer, $`R'=\ln(4W/\ell)/(\pi k)`$, and of a buried oxide, the feedback on the current with the condition for a negative output conductance, and the time it takes to warm up.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 15, Chapter 21 (Velocity Saturation).

![Self-Heating: the Transistor Warms Itself](../../figures/self_heating_01.png)

**[Full derivation with all 3 figures →](28_self_heating.md)**  ·  [Notebook](28_self_heating.ipynb)

---

## 30. Channel Mobility and the p-MOSFET: Why the Gate Slows Its Own Carriers, and Holes More

Phonons, dopants and the roughness of the oxide scatter the carriers, and a stronger gate field makes it worse. Against the mean field of the carriers,

```math
E_{eff}=\frac{Q_{dep}+\eta\,Q_{inv}}{\varepsilon_{Si}},
```

the mobility of all devices falls on one universal curve. The chapter derives this field, measures the curve on simulated n- and p-MOSFETs, shows what it costs in current, and explains the p-MOSFET as a mirror image and why the gap between holes and electrons shrinks in short channels.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 21 (Velocity Saturation), Chapter 29 (How the Simulator Works).

![Channel Mobility and the p-MOSFET: Why the Gate Slows Its Own Carriers, and Holes More](../../figures/mobility_02.png)

**[Full derivation with all 4 figures →](30_mobility_pmos.md)**  ·  [Notebook](30_mobility_pmos.ipynb)


Run this part: `python scripts/run_notebooks.py 5_real_device_effects`
