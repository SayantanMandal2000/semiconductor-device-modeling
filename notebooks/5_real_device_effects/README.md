# Part 5: Real-Device Effects

What the ideal transistor leaves out. The dopants are atoms at random places, so no two transistors are the same; and bonds at the oxide break, so every transistor ages. Inversion-layer mobility, series resistance, quantum confinement and high-k/metal gates will be added here.

Each chapter below has a summary and its key figure. The linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 23 | [Random Dopant Fluctuation](23_random_dopant_fluctuation.md) | 5 | [`23_random_dopant_fluctuation.ipynb`](23_random_dopant_fluctuation.ipynb) |
| 24 | [Transistor Aging: BTI and Hot Carriers](24_transistor_aging.md) | 5 | [`24_transistor_aging.ipynb`](24_transistor_aging.ipynb) |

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

The chapter derives both laws, checks the first by solving the diffusion equation (with recovery), puts the traps into the 2D device, and extrapolates to a 10-year lifetime against the supply voltage. The magnitudes are typical constants, to be calibrated to stress data.

**Builds on:** Chapter 10 (MOS Capacitor), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 21 (Velocity Saturation), Chapter 23 (Random Dopant Fluctuation).

![Transistor Aging](../../figures/transistor_aging_02.png)

**[Full derivation with all 5 figures →](24_transistor_aging.md)**  ·  [Notebook](24_transistor_aging.ipynb)


Run this part: `python scripts/run_notebooks.py 5_real_device_effects`
