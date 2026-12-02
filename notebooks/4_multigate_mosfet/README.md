# Part 4: Multi-Gate MOSFETs

Regaining gate control with more gates: double-gate and FinFET electrostatics, the natural length and the exact Frank–Taur solution. GAA nanosheets will be added here.

Each chapter below has a summary and its key figure. The linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 22 | [2D Electrostatics of the Double-Gate MOSFET / FinFET](22_finfet_electrostatics.md) | 7 | [`22_finfet_electrostatics.ipynb`](22_finfet_electrostatics.ipynb) |

---

## 22. 2D Electrostatics of the Double-Gate MOSFET / FinFET: Parabolic Model, Natural Length and Short-Channel Control

A FinFET with a tall fin acts as a **symmetric double-gate (DG) MOSFET**. The two sidewall gates sandwich a fin of width $`t_{si}`$, each through an oxide of thickness $`t_{ox}`$.

The notes model it in three steps:

1. Assume the potential is **parabolic across the fin**:

```math
\phi(x,y)=\phi_s(x)-\frac{\varepsilon_{ox}\,y}{\varepsilon_{si}t_{ox}}\Big(1-\frac{y}{t_{si}}\Big)\big[V_{GS}-V_{fb}-\phi_s(x)\big].
```

2. Use it to reduce 2D Poisson to a 1D equation for the surface potential, which has the **natural length**

```math
L_n=\sqrt{\frac{\varepsilon_{si}t_{si}t_{ox}}{2\varepsilon_{ox}}}\;(=4.5\text{ nm for }t_{si}=9,\ t_{ox}=1.5\text{ nm}).
```

3. Solve it with $`\sinh`$ functions to get the surface potential and field along the channel.

In this notebook we:

- **verify every step against a 2D finite-volume Poisson solver** that resolves the silicon and both oxides;
- correct two sign errors (the lateral-field bracket and the surface-field box) and the missing built-in potential in the boundary conditions;
- compare $`L_n`$ with the exact **Frank–Taur** scale length and with lengths extracted from the 2D solution (Frank–Taur matches the 2D decay to within 1 % for fins up to 12 nm);
- compute **subthreshold swing and DIBL** versus $`L`$ from the subthreshold current, and compare single-gate, double-gate and gate-all-around devices;
- show that all devices collapse onto a universal curve in $`L/\lambda`$.

**Builds on:** Chapter 19 (Short-Channel Effects) (bulk natural length, DIBL), Chapter 20 ($`V_t`$ Roll-off and Parasitics) (doping vs body-thickness control), Chapter 16 (Subthreshold Conduction).

![2D Electrostatics of the Double-Gate MOSFET / FinFET](../../figures/finfet_electrostatics_01.png)

**[Full derivation with all 7 figures →](22_finfet_electrostatics.md)**  ·  [Notebook](22_finfet_electrostatics.ipynb)


Run this part: `python scripts/run_notebooks.py 4_multigate_mosfet`
