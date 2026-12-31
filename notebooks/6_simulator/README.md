# Part 6: The Simulator

What happens inside `pmmd` when it computes a transistor: the equations, how they become a system a computer can solve, and how we know that the answer is right.

The linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 29 | [How the Simulator Works: From Three Equations to an I–V Curve](29_drift_diffusion_solver.md) | 4 | [`29_drift_diffusion_solver.ipynb`](29_drift_diffusion_solver.ipynb) |

---

## 29. How the Simulator Works: From Three Equations to an I–V Curve

Poisson's equation and the continuity equation are turned into balances between small cells, so that current is never lost. The current between two nodes follows from the Scharfetter–Gummel formula

```math
J_{ab}=\frac{q\mu V_T}{h}\,\big[n_bB(u)-n_aB(-u)\big],\qquad B(u)=\frac u{e^u-1},
```

which stays exact where the simple difference gives negative densities. Newton's method solves Poisson's equation, and the Gummel loop couples it to the current. Three checks close the chapter: charge balance, grid independence, and an independent 1D theory over almost six decades of current.

**Builds on:** Chapter 11 (Exact MOS Electrostatics), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 19 (Short-Channel Effects).

![How the Simulator Works](../../figures/simulator_01.png)

**[Full derivation with all 4 figures →](29_drift_diffusion_solver.md)**  ·  [Notebook](29_drift_diffusion_solver.ipynb)


Run this part: `python scripts/run_notebooks.py 6_simulator`
