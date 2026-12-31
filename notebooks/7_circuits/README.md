# Part 7: Circuits

What the transistors are for. The simulated current–voltage tables of an n- and a p-MOSFET are put together into the first logic gate; then every transistor gets its own threshold voltage, as on a real chip.

Each linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 31 | [The CMOS Inverter: From Two Transistors to a Logic Gate](31_cmos_inverter.md) | 5 | [`31_cmos_inverter.ipynb`](31_cmos_inverter.ipynb) |
| 32 | [Process Variation: Why No Two Transistors Are Equal, and What a Circuit Notices](32_process_variation.md) | 7 | [`32_process_variation.ipynb`](32_process_variation.ipynb) |

---

## 31. The CMOS Inverter: From Two Transistors to a Logic Gate

The output voltage follows from equal currents in both transistors, $`W_nI_n=W_pI_p`$. The chapter derives the switching threshold, the gain and the noise margins,

```math
V_M=\frac{V_{tn}+r\,(V_{DD}-|V_{tp}|)}{1+r},\qquad A_v=-\frac{g_{mn}+g_{mp}}{g_{dsn}+g_{dsp}},
```

checks them against the simulated devices, lowers the supply until the gate nearly fails, and computes delay and energy. It ends with the choice of $`W_p/W_n`$ and with an aged p-MOSFET.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 17 (MOSFET Intrinsic Capacitances), Chapter 24 (Transistor Aging), Chapter 30 (Channel Mobility and the p-MOSFET).

![The CMOS Inverter: From Two Transistors to a Logic Gate](../../figures/inverter_01.png)

**[Full derivation with all 5 figures →](31_cmos_inverter.md)**  ·  [Notebook](31_cmos_inverter.ipynb)

---

## 32. Process Variation: Why No Two Transistors Are Equal, and What a Circuit Notices

Small independent variations add as squares. The local part, the difference between neighbours, can be calculated from the device: whatever varies along it, the transistor sees its average, with the variance

```math
\sigma^2(\bar f)=\sigma_f^2\,\frac2{X^2}\int_0^X(X-s)\,r(s)\,ds\;\longrightarrow\;\sigma(V_t)=\frac{A_{VT}}{\sqrt{WL}},
```

which is Pelgrom's law for large devices. The chapter applies it to the metal grains of the gate, with a derivation of which part of the gate counts, and to rough gate edges, adds the random dopants, and follows the spread into the inverter: $`\sigma(V_M)`$, delay against supply voltage, and how many $`\sigma`$ a chip must survive.

**Builds on:** Chapter 16 (Subthreshold Conduction), Chapter 19 (Short-Channel Effects), Chapter 23 (Random Dopant Fluctuation), Chapter 31 (The CMOS Inverter).

![Process Variation: Why No Two Transistors Are Equal, and What a Circuit Notices](../../figures/variation_03.png)

**[Full derivation with all 7 figures →](32_process_variation.md)**  ·  [Notebook](32_process_variation.ipynb)


Run this part: `python scripts/run_notebooks.py 7_circuits`
