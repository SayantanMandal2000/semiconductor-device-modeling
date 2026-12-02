# Part 1: The MOS Gate

How the gate controls charge in the silicon: surface regimes, the exact electrostatics of the MOS capacitor, C–V and the body effect. Everything a transistor model needs from the gate stack.

Each chapter below has a summary and its key figure. The linked page has the complete step-by-step derivation, the computed results and every plot; the notebook reproduces them with the tested `pmmd` package.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 10 | [The Two-Terminal MOS Structure](10_mos_capacitor.md) | 7 | [`10_mos_capacitor.ipynb`](10_mos_capacitor.ipynb) |
| 11 | [Two-Terminal MOS Electrostatics](11_mos_electrostatics.md) | 6 | [`11_mos_electrostatics.ipynb`](11_mos_electrostatics.ipynb) |
| 12 | [Two-Terminal MOS Capacitances](12_mos_capacitances.md) | 6 | [`12_mos_capacitances.ipynb`](12_mos_capacitances.ipynb) |
| 13 | [Three-Terminal MOS (Gated Diode) Electrostatics](13_mos3t_electrostatics.md) | 7 | [`13_mos3t_electrostatics.ipynb`](13_mos3t_electrostatics.ipynb) |

---

## 10. The Two-Terminal MOS Structure: Surface Regimes, Exact Electrostatics, Threshold Voltage and C–V Characteristics

The MOS capacitor (gate–oxide–semiconductor) is the core of every MOSFET. For a p-type substrate we derive the surface carrier densities as functions of the surface potential, $`p(0)=N_ae^{-\phi_s/\phi_t}`$ and $`n(0)=(n_i^2/N_a)e^{\phi_s/\phi_t}`$, and use them to define the eight regimes of the notes: flat band, accumulation, depletion, intrinsic, weak inversion, the onset of moderate inversion ($`\phi_s=2\phi_f`$, $`n(0)=N_a`$), moderate inversion and strong inversion ($`n(0)\ge e^3N_a`$). We derive the exact semiconductor charge from the first integral of the Poisson–Boltzmann equation, verify it against an independent finite-difference solution, and compute exact band diagrams for each regime. Adding the oxide gives the gate-voltage relation, from which we derive the threshold voltage, the pinning of the surface potential in strong inversion, the linear inversion charge $`|Q_i|\approx C_{ox}(V_G-V_t)`$ and the subthreshold slope $`\phi_t\ln10(1+C_d/C_{ox})`$, whose 60 mV/decade floor limits low-power CMOS. We map the threshold voltage against doping and oxide thickness, compute low- and high-frequency C–V curves, and show how oxide thickness, substrate doping and flat-band voltage are extracted from a C–V measurement.

**Builds on:** carrier statistics ($`n=n_ie^{(E_F-E_i)/kT}`$), the Debye length and the Poisson equation (homojunction notebook).

![The Two-Terminal MOS Structure](../../figures/mos_capacitor_01.png)

**[Full derivation with all 7 figures →](10_mos_capacitor.md)**  ·  [Notebook](10_mos_capacitor.ipynb)

---

## 11. Two-Terminal MOS Electrostatics: the Exact Surface Field and Semiconductor Charge

We derive, step by step, the exact relation between the surface potential $`\phi_s`$ of a MOS structure and the electric field $`F_s`$ and total charge $`Q_s`$ in the semiconductor. Starting from Boltzmann statistics and Poisson's equation under the long-channel assumption, the charge density is written as a function of the local band bending $`\phi`$ alone; multiplying Poisson's equation by $`2\,d\phi/dy`$ turns it into an exact differential that integrates in closed form (the "first integral"), giving

```math
F_s=\pm\sqrt{\tfrac{2qN_a\phi_t}{\varepsilon_s}}\Big[\big(e^{-\phi_s/\phi_t}+\tfrac{\phi_s}{\phi_t}-1\big)+e^{-2\phi_f/\phi_t}\big(e^{\phi_s/\phi_t}-\tfrac{\phi_s}{\phi_t}-1\big)\Big]^{1/2},\qquad Q_s=-\varepsilon_sF_s.
```

We verify every step numerically: the field–potential relation is checked against full finite-difference solutions of Poisson's equation (whose trajectories lie exactly on the analytic curve), and Gauss's law against direct integration of the charge density. We compute potential, carrier and charge profiles, the thickness of the inversion layer, the accuracy of the depletion and regional approximations, and solve the implicit gate-voltage equation for $`\phi_s`$ by Newton iteration, as surface-potential compact models used in circuit simulators do. Finally we quantify the long-channel assumption and the channel length below which it fails.

**Builds on:** the MOS capacitor notebook (surface regimes, $`V_G=V_{FB}+\phi_s-Q_s/C_{ox}`$).

![Two-Terminal MOS Electrostatics](../../figures/mos_electrostatics_01.png)

**[Full derivation with all 6 figures →](11_mos_electrostatics.md)**  ·  [Notebook](11_mos_electrostatics.ipynb)

---

## 12. Two-Terminal MOS Capacitances: from the Exact Surface Charge to the C–V Curve

The gate capacitance of a MOS capacitor is the series combination of the oxide capacitance and the semiconductor capacitance, $`1/C_{gb}=1/C_{ox}+1/C_{si}`$, where $`C_{si}=|dQ_{si}/d\phi_s|`$ is obtained from the exact surface-charge expression derived in the electrostatics notebook. We derive $`C_{si}`$ in closed form, split it into depletion and inversion parts, and then work through the seven operating regions of the notes (accumulation, flat band, depletion, weak inversion, onset of moderate inversion, moderate inversion, strong inversion). Each regional approximation is derived and checked against the exact result. Three of the notes' formulas, for weak inversion, the onset of moderate inversion and moderate inversion, are shown to be incorrect, and corrected versions are derived and verified. We explain where the "$`2\phi_f+(3\text{–}4)\phi_t`$" boundary comes from ($`\phi_t\ln(2\phi_f/\phi_t)\approx3.5\phi_t`$). We compute the low-frequency, high-frequency and deep-depletion C–V curves, verify the series formula against a direct numerical derivative $`dQ_G/dV_{G}`$, show the exact symmetry between accumulation and strong inversion predicted by the notes, and give design charts of $`C_{min}/C_{ox}`$ versus doping and oxide thickness.

**Builds on:** Chapter 11 (Exact MOS Electrostatics) (exact $`F_s`$ and $`Q_s`$) and Chapter 10 (The Two-Terminal MOS Structure) (surface regimes, C–V measurement).

![Two-Terminal MOS Capacitances](../../figures/mos_capacitances_01.png)

**[Full derivation with all 6 figures →](12_mos_capacitances.md)**  ·  [Notebook](12_mos_capacitances.ipynb)

---

## 13. Three-Terminal MOS (Gated Diode) Electrostatics: Body Effect and Temperature Sensitivity of $`V_t`$

Adding an n$`^{+}`$ source to a MOS capacitor turns it into a three-terminal "gated diode". This changes two things. First, inversion electrons are supplied by the source rather than by slow thermal generation, so the channel forms at any frequency. Second, the source–body voltage $`V_{sb}`$ becomes a second control knob. We derive:

- the surface electron density $`n(0)=N_ae^{(\phi_s-2\phi_f-V_{sb})/\phi_t}`$
- the inversion condition $`\phi_s\ge2\phi_f+V_{sb}`$
- the body-effect threshold $`V_t=V_{t0}+\gamma(\sqrt{2\phi_f+V_{sb}}-\sqrt{2\phi_f})`$
- the body sensitivity $`\partial V_t/\partial V_{sb}=C_{dm}/C_{ox}\approx3t_{ox}/W_{dm}`$
- the temperature coefficient $`\partial V_t/\partial T=\frac{m-1}{q}\frac{dE_g}{dT}-(2m-1)\frac kq\left[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}\right]`$

Every result is checked numerically:

- The body effect is compared with an exact charge-based threshold computed from the first integral with a split quasi-Fermi level.
- The temperature coefficient is compared with a direct numerical derivative of $`V_t(T)`$, using Varshni $`E_g(T)`$ and $`N_{c,v}\propto T^{3/2}`$.

We then:

- map the body coefficient across historical and scaled technologies
- simulate how $`I_D`$–$`V_{GS}`$ changes from 300 to 400 K, including off-current growth and the zero-temperature-coefficient point
- simulate Zerbst-type inversion-layer formation in a source-less capacitor and the gated-diode C–V curve under body bias

**Builds on:** Chapter 11 (Exact MOS Electrostatics) (first integral) and Chapter 12 (MOS Capacitances and C–V) (C–V, $`m=1+C_{dm}/C_{ox}`$).

![Three-Terminal MOS (Gated Diode) Electrostatics](../../figures/mos3t_electrostatics_01.png)

**[Full derivation with all 7 figures →](13_mos3t_electrostatics.md)**  ·  [Notebook](13_mos3t_electrostatics.ipynb)


Run this part: `python scripts/run_notebooks.py 1_mos_gate`
