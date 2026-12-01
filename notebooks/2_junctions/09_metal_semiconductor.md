# Metal–Semiconductor Junctions: Schottky Barriers, Fermi-Level Pinning and Ohmic Contacts

**Abstract.** We develop the physics of metal/n-Si contacts from the band diagrams in the notes, verifying each step numerically.

1. **Electrostatics.** Schottky–Mott theory gives $`V_{bi}=\Phi_m-\Phi_{si}`$ and $`\Phi_B=\Phi_m-\chi_{si}`$. We compute exact band profiles from the Poisson first integral: depletion (rectifying), accumulation (ohmic) and the thin barrier of a heavily doped contact, at equilibrium and under bias.
2. **Barrier heights.** Measured barrier heights on Si depend only weakly on the metal work function. We fit the pinning factor $`S`$ and show why choosing the metal by work function rarely gives an ohmic contact on Si.
3. **Rectifying contacts.** Thermionic-emission current, comparison with a p–n diode, Richardson-plot and $`1/C^2`$ extraction of $`\Phi_B`$, $`V_{bi}`$ and $`N_d`$, and image-force lowering with its non-saturating reverse current.
4. **Ohmic contacts.** We compute the specific contact resistivity $`\rho_c`$ from first principles: WKB tunnelling through the actual parabolic barrier, integrated over energy with the Tsu–Esaki formula. This reproduces the thermionic (TE), thermionic-field (TFE) and field-emission (FE) regimes, the $`E_{00}`$ criterion and the exponential fall of $`\rho_c`$ with doping, and shows where in energy the electrons cross.

**Builds on:** Chapter 7 (Homojunction Electrostatics) (one-sided junction), Chapter 11 (Exact MOS Electrostatics) (first integral), Chapter 5 (Carrier Transport) (thermionic emission and Richardson constant).

## Setup

**Computed output.**

```
N_d = 1e+15: E_c - E_F = +0.265 eV, Phi_si = chi + (E_c-E_F)/q = 4.315 V
N_d = 1e+16: E_c - E_F = +0.205 eV, Phi_si = chi + (E_c-E_F)/q = 4.255 V
N_d = 1e+17: E_c - E_F = +0.146 eV, Phi_si = chi + (E_c-E_F)/q = 4.196 V
N_d = 1e+19: E_c - E_F = +0.023 eV, Phi_si = chi + (E_c-E_F)/q = 4.073 V
N_d = 1e+20: E_c - E_F = -0.067 eV, Phi_si = chi + (E_c-E_F)/q = 3.983 V
```

## Energies, work functions and the Schottky–Mott rule

All energies are measured from the vacuum level.

- **Metal work function** $`q\Phi_m`$: from $`E_{Fm}`$ to vacuum.
- **Electron affinity** $`q\chi_{si}=4.05`$ eV: from $`E_c`$ to vacuum, a material constant.
- **Semiconductor work function**, which depends on doping through $`E_c-E_F`$:

```math
\Phi_{si}=\chi_{si}+\frac{E_c-E_F}q.
```

On contact, electrons flow from the side with the higher Fermi level (smaller work function) until $`E_F`$ is flat. The vacuum level stays continuous, so the potential step $`\Phi_m-\Phi_{si}`$ appears as band bending in the semiconductor.

**Schottky–Mott rule:**

```math
V_{bi}=\Phi_m-\Phi_{si},\qquad\Phi_B=V_{bi}+\frac{E_c-E_F}q=\Phi_m-\chi_{si}.
```

- **$`\Phi_m>\Phi_{si}`$ on n-Si:** electrons leave the Si, depleting it. A barrier $`\Phi_B`$ forms, and the contact is *rectifying* (Schottky).
- **$`\Phi_m<\Phi_{si}`$ on n-Si:** electrons enter the Si, which accumulates. There is no barrier, and the contact is *ohmic*.
- **p-Si:** the conditions are reversed, with hole barrier $`\Phi_{Bp}=\chi_{si}+E_g/q-\Phi_m`$.

**One-sided junction.** The metal's charge sits in a sheet about an ångström thick, so all the band bending occurs in the Si, as on the lightly doped side of a p$`^{+}`$–n junction:

```math
W_d=\sqrt{\frac{2\varepsilon_{si}(V_{bi}-V)}{qN_d}},\qquad F_{max}=\frac{qN_dW_d}{\varepsilon_{si}}.
```

**Computed output.**

```
 Metal (Phi_m) | Phi_B(SM) on n-Si | V_bi at N_d = 1e16 | W_d (um) | regime
 Al (4.28)     |      +0.23 V       |      +0.025 V      |  0.057   | rectifying (depletion)
 Ti (4.33)     |      +0.28 V       |      +0.075 V      |  0.098   | rectifying (depletion)
 W (4.55)      |      +0.50 V       |      +0.295 V      |  0.195   | rectifying (depletion)
 Au (5.10)     |      +1.05 V       |      +0.845 V      |  0.331   | rectifying (depletion)
 Pt (5.65)     |      +1.60 V       |      +1.395 V      |  0.425   | rectifying (depletion)
 low-Phi 4.10  |      +0.05 V       |      -0.155 V      |  0.000   | ohmic (accumulation)
```

## Band diagrams from the exact Poisson solution

For n-Si with band bending $`\psi(y)`$ (upward positive), Boltzmann electrons give $`n=N_de^{-\psi/\phi_t}`$ and $`\rho=q(N_d-n)`$. The first integral (as in Chapter 11 (Exact MOS Electrostatics)) gives

```math
F(\psi)^2=\frac{2qN_d\phi_t}{\varepsilon_{si}}\Big[\frac\psi{\phi_t}+e^{-\psi/\phi_t}-1\Big],\qquad y(\psi)=\int_\psi^{\psi_s}\frac{d\psi'}{F(\psi')}.
```

This covers depletion ($`\psi_s>0`$) and accumulation ($`\psi_s<0`$) in one expression.

**Under bias** $`V`$ (forward = metal positive), we set the metal Fermi level at 0, so the semiconductor Fermi level is at $`+qV`$. The barrier from the metal side stays at $`\Phi_B`$, and the band bending becomes $`\psi_s=V_{bi}-V`$.

For the heavily doped contact we use the depletion approximation, which is adequate when the barrier is only a few nm thick.

**Computed output.**

```
(d): Phi_B(SM) = 0.05 V < E_c-E_F = 0.205 eV -> surface band bending -0.155 V (accumulation)
W_d for Phi_B = 0.6 V, N_d = 1e+16: 226.0 nm
W_d for Phi_B = 0.6 V, N_d = 1e+18: 25.8 nm
W_d for Phi_B = 0.6 V, N_d = 1e+19: 8.6 nm
W_d for Phi_B = 0.6 V, N_d = 1e+20: 2.9 nm
```

![Metal–Semiconductor Junctions: Band diagrams from the exact Poisson solution.](../../figures/metal_semiconductor_01.png)

**Reading Figure 9.1.**

- **(a)–(c)** reproduce the notes' Schottky band diagrams.
  - The barrier seen from the metal, $`\Phi_B`$, stays fixed.
  - The barrier seen from the Si, $`V_{bi}-V`$, falls with forward bias and rises with reverse bias. The depletion width shrinks and grows with it.
  - This asymmetry is the origin of rectification.
- **(d)** If the Schottky–Mott rule held, a low-work-function metal would bend the bands *down* into accumulation. There would be no barrier, giving an ohmic contact (the notes' non-rectifying case).
- **(e)** On $`n^{++}`$ Si, even a 0.6 V barrier is only about 3 nm thick, so electrons tunnel through it. This is the notes' "ideal terminal contact".
- **(f)** Barrier thickness falls as $`N_d^{-1/2}`$, reaching the tunnelling range above about $`10^{19}`$ cm$`^{-3}`$.

## Fermi-level pinning: measured barrier heights

Real Si surfaces carry a high density of **interface states**: dangling bonds, metal-induced gap states and interfacial layers. These states can absorb charge, so most of the work-function difference drops across the interface dipole instead of the depletion region. The Fermi level is "pinned" near a charge-neutrality level $`\phi_0`$. The Cowley–Sze description is

```math
\Phi_B=S(\Phi_m-\chi_{si})+(1-S)\Big(\frac{E_g}{q}-\phi_0\Big),
```

- $`S=1`$: the Schottky–Mott limit (no interface states).
- $`S=0`$: the Bardeen limit (fully pinned).

Below are typical literature barrier heights for metals on n-Si (approximate values, which vary with surface preparation; e.g. Sze & Ng, *Physics of Semiconductor Devices*), against vacuum work functions.

**Computed output.**

```
least-squares fit: Phi_B = 0.144 Phi_m + 0.025   ->  pinning factor S = 0.14
implied charge-neutrality level: E_v + 0.41 eV  (E_F pinned about 0.37 of the gap above E_v)
```

![Metal–Semiconductor Junctions: Fermi-level pinning: measured barrier heights.](../../figures/metal_semiconductor_02.png)

**Reading Figure 9.2.**

- **(a)** Over 1.4 eV of work-function range, the barrier on n-Si moves by only about 0.4 eV. The fitted pinning factor is $`S\approx0.14`$, compared with $`S=1`$ for Schottky–Mott; literature values for Si are about 0.1–0.3. The implied pinning level sits about 0.4 eV above $`E_v`$, roughly 1/3 of the gap.
- No common metal gets anywhere near the "ohmic" line ($`\Phi_B<E_c-E_F`$). Even low-work-function Al and Ti give 0.5–0.7 V barriers.
- **(b)** The barriers for electrons and holes add up to about $`E_g`$. A metal on p-Si gives a hole barrier of 0.2–0.6 V. Low-barrier contacts are easier on p-Si (Pt, PtSi), but are still not reliably ohmic on lightly doped material.

**Consequence.** The notes' Approach 1, choosing $`\Phi_m<\Phi_{si}`$ on n-Si, does not work on silicon. Practical ohmic contacts rely on tunnelling through a thin barrier (Approach 3, §8).

## Rectifying contacts: thermionic emission

In a Schottky diode the current is carried by **majority carriers** (electrons) crossing the barrier top. The derivation is the same as for vacuum thermionic emission. Electrons with enough kinetic energy normal to the interface cross; the flux from the semiconductor rises as $`e^{qV/kT}`$, while the flux from the metal stays fixed at $`A^*T^2e^{-q\Phi_B/kT}`$:

```math
J=A^*T^2e^{-q\Phi_B/kT}\Big(e^{qV/nkT}-1\Big),\qquad A^*=\frac{4\pi qm^*k^2}{h^3}\approx112\ \text{A cm}^{-2}\text{K}^{-2}\ \text{(n-Si)}.
```

Compare a one-sided p$`^{+}`$–n diode, where the current is minority-hole diffusion:

```math
J_s=\frac{qn_i^2D_p}{L_pN_d}.
```

**Computed output.**

```
p+n saturation current density J_s = 5.55e-12 A/cm^2
Schottky Phi_B = 0.5 V: J_s = 4.02e-02 A/cm^2 (7.2e+09 x p-n); V at 1 A/cm^2 = 0.084 V (p-n: 0.670 V)
Schottky Phi_B = 0.65 V: J_s = 1.21e-04 A/cm^2 (2.2e+07 x p-n); V at 1 A/cm^2 = 0.233 V (p-n: 0.670 V)
Schottky Phi_B = 0.8 V: J_s = 3.66e-07 A/cm^2 (6.6e+04 x p-n); V at 1 A/cm^2 = 0.383 V (p-n: 0.670 V)
```

![Metal–Semiconductor Junctions: Rectifying contacts: thermionic emission.](../../figures/metal_semiconductor_03.png)

**Reading Figure 9.3.**

- A Schottky diode's saturation current is $`10^{5}`$–$`10^{10}`$ times larger than a p–n diode's ($`\Phi_B`$ = 0.8–0.5 V). So:
  - it turns on 0.3–0.6 V earlier: 1 A/cm$`^{2}`$ is reached at 0.08–0.38 V instead of 0.67 V (useful for clamps and low-drop rectifiers);
  - it leaks much more in reverse.
- Because no minority carriers are injected and stored, the Schottky diode switches with essentially no reverse-recovery time. This makes it the diode of choice in switching power supplies and RF detectors.

## Extracting the barrier: Richardson plot and $`1/C^2`$

**Richardson plot.** Rearranging $`J_s=A^*T^2e^{-q\Phi_B/kT}`$:

```math
\ln\frac{J_s}{T^2}=\ln A^*-\frac{q\Phi_B}{k}\frac1T.
```

The slope gives $`\Phi_B`$ and the intercept gives $`A^*`$.

**Capacitance–voltage.** From the exact first integral, $`Q_s=\varepsilon_{si}F(\psi_s)`$ and $`C=dQ_s/d\psi_s`$. Including the majority-carrier tail gives

```math
\frac{1}{C^2}=\frac{2}{q\varepsilon_{si}N_d}\Big(V_{bi}-V-\frac{kT}q\Big).
```

- The slope gives $`N_d`$.
- The voltage intercept gives $`V_{bi}-kT/q`$; then $`\Phi_B=V_{bi}+(E_c-E_F)/q`$.

**Computed output.**

```
Richardson plot: Phi_B = 0.7000 V (true 0.7), A* = 112.0 A/cm^2K^2 (true 112.0)
1/C^2: N_d = 1.0000e+16 (true 1e+16); intercept = 0.4690 V = V_bi - kT/q -> V_bi = 0.4948 (true 0.4948); Phi_B = 0.7000 V
```

![Metal–Semiconductor Junctions: Extracting the barrier: Richardson plot and $`1/C^2`$.](../../figures/metal_semiconductor_04.png)

**Reading Figure 9.4.**

- Both methods recover the barrier from simulated data.
- The $`1/C^2`$ intercept lies $`kT/q`$ (26 mV) below $`V_{bi}`$. The cause is the majority-carrier (Debye) tail at the depletion edge, the same $`-\phi_t`$ correction met in the MOS depletion formula.

In real devices the two methods often disagree by 0.05–0.1 eV. Image-force lowering (§7) and barrier inhomogeneity affect the current but not the capacitance, and that disagreement is itself a diagnostic.

## Image-force lowering

An electron at distance $`x`$ from a metal is attracted by its image charge, with potential energy $`-q^2/(16\pi\varepsilon_{si}x)`$. Adding this to the linear potential of the junction field $`F`$ rounds off the barrier top. The maximum moves to $`x_m=\sqrt{q/(16\pi\varepsilon_{si}F)}`$, and the barrier is lowered by

```math
\Delta\Phi=\sqrt{\frac{qF_{max}}{4\pi\varepsilon_{si}}},\qquad F_{max}=\sqrt{\frac{2qN_d(V_{bi}-V-kT/q)}{\varepsilon_{si}}}.
```

Since $`\Delta\Phi`$ grows with reverse bias, the reverse current $`J=A^*T^2e^{-q(\Phi_B-\Delta\Phi)/kT}`$ does **not** saturate. In forward bias the field falls, so $`\Delta\Phi`$ shrinks ($`\partial\Delta\Phi/\partial V<0`$). The current then rises slightly more slowly than $`e^{qV/kT}`$, giving an ideality factor $`n=\big(1+\partial\Delta\Phi/\partial V\big)^{-1}`$ slightly above 1.

**Computed output.**

```
N_d = 1e+16: dPhi(0) = 21.7 meV, dPhi(5 V rev) = 40.0 meV -> reverse J rises x2.0; ideality n (V=0.2) = 1.018
N_d = 1e+17: dPhi(0) = 39.7 meV, dPhi(5 V rev) = 71.3 meV -> reverse J rises x3.4; ideality n (V=0.2) = 1.028
```

![Metal–Semiconductor Junctions: Image-force lowering.](../../figures/metal_semiconductor_05.png)

**Reading Figure 9.5.**

- Image-force lowering is a few tens of meV and grows as about $`V_r^{1/4}`$.
- Between 0 and 5 V reverse bias, the reverse current rises about 2$`\times`$ at $`10^{16}`$ and 3.4$`\times`$ at $`10^{17}`$ cm$`^{-3}`$. Real Schottky diodes therefore show a "soft", rising reverse characteristic, unlike the flat saturation in the notes' picture.
- In forward bias the effect raises the ideality factor slightly above 1 (about 1.02–1.03 here).
- The barrier maximum sits a couple of nanometres inside the semiconductor (c).

## Ohmic contacts: TE, TFE and FE from first principles

**Specific contact resistivity**, the quantity that sets the notes' "good terminal" criterion:

```math
\rho_c=\Big(\frac{\partial J}{\partial V}\Big)^{-1}_{V=0}\quad(\Omega\,\text{cm}^2),\qquad R_c=\rho_c/A.
```

**Model.** We compute $`J(V)`$ directly rather than using regime-by-regime formulas. Electrons at energy $`E`$ cross the parabolic depletion barrier

```math
E_c(x)=E_{F,s}+\xi+\psi_s(1-x/W)^2
```

with the WKB transmission

```math
\mathcal T(E)=\exp\Big[-\frac{2}{\hbar}\int_0^{x_t}\sqrt{2m^*(E_c(x)-E)}\,dx\Big].
```

For a parabolic barrier this integral has a closed form. With $`a^2=(E-E_{c,b})/q\psi_s`$:

```math
\mathcal T=\exp\Big\{-\frac{W\sqrt{2m^*q\psi_s}}{\hbar}\Big[\sqrt{1-a^2}-a^2\ln\frac{1+\sqrt{1-a^2}}{a}\Big]\Big\},\qquad\mathcal T=1\ \text{above the barrier}.
```

The net current is the Tsu–Esaki integral over energy:

```math
J=\frac{A^*T}{k}\int\mathcal T(E)\ln\frac{1+e^{(E_{F,s}-E)/kT}}{1+e^{(E_{F,m}-E)/kT}}\,dE.
```

This reduces exactly to thermionic emission when $`\mathcal T`$ is a step function.

**The $`E_{00}`$ criterion.** The tunnelling energy is

```math
E_{00}=\frac{q\hbar}2\sqrt{\frac{N_d}{m^*\varepsilon_{si}}}.
```

- $`E_{00}\ll kT`$: TE.
- $`E_{00}\approx kT`$: TFE.
- $`E_{00}\gg kT`$: FE, with $`\rho_c\propto\exp(q\Phi_B/E_{00})\propto\exp(\Phi_B/\sqrt{N_d})`$.

**Computed output.**

```
Phi_B = 0.4: rho_c(N_d=1e15) model = 1.197e-02 Ohm cm^2, TE formula k/(qA*T) e^(qPhi_B/kT) = 1.345e-02
Phi_B = 0.6: rho_c(N_d=1e15) model = 2.627e+01 Ohm cm^2, TE formula k/(qA*T) e^(qPhi_B/kT) = 3.080e+01
N_d = 1e+16: E00 =    1.1 meV (E00/kT = 0.04)
N_d = 1e+17: E00 =    3.4 meV (E00/kT = 0.13)
N_d = 1e+18: E00 =   10.6 meV (E00/kT = 0.41)
N_d = 1e+19: E00 =   33.7 meV (E00/kT = 1.30)
N_d = 1e+20: E00 =  106.5 meV (E00/kT = 4.12)
```

**Computed output.**

```
Phi_B = 0.4: rho_c = 1.00e-02 (1e16), 1.50e-05 (1e19), 2.44e-08 (1e20), 2.80e-09 (3e20) Ohm cm^2
Phi_B = 0.6: rho_c = 2.11e+01 (1e16), 1.99e-03 (1e19), 1.42e-07 (1e20), 7.42e-09 (3e20) Ohm cm^2
Phi_B = 0.8: rho_c = 4.54e+04 (1e16), 2.88e-01 (1e19), 8.59e-07 (1e20), 2.02e-08 (3e20) Ohm cm^2
```

![Metal–Semiconductor Junctions: Ohmic contacts: TE, TFE and FE from first principles.](../../figures/metal_semiconductor_06.png)

**Reading Figure 9.6.**

- **(a)** Up to about $`10^{18}`$ cm$`^{-3}`$, $`\rho_c`$ sits on the thermionic plateau (dotted). That is $`10^{0}`$–$`10^{6}`$ $`\Omega\cdot`$cm$`^{2}`$ for $`\Phi_B=0.4`$–0.8 V: a rectifying, useless terminal.
- Through TFE and into FE, $`\rho_c`$ falls by many orders of magnitude. At $`10^{20}`$ cm$`^{-3}`$ it reaches the notes' $`10^{-4}`$ $`\Omega\cdot`$cm$`^{2}`$ target and below, and the modern $`10^{-8}`$ range needs the highest doping and/or lower barriers.
- **(b)** The energy at which electrons cross moves down with doping:
  - TE: at the barrier top;
  - TFE: part-way down, where thermal energy and tunnelling probability balance (the notes' TFE arrows);
  - FE: right at the Fermi level, by direct tunnelling.
- **(c)** In FE, $`\ln\rho_c`$ is close to linear in $`N_d^{-1/2}`$, with slope proportional to $`\Phi_B`$. Doping and barrier height are the two levers.

At $`10^{15}`$ cm$`^{-3}`$ the model lies 11–15% below the pure-TE formula. The difference is real: electrons tunnel through the very thin tip of the barrier just below its top, a small TFE contribution present at any doping.

(The model neglects image force, band-gap narrowing and incomplete ionisation. It is meant to show trends, not to reproduce process-specific values. For $`\Phi_B=0.6`$ V it gives $`\rho_c`$ = 21, $`2\times10^{-3}`$, $`1.4\times10^{-7}`$ and $`7\times10^{-9}`$ $`\Omega\cdot`$cm$`^{2}`$ at $`10^{16}`$, $`10^{19}`$, $`10^{20}`$ and $`3\times10^{20}`$ cm$`^{-3}`$.)

**Computed output.**

```
rho_c = 1e-04: R_c = 1.00e+04 Ohm for 1 um^2, 2.50e+07 Ohm for (20 nm)^2
rho_c = 1e-08: R_c = 1.00e+00 Ohm for 1 um^2, 2.50e+03 Ohm for (20 nm)^2
```

![Metal–Semiconductor Junctions: Ohmic contacts: TE, TFE and FE from first principles.](../../figures/metal_semiconductor_07.png)

**Reading Figure 9.6b.** Contact resistance scales as $`1/A`$. The notes' $`10^{-4}`$ $`\Omega\cdot`$cm$`^{2}`$ gives 10 k$`\Omega`$ on a 1 $`\mu`$m$`^{2}`$ contact, and gigaohms on a (20 nm)$`^{2}`$ contact. That is why modern technologies need $`\rho_c\approx10^{-8}`$–$`10^{-9}`$ $`\Omega\cdot`$cm$`^{2}`$, achieved with silicides, doping near solid solubility and barrier-lowering interface engineering.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | Schottky–Mott | $`V_{bi}=\Phi_m-\Phi_{si}`$, $`\Phi_B=\Phi_m-\chi_{si}`$ | Correct as the ideal theory. On Si, interface states pin $`E_F`$: $`S\approx0.1`$–$`0.3`$ (0.14 from the data here), $`\Phi_{Bn}\approx0.5`$–0.9 V for common metals (§4). |
| 2 | Notation | "$`\Phi_{bi}`$" for barrier height | Usually $`\Phi_B`$ ($`\Phi_{Bn}`$). $`\Phi_{si}`$ here is the semiconductor *work function*, not the Fermi potential $`\phi_f`$ of the MOS notes. |
| 3 | Equilibrium | "one-sided p$`^{+}`$–n junction" | Correct for the electrostatics ($`W_d`$, $`C`$). The current mechanism differs: majority-carrier thermionic emission, not minority diffusion (§5). |
| 4 | Rectifying, reverse bias | Barrier $`V_{bi}+V_r`$ | Correct. Image-force lowering makes the reverse current rise with $`V_r`$ (§7). |
| 5 | Non-rectifying | $`\Phi_m<\Phi_{si}`$ ⇒ accumulation | Correct in Schottky–Mott theory, but pinning prevents it on Si. This is presumably why the notes call such contacts "poor quality terminals". |
| 6 | Approach 1 | Choose $`\Phi_m`$ vs $`\Phi_{si}`$ | Ineffective on Si because of pinning. On p-Si it would require $`\Phi_m\gtrsim5.2`$ V. |
| 7 | Approach 2 | Damage $`\rightarrow`$ "poly" | Better described as an amorphised/damaged layer whose traps enable recombination and trap-assisted tunnelling. Not used in ICs. |
| 8 | Approach 3 | Heavy doping $`\rightarrow`$ TFE/FE | Correct and standard (with silicides). Verified: $`\rho_c`$ falls exponentially with $`N_d^{-1/2}`$ (§8). |
| 9 | Criterion | $`\rho_c<10^{-4}`$ $`\Omega\cdot`$cm$`^{2}`$ | Adequate for large contacts. Nanoscale contacts need $`10^{-8}`$–$`10^{-9}`$ (§8). |
| 10 | Ideal terminal sketch | TE + TFE arrows | Correct physics. At very high doping, direct FE at the Fermi level dominates (Figure 9.6b). |

## Conclusions

1. Contact behaviour follows from aligning Fermi levels. In the ideal theory, $`\Phi_B=\Phi_m-\chi`$ and $`V_{bi}=\Phi_m-\Phi_{si}`$, and the depletion electrostatics are those of a one-sided junction.
2. On real Si, Fermi-level pinning ($`S\approx0.1`$–0.3) gives 0.5–0.9 V barriers for almost any metal. Work-function engineering alone cannot make ohmic contacts.
3. Schottky diodes conduct by majority-carrier thermionic emission, with $`J_s`$ $`10^{5}`$–$`10^{10}`$ times a p–n diode's. This gives low turn-on and fast switching, but higher, non-saturating leakage (image force).
4. $`\Phi_B`$, $`V_{bi}`$ and $`N_d`$ can be extracted from Richardson plots and $`1/C^2`$; mind the $`kT/q`$ offset.
5. Ohmic contacts work by making the barrier thin, not low. Doping above about $`10^{19}`$–$`10^{20}`$ cm$`^{-3}`$ moves conduction from TE through TFE to FE, and lowers $`\rho_c`$ by many orders of magnitude.

**Possible extensions:** inhomogeneous barriers (Tung model) and the $`T_0`$ anomaly; Schottky diode with series resistance and Cheung–Cheung extraction; transfer-length method (TLM) for measuring $`\rho_c`$; silicide/Ge contacts and dipole (interlayer) barrier engineering; MIS contacts that de-pin $`E_F`$ with ultrathin dielectrics.
