# Three-Terminal MOS (Gated Diode) Electrostatics: Body Effect and Temperature Sensitivity of $`V_t`$

**Abstract.** Adding an n$`^{+}`$ source to a MOS capacitor turns it into a three-terminal "gated diode". This changes two things. First, inversion electrons are supplied by the source rather than by slow thermal generation, so the channel forms at any frequency. Second, the source–body voltage $`V_{sb}`$ becomes a second control knob. We derive:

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

## Setup

**Computed output.**

```
E_g(300) = 1.1245 eV, dE_g/dT = -2.546e-04 eV/K, sqrt(NcNv) = 2.978e+19 cm^-3, n_i(300) = 1.067e+10 cm^-3
reference device: N_a = 1e17, t_ox = 5 nm: phi_f = 0.4150 V, gamma = 0.264 V^0.5, m = 1.145, V_fb = -0.977 V, W_dm = 103.6 nm
```

## Why a source is needed: inversion-layer formation time

In a two-terminal MOS capacitor, the only source of electrons is **thermal generation** in the depletion region. The equilibrium minority density there is minute: $`n(\infty)=n_i^2/N_a\approx10^3`$ cm$`^{-3}`$. Suppose the gate is stepped into inversion. The surface first goes into **deep depletion**, with $`W>W_{dm}`$, and the inversion charge then builds up at the generation rate.

**Model (Zerbst).** The SRH generation rate in a depleted region is $`n_i/2\tau_g`$. Including surface generation with velocity $`s_0`$:

```math
\frac{d|Q_{inv}|}{dt}=qn_i\left[\frac{W-W_{dm}}{2\tau_g}+s_0\right].
```

The width $`W`$ adjusts at every instant to satisfy the potential balance, with $`\phi_s=qN_aW^2/2\varepsilon_{si}`$:

```math
V_G-V_{fb}=\frac{qN_aW^2}{2\varepsilon_{si}}+\frac{qN_aW+|Q_{inv}|}{C_{ox}}.
```

This is a quadratic in $`W`$. The process ends when $`W\to W_{dm}`$, i.e. equilibrium inversion.

**Gated diode.** With an n$`^{+}`$ source, electrons arrive laterally by drift and diffusion. The time scale is about $`L^2/2D_n\sim10^{-10}`$ s for $`L=1`$ $`\mu`$m, set by transport rather than generation.

The notes estimate the formation time as about the 10 ms carrier lifetime, which puts the high-frequency limit near 100 Hz. The simulation below shows that the generation-limited time is far longer.

**Computed output.**

```
tau_g = 1e-06 s: W(0+) = 183 nm (deep depletion), W_dm = 104 nm, formation time (to W = 1.01 W_dm) = 739 s
tau_g = 1e-05 s: W(0+) = 183 nm (deep depletion), W_dm = 104 nm, formation time (to W = 1.01 W_dm) = 7.39e+03 s
tau_g = 1e-04 s: W(0+) = 183 nm (deep depletion), W_dm = 104 nm, formation time (to W = 1.01 W_dm) = 7.39e+04 s
tau_g = 1e-5 s with s0 = 1 cm/s surface generation: formation time = 640 s
gated diode: lateral supply time ~ L^2/2D_n = 5.4e-10 s (L = 1 um, D_n ~ 9 cm^2/s)
```

![Three-Terminal MOS: Why a source is needed: inversion-layer formation time.](../../figures/mos3t_electrostatics_01.png)

**Reading Figure 13.1.**

- **(a)** After the gate step the capacitor sits in deep depletion: $`W`$ is about 1.8$`\times`$ $`W_{dm}`$ and $`C`$ lies below the equilibrium minimum. It creeps back only after about 12 minutes ($`\tau_g=1`$ $`\mu`$s) to about a day ($`\tau_g=100`$ $`\mu`$s). Surface generation ($`s_0=1`$ cm/s) shortens this considerably. A source supplies the same electrons in about $`10^{-10}`$ s.
- **(b)** The formation time scales as roughly $`(N_a/n_i)\tau_g`$, which is $`10^{6}`$–$`10^{8}`$ times the generation lifetime.

So the notes' conclusion is right, and in fact understated. A source-less capacitor cannot follow the AC signal at 100 Hz, and not even at 0.01 Hz. This is why low-frequency C–V is measured quasi-statically with a slow ramp, and why every MOSFET has a source.

## Surface electron density with source bias

With the bulk as reference ($`\phi(\infty)=0`$) and Boltzmann statistics:

```math
p(y)=N_ae^{-\phi/\phi_t},\qquad n(y)=\frac{n_i^2}{p}=N_a\Big(\frac{n_i}{N_a}\Big)^2e^{\phi/\phi_t}=N_ae^{(\phi-2\phi_f)/\phi_t}.
```

**Effect of the source.** Inversion electrons belong to the source. They are in equilibrium with the source, so their quasi-Fermi level is $`E_{Fn}=E_{F,source}=E_{Fp}-qV_{sb}`$. Every electron density therefore acquires a factor $`e^{-V_{sb}/\phi_t}`$:

```math
\boxed{n(0)=N_ae^{(\phi_s-2\phi_f-V_{sb})/\phi_t}}
```

**Inversion condition.** $`n(0)\ge p(\infty)=N_a`$ requires

```math
\phi_s\ge2\phi_f+V_{sb},\qquad W_{dm}(V_{sb})=\sqrt{\frac{2\varepsilon_{si}(2\phi_f+V_{sb})}{qN_a}}.
```

The bands must bend further by $`V_{sb}`$, the depletion region deepens, and it holds more fixed charge.

![Three-Terminal MOS: Surface electron density with source bias.](../../figures/mos3t_electrostatics_02.png)

**Reading Figure 13.2.**

- **(a)** Each volt of $`V_{sb}`$ shifts the electron curve right by the same voltage, i.e. $`1/(\phi_t\ln10)\approx39`$ decades at 300 K. The crossing with $`N_a`$ moves from $`2\phi_f`$ to $`2\phi_f+V_{sb}`$.
- **(b)** The red band diagram in the notes, computed in the depletion approximation. The deeper band bending pushes $`W_{dm}`$ from 104 nm to 191 nm at $`V_{sb}=2`$ V.

## Threshold voltage under body bias

At threshold the inversion charge is still negligible, so the oxide supports only the depletion charge:

```math
V_{gb}=V_{fb}+\phi_s+\frac{|Q_{dm}|}{C_{ox}}=V_{fb}+(2\phi_f+V_{sb})+\frac{\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V_{sb})}}{C_{ox}}.
```

Write $`V_{gb}=V_{gs}+V_{sb}`$. The $`V_{sb}`$ on each side cancels, leaving the threshold measured from the source:

```math
\boxed{V_t=V_{fb}+2\phi_f+\frac{\sqrt{2\varepsilon_{si}qN_a(2\phi_f+V_{sb})}}{C_{ox}}=V_{t0}+\gamma\left(\sqrt{2\phi_f+V_{sb}}-\sqrt{2\phi_f}\right),\qquad\gamma=\frac{\sqrt{2\varepsilon_{si}qN_a}}{C_{ox}}}
```

**Exact check.** The first integral with the electron quasi-Fermi level split by $`V_{sb}`$ gives

```math
Q_{si}=-K\Big[e^{-x}+x-1+e^{-(2\phi_f+V_{sb})/\phi_t}\big(e^{x}-x-1\big)\Big]^{1/2},\qquad x=\phi_s/\phi_t.
```

The inversion charge is the square-root difference $`Q_{inv}=-K\big[\sqrt{g}-\sqrt{e^{-x}+x-1}\big]`$ (Chapter 12 (MOS Capacitances and C–V)). Defining threshold by a fixed inversion charge ($`|Q_{inv}|/q=10^{11}`$ cm$`^{-2}`$, a constant-current-like criterion), we solve for $`\phi_s`$ and $`V_{gs}=V_{fb}+\phi_s+|Q_{si}|/C_{ox}-V_{sb}`$. We then compare the resulting body-effect shift with the closed form.

**Computed output.**

```
 V_sb | classical V_t | charge-based V_t (1e11 cm^-2) | phi_s - (2phi_f+V_sb) | shift classical | shift charge-based
  0.0 |     0.0931    |       0.1683                   |     1.88 phi_t       |    0.0000       |   0.0000
  0.5 |     0.1570    |       0.2379                   |     2.11 phi_t       |    0.0639       |   0.0696
  1.0 |     0.2096    |       0.2944                   |     2.26 phi_t       |    0.1165       |   0.1261
  2.0 |     0.2965    |       0.3866                   |     2.47 phi_t       |    0.2035       |   0.2183
  3.0 |     0.3690    |       0.4627                   |     2.62 phi_t       |    0.2759       |   0.2944
```

The charge-based threshold sits a few $`\phi_t`$ above $`2\phi_f+V_{sb}`$, the moderate-inversion margin of the previous notebook, and so is offset by a roughly constant amount. The **body-effect shift** $`V_t(V_{sb})-V_t(0)`$ agrees with the closed form to within about 7% (18 mV at $`V_{sb}=3`$ V). The residual has a physical cause: with a deeper depletion layer, a fixed inversion charge needs slightly more band bending above $`2\phi_f+V_{sb}`$ (1.9 $`\rightarrow`$ 2.6 $`\phi_t`$), because $`Q_{inv}\approx KE/2\sqrt{\phi_s/\phi_t-1}`$. The $`\gamma`$-formula is therefore a good, slightly conservative estimate of the shift, while its absolute $`V_t`$ depends on the chosen definition.

![Three-Terminal MOS: Threshold voltage under body bias.](../../figures/mos3t_electrostatics_03.png)

**Reading Figure 13.3.**

- **(a)** The square-root law and the exact charge-based shifts (circles) agree for all four technologies to within a few percent.
- **(b)** The derivative $`\gamma/2\sqrt{2\phi_f+V_{sb}}`$ equals $`C_{dm}/C_{ox}`$ (squares) identically, which is the notes' result.

**Physical meaning.** The gate (through $`C_{ox}`$) and the body (through $`C_{dm}`$) form a capacitive divider acting on the surface potential, and $`\partial V_t/\partial V_{sb}`$ is the divider ratio. It falls with $`V_{sb}`$ because $`W_{dm}`$ grows, which weakens the body's coupling.

## Body sensitivity and technology scaling

```math
\frac{\partial V_t}{\partial V_{sb}}\Big|_{V_{sb}=0}=\frac{C_{dm}}{C_{ox}}=\frac{\varepsilon_{si}}{\varepsilon_{ox}}\frac{t_{ox}}{W_{dm}}\approx\frac{3t_{ox}}{W_{dm}}=m-1
```

This is the same $`m`$ that sets the subthreshold swing $`S=m\phi_t\ln10`$. The notes conclude "larger devices are more robust than scaled devices". The map below tests that by placing historical technology points on it.

**Computed output.**

```
~1980, 3 µm           : W_dm =    875 nm, m-1 = 0.240, gamma = 0.369
~1990, 0.8 µm         : W_dm =    303 nm, m-1 = 0.198, gamma = 0.334
~2000, 180 nm         : W_dm =    104 nm, m-1 = 0.116, gamma = 0.211
~2005, 90 nm          : W_dm =     49 nm, m-1 = 0.136, gamma = 0.260
notes: 1e16           : W_dm =    303 nm, m-1 = 0.099, gamma = 0.167
notes: 1e18           : W_dm =     35 nm, m-1 = 0.300, gamma = 0.584
```

![Three-Terminal MOS: Body sensitivity and technology scaling.](../../figures/mos3t_electrostatics_04.png)

**Reading Figure 13.4.** The body coefficient is set by the **ratio** $`t_{ox}/W_{dm}`$, not by device size. The notes' two examples (m = 1.1 for $`10^{16}`$, m = 1.3 for $`10^{18}`$) do show the scaled device as more body-sensitive. Real technology nodes, however, scaled $`t_{ox}`$ and $`W_{dm}`$ together (constant-field scaling) and stayed in the $`m-1\approx0.1`$–$`0.3`$ band.

A device is "robust" against body bias when $`t_{ox}`$ is small compared with $`W_{dm}`$, i.e. a strong gate and a weak body. Fully depleted SOI, FinFETs and gate-all-around devices take this to the limit: the thin, undoped body gives almost no back-gate coupling.

## Temperature sensitivity of $`V_t`$

### Derivation

**Flat-band voltage.** For a metal gate, $`\phi_{ms}=\Phi_m-(\chi_{si}+E_g/2q+\phi_f)`$. For an n$`^{+}`$ poly gate, $`E_F=E_c`$ in the gate, so $`\phi_{ms}=\chi_{si}-(\chi_{si}+E_g/2q+\phi_f)=-(E_g/2q+\phi_f)`$. With $`\Phi_m`$, $`\chi`$ and the oxide charge independent of temperature:

```math
\frac{\partial V_{fb}}{\partial T}=\frac{\partial\phi_{ms}}{\partial T}=-\frac1{2q}\frac{\partial E_g}{\partial T}-\frac{\partial\phi_f}{\partial T}.
```

**Threshold voltage.** Differentiate $`V_t=V_{fb}+2\phi_f+\sqrt{4\varepsilon_{si}qN_a\phi_f}/C_{ox}`$:

```math
\frac{\partial V_t}{\partial T}=\frac{\partial V_{fb}}{\partial T}+2\frac{\partial\phi_f}{\partial T}+\frac{\sqrt{4\varepsilon_{si}qN_a}}{C_{ox}}\frac{1}{2\sqrt{\phi_f}}\frac{\partial\phi_f}{\partial T}.
```

The last coefficient is $`\sqrt{\varepsilon_{si}qN_a/\phi_f}/C_{ox}=2(\varepsilon_{si}/W_{dm})/C_{ox}=2(m-1)`$. Hence

```math
\frac{\partial V_t}{\partial T}=-\frac1{2q}\frac{\partial E_g}{\partial T}+\big[-1+2+2(m-1)\big]\frac{\partial\phi_f}{\partial T}=-\frac1{2q}\frac{\partial E_g}{\partial T}+(2m-1)\frac{\partial\phi_f}{\partial T}.
```

**Fermi potential.** With $`n_i=\sqrt{N_cN_v}\,e^{-E_g/2kT}`$:

```math
\phi_f=\frac{kT}{q}\ln\frac{N_a}{\sqrt{N_cN_v}}+\frac{E_g}{2q}.
```

Since $`N_c,N_v\propto T^{3/2}`$, $`\sqrt{N_cN_v}\propto T^{3/2}`$ and $`\partial_T\ln\sqrt{N_cN_v}=3/2T`$. Therefore

```math
\frac{\partial\phi_f}{\partial T}=\frac kq\ln\frac{N_a}{\sqrt{N_cN_v}}-\frac{3k}{2q}+\frac1{2q}\frac{\partial E_g}{\partial T}.
```

**Combine.** The $`E_g`$ terms collect as $`\frac{(2m-1)-1}{2q}=\frac{m-1}{q}`$:

```math
\boxed{\frac{\partial V_t}{\partial T}=\frac{m-1}{q}\frac{\partial E_g}{\partial T}-(2m-1)\frac kq\left[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}\right]}
```

For $`m=1`$, a thin oxide with negligible depletion coupling, the band-gap term drops out entirely.

**Physical meaning.** Heating raises $`n_i`$ exponentially. The Fermi level slides toward midgap, so $`\phi_f`$ shrinks, and with it both the $`2\phi_f`$ term and the depletion charge $`\sqrt{4\varepsilon qN_a\phi_f}`$. $`V_t`$ therefore falls: a hot transistor turns on earlier and leaks more.

### Numerical verification
We build $`V_t(T)`$ directly from $`E_g(T)`$ (Varshni), $`N_{c,v}\propto T^{3/2}`$ and the n$`^{+}`$-poly $`\phi_{ms}`$. We differentiate it numerically and compare with the boxed formula. Note that $`m`$ and $`\sqrt{N_cN_v}`$ in the formula must be evaluated at the same $`T`$.

**Computed output.**

```
 N_a     t_ox   m      dphi_f/dT: numeric / formula (mV/K)   dV_t/dT: numeric / formula (mV/K)
 1e+16 10.0nm 1.099    -0.9459 /  -0.9459                 -1.0057 /  -1.0057
 1e+17  5.0nm 1.145    -0.7474 /  -0.7474                 -0.8366 /  -0.8366
 1e+18  3.5nm 1.300    -0.5490 /  -0.5490                 -0.7508 /  -0.7508
 1e+18  2.0nm 1.171    -0.5490 /  -0.5490                 -0.6098 /  -0.6098

Notes' examples (with their m values, sqrt(NcNv) = 3e19, dEg/dT = -2.7e-4):
   N_a = 1e+16, m = 1.1: dV_t/dT = -1.010 mV/K
   N_a = 1e+18, m = 1.3: dV_t/dT = -0.757 mV/K
```

**Computed output.**

```
N_a = 1e+16: V_t(400K) - V_t(300K) exact = -104.7 mV, linear = -100.6 mV
N_a = 1e+17: V_t(400K) - V_t(300K) exact = -87.6 mV, linear = -83.7 mV
N_a = 1e+18: V_t(400K) - V_t(300K) exact = -80.0 mV, linear = -75.1 mV
```

![Three-Terminal MOS: Numerical verification.](../../figures/mos3t_electrostatics_05.png)

**Reading Figure 13.5.**

- **Numerical check:** the analytic $`\partial\phi_f/\partial T`$ and $`\partial V_t/\partial T`$ match the numerical derivatives to all printed digits.
- **(a)** $`V_t`$ falls nearly linearly, so the notes' rule $`V_t(400\,K)\approx V_t(300\,K)-0.1`$ V holds to within about 10 mV for lightly doped devices. The slight curvature comes from $`dE_g/dT`$ and the $`T`$-dependence of $`\ln(\sqrt{N_cN_v}/N_a)`$.
- **(b)** $`\phi_f`$ falls by about 1 mV/K. The n$`^{+}`$-poly flat-band voltage rises (becomes less negative), partly cancelling it; the net effect is what the $`(2m-1)`$ factor encodes.
- **(c)** For the thin oxides of practical devices ($`m\lesssim1.3`$), $`\partial V_t/\partial T`$ lies between about −0.5 and −1.2 mV/K. Two effects compete. Heavier doping shrinks the $`\ln(\sqrt{N_cN_v}/N_a)`$ term, which weakens the coefficient. But it also raises $`m`$, which strengthens it through the $`(2m-1)`$ factor. For thin oxides the first effect wins; for thick oxides on heavy doping ($`m\gg1`$) the second wins and the coefficient becomes much steeper. The notes' two values (stars) sit on the map.

## Consequences for the transistor: $`I_D`$–$`V_{GS}`$ from 300 K to 400 K

The notes sketch the transfer characteristic at two temperatures. To quantify it, we use the charge-based EKV interpolation, valid from weak to strong inversion in saturation:

```math
I_D=I_S\ln^2\!\left[1+e^{(V_{GS}-V_t)/2m\phi_t}\right],\qquad I_S=2m\mu C_{ox}\frac WL\phi_t^2,\qquad\mu\propto T^{-3/2}\ \text{(phonon scattering)}.
```

- **Weak inversion:** $`I_D\propto e^{(V_{GS}-V_t)/m\phi_t}`$, with swing $`S=m\phi_t\ln10`$.
- **Strong inversion:** $`I_D\approx\frac{\mu C_{ox}}{2m}\frac WL(V_{GS}-V_t)^2`$.

Heating changes three things at once:

1. $`V_t`$ falls (§6), which increases the current.
2. $`\phi_t`$ rises, so the subthreshold swing degrades and the current increases further.
3. $`\mu`$ falls, which decreases the current.

At a particular gate voltage, the **zero-temperature-coefficient (ZTC) point**, the effects cancel. Device: $`N_a=10^{18}`$, $`t_{ox}=3.5`$ nm (the notes' "scaled device"), $`W/L=10`$, $`\mu(300\,K)=300`$ cm$`^{2}`$/V$`\cdot`$s.

**Computed output.**

```
V_t(300) = 0.481 V, V_t(400) = 0.401 V
S(300) = 77.4 mV/dec, S(400) = 104.8 mV/dec
I_off (V_gs = 0): 300 K = 3.101e-12 A, 400 K = 8.812e-10 A, ratio = 284x
ZTC point: V_gs = 0.802 V, I_D = 0.118 mA
```

![Three-Terminal MOS: Consequences for the transistor: $`I_D`$–$`V_{GS}`$ from 300 K to 400 K.](../../figures/mos3t_electrostatics_06.png)

**Reading Figure 13.6.**

- **(a)** Below the ZTC point the hot device conducts *more*, because the $`V_t`$ drop wins. Above it, it conducts *less*, because mobility loss wins. Analogue designers bias at the ZTC point for temperature-stable current references. Digital designers see the crossing as "temperature inversion" in low-voltage logic.
- **(b)** Off-current grows by nearly 300$`\times`$ from 300 to 400 K. Two effects combine: the 0.08 V $`V_t`$ drop and the 35% worse swing (77 $`\rightarrow`$ 105 mV/dec). This is why leakage power dominates in hot chips, and why the notes' design rule of adding margin to $`V_t`$ (defining it at $`\phi_s=2\phi_f+(3\text{–}4)\phi_t`$) matters.

## Gated-diode C–V under body bias

Measured gate-to-(source + body), the gated diode follows the **low-frequency** curve at any frequency, because the source supplies the electrons. With $`V_{sb}>0`$ the surface must reach $`2\phi_f+V_{sb}`$ before it inverts. Until then the capacitance keeps falling along the depletion branch, and the recovery to $`C_{ox}`$ moves to $`V_{gb}=V_t(V_{sb})+V_{sb}`$.

The exact $`C_{si}=K|g'|/(2\sqrt g)`$ with $`g=g_{sb}`$ from §4, plus $`V_{gb}=V_{fb}+\phi_s+|Q_{si}|/C_{ox}`$, gives the curves (Grove & Fitzgerald, 1966).

**Computed output.**

```
V_sb = 0 V: C_min/C_ox = 0.138 at V_gb = -0.03 V; V_t + V_sb = 0.09 V
V_sb = 1 V: C_min/C_ox = 0.093 at V_gb = 1.07 V; V_t + V_sb = 1.21 V
V_sb = 2 V: C_min/C_ox = 0.075 at V_gb = 2.15 V; V_t + V_sb = 2.30 V
V_sb = 3 V: C_min/C_ox = 0.065 at V_gb = 3.21 V; V_t + V_sb = 3.37 V
```

![Three-Terminal MOS: Gated-diode C–V under body bias.](../../figures/mos3t_electrostatics_07.png)

**Reading Figure 13.7.** Each volt of reverse body bias pushes the inversion edge right by $`1+\partial V_t/\partial V_{sb}`$ volts. The minimum deepens because $`W_{dm}`$ grows. The shift of the step is a direct measurement of the body effect, and the classic gated-diode experiment uses it to extract $`N_a`$ and $`\gamma`$ without a transistor.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | p.1, inversion time | Lifetime ~10 ms ⇒ no channel above ~100 Hz | Formation is **generation-limited**: $`t\sim(N_a/n_i)\tau_g`$, i.e. minutes to days (§2). The conclusion holds, even more strongly. |
| 2 | p.1, body effect | $`n(0)=N_ae^{(\phi_s-2\phi_f-V_{sb})/\phi_t}`$; $`V_t=V_{t0}+\gamma(\cdot)`$ | Correct. Verified against an exact charge-based threshold (§4). |
| 3 | p.2, body sensitivity | $`\partial V_t/\partial V_{sb}=C_{dm}/C_{ox}\approx3t_{ox}/W_{dm}`$ | Correct. |
| 4 | p.2, "larger devices more robust" | Inferred from scaling | Set by $`t_{ox}/W_{dm}`$, not size; historical nodes stayed at $`m-1\approx0.1`$–$`0.3`$ (§5). |
| 5 | p.2, $`V_{fb}=\phi_{ms}-Q_{it}/C_{ox}`$ | Uses interface-trap charge | Normally the fixed oxide charge $`Q_f`$. $`Q_{it}`$ depends on bias and $`T`$, which adds to $`\partial V_t/\partial T`$. |
| 6 | p.2, $`\partial V_t/\partial T`$ | Full derivation | Correct. Verified against the numerical derivative to all printed digits (§6). Assumes $`\Phi_m`$, $`\chi`$, $`C_{ox}`$ and oxide charge independent of $`T`$. |
| 7 | p.3, typical values | $`\sqrt{N_cN_v}\approx3\times10^{19}`$, $`dE_g/dT\approx-2.7\times10^{-4}`$ eV/K | Acceptable. The mass-dependent range is $`1.7`$–$`3\times10^{19}`$; Varshni gives $`-2.55\times10^{-4}`$. Effect < 0.05 mV/K. |
| 8 | p.3, sketches | $`V_t`$ shift, $`I_{off}`$ increase | Correct. A full picture includes swing degradation and the ZTC crossing (§7). |
| 9 | p.3, design margin | $`\phi_s=2\phi_f+3\phi_t`$, then "4$`\times`$0.025 = 0.1 V" | 3 vs 4 $`\phi_t`$ is inconsistent; the physically motivated margin is $`\phi_t\ln(2\phi_f/\phi_t)\approx3.5\phi_t`$ (previous notebook). |

## Conclusions

1. The source supplies inversion electrons in ~0.1–1 ns, whereas thermal generation takes minutes to days. Hence the gated diode follows low-frequency C–V at any frequency.
2. Source bias splits the quasi-Fermi levels. The surface must bend to $`2\phi_f+V_{sb}`$, giving $`V_t=V_{t0}+\gamma(\sqrt{2\phi_f+V_{sb}}-\sqrt{2\phi_f})`$, which matches an exact charge-based threshold shift to within about 7%.
3. Body sensitivity is the capacitive divider $`C_{dm}/C_{ox}=m-1`$, set by $`t_{ox}/W_{dm}`$.
4. $`\partial V_t/\partial T=\frac{m-1}{q}\frac{dE_g}{dT}-(2m-1)\frac kq[\frac32+\ln\frac{\sqrt{N_cN_v}}{N_a}]`$, about −0.5 to −1.2 mV/K for practical devices. It is verified exactly, and $`V_t`$ drops about 0.1 V from 300 to 400 K.
5. At the transistor level, heating from 300 to 400 K raises $`I_{off}`$ by about 300$`\times`$ and degrades the swing by 35%. A ZTC bias point exists where the $`V_t`$ and mobility effects cancel.

**Possible extensions:** non-uniform (retrograde/halo) channel doping and its effect on $`\gamma`$; short-channel charge sharing, which reduces the body effect; temperature dependence of $`Q_{it}`$ and of mobility (surface roughness, Coulomb); FD-SOI back-gate coupling $`\partial V_t/\partial V_{bg}=C_{si}C_{box}/(C_{ox}(C_{si}+C_{box}))`$; cryogenic operation (freeze-out, $`\phi_f`$ saturation).
