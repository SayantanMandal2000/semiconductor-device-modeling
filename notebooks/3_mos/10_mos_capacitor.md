# The Two-Terminal MOS Structure: Surface Regimes, Exact Electrostatics, Threshold Voltage and C–V Characteristics

**Abstract.** The MOS capacitor (gate–oxide–semiconductor) is the core of every MOSFET. For a p-type substrate we derive the surface carrier densities as functions of the surface potential, $`p(0)=N_ae^{-\phi_s/\phi_t}`$ and $`n(0)=(n_i^2/N_a)e^{\phi_s/\phi_t}`$, and use them to define the eight regimes of the notes: flat band, accumulation, depletion, intrinsic, weak inversion, the onset of moderate inversion ($`\phi_s=2\phi_f`$, $`n(0)=N_a`$), moderate inversion and strong inversion ($`n(0)\ge e^3N_a`$). We derive the exact semiconductor charge from the first integral of the Poisson–Boltzmann equation, verify it against an independent finite-difference solution, and compute exact band diagrams for each regime. Adding the oxide gives the gate-voltage relation, from which we derive the threshold voltage, the pinning of the surface potential in strong inversion, the linear inversion charge $`|Q_i|\approx C_{ox}(V_G-V_t)`$ and the subthreshold slope $`\phi_t\ln10(1+C_d/C_{ox})`$, whose 60 mV/decade floor limits low-power CMOS. We map the threshold voltage against doping and oxide thickness, compute low- and high-frequency C–V curves, and show how oxide thickness, substrate doping and flat-band voltage are extracted from a C–V measurement.

**Builds on:** carrier statistics ($`n=n_ie^{(E_F-E_i)/kT}`$), the Debye length and the Poisson equation (homojunction notebook).

## Setup

**Computed output.**

```
N_a = 1e+17 cm^-3: phi_f = 0.417 V, 2phi_f = 0.833 V, 2phi_f + 3phi_t = 0.911 V
t_ox = 5 nm: C_ox = 0.691 uF/cm^2
```

## Definitions and the surface carrier densities

Let $`y`$ be the depth into the substrate, with the oxide interface at $`y=0`$; deep in the bulk ($`y\to\infty`$) the material is undisturbed p-type silicon.

```math
\phi_s\equiv\frac{E_i(\infty)-E_i(0)}{q}\quad\text{(surface potential)},\qquad\phi_f\equiv\frac{E_i(\infty)-E_F}{q}\quad\text{(Fermi potential)},\qquad\phi_t=\frac{kT}{q}.
```

$`\phi_s>0`$ means the bands bend **down** toward the surface.

**Bulk.** $`p(\infty)=n_ie^{(E_i(\infty)-E_F)/kT}=n_ie^{\phi_f/\phi_t}=N_a`$, hence

```math
\boxed{N_a=n_ie^{\phi_f/\phi_t}}\iff\phi_f=\phi_t\ln\frac{N_a}{n_i},\qquad n(\infty)=\frac{n_i^2}{N_a}.
```

**Surface.** No current flows through the oxide, so $`E_F`$ is flat throughout the substrate. Then

```math
E_i(0)-E_F=[E_i(\infty)-E_F]-[E_i(\infty)-E_i(0)]=q(\phi_f-\phi_s),
```

```math
\boxed{p(0)=n_ie^{(\phi_f-\phi_s)/\phi_t}=N_ae^{-\phi_s/\phi_t}},\qquad\boxed{n(0)=n_ie^{(\phi_s-\phi_f)/\phi_t}=\frac{n_i^2}{N_a}e^{\phi_s/\phi_t}}
```

These two expressions, with $`\phi_s`$ keeping its sign, describe every regime. Each decade of change in a surface density requires $`\phi_t\ln10\approx60`$ mV of band bending.

![The Two-Terminal MOS Structure: Definitions and the surface carrier densities.](../../figures/mos_capacitor_01.png)

## The eight surface regimes

**1. Flat band** ($`\phi_s=0`$): $`p(0)=N_a`$, $`n(0)=n_i^2/N_a`$. The surface is identical to the bulk; the gate voltage that produces this is the flat-band voltage $`V_{FB}`$.

**2. Accumulation** ($`\phi_s<0`$, bands bend up): $`p(0)=N_ae^{|\phi_s|/\phi_t}\gg N_a`$, $`n(0)\ll n(\infty)`$. A negative gate attracts majority holes into a thin, dense layer.

**3. Depletion** ($`0<\phi_s<\phi_f`$): $`p(0)=N_ae^{-\phi_s/\phi_t}\ll N_a`$, $`n(0)\gg n(\infty)`$ but still $`n(0)<p(0)`$. Holes are repelled, exposing ionised acceptors; the charge is the fixed depletion charge.

**4. Intrinsic** ($`\phi_s=\phi_f`$): $`E_i(0)=E_F`$, so $`p(0)=n(0)=n_i`$.

**5. Weak inversion** ($`\phi_f<\phi_s<2\phi_f`$): $`E_i(0)`$ lies below $`E_F`$, so $`n(0)>p(0)`$: the surface is inverted to n-type. Using $`n_i/N_a=e^{-\phi_f/\phi_t}`$, $`n(0)=\frac{n_i^2}{N_a}e^{\phi_s/\phi_t}`$ is still below $`N_a`$, so the depletion charge dominates.

**6. Onset of moderate inversion** ($`\phi_s=2\phi_f`$):

```math
n(0)=\frac{n_i^2}{N_a}e^{2\phi_f/\phi_t}=\frac{n_i^2}{N_a}\left(\frac{N_a}{n_i}\right)^2=N_a,\qquad p(0)=\frac{n_i^2}{N_a}.
```

The surface is as n-type as the bulk is p-type, the mirror image of the bulk; this is the classical threshold condition.

**7. Moderate inversion** ($`2\phi_f<\phi_s<2\phi_f+3\phi_t`$). Write $`n(0)=n_ie^{(\phi_s-\phi_f)/\phi_t}=[n_ie^{\phi_f/\phi_t}]\,e^{(\phi_s-2\phi_f)/\phi_t}`$:

```math
\boxed{n(0)=N_ae^{(\phi_s-2\phi_f)/\phi_t}}>N_a,\qquad p(0)=N_ae^{-\phi_s/\phi_t}\ll N_a.
```

**8. Strong inversion** ($`\phi_s\ge2\phi_f+3\phi_t`$): $`n(0)\ge N_ae^3\approx20N_a`$. A dense electron layer, the channel of a MOSFET, forms at the surface.

**Computed output.**

```
regime                       phi_s (V)  n(0) cm^-3  p(0) cm^-3  n(0)/N_a
1. flat band                    +0.000    1.00e+03    1.00e+17  1.00e-14
2. accumulation                 -0.150    3.02e+00    3.31e+19  3.02e-17
3. depletion                    +0.208    3.16e+06    3.16e+13  3.16e-11
4. intrinsic                    +0.417    1.00e+10    1.00e+10  1.00e-07
5. weak inversion               +0.625    3.16e+13    3.16e+06  3.16e-04
6. onset of moderate inv.       +0.833    1.00e+17    1.00e+03  1.00e+00
7. moderate inversion           +0.872    4.48e+17    2.23e+02  4.48e+00
8. strong inversion             +0.963    1.48e+19    6.74e+00  1.48e+02

e^3 = 20.09  (n(0) at the start of strong inversion is e^3 N_a)
```

## Exact electrostatics: the Poisson–Boltzmann first integral

### Derivation

Let $`\psi(y)`$ be the band bending at depth $`y`$ ($`\psi(0)=\phi_s`$, $`\psi(\infty)=0`$). Then $`p=N_ae^{-\psi/\phi_t}`$, $`n=\frac{n_i^2}{N_a}e^{\psi/\phi_t}`$, and with fully ionised acceptors Poisson's equation reads

```math
\frac{d^2\psi}{dy^2}=-\frac{\rho}{\varepsilon_s}=-\frac{q}{\varepsilon_s}\left[N_a\left(e^{-\psi/\phi_t}-1\right)-\frac{n_i^2}{N_a}\left(e^{\psi/\phi_t}-1\right)\right].
```

Multiply both sides by $`2\,d\psi/dy`$ and use $`\frac{d}{dy}\left(\frac{d\psi}{dy}\right)^2=2\frac{d\psi}{dy}\frac{d^2\psi}{dy^2}`$; integrate from the bulk (where $`\psi=0`$ and $`d\psi/dy=0`$) to a point $`\psi`$. With the field $`F=-d\psi/dy`$:

```math
F^2=\frac{2qN_a\phi_t}{\varepsilon_s}\left[\left(e^{-\psi/\phi_t}+\frac{\psi}{\phi_t}-1\right)+\frac{n_i^2}{N_a^2}\left(e^{\psi/\phi_t}-\frac{\psi}{\phi_t}-1\right)\right].
```

By Gauss's law the total semiconductor charge per unit area equals $`-\varepsilon_sF(0)`$:

```math
\boxed{Q_s=\mp\sqrt{2\varepsilon_sqN_a\phi_t}\sqrt{\left(e^{-\phi_s/\phi_t}+\frac{\phi_s}{\phi_t}-1\right)+\frac{n_i^2}{N_a^2}\left(e^{\phi_s/\phi_t}-\frac{\phi_s}{\phi_t}-1\right)}}
```

(negative for $`\phi_s>0`$). The first bracket is the hole/acceptor (bulk) contribution, the second the electrons.

### Limits

- **Accumulation** ($`\phi_s<0`$): $`e^{-\phi_s/\phi_t}`$ dominates, $`|Q_s|\propto e^{|\phi_s|/2\phi_t}`$.
- **Depletion** ($`\phi_t\ll\phi_s<2\phi_f`$): $`\phi_s/\phi_t`$ dominates, $`|Q_s|\approx\sqrt{2\varepsilon_sqN_a(\phi_s-\phi_t)}`$: the depletion-approximation result with a $`\phi_t`$ correction.
- **Inversion**: $`\frac{n_i^2}{N_a^2}e^{\phi_s/\phi_t}=e^{(\phi_s-2\phi_f)/\phi_t}`$ takes over beyond $`2\phi_f`$, $`|Q_s|\propto e^{\phi_s/2\phi_t}`$.
- **Flat band**: near $`\phi_s=0`$ the bracket is $`\approx\phi_s^2/\phi_t^2`$, so $`|Q_s|\approx\varepsilon_s\phi_s/L_D`$, with the Debye length $`L_D=\sqrt{\varepsilon_s\phi_t/qN_a}`$.

### Independent numerical check

We solve Poisson's equation directly as a boundary-value problem (Newton's method on a 0.05 nm grid, $`\psi(0)=\phi_s`$, $`\psi=0`$ deep in the substrate) and compare the surface field with the closed form.

**Computed output.**

```
 phi_s (V)  F(0) Newton (V/cm)  F(0) closed form  rel. diff
    -0.150          5.0829e+05        5.0920e+05    1.8e-03
     0.100          4.8065e+04        4.8065e+04    2.7e-08
     0.417          1.0995e+05        1.0995e+05    2.1e-08
     0.833          1.6055e+05        1.6055e+05    6.1e-06
     0.963          3.8394e+05        3.8426e+05    8.3e-04
```

**Computed output.**

```
phi_s = 0.833 V: Q_i/Q_b = 0.016
phi_s = 0.911 V: Q_i/Q_b = 0.260
phi_s = 0.963 V: Q_i/Q_b = 1.257
```

![The Two-Terminal MOS Structure: Independent numerical check.](../../figures/mos_capacitor_02.png)

The finite-difference solution reproduces the closed-form surface field in every regime, confirming the first integral. Note that at $`\phi_s=2\phi_f`$, where $`n(0)=N_a`$, the inversion charge is still only ~1.6% of the depletion charge: the electrons occupy a layer a few nanometres thick while the depletion charge extends ~100 nm. Inversion charge equals depletion charge only a few $`\phi_t`$ above $`2\phi_f`$, which is why the threshold is a gradual transition rather than a sharp event.

## Band diagrams

The first integral also gives the profile: $`dy=-d\psi/F(\psi)`$, so $`y(\psi)=\int_\psi^{\phi_s}d\psi'/F(\psi')`$. Inverting gives $`\psi(y)`$, and the bands follow from $`E_i(y)-E_F=q[\phi_f-\psi(y)]`$, $`E_c=E_i+E_g/2`$, $`E_v=E_i-E_g/2`$.

![The Two-Terminal MOS Structure: Band diagrams.](../../figures/mos_capacitor_03.png)

In accumulation the bands bend up over a few nanometres; in depletion and inversion they bend down over the depletion width (~100 nm here). Once $`E_i`$ crosses below $`E_F`$ at the surface the surface is inverted, and in strong inversion the conduction band at the surface lies close to $`E_F`$.

## Gate voltage, threshold and subthreshold behaviour

### The gate-voltage equation

The gate charge $`Q_G=-Q_s`$ sits across the oxide capacitance, dropping $`-Q_s/C_{ox}`$; the rest of the applied voltage bends the bands:

```math
\boxed{V_G=V_{FB}+\phi_s-\frac{Q_s(\phi_s)}{C_{ox}}}
```

### Threshold voltage

At the classical threshold $`\phi_s=2\phi_f`$ the charge is essentially the depletion charge $`Q_b=-\sqrt{2\varepsilon_sqN_a(2\phi_f)}`$:

```math
\boxed{V_t=V_{FB}+2\phi_f+\frac{\sqrt{2\varepsilon_sqN_a\,2\phi_f}}{C_{ox}}}
```

### Above threshold: pinning and the linear charge

In strong inversion $`|Q_i|\propto e^{\phi_s/2\phi_t}`$: each doubling of the inversion charge needs only $`2\phi_t\ln2\approx36`$ mV more band bending. The surface potential is therefore **pinned** near $`2\phi_f`$ plus a few $`\phi_t`$, and extra gate voltage drops across the oxide:

```math
|Q_i|\approx C_{ox}(V_G-V_t).
```

### Below threshold: the subthreshold slope

In weak inversion $`Q_i`$ is tiny and $`|Q_i|\propto n(0)\propto e^{\phi_s/\phi_t}`$. The gate voltage changes $`\phi_s`$ through a capacitive divider:

```math
\frac{dV_G}{d\phi_s}=1+\frac{C_d}{C_{ox}},\qquad C_d=\frac{dQ_b}{d\phi_s}=\frac{\varepsilon_s}{W_d}.
```

Hence the gate voltage needed per decade of inversion charge (or of drain current in a MOSFET) is

```math
\boxed{S=\frac{dV_G}{d\log_{10}|Q_i|}=\phi_t\ln10\left(1+\frac{C_d}{C_{ox}}\right)\ge60\text{ mV/decade at 300 K}}
```

The lower bound $`\phi_t\ln10`$ comes from Boltzmann statistics and cannot be beaten by any conventional MOSFET at room temperature. It is why the supply voltage (and hence power) of CMOS cannot be scaled down freely.

**Computed output.**

```
V_G = 1.5 V: phi_s = 0.959 V (= 2phi_f + 4.8 phi_t), Q_i exact / C_ox(V_G-V_t) = 0.672
V_G = 2.0 V: phi_s = 0.995 V (= 2phi_f + 6.3 phi_t), Q_i exact / C_ox(V_G-V_t) = 0.803
V_G = 2.5 V: phi_s = 1.016 V (= 2phi_f + 7.1 phi_t), Q_i exact / C_ox(V_G-V_t) = 0.853
V_G = 3.0 V: phi_s = 1.031 V (= 2phi_f + 7.7 phi_t), Q_i exact / C_ox(V_G-V_t) = 0.886
V_t = 1.074 V; subthreshold slope numerical 71.2 mV/dec, formula 69.5 mV/dec, floor phi_t ln10 = 59.5 mV/dec
linear fit of |Q_i| for 2-3 V: slope = 0.959 C_ox, extrapolated threshold = 1.226 V (classical V_t = 1.074 V)
```

![The Two-Terminal MOS Structure: Below threshold: the subthreshold slope.](../../figures/mos_capacitor_04.png)

Above threshold the exact charge rises with slope close to $`C_{ox}`$ (slightly less, because $`\phi_s`$ keeps creeping up), but it extrapolates to zero about 0.15 V above the classical $`V_t`$. The classical definition at $`\phi_s=2\phi_f`$ marks where $`n(0)=N_a`$, when the inversion charge is still only ~2% of the depletion charge; the effective (extrapolated) threshold, used when $`V_t`$ is measured on real transistors, corresponds to $`\phi_s\approx2\phi_f+`$ several $`\phi_t`$. This is one reason the strong-inversion boundary in the notes is placed above $`2\phi_f`$.

### Threshold-voltage design

With a realistic n$`^+`$ polysilicon gate on p-Si, $`V_{FB}=\phi_{ms}\approx-(E_g/2q+\phi_f)`$ (the gate Fermi level sits at $`E_c`$). The threshold then depends on substrate doping and oxide thickness as below. Thinner oxides make $`V_t`$ less sensitive to doping, and the subthreshold slope approaches the 60 mV/decade floor as $`C_{ox}\gg C_d`$.

**Computed output.**

```
n+ poly on 1e17 p-Si: V_FB = -0.977 V, V_t(5 nm) = 0.098 V
```

![The Two-Terminal MOS Structure: Threshold-voltage design.](../../figures/mos_capacitor_05.png)

## C–V characteristics and parameter extraction

### Derivation

A small change of gate voltage divides between the oxide and the semiconductor, which act as two capacitors in series:

```math
\frac{1}{C}=\frac{1}{C_{ox}}+\frac{1}{C_s},\qquad C_s=-\frac{dQ_s}{d\phi_s}.
```

- **Accumulation**: $`C_s`$ is very large (charge in a thin layer), so $`C\to C_{ox}`$.
- **Flat band**: from Section 4.2, $`C_s=\varepsilon_s/L_D`$, so $`C_{FB}=\left(\frac1{C_{ox}}+\frac{L_D}{\varepsilon_s}\right)^{-1}`$.
- **Depletion**: $`C_s=\varepsilon_s/W_d`$ falls as the depletion width grows.
- **Inversion, low frequency**: inversion electrons follow the signal, $`C_s`$ grows exponentially and $`C\to C_{ox}`$ again.
- **Inversion, high frequency**: the inversion electrons come from slow thermal generation and cannot follow; the depletion width stays at its maximum $`W_{max}=\sqrt{2\varepsilon_s(2\phi_f+3\phi_t)/qN_a}`$ and $`C_{min}=\left(\frac1{C_{ox}}+\frac{W_{max}}{\varepsilon_s}\right)^{-1}`$.

**Computed output.**

```
C_FB/C_ox = 0.537 (numerical at V_FB: 0.537); C_min/C_ox = 0.121; W_max = 109 nm; L_D = 12.9 nm
```

![The Two-Terminal MOS Structure: Derivation.](../../figures/mos_capacitor_06.png)

### Extracting device parameters from a C–V measurement

From a high-frequency C–V curve one can recover:

1. **Oxide thickness** from the accumulation capacitance: $`t_{ox}=\varepsilon_{ox}/C_{max}`$ (strictly $`C_{max}<C_{ox}`$ slightly; we use deep accumulation).
2. **Substrate doping** from the minimum capacitance: $`W_{max}=\varepsilon_s(1/C_{min}-1/C_{ox})`$ and $`W_{max}=\sqrt{2\varepsilon_s(2\phi_f+3\phi_t)/qN_a}`$ with $`\phi_f=\phi_t\ln(N_a/n_i)`$, solved iteratively for $`N_a`$.
3. **Flat-band voltage** as the gate voltage where $`C=C_{FB}`$ computed from the extracted $`t_{ox}`$ and $`N_a`$.

We generate a "measured" curve for an unknown device ($`t_{ox}=7`$ nm, $`N_a=3\times10^{16}`$ cm$`^{-3}`$, $`V_{FB}=-0.85`$ V) with 0.3% noise and extract the three parameters.

**Computed output.**

```
 parameter       true  extracted
 t_ox (nm)       7.00       7.20
       N_a   3.00e+16   3.02e+16
  V_FB (V)     -0.850     -0.846
```

![The Two-Terminal MOS Structure: Extracting device parameters from a C–V measurement.](../../figures/mos_capacitor_07.png)

The three parameters are recovered within a few per cent (oxide thickness is slightly overestimated because even deep accumulation does not quite reach $`C_{ox}`$; production extraction corrects for this and for quantum-mechanical effects in thin oxides). Shifts of $`V_{FB}`$ between measurements reveal oxide charge, which is how gate-oxide quality is monitored in a fab.

## Corrections to the handwritten notes

| Item | Notes | Correct |
|---|---|---|
| Accumulation | $`p(0)=N_ae^{+\phi_s/\phi_t}`$ ($`\phi`$ $`_s`$ used as a magnitude) | with $`\phi_s=[E_i(\infty)-E_i(0)]/q`$, accumulation is $`\phi_s<0`$ and the single formula $`p(0)=N_ae^{-\phi_s/\phi_t}`$ applies everywhere |
| Title of regime 6 | "onset of moderation inversion" | moderate inversion |
| Strong-inversion boundary | $`2\phi_f+3\phi_t`$ | a convention: many texts define threshold/strong inversion at $`\phi_s=2\phi_f`$; others use $`2\phi_f+6\phi_t`$. At $`2\phi_f`$ the inversion charge is still only ~2% of the depletion charge (Section 4) |
| $`n(0)=N_ae^3`$ | "= 20 N$`_a`$" | $`e^3=20.1`$ ✓ |
| Scope | densities vs $`\phi_s`$ only | the gate-voltage relation $`V_G=V_{FB}+\phi_s-Q_s/C_{ox}`$ links $`\phi_s`$ to what is applied; added in Section 6 |

## Conclusions

1. **One pair of formulas**, $`p(0)=N_ae^{-\phi_s/\phi_t}`$ and $`n(0)=\frac{n_i^2}{N_a}e^{\phi_s/\phi_t}`$, generates all eight regimes; the key landmarks are $`\phi_s=\phi_f`$ ($`n=p=n_i`$) and $`\phi_s=2\phi_f`$ ($`n(0)=N_a`$).
2. **Exact charge.** The first integral of the Poisson–Boltzmann equation gives $`Q_s(\phi_s)`$, confirmed by a finite-difference solution; it is exponential in accumulation, $`\propto\sqrt{\phi_s}`$ in depletion and exponential in inversion. At $`2\phi_f`$ the inversion charge is only 1.6% of the depletion charge.
3. **Gate control.** $`V_G=V_{FB}+\phi_s-Q_s/C_{ox}`$ gives $`V_t=V_{FB}+2\phi_f+\sqrt{4\varepsilon_sqN_a\phi_f}/C_{ox}`$ (1.07 V here with $`V_{FB}=0`$). Above threshold $`\phi_s`$ is pinned and $`|Q_i|\approx C_{ox}(V_G-V_t)`$; below threshold $`Q_i`$ falls by a decade per $`S=\phi_t\ln10(1+C_d/C_{ox})`$ $`\approx`$ 70 mV, never below 60 mV at room temperature.
4. **C–V.** Series oxide and semiconductor capacitances give the characteristic accumulation–depletion–inversion curve, with $`C_{FB}`$ set by the Debye length and $`C_{min}`$ by the maximum depletion width. A measured curve yields $`t_{ox}`$, $`N_a`$ and $`V_{FB}`$.

**Possible extensions:** interface traps (stretch-out of C–V, degraded subthreshold slope); oxide charge and $`V_{FB}`$ shift; poly-gate depletion and quantum confinement of the inversion layer; body effect on $`V_t`$ in the four-terminal MOSFET; the full MOSFET I–V from the inversion charge.
