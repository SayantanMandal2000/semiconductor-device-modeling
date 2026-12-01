# Homojunction Electrostatics: Built-in Potential, Depletion Region, Capacitance, One-Sided and p–i–n Junctions

**Abstract.** The p–n junction is the building block of diodes, bipolar and MOS transistors, solar cells and photodetectors. We derive its equilibrium and biased electrostatics from the results of the previous notebooks: Fermi-level invariance fixes the built-in potential $`\phi_{bi}=\phi_t\ln(N_aN_d/n_i^2)`$, and bias adds directly to it. Within the depletion approximation, charge neutrality and Poisson's equation give the triangular field, the parabolic potential, the depletion width $`W=\sqrt{(2\varepsilon\phi_{max}/q)(1/N_a+1/N_d)}`$ and the parallel-plate capacitance $`C=\varepsilon/W`$. Every result is tested against an exact numerical solution of the nonlinear Poisson–Boltzmann equation; the comparison quantifies the error of the depletion approximation and confirms the known $`2kT/q`$ correction from the carrier tails. We show how capacitance–voltage measurements recover a non-uniform doping profile, derive the one-sided junction (including the correction needed when the heavy side is not degenerate), and derive the p–i–n structure, whose wider depletion region lowers both capacitance and peak field. As an application to optical communication, we compute the bandwidth of a p–i–n photodiode versus i-layer thickness and find the optimum set by the trade-off between transit time and RC time. Finally we answer the four conceptual questions posed in the notes.

**Builds on:** Fermi-level invariance and Gauss's law (carrier-transport notebook), carrier densities and $`n_i`$ (extrinsic-semiconductor notebook).

## Setup and an exact Poisson solver

To test the depletion approximation we need an exact reference. In equilibrium the electrostatic potential $`\psi(x)`$ (measured from $`E_i`$, with $`E_F=0`$) determines the carrier densities through Boltzmann statistics, $`n=n_ie^{\psi/\phi_t}`$ and $`p=n_ie^{-\psi/\phi_t}`$, and Poisson's equation closes the system:

```math
\frac{d^2\psi}{dx^2}=-\frac{\rho}{\varepsilon_{Si}}=\frac{q}{\varepsilon_{Si}}\left(n-p-N_d^++N_a^-\right).
```

This is the **Poisson–Boltzmann equation**: nonlinear because $`n`$ and $`p`$ depend exponentially on $`\psi`$. Under reverse bias $`V`$ (n side positive) we use the standard approximation that the quasi-Fermi levels are flat across the depletion region, $`F_p=0`$ and $`F_n=-qV`$, so $`n=n_ie^{(\psi-V)/\phi_t}`$. Far from the junction the material is neutral, which fixes the boundary values.

The equation is solved on a uniform grid (1 nm spacing, well below the 41 nm Debye length) by **Newton's method**: linearise about the current guess, solve the tridiagonal system for the correction, repeat until the correction is below $`10^{-9}`$ V.

**Computed output.**

```
kT/q = 25.85 mV, n_i = 1.45e+10 cm^-3, eps_Si = 1.036e-12 F/cm
```

## Bands before and after contact: the built-in potential

### Reference energies

All band diagrams are drawn against the **vacuum level** $`E=0`$, the energy of an electron at rest just outside the material.

- **Work function** $`q\Phi`$: from $`E_F`$ to the vacuum level; depends on doping in a semiconductor.
- **Electron affinity** $`q\chi`$: from $`E_c`$ to the vacuum level; a material constant (4.05 eV for Si).

When two materials touch, electrons flow from the one with the higher $`E_F`$ (smaller work function) to the other until **$`E_F`$ is constant** throughout (Fermi-level invariance). The transferred charge sets up a field, so the vacuum level and the bands bend by the original work-function difference. The MOS sketch in the notes is the general case; the homojunction is the simplest.

### Homojunctions and heterojunctions (band offsets)

In a **homojunction** both sides are the same material, so $`\chi`$ and $`E_g`$ are equal and the bands bend smoothly without steps. In a **heterojunction** of two materials, Anderson's rule aligns the vacuum levels, giving conduction- and valence-band **offsets**

```math
\Delta E_c=q(\chi_1-\chi_2),\qquad\Delta E_v=(q\chi_2+E_{g2})-(q\chi_1+E_{g1}).
```

These steps confine carriers in quantum-well lasers and HEMTs.

### Derivation of the built-in potential

Before contact, assuming full ionisation and $`N\gg n_i`$:

```math
N_a\approx p=n_ie^{(E_{ip}-E_{fp})/kT},\qquad N_d\approx n=n_ie^{(E_{fn}-E_{in})/kT}.
```

Multiplying:

```math
N_aN_d=n_i^2\,e^{(E_{ip}-E_{in})/kT}\,e^{(E_{fn}-E_{fp})/kT}.
```

After contact, in equilibrium, $`E_{fn}=E_{fp}`$, so the second factor is 1. The difference $`E_{ip}-E_{in}`$ is the total band bending $`q\phi_{bi}`$:

```math
\frac{N_aN_d}{n_i^2}=e^{q\phi_{bi}/kT}\quad\Longrightarrow\quad\boxed{\phi_{bi}=\phi_t\ln\frac{N_aN_d}{n_i^2}}
```

The built-in potential equals the difference between the two Fermi levels (work functions) before contact.

**Computed output.**

```
N_a = N_d = 1e16: E_i - E_F (p side) = 0.348 eV, E_F - E_i (n side) = 0.348 eV
work functions: p-Si 4.958 eV, n-Si 4.262 eV -> difference 0.695 eV
phi_bi = phi_t ln(NaNd/ni^2) = 0.695 V

 N_a = N_d  phi_bi (V)  phi_bi / (Eg/q)
     1e+14       0.457             0.41
     1e+15       0.576             0.51
     1e+16       0.695             0.62
     1e+17       0.814             0.73
     1e+18       0.933             0.83
```

![Homojunction Electrostatics: Derivation of the built-in potential.](../../figures/homojunction_electrostatics_01.png)

$`\phi_{bi}`$ grows only logarithmically with doping and stays below $`E_g/q`$; it approaches the gap only for degenerate doping, where $`E_F`$ enters the bands. It cannot be measured with a voltmeter: in a closed circuit the contact potentials at the metal–semiconductor contacts cancel it exactly, otherwise a diode at rest could deliver power.

## The junction under bias

Apply $`+V`$ to the n side with the p side grounded (the notes' convention). A positive potential lowers all n-side electron energies by $`qV`$: $`E'_{fn}=E_{fn}-qV`$, $`E'_{in}=E_{in}-qV`$, so

```math
E_{fp}-E'_{fn}=qV.
```

The doping is unchanged, so repeating the product with the shifted levels,

```math
\frac{N_aN_d}{n_i^2}=e^{(E_{ip}-E'_{in})/kT}\,e^{(E'_{fn}-E_{fp})/kT}=e^{(E_{ip}-E'_{in})/kT}\,e^{-V/\phi_t}.
```

The left side is still $`e^{\phi_{bi}/\phi_t}`$. Defining the new total band bending $`E_{ip}-E'_{in}=q\phi_{max}`$:

```math
e^{\phi_{bi}/\phi_t}=e^{\phi_{max}/\phi_t}e^{-V/\phi_t}\quad\Longrightarrow\quad\boxed{\phi_{max}=\phi_{bi}+V}
```

$`\phi_{max}`$, the **contact potential** in the notes, is the total potential drop across the junction. With $`V>0`$ (n side positive) the barrier grows and the depletion region widens: **reverse bias**. Forward bias is $`V<0`$ in this convention (most textbooks write $`\phi_{bi}-V_a`$ with $`V_a>0`$ forward). Note that $`\phi_t\ln(N_aN_d/n_i^2)`$ is $`\phi_{bi}`$ alone, not $`\phi_{bi}+V`$.

Physically (the cross-section sketches in the notes): raising the n side pulls electrons and holes further from the junction, uncovering more ionised dopants, so $`W'_{dep}>W_{dep}`$.

## Junction electrostatics in the depletion approximation

### Assumptions

1. **Abrupt (step) junction**: uniform $`N_a`$ for $`x<0`$, $`N_d`$ for $`x>0`$.
2. **Shallow, fully ionised dopants.**
3. **Depletion approximation**: no mobile carriers in $`-x_p<x<x_n`$; exact neutrality outside. Section 8 shows why this works.

The charge density is $`\rho=-qN_a`$ on $`(-x_p,0)`$ and $`+qN_d`$ on $`(0,x_n)`$.

### Charge neutrality

The total charge per unit area must vanish:

```math
-qN_ax_p+qN_dx_n=0\quad\Longrightarrow\quad\boxed{N_ax_p=N_dx_n}
```

The two charge rectangles have equal area; the lightly doped side has the wider depletion region.

### Electric field

Gauss's law in 1D: $`dF/dx=\rho/\varepsilon_{Si}`$. Integrating from each depletion edge, where $`F=0`$:

```math
F(x)=-\frac{qN_a}{\varepsilon_{Si}}(x+x_p)\quad(-x_p<x<0),\qquad F(x)=\frac{qN_d}{\varepsilon_{Si}}(x-x_n)\quad(0<x<x_n).
```

They meet at $`x=0`$, which reproduces charge neutrality, at the peak magnitude

```math
\boxed{F_{max}=\frac{qN_ax_p}{\varepsilon_{Si}}=\frac{qN_dx_n}{\varepsilon_{Si}}}
```

### Potential

With $`d\phi=-F\,dx`$ and $`\phi=0`$ in the neutral p region:

```math
\phi(0)=\frac{qN_a}{\varepsilon_{Si}}\int_{-x_p}^0(x+x_p)\,dx=\frac{qN_a}{\varepsilon_{Si}}\left[\frac{x^2}{2}+x_px\right]_{-x_p}^0=\frac{qN_ax_p^2}{2\varepsilon_{Si}},
```

```math
\phi_{max}-\phi(0)=\frac{qN_d}{\varepsilon_{Si}}\int_0^{x_n}(x_n-x)\,dx=\frac{qN_dx_n^2}{2\varepsilon_{Si}},
```

```math
\boxed{\phi_{max}=\frac{q}{2\varepsilon_{Si}}\left(N_ax_p^2+N_dx_n^2\right)}
```

Two parabolas joined at the junction: a linear field integrates to a quadratic potential. Geometrically, $`\phi_{max}`$ is the area of the field triangle, $`\tfrac12F_{max}W_{dep}`$.

### Depletion width

With $`W_{dep}=x_p+x_n`$ and neutrality,

```math
x_n=\frac{N_aW_{dep}}{N_a+N_d},\qquad x_p=\frac{N_dW_{dep}}{N_a+N_d}.
```

Substituting into $`\phi_{max}`$:

```math
\phi_{max}=\frac{q}{2\varepsilon_{Si}}\frac{N_aN_d^2+N_dN_a^2}{(N_a+N_d)^2}W_{dep}^2=\frac{qN_aN_dW_{dep}^2}{2\varepsilon_{Si}(N_a+N_d)},
```

```math
\boxed{W_{dep}=\sqrt{\frac{2\varepsilon_{Si}\phi_{max}}{q}\left(\frac1{N_a}+\frac1{N_d}\right)}}
```

### Comparison with the exact solution

**Computed output.**

```
 V (rev)   W (um)  phi drop exact  Fmax exact  Fmax depl.  Fmax depl. (phi-2kT/q)
       0    0.424          0.6951       31.47       32.79                   31.54
       2    0.835          2.6951       63.86       64.56                   63.94
       5    1.214          5.6951       93.35       93.85                   93.42
```

![Homojunction Electrostatics: Comparison with the exact solution.](../../figures/homojunction_electrostatics_02.png)

The exact solution reproduces the total drop $`\phi_{bi}+V`$ exactly and agrees closely with the depletion approximation in shape. Two systematic differences appear:

- **Soft edges.** The charge does not switch on abruptly at $`-x_p`$ and $`x_n`$; it rises over a few Debye lengths (Section 8).
- **Peak field.** The exact $`F_{max}`$ is slightly lower (4% at zero bias, under 1% at 5 V reverse). The mobile carriers in the edge tails carry part of the potential drop, about $`kT/q`$ on each side. The well-known refinement replaces $`\phi_{max}`$ by $`\phi_{max}-2kT/q`$ in the depletion formulas; the last column shows it brings the depletion estimate to within a fraction of a per cent of the exact value.

For $`N_a=N_d=10^{16}`$ cm$`^{-3}`$ at zero bias, $`W_{dep}=0.424`$ $`\mu`$m and $`F_{max}\approx33`$ kV/cm, well below silicon's breakdown field (~300 kV/cm).

## Depletion capacitance and C–V profiling

### Derivation

The charge on each side of the depletion region, per unit area, is

```math
|Q_{dep}|=qN_ax_p=qN_dx_n=\frac{qW_{dep}}{\frac1{N_a}+\frac1{N_d}}=\sqrt{\frac{2\varepsilon_{Si}q\,\phi_{max}}{\frac1{N_a}+\frac1{N_d}}},\qquad\phi_{max}=\phi_{bi}+V.
```

The small-signal capacitance is $`C=d|Q_{dep}|/dV`$, with $`d\phi_{max}/dV=1`$ and $`d\sqrt\phi/d\phi=1/(2\sqrt\phi)`$:

```math
C_{dep}=\sqrt{\frac{2\varepsilon_{Si}q}{\frac1{N_a}+\frac1{N_d}}}\cdot\frac{1}{2\sqrt{\phi_{max}}}=\frac{\varepsilon_{Si}}{\sqrt{\frac{2\varepsilon_{Si}\phi_{max}}{q}\left(\frac1{N_a}+\frac1{N_d}\right)}}\quad\Longrightarrow\quad\boxed{C_{dep}=\frac{\varepsilon_{Si}}{W_{dep}}}
```

Although the charge is spread over the whole depletion region, a change of voltage adds or removes charge **only at the edges**, which move. The junction therefore behaves exactly like a parallel-plate capacitor of plate separation $`W_{dep}`$. Because $`W`$ depends on $`V`$, it is a voltage-controlled capacitor: a **varactor**, used for tuning in VCOs and RF filters.

### Measuring doping from capacitance

For a one-sided junction (Section 6) $`C=\sqrt{q\varepsilon N/[2(\phi_{bi}+V)]}`$, so

```math
\frac{1}{C^2}=\frac{2(\phi_{bi}+V)}{q\varepsilon_{Si}N}.
```

A plot of $`1/C^2`$ against $`V`$ is a straight line: the slope gives $`N`$, the intercept gives $`\phi_{bi}`$. More generally, if the doping varies with depth, each bias probes the doping at the depletion edge $`W=\varepsilon/C`$:

```math
\boxed{N(W)=\frac{2}{q\varepsilon_{Si}}\left[\frac{d(1/C^2)}{dV}\right]^{-1}}
```

This **C–V profiling** is a standard way to measure doping profiles in a fab. We test it on (a) a uniform junction with measurement noise and (b) a non-uniform, retrograde doping profile, computing $`C(V)`$ from the electrostatics and then extracting $`N(x)`$.

**Computed output.**

```
uniform n+p: N_a extracted 2.996e+15 (true 3.0e+15), phi_bi extracted 0.847 V (true 0.843)
non-uniform profile: depths probed 0.66-1.80 um; median error 0.00%
```

![Homojunction Electrostatics: Measuring doping from capacitance.](../../figures/homojunction_electrostatics_03.png)

The uniform case returns the doping and built-in potential from a noisy measurement. For the non-uniform profile, sweeping the bias moves the depletion edge through the material, and the local slope of $`1/C^2`$ maps out $`N(x)`$ over the depths reached (here 0.66–1.8 $`\mu`$m; shallower depths need forward bias, deeper ones higher reverse bias). The agreement is exact here by construction, because $`C(V)`$ was generated with the same depletion model used to invert it; it demonstrates the method rather than its accuracy. In a real measurement the extracted profile is blurred over a few Debye lengths, which limits the depth resolution of the technique.

## One-sided junctions

### Derivation

From $`x_p=W/(N_a/N_d+1)`$ and $`x_n=W/(1+N_d/N_a)`$: when $`N_d\gg N_a`$ (an n$`^+`$p junction), $`x_p\to W`$ and $`x_n\to0`$. The whole depletion region lies on the lightly doped side, and since $`1/N_d\ll1/N_a`$,

```math
\boxed{W_{dep}=\sqrt{\frac{2\varepsilon_{Si}\phi_{max}}{qN_a}}},\qquad\boxed{C_{dep}=\sqrt{\frac{\varepsilon_{Si}qN_a}{2\phi_{max}}}}
```

### Contact potential

If the n$`^+`$ side is degenerate, $`E_F\approx E_c`$, which lies $`E_g/2`$ above $`E_i`$; on the p side $`E_F`$ lies $`q\phi_{fp}=kT\ln(N_a/n_i)`$ below $`E_i`$. The total band bending is then

```math
\phi_{max}=\frac{E_g}{2q}+\phi_t\ln\frac{N_a}{n_i}+V.
```

If the n$`^+`$ side is heavily doped but **not** degenerate, $`E_F`$ lies $`kT\ln(N_c/N_d)`$ below $`E_c`$, and the exact form

```math
\phi_{max}=\frac{E_g}{2q}-\phi_t\ln\frac{N_c}{N_d}+\phi_t\ln\frac{N_a}{n_i}+V
```

is needed; it reduces to the notes' expression when $`N_d\to N_c`$.

**Computed output.**

```
     N_d  phi_bi exact (V)  notes Eg/2q + phi_fp  with ln(Nc/Nd) term   x_n/W
   1e+17             0.755                 0.908                0.762   0.091
   1e+18             0.814                 0.908                0.821   0.010
   1e+19             0.874                 0.908                0.881   0.001

n+p 1e18/1e16: x_p = 0.323 um, x_n = 3.2 nm (1.0% of W)
```

![Homojunction Electrostatics: Contact potential.](../../figures/homojunction_electrostatics_04.png)

**Conclusion (the blank in the notes).** In a one-sided junction the depletion width, capacitance and breakdown voltage are set by the **lightly doped side alone**; the heavily doped side acts almost like a metal. This is the structure of MOSFET source/drain junctions (depletion extends into the body), of the n$`^+`$p emitter–base junction of an n–p–n BJT (heavy emitter doping makes electron injection dominate, giving high current gain), and the basis of C–V doping measurements. The notes' contact-potential formula assumes a degenerate heavy side; at $`N_d=10^{18}`$ cm$`^{-3}`$ it overestimates $`\phi_{bi}`$ by about 90 mV, and including the $`\phi_t\ln(N_c/N_d)`$ term removes most of the error.

## p–i–n junctions and photodiode bandwidth

### Derivation

Insert an undoped (intrinsic) layer $`0<x<d`$, assumed fully depleted and free of charge. Then:

| Region | Range | $`dF/dx`$ | Field |
|---|---|---|---|
| ① | $`-x_p<x<0`$ | $`-qN_a/\varepsilon`$ | $`-\frac{qN_a}{\varepsilon}(x+x_p)`$ |
| ② | $`0<x<d`$ | $`0`$ | constant $`=-F'_{max}`$ |
| ③ | $`d<x<x_n`$ | $`+qN_d/\varepsilon`$ | $`\frac{qN_d}{\varepsilon}(x-x_n)`$ |

Continuity of $`F`$ at both interfaces gives

```math
F'_{max}=\frac{qN_ax_p}{\varepsilon_{Si}}=\frac{qN_d(x_n-d)}{\varepsilon_{Si}}\quad\Longrightarrow\quad N_ax_p=N_d(x_n-d).
```

The potential drops are

```math
\phi(0)=\frac{qN_ax_p^2}{2\varepsilon},\qquad\phi(d)-\phi(0)=F'_{max}d\ \ (\text{linear}),\qquad\phi_{max}-\phi(d)=\frac{qN_d(x_n-d)^2}{2\varepsilon}.
```

With $`W'=x_n+x_p=x_p(1+N_a/N_d)+d`$ and neutrality, the sum is

```math
\phi_{max}=\frac{F'_{max}}{2}(W'-d)+F'_{max}d=\boxed{\frac{F'_{max}}{2}(W'+d)},
```

the area of the trapezoidal field profile. From $`F'_{max}=qN_ax_p/\varepsilon`$, $`W'-d=\frac{\varepsilon F'_{max}}{q}\left(\frac1{N_a}+\frac1{N_d}\right)`$; substituting $`F'_{max}=2\phi_{max}/(W'+d)`$:

```math
(W'-d)(W'+d)=\frac{2\varepsilon\phi_{max}}{q}\left(\frac1{N_a}+\frac1{N_d}\right)=W_{dep}^2\quad\Longrightarrow\quad\boxed{W'=\sqrt{W_{dep}^2+d^2}}
```

where $`W_{dep}`$ is the width without the i-layer. Hence

```math
\boxed{\frac{C'}{C}=\frac{1}{\sqrt{1+(d/W_{dep})^2}}},\qquad\frac{F'_{max}}{F_{max}}=\frac{2\phi_{max}/(W'+d)}{2\phi_{max}/W_{dep}}=\frac{W_{dep}(W'-d)}{W'^2-d^2}=\boxed{\sqrt{1+\left(\frac{d}{W_{dep}}\right)^2}-\frac{d}{W_{dep}}}
```

**Computed output.**

```
 d (um)  W formula (um)  F_max formula  F_max exact  C ratio
      0           0.424          32.79        31.48    1.000
   0.25           0.492          18.73        17.68    0.861
    0.5           0.656          12.03        11.48    0.647
    1.0           1.086           6.66         7.43    0.390
    1.5           1.559           4.54         6.32    0.272
photodiode 20x20 um^2: optimum i-layer 0.75 um, bandwidth 41.5 GHz
photodiode 50x50 um^2: optimum i-layer 1.94 um, bandwidth 16.6 GHz
photodiode 100x100 um^2: optimum i-layer 3.82 um, bandwidth 8.3 GHz
```

![Homojunction Electrostatics: Derivation.](../../figures/homojunction_electrostatics_05.png)

**Validity.** In equilibrium the formulas are accurate for thin i-layers ($`d\lesssim W_{dep}`$) but increasingly underestimate the exact peak field for thicker ones (10% at $`d=1`$ $`\mu`$m, 28% at 1.5 $`\mu`$m). The cause is carrier spill-over: in equilibrium mobile carriers diffuse from the doped regions into the undoped layer (whose Debye length is tens of micrometres), so it is not charge-free. Under reverse bias, the operating condition of a photodiode, the spill-over is swept out and the formulas become accurate; the next cell checks this.

**Computed output.**

```
reverse V  d (um)  F_max formula (kV/cm)  F_max exact   error
        0     0.5                  12.03        11.49    4.7%
        0     1.0                   6.66         7.43  -10.4%
        0     1.5                   4.54         6.33  -28.2%
        5     0.5                  62.84        62.46    0.6%
        5     1.0                  44.28        43.95    0.7%
        5     1.5                  33.21        32.95    0.8%
       10     0.5                  95.63        95.36    0.3%
       10     1.0                  72.74        72.47    0.4%
       10     1.5                  57.20        56.98    0.4%
```

Under 5–10 V reverse bias the p–i–n formulas agree with the exact solution to better than 1% for all i-layer thicknesses.

**Significance.** The i-layer spreads the same voltage over a wider region with a flat field:

1. **Lower capacitance** (by $`1/\sqrt{1+(d/W)^2}`$): faster circuits.
2. **Lower peak field** (5$`\times`$ for $`d=1`$ $`\mu`$m here): higher breakdown voltage, used in power diodes and RF switches.
3. **A wide, high-field absorption region**: photogenerated carriers are collected quickly by drift rather than slow diffusion. This is why the **p–i–n photodiode is the standard receiver in optical communication**. Figure 7.5c shows its design trade-off: a thin i-layer has a short transit time but a large capacitance; a thick one the reverse. The optimum thickness shrinks with device area. (The model uses $`v_{sat}=10^7`$ cm/s and a 50 $`\Omega`$ load; real designs also trade bandwidth against responsivity, since a thinner layer absorbs less light, especially for Si at long wavelengths. This is one reason InGaAs is used at 1550 nm.)

## Debye length versus depletion width, and the four questions

### Two length scales

The **Debye length** $`L_D=\sqrt{\varepsilon kT/(q^2N)}`$ is the distance over which mobile carriers screen a **small** charge disturbance in neutral material. The **depletion width** is the distance over which a **large** potential ($`\phi_{bi}\gg kT/q`$) pushes carriers out. For a symmetric junction,

```math
\frac{W_{dep}}{L_D}=\sqrt{\frac{\frac{2\varepsilon\phi_{max}}{q}\cdot\frac{2}{N}}{\frac{\varepsilon\phi_t}{qN}}}=2\sqrt{\frac{\phi_{max}}{\phi_t}}.
```

**Computed output.**

```
N = 1e16: W = 0.424 um, L_D = 40.9 nm, W/L_D = 10.4
```

![Homojunction Electrostatics: Two length scales.](../../figures/homojunction_electrostatics_06.png)

### Answers to the questions in the notes

**Q1. Difference between contact and built-in potentials?** $`\phi_{bi}=\phi_t\ln(N_aN_d/n_i^2)`$ is the equilibrium band bending, fixed by the doping (the original Fermi-level difference). The contact potential $`\phi_{max}=\phi_{bi}+V`$ is the actual total drop at any bias; it equals $`\phi_{bi}`$ only at $`V=0`$, and it is $`\phi_{max}`$ that sets $`W`$, $`C`$ and $`F_{max}`$.

**Q2. Why is the depletion region also called the space-charge region?** Both names describe it: it is *depleted* of mobile carriers (swept out by the built-in field), and what remains is an uncompensated *space charge* of ionised dopants, $`-qN_a`$ and $`+qN_d`$, which creates the field and the band bending.

**Q3. What charges are present in each region?**

| Region | Mobile | Fixed | Net |
|---|---|---|---|
| neutral p | holes $`\approx N_a`$ (+ tiny $`n_{p0}=n_i^2/N_a`$) | B$`^-`$ | 0 |
| depleted p | $`\approx`$ none | B$`^-`$ | $`-qN_a`$ |
| depleted n | $`\approx`$ none | P$`^+`$ | $`+qN_d`$ |
| neutral n | electrons $`\approx N_d`$ (+ tiny $`p_{n0}`$) | P$`^+`$ | 0 |

**Q4. Debye length vs depletion width; why $`W\gg L_D`$?** $`L_D`$ (41 nm at $`10^{16}`$ cm$`^{-3}`$) is the screening length for small perturbations; $`W`$ (424 nm) is the extent of carrier removal by the large built-in potential. Their ratio $`2\sqrt{\phi_{max}/\phi_t}\approx10`$ is large because $`\phi_{bi}\approx27\,kT/q`$. The transition from depleted to neutral occupies only a few $`L_D`$ (Figure 7.6c), thin compared with $`W`$, which is exactly what justifies the depletion approximation. It degrades near flat-band (strong forward bias), where $`\phi_{max}`$ becomes comparable to $`kT/q`$.

## Corrections to the handwritten notes

| Item | Notes | Correct |
|---|---|---|
| Depletion width for $`N_a=N_d=10^{16}`$ | 42.5 $`\mu`$m | **0.425 $`\mu`$m** (4.25$`\times`$10$`^{-5}`$ cm); confirmed by the exact solution (0.424 $`\mu`$m) and consistent with $`W/L_D\approx10`$ |
| Bias result | $`\phi_{max}=\phi_{bi}+V=\phi_t\ln(N_aN_d/n_i^2)`$; intermediate $`N_aN_d/n_i^2=e^{(\phi_{bi}+V)/\phi_t}`$ | $`\phi_{max}=\phi_{bi}+V`$, with $`\phi_{bi}=\phi_t\ln(N_aN_d/n_i^2)`$; $`N_aN_d/n_i^2`$ is fixed by doping and cannot depend on $`V`$ |
| Sign | $`E_{fp}-E'_{fn}=(-q)(+V)=-qV`$ | with $`+V`$ on the n side the n-side levels drop: $`E_{fp}-E'_{fn}=+qV`$ |
| Convention | $`+V`$ on n side | this is reverse bias; textbooks often write $`\phi_{bi}-V_a`$ with $`V_a>0`$ forward |
| One-sided contact potential | $`\frac{E_g}{2q}+\phi_t\ln\frac{N_a}{n_i}+V`$ | exact only for a degenerate n$`^+`$ side; otherwise subtract $`\phi_t\ln(N_c/N_d)`$ (~90 mV at $`10^{18}`$) |
| p–i–n | i-layer charge-free | approximate in equilibrium (carrier spill-over: 10–30% error for $`d\gtrsim2W`$); accurate (<1%) under reverse bias |
| One-sided "Conclusion:" | blank | depletion, capacitance and breakdown are set by the lightly doped side (Section 6) |

## Conclusions

1. **Built-in potential.** Fermi-level alignment gives $`\phi_{bi}=\phi_t\ln(N_aN_d/n_i^2)=0.695`$ V for $`10^{16}`$/$`10^{16}`$ Si; bias adds to it, $`\phi_{max}=\phi_{bi}+V`$.
2. **Electrostatics.** Charge neutrality and Poisson's equation give a triangular field, parabolic potential and $`W=\sqrt{(2\varepsilon\phi_{max}/q)(1/N_a+1/N_d)}`$ = 0.424 $`\mu`$m at zero bias. An exact Poisson–Boltzmann solution confirms the depletion approximation; its residual error in $`F_{max}`$ (4% at zero bias) is removed by the $`\phi_{max}-2kT/q`$ correction.
3. **Capacitance.** $`C=\varepsilon/W`$: a parallel-plate capacitor with voltage-dependent spacing. C–V profiling recovers both uniform and non-uniform doping profiles.
4. **One-sided junctions.** The depletion region lies on the lightly doped side (99% for a 100:1 ratio), so $`W`$, $`C`$ and breakdown depend only on the light doping; the contact potential needs a $`\phi_t\ln(N_c/N_d)`$ correction when the heavy side is not degenerate.
5. **p–i–n.** $`W'=\sqrt{W^2+d^2}`$, with capacitance and peak field reduced by $`1/\sqrt{1+(d/W)^2}`$ and $`\sqrt{1+(d/W)^2}-d/W`$. For optical receivers, the trade-off between transit time and RC time sets an optimum i-layer thickness that shrinks with device area.
6. **Length scales.** $`W/L_D=2\sqrt{\phi_{max}/\phi_t}\approx10`$ because $`\phi_{bi}\gg kT/q`$, which is why the depletion approximation works.

**Possible extensions:** linearly graded junctions ($`W\propto\phi^{1/3}`$); avalanche breakdown voltage versus doping from the impact-ionisation integral; heterojunction electrostatics with different permittivities; the forward-biased junction with injection (leading to the diode I–V of the generation–recombination notebook).
