# MOSFET Scaling Theory: Generalized, Constant-Field and Constant-Voltage Scaling, and Why Dennard Scaling Ended

**Abstract.** In generalized scaling (Baccarani–Wordeman–Dennard), all dimensions shrink by $`\kappa`$ and all electric fields grow by $`\alpha`$. Then:

- voltages scale as $`\alpha/\kappa`$
- doping as $`\alpha\kappa`$
- capacitance per area as $`\kappa`$
- current as $`\alpha^2/\kappa`$ (long channel) or $`\alpha/\kappa`$ (velocity-saturated)
- delay as $`1/\alpha\kappa`$ or $`1/\kappa`$
- power as $`\alpha^3/\kappa^2`$ or $`\alpha^2/\kappa^2`$
- power density as $`\alpha^3`$ or $`\alpha^2`$

Constant-field ($`\alpha=1`$) and constant-voltage ($`\alpha=\kappa`$) scaling are the two limits.

We derive every factor and generate the tables for any $`(\alpha,\kappa)`$. We then verify them by **numerically scaling a real long-channel MOSFET model**: exact first-integral electrostatics plus the bulk-charge current model.

The checks confirm the circuit-level factors, but show that **quantities tied to the thermal voltage $`kT/q`$ do not scale**: $`\phi_f`$, $`V_{FB}`$, the Debye length, the inversion-layer thickness, $`C_{inv}`$ and the subthreshold swing. In particular:

- The inversion charge scales as $`\alpha`$ (Gauss's law), not $`\sqrt{\alpha\kappa}`$ as in the notes; for constant-field scaling, 1 rather than $`\sqrt\kappa`$.
- The off-current grows *exponentially* if $`V_t`$ is scaled, because $`SS=m\phi_t\ln10`$ is fixed.

That last point sets a floor on $`V_t`$ and hence $`V_{DD}`$, which ended Dennard scaling. We show the resulting rise in power density along a representative supply-voltage history.

**Builds on:** Chapter 11 (Exact MOS Electrostatics), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 16 (Subthreshold Conduction), Chapter 17 (MOSFET Intrinsic Capacitances).

## Setup

**Computed output.**

```
thermal voltage phi_t = 25.85 mV  (does not scale)
```

## The scaling rules and their derivation

**Assumptions.**

- Dimensions: $`L'=L/\kappa`$ for $`L,W,t_{ox},x_j,W_{dep}`$.
- Fields: $`F'=\alpha F`$.

**Voltages:** $`\phi'=F'x'=\frac\alpha\kappa\phi`$.

**Doping from Poisson's equation** (fixed charge only):

```math
\frac{\alpha}{\kappa}\kappa^2\nabla^2\phi=\frac{qN_a'}{\varepsilon}\ \Rightarrow\ N_a'=\alpha\kappa N_a.
```

Then $`W_{dep}'=\sqrt{2\varepsilon\phi'/qN_a'}=W_{dep}/\kappa`$, so depletion regions shrink with the geometry. This is what keeps short-channel effects in check.

**Capacitance:** per area $`C_{ox}'=\varepsilon_{ox}/t_{ox}'=\kappa C_{ox}`$; absolute $`C'=\kappa C_{ox}\cdot WL/\kappa^2=C/\kappa`$.

**Charge (Gauss's law):** $`Q=\varepsilon F`$, so $`Q'=\alpha Q`$. This applies to the depletion charge ($`qN_aW_{dep}\to\alpha\kappa/\kappa`$) and to the inversion charge ($`C_{ox}V_{ov}\to\kappa\cdot\alpha/\kappa`$).

**Velocity:**

- Long channel: $`v=\mu F\to\alpha v`$.
- Velocity-saturated: $`v_{sat}`$, which does not scale.

**Circuit quantities:**

- Current: $`I=WQ_{inv}v`$, giving $`\frac1\kappa\alpha\alpha=\frac{\alpha^2}\kappa`$ (long) or $`\frac\alpha\kappa`$ (saturated).
- Delay: $`\tau=CV/I`$, giving $`\frac1\kappa\frac\alpha\kappa\frac\kappa{\alpha^2}=\frac1{\alpha\kappa}`$ (long) or $`\frac1\kappa`$ (saturated).
- Power: $`P=VI`$, giving $`\frac{\alpha^3}{\kappa^2}`$ or $`\frac{\alpha^2}{\kappa^2}`$.
- Energy per switching event: $`PDP=P\tau=\frac{\alpha^2}{\kappa^3}`$ in both regimes.
- Density: $`\#/A`$ scales as $`\kappa^2`$.
- Power density: $`P/A`$ scales as $`\alpha^3`$ or $`\alpha^2`$.

**Quantities set by $`\phi_t=kT/q`$ (fixed by temperature) do not follow these rules.** We will check this numerically:

- Debye length: $`L_D=\sqrt{\varepsilon\phi_t/qN_a}\to1/\sqrt{\alpha\kappa}`$.
- Inversion-layer thickness: $`\sim\phi_t/F_s\to1/\alpha`$.
- Inversion volume density: $`n_{inv}\sim Q/(q\,t_{inv})\to\alpha^2`$.
- Inversion capacitance: $`C_{inv}=|Q_{inv}|/2\phi_t\to\alpha`$.
- Subthreshold swing: $`SS=m\phi_t\ln10\to1`$.

## Scaling-table generator

Each quantity is written as $`\alpha^a\kappa^b`$, and we evaluate the exponents for any scenario. The rows marked † are corrected relative to the notes (see §9).

**Computed output.**

```
Quantity                               general (long | sat)     const. field       const. voltage    
Dimensions L, W, t_ox, W_dep           k^-1                     k^-1               k^-1              
Electric fields                        a                        1                  k                 
Potentials V_GS, V_DS, phi_s           a k^-1                   k^-1               1                 
Doping N_a                             a k                      k                  k^2               
C_ox, C_dep per area                   k                        k                  k                 
C_gs, C_gd (absolute)                  k^-1                     k^-1               k^-1              
Inversion charge Q_inv  †              a                        1                  k                 
Inversion volume density n_inv  †      a^2                      1                  k^2               
Inversion capacitance C_inv  †         a                        1                  k                 
Drift velocity                         a | 1                    1 | 1              k | 1             
Debye length (exponents x2)            (a k)^-1/2               k^-1/2             k^-1              
Drift current I_D                      a^2 k^-1 | a k^-1        k^-1 | k^-1        k | 1             
Delay tau                              a^-1 k^-1 | k^-1         k^-1 | k^-1        k^-2 | k^-1       
Power P                                a^3 k^-2 | a^2 k^-2      k^-2 | k^-2        k | 1             
PDP (energy/switch)                    a^2 k^-3                 k^-3               k^-1              
Power density P/A                      a^3 | a^2                1 | 1              k^3 | k^2         
Circuit density #/A                    k^2                      k^2                k^2               

(a = alpha, k = kappa;  † = corrected vs the notes)
```

## Numerical verification: scaling a real MOSFET model

**Reference device** (roughly 1 $`\mu`$m-era): $`L=1`$ $`\mu`$m, $`W=10`$ $`\mu`$m, $`t_{ox}=20`$ nm, $`N_a=10^{16}`$ cm$`^{-3}`$, $`V_{DD}=5`$ V, $`V_{ov}=2`$ V. We scale it with $`\kappa=2`$ in three scenarios: constant field ($`\alpha=1`$), generalized ($`\alpha=\sqrt2`$) and constant voltage ($`\alpha=\kappa`$).

For each scaled device we compute, with no scaling rules assumed:

1. **Exact 1D electrostatics** at the scaled overdrive $`V_{ov}'=(\alpha/\kappa)V_{ov}`$, using the first-integral charge. This gives $`Q_{inv}`$, the surface field, the surface electron density $`n(0)`$, the inversion thickness $`t_{inv}=|Q_{inv}|/qn(0)`$, $`C_{inv}`$, $`W_{dep}`$, $`L_D`$ and $`\phi_f`$.
2. **Bulk-charge drain current** $`I_{Dsat}`$ at the scaled $`V_{GS}`$, with constant mobility (long channel). Velocity-saturated current $`WQ_{inv}v_{sat}`$ is also computed.
3. **Delay** $`\tau=C_{gs}V_{DD}/I_{Dsat}`$ with $`C_{gs}=\frac23WLC_{ox}`$; power $`P=V_{DD}I_{Dsat}`$; PDP; power density.

The threshold is referenced to each device's own $`V_t`$ (§5 shows $`V_t`$ itself does not scale exactly).

**Computed output.**

```
reference: V_t = 0.079 V, m = 1.197, phi_f = 0.357 V, W_dm = 304 nm, L_D = 40.9 nm

quantity  |        CF (a=1) sim / ideal |  gen. (a=sqrt2) sim / ideal |        CV (a=k) sim / ideal 
N_a       |    2.000 /   2.000      |    2.828 /   2.828      |    4.000 /   4.000      
C_ox      |    2.000 /   2.000      |    2.000 /   2.000      |    2.000 /   2.000      
W_dep     |    0.714 /   0.500      |    0.609 /   0.500      |    0.520 /   0.500      
F_s       |    0.989 /   1.000      |    1.415 /   1.414      |    2.013 /   2.000      
Q_inv     |    0.912 /   1.000      |    1.360 /   1.414      |    2.001 /   2.000      
n0        |    0.953 /   1.000      |    1.979 /   2.000      |    4.046 /   4.000      
t_inv     |    0.956 /   1.000      |    0.687 /   0.707      |    0.495 /   0.500      
C_inv     |    0.963 /   1.000      |    1.398 /   1.414      |    2.010 /   2.000      
L_D       |    0.707 /   0.707      |    0.595 /   0.595      |    0.500 /   0.500      
phi_f     |    1.050 /     nan      |    1.075 /     nan      |    1.100 /     nan      
I_D       |    0.516 /   0.500      |    1.018 /   1.000      |    2.008 /   2.000      
I_Dvs     |    0.456 /   0.500      |    0.680 /   0.707      |    1.001 /   1.000      
tau       |    0.485 /   0.500      |    0.347 /   0.354      |    0.249 /   0.250      
P         |    0.258 /   0.250      |    0.720 /   0.707      |    2.008 /   2.000      
PDP       |    0.125 /   0.125      |    0.250 /   0.250      |    0.500 /   0.500      
P_per_A   |    1.032 /   1.000      |    2.879 /   2.828      |    8.033 /   8.000      

notes' factors for comparison: Q_inv sqrt(a k): CF 1.414, CV 2.000;  n_inv a k: CF 2.000, CV 4.000
```

![Scaling Theory: Numerical verification: scaling a real MOSFET model.](../../figures/scaling_theory_01.png)

**Reading Figure 18.1.** Bars are $`\log_2`$ of the scaling factor, so +1 means doubled and −1 means halved.

- **As the rules say:** doping, $`C_{ox}`$, the surface field and the circuit quantities (current, delay, power, PDP, power density). The deviations in $`I_D`$, $`\tau`$ and $`P`$ are a few percent, coming from the depletion term in the bulk-charge model ($`m`$ is not exactly invariant).
- **$`W_{dep}`$ in inversion does not shrink as $`1/\kappa`$ in constant-field scaling (0.71 instead of 0.5).** The surface potential is pinned near $`2\phi_f`$, which does not scale, so $`W_{dep}=\sqrt{2\varepsilon\phi_s/qN_a}`$ falls only as about $`1/\sqrt\kappa`$. In constant-voltage scaling, $`\phi_s`$ is not required to scale, and the rule holds (0.52).
- **$`Q_{inv}`$ scales as $`\alpha`$** ($`\times`$1 in constant field, $`\times`$2 in constant voltage). It follows Gauss's law, not the notes' $`\sqrt{\alpha\kappa}`$ (crosses), which would be $`\times`$1.41 in constant field.
- **The surface electron density $`n(0)`$ scales as about $`\alpha^2`$** ($`\times`$1 CF, $`\times`$4 CV), not $`\alpha\kappa`$ ($`\times`$2 in CF).
- **The inversion thickness $`t_{inv}`$ does not shrink** in constant-field scaling, unlike every geometric dimension. $`C_{inv}`$ grows only as $`\alpha`$ while $`C_{ox}`$ grows as $`\kappa`$, so the inversion layer becomes a growing series penalty on the gate capacitance.
- **$`L_D`$ shrinks only as $`1/\sqrt{\alpha\kappa}`$.**

All of these are consequences of the fixed thermal voltage.

## What does not scale: $`\phi_t`$, $`\phi_f`$, $`V_{FB}`$, $`L_D`$, $`C_{inv}`$

Several potentials are set by material constants and $`kT/q`$, not by geometry:

- $`\phi_f=\phi_t\ln(N_a/n_i)`$ *increases* (logarithmically) with doping, instead of falling as $`\alpha/\kappa`$.
- $`V_{FB}=-(E_g/2q+\phi_f)`$ (n$`^{+}`$ poly) is pinned to the band gap.
- $`V_t`$ therefore does not follow $`\alpha/\kappa`$ on its own. Designers must re-tune it, using threshold-adjust implants or a different gate work function, every generation.

**Computed output.**

```
CF kappa=1: t_ox = 20.00 nm, eps_ox/C_inv = 0.51 nm (3% of t_ox); phi_f = 0.357 V (rule 0.357); natural V_t = 0.079 V
CF kappa=2: t_ox = 10.00 nm, eps_ox/C_inv = 0.53 nm (5% of t_ox); phi_f = 0.375 V (rule 0.179); natural V_t = 0.019 V
CF kappa=4: t_ox =  5.00 nm, eps_ox/C_inv = 0.58 nm (12% of t_ox); phi_f = 0.393 V (rule 0.089); natural V_t = -0.019 V
CF kappa=8: t_ox =  2.50 nm, eps_ox/C_inv = 0.73 nm (29% of t_ox); phi_f = 0.411 V (rule 0.045); natural V_t = -0.042 V
```

![Scaling Theory: What does not scale: $`\phi_t`$, $`\phi_f`$, $`V_{FB}`$, $`L_D`$, $`C_{inv}`$.](../../figures/scaling_theory_02.png)

**Reading Figure 18.2.**

- **(a)** Under constant-field scaling $`\phi_f`$ *rises* (0.36 $`\rightarrow`$ 0.41 V for $`\kappa`$ = 1 $`\rightarrow`$ 8) instead of falling as $`1/\kappa`$.
- **(b)** The natural threshold of the scaled device departs strongly from the ideal $`\alpha V_t/\kappa`$. With an n$`^{+}`$-poly gate on uniform doping it even goes the wrong way. Real technologies tune $`V_t`$ separately (channel implants, halo doping, metal-gate work functions).
- **(c)** The inversion layer adds a series "oxide" of thickness $`\varepsilon_{ox}/C_{inv}`$ that does not scale with $`\kappa`$. Its share of $`t_{ox}`$ grows from a few percent to tens of percent. This is why the *electrical* oxide thickness of modern devices exceeds the physical one, and why high-$`\kappa`$ dielectrics were needed.

## Off-current and the $`V_t`$ floor

From Chapter 16 (Subthreshold Conduction):

```math
I_{off}=\mu C_{ox}\frac WL(m-1)\phi_t^2\,e^{-V_t/m\phi_t}\qquad(V_{GS}=0,\ V_{DS}\gg\phi_t).
```

Under scaling:

- the prefactor gives $`C_{ox}\to\kappa`$, with $`W/L`$, $`m`$ and $`\phi_t`$ unchanged, so $`\times`$ $`\kappa`$ (the notes' result);
- the exponent depends on $`V_t`$. If $`V_t`$ scales as $`\alpha/\kappa`$:

```math
\boxed{I_{off}'=\kappa I_{off}\exp\Big[\frac{V_t(1-\alpha/\kappa)}{m\phi_t}\Big]}
```

Because $`SS=m\phi_t\ln10`$ does not scale, every 60–80 mV of $`V_t`$ reduction costs a decade of leakage.

With a target $`I_{on}/I_{off}`$ ratio of $`10^N`$, the threshold cannot go below about

```math
V_{t,min}\approx N\cdot SS=N\,m\phi_t\ln10,
```

which is around 0.3–0.4 V for $`N=5`$. This **$`V_t`$ floor** is what prevents $`V_{DD}`$ from scaling.

**Computed output.**

```
kappa = 2: I_off ratio with V_t fixed = 2.00 (notes: 2); with V_t/kappa = 8.18e+05
           actual m of the scaled device = 1.136 (reference 1.197): W_dm shrinks only as 0.725 (rule 0.500) because phi_f does not scale
kappa = 4: I_off ratio with V_t fixed = 4.00 (notes: 4); with V_t/kappa = 1.05e+09
           actual m of the scaled device = 1.094 (reference 1.197): W_dm shrinks only as 0.524 (rule 0.250) because phi_f does not scale
m = 1.0: V_t,min for 5 decades = 0.298 V
m = 1.2: V_t,min for 5 decades = 0.357 V
m = 1.4: V_t,min for 5 decades = 0.417 V
```

![Scaling Theory: Off-current and the $`V_t`$ floor.](../../figures/scaling_theory_03.png)

**Reading Figure 18.3.**

- **(a)** With $`V_t`$ held fixed (and $`m`$ invariant, as ideal scaling assumes), $`I_{off}`$ grows only as $`\kappa`$, the notes' result. If $`V_t`$ is scaled with the supply, as constant-field scaling demands, $`I_{off}`$ explodes: about $`10^6`$ times at $`\kappa`$ = 2 and $`10^9`$ at $`\kappa`$ = 4 (values printed above).
- In a real scaled device $`m`$ itself drifts, because $`W_{dm}`$ shrinks more slowly than $`t_{ox}`$ (again $`\phi_f`$). This changes the slope and adds to the uncertainty.
- **(b)** Five decades of on/off ratio need $`V_t\gtrsim0.3`$–0.4 V at room temperature, whatever the technology node. This floor stopped $`V_t`$, and with it $`V_{DD}`$, from scaling.

## Constant-field vs constant-voltage vs generalized: multi-generation trends

Each technology generation shrinks dimensions by about 0.7, i.e. $`\kappa_{gen}=\sqrt2\approx1.41`$ per generation. After $`g`$ generations, $`\kappa=\sqrt2^{\,g}`$. We compare three scenarios:

- **CF:** $`\alpha=1`$
- **CV:** $`\alpha=\kappa`$
- **generalized:** $`\alpha=\sqrt\kappa`$ (voltages fall at half the rate of dimensions)

We use the velocity-saturated factors, appropriate for sub-$`\mu`$m devices.

**Computed output.**

```
after 10 generations (kappa = 32): power density CF x1, generalized x32, CV x1024; field CF x1, CV x32
```

![Scaling Theory: Constant-field vs constant-voltage vs generalized: multi-generation trends.](../../figures/scaling_theory_04.png)

**Reading Figure 18.4.** In the velocity-saturated regime the delay improves as $`1/\kappa`$ in all three scenarios. The scenarios differ in what they cost:

- Power density stays flat for constant field, rises 32$`\times`$ for generalized and 1024$`\times`$ for constant voltage over ten generations.
- The field rises in step with $`\alpha`$, which stresses the oxide.

Constant-field scaling is the only sustainable path, but §6 shows it is blocked by the $`V_t`$ floor.

## The end of Dennard scaling

The supply-voltage history below is **approximate and representative** (rounded values typical of logic technologies). It is shown only to illustrate the trend, not as authoritative data.

Along this path, the effective field factor between node $`L_0`$ and node $`L`$ is $`\alpha=\kappa\,V_{DD}/V_{DD,0}`$ with $`\kappa=L_0/L`$. The relative power density follows from the generalized-scaling rule ($`\alpha^2`$, velocity-saturated).

**Computed output.**

```
 1000 nm: alpha = 1.00, relative power density = 1.0
  250 nm: alpha = 2.00, relative power density = 4.0
   90 nm: alpha = 2.44, relative power density = 6.0
   32 nm: alpha = 5.62, relative power density = 31.6
    7 nm: alpha = 20.00, relative power density = 400.0
```

![Scaling Theory: The end of Dennard scaling.](../../figures/scaling_theory_05.png)

**Reading Figure 18.5.**

- Until the mid-1990s supply voltages were held at standard values (5 V, then 3.3 V). Dimensions shrank faster, so $`\alpha>1`$.
- From about 250 nm to 90 nm, $`V_{DD}`$ tracked geometry fairly closely (near-Dennard).
- Below about 65 nm, $`V_{DD}`$ flattened near 0.7–1 V. That is only a few times the subthreshold-limited $`V_t`$ floor. $`\alpha`$, and with it the power density, rises steadily again.

The industry responses were:

- clock frequencies stopped rising (about 2005);
- multicore designs and "dark silicon" (not all transistors can be on at once);
- aggressive power gating;
- new device structures (FinFET, gate-all-around) that bring $`m`$ close to 1 to recover steeper subthreshold slopes.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | Derivation, $`n'(0)`$ | $`\exp\{\frac\alpha\kappa\frac{\phi_s-2\phi_f}{\phi_t}\}\approx\exp\{\frac{\phi_s-2\phi_f}{\phi_t}\}`$ | Exact only for $`\alpha=\kappa`$. Under constant field the exponent is divided by $`\kappa`$ while $`\phi_t`$ is fixed. |
| 2 | Table row 7 | $`n_{inv}\propto\alpha\kappa`$ (CF: $`\kappa`$) | Scales as $`\alpha^2`$ (CF: **1**, CV: $`\kappa^2`$ ✓); verified in §4. |
| 3 | Table row 8 | $`Q_{inv}\propto\sqrt{\alpha\kappa}`$ (CF: $`\sqrt\kappa`$) | Gauss's law: $`Q=\varepsilon F\propto\alpha`$ (CF: **1**, CV: $`\kappa`$ ✓). The current results are unaffected ($`I=WQv`$). |
| 4 | Table row 5 | $`C_{inv}`$ scales as $`\kappa`$ | $`C_{inv}=|Q_{inv}|/2\phi_t\propto\alpha`$; it does not keep up with $`C_{ox}`$ (§5). |
| 5 | Row 17, $`I_{off}`$ | $`I_{off}'\approx\kappa I_{off}`$ | Holds only if $`V_t`$ is not scaled. With $`V_t\to\alpha V_t/\kappa`$: $`I_{off}'=\kappa I_{off}e^{V_t(1-\alpha/\kappa)/m\phi_t}`$, an exponential increase (§6). |
| 6 | $`C_{ox}'`$ | $`\varepsilon_{si}/t_{ox}`$ | Typo: $`\varepsilon_{ox}/t_{ox}`$. |
| 7 | Poisson scaling | Fixed charge only | With mobile carriers (Boltzmann), exact scaling is impossible because $`\phi_t`$ is fixed. |
| 8 | Missing non-scaling quantities | — | $`\phi_f`$ (hence $`\phi_s\approx2\phi_f`$ and $`W_{dep}`$ in inversion), $`V_{FB}`$, $`V_{bi}`$, $`E_g`$, $`SS`$, $`C_{inv}`$, $`t_{inv}`$, parasitic $`R_c=\rho_c/A\propto\kappa^2`$. |
| 9 | Mobility | Constant | Degrades with doping ($`\alpha\kappa`$) and vertical field ($`\alpha`$), reducing current gains. |
| 10 | Rows 1–6, 9–16 | — | Correct. Circuit-level factors verified numerically (§4). |

## Conclusions

1. Generalized scaling follows from two assumptions ($`L/\kappa`$, $`\alpha F`$) and Poisson's equation: $`V\to\alpha/\kappa`$, $`N_a\to\alpha\kappa`$, $`C\to1/\kappa`$, $`Q\to\alpha`$. These give the circuit factors for current, delay, power, PDP and power density.
2. Constant-field scaling keeps power density constant while density rises as $`\kappa^2`$ and delay and energy fall. That is the economic engine of Moore's law.
3. Numerical scaling of a real device model confirms the geometric and circuit factors. It also shows that everything tied to $`kT/q`$ does not scale: $`Q_{inv}`$ and $`n_{inv}`$ follow $`\alpha`$ and $`\alpha^2`$ (correcting the notes), the inversion layer does not thin, and $`\phi_f`$, $`V_{FB}`$ and $`L_D`$ deviate.
4. Because $`SS\geq60`$ mV/dec, $`V_t`$ has a floor of about 0.3–0.4 V. Scaling $`V_t`$ anyway increases $`I_{off}`$ exponentially. $`V_{DD}`$ therefore stopped scaling, $`\alpha`$ grew, and power density rose: the end of Dennard scaling.

**Possible extensions:** short-channel effects (DIBL, $`V_t`$ roll-off) with the natural length $`\lambda=\sqrt{\varepsilon_{si}t_{ox}t_{si}/\varepsilon_{ox}}`$; FinFET/GAA scaling rules; high-$`\kappa`$ EOT scaling; interconnect RC scaling (wires get slower); cryogenic CMOS ($`\phi_t`$ scaled by temperature).
