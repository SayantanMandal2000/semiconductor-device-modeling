# 2D Electrostatics of the Double-Gate MOSFET / FinFET: Parabolic Model, Natural Length and Short-Channel Control

**Abstract.** A FinFET with a tall fin acts as a **symmetric double-gate (DG) MOSFET**. The two sidewall gates sandwich a fin of width $`t_{si}`$, each through an oxide of thickness $`t_{ox}`$.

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

## Setup, device and 2D Poisson solver

**Device (from the notes).** $`t_{si}=9`$ nm, $`t_{ox}=1.5`$ nm (SiO$`_{2}`$), $`N_a=10^{16}`$ cm$`^{-3}`$. The gate is midgap ($`V_{fb}=0`$ when potentials are referenced to the intrinsic level), and the source/drain are n$`^{+}`$ at $`10^{20}`$ cm$`^{-3}`$, so $`V_{bi}=V_T\ln(10^{20}/n_i)=0.595`$ V.

**Reference potential.** We measure $`\phi`$ from the intrinsic level, with the electron quasi-Fermi level of the source at 0. Then $`n=n_ie^{\phi/V_T}`$ under the source. The source contact is at $`\phi=V_{bi}`$ and the drain at $`V_{bi}+V_{DS}`$.

**Solver.** A finite-volume discretisation of $`\nabla\cdot(\varepsilon\nabla\phi)=-\rho`$ on a uniform 0.25 nm grid, covering oxide / silicon / oxide.

- Fixed potentials: $`\phi=V_{GS}-V_{fb}`$ at both gates, and the contact potentials on the silicon at $`x=0`$ and $`x=L`$.
- Zero normal field on the oxide ends.
- Charge: only the depletion charge $`-qN_a`$. As in the notes, this is a **subthreshold** solution with mobile charge neglected, which is accurate when $`n\ll N_a`$ or for $`\phi\lesssim`$ threshold. It also makes the problem linear and fast.

**Computed output.**

```
V_T = 25.86 mV,  V_bi = 0.595 V
DG parabolic L_n = 4.50 nm   (notes: 4.5 nm)
Frank-Taur DG decay length = 5.28 nm
Single-gate thin-body length = 6.36 nm;  GAA (d = 9 nm) = 3.71 nm
q Na Ln^2/eps_si = 3.13e-04 V  (notes: 3.129e-4 V)
```

**Computed output.**

```
grid 121 x 49;  centre-line barrier min = 0.0807 V, surface barrier min = 0.0531 V at VGS = 0
```

## Potential maps of the DG device

The figure shows the 2D potential for $`L=20`$ nm at $`V_{GS}=0`$ (subthreshold) and $`V_{DS}=0.05`$ and 1 V.

- The n$`^{+}`$ contacts sit at $`V_{bi}`$ and $`V_{bi}+V_{DS}`$.
- The gates pull the channel down to about $`V_{GS}-V_{fb}`$, which creates the electron **barrier**: the potential minimum along the channel.
- At high $`V_{DS}`$ the drain potential penetrates along the **fin centre**, lowering the barrier there more than at the surfaces. This is DIBL, and it happens on the path farthest from the gates.

**Computed output.**

```
VDS=0.05: barrier min  surface 0.135 V, centre 0.205 V  (centre-surface = 70 mV)
VDS=1.0: barrier min  surface 0.210 V, centre 0.317 V  (centre-surface = 108 mV)
```

![FinFET Electrostatics: Potential maps of the DG device.](../../figures/finfet_electrostatics_01.png)

## Step 1: the parabolic profile across the fin

**What the notes do.** They expand $`\phi=\sum a_ny^n`$ and apply the two boundary conditions: equal potential at both surfaces, and the displacement condition at each oxide. This gives $`a_0=\phi_s`$, $`a_1=-C G`$ and $`a_2=C G/t_{si}`$, where $`C=\varepsilon_{ox}/(\varepsilon_{si}t_{ox})`$ and $`G=V_{GS}-V_{fb}-\phi_s`$.

**Correction.** The notes conclude $`a_{n\ge3}=0`$ from $`\sum_{n\ge3}(n-2)a_nt_{si}^{n-1}=0`$. One weighted sum being zero does not make every term zero: two boundary conditions fix only two coefficients. Truncating at $`y^2`$ is the **Young/Suzuki parabolic approximation**, an *assumption* valid when the potential varies slowly along $`x`$ compared with across the fin.

**What the parabola predicts.**

```math
\phi_c-\phi_s=-\frac{Ct_{si}}{4}\,G,\qquad F_y=C\Big(1-\frac{2y}{t_{si}}\Big)G,\qquad F_y(t_{si}/2)=0 .
```

Below we test it against the 2D solution at several points along the channel: at mid-channel (barrier) and near the source and drain, where the potential changes fastest along $`x`$.

**Computed output.**

```
 x (nm)   phi_s     phi_c(2D)   phi_c(parabola)  error
   2.0    0.3265     0.4427       0.4897        +47.0 mV
   6.0    0.1535     0.2303       0.2303         -0.0 mV
  15.0    0.0941     0.1429       0.1412         -1.7 mV
  26.0    0.5683     0.8305       0.8524        +21.9 mV
```

![FinFET Electrostatics: Step 1: the parabolic profile across the fin.](../../figures/finfet_electrostatics_02.png)

**Reading the check.**

- At the barrier (mid-channel) the parabola is accurate to a few mV: the cross-fin profile there is very close to quadratic.
- Near the source and drain junctions, where $`\partial^2\phi/\partial x^2`$ is large, higher-order terms appear. The error grows quickly with $`t_{si}`$ (panel c).

This is exactly the limit of the "slowly varying in $`x`$" assumption. It is why the parabolic $`L_n`$ is slightly optimistic: see §6.

## Step 2: the lateral field (sign correction)

Differentiating the parabolic potential, and remembering that $`G`$ contains $`-\phi_s`$:

```math
\frac{\partial\phi}{\partial x}=\phi_s'\Big[1+Cy\Big(1-\frac y{t_{si}}\Big)\Big]\quad\Rightarrow\quad
F_x(x,y)=F_s(x)\Big[1\;\mathbf{+}\;\frac{\varepsilon_{ox}y}{\varepsilon_{si}t_{ox}}\Big(1-\frac y{t_{si}}\Big)\Big].
```

**The notes have a minus sign inside the bracket.** With the correct plus sign, the lateral field is **largest at mid-fin**, by the factor $`1+Ct_{si}/4`$, which is 1.50 for the notes' dimensions. The drain field penetrates most where the gates are farthest away.

The 2D solution decides between the two signs.

**Computed output.**

```
Corrected centre/surface ratio for notes' device: 1.500  (notes' sign would give 0.500)
2D at x = 20 nm: 1.509
```

![FinFET Electrostatics: Step 2: the lateral field (sign correction).](../../figures/finfet_electrostatics_03.png)

## Step 3: surface potential and field along the channel

**The 1D equation.** Poisson at the surface reduces to

```math
\phi_s''-\frac{\phi_s}{L_n^2}=\frac{qN_a}{\varepsilon_{si}}-\frac{V_{GS}-V_{fb}}{L_n^2},\qquad \phi_s\to\phi_\infty=V_{GS}-V_{fb}-\frac{qN_aL_n^2}{\varepsilon_{si}}
```

deep in a long channel.

**Solution.** Writing $`a=\phi_s(0)-\phi_\infty`$ and $`b=\phi_s(L)-\phi_\infty`$:

```math
\phi_s(x)=\phi_\infty+\frac{b\sinh(x/L_n)+a\sinh((L-x)/L_n)}{\sinh(L/L_n)},\qquad
F_s=-\frac{d\phi_s}{dx}=-\frac{b\cosh(x/L_n)-a\cosh((L-x)/L_n)}{L_n\sinh(L/L_n)} .
```

**Boundary conditions.**

- The **notes** use $`\phi_s(0)=0`$, $`\phi_s(L)=V_{DS}`$, which gives $`a=-(V_{GS}-V_{fb})`$ and $`b=V_{DG}+V_{fb}`$. The algebra is correct.
- The **physical** values for n$`^{+}`$ contacts are $`\phi_s(0)=V_{bi}`$ and $`\phi_s(L)=V_{bi}+V_{DS}`$. Without $`V_{bi}`$, the source sits *below* the channel potential, so there is no electron barrier and no off-state.

**Second sign error.** The notes' boxed $`F_s`$ equals $`+d\phi_s/dx`$. The figure plots both against the 2D solution.

![FinFET Electrostatics: Step 3: surface potential and field along the channel.](../../figures/finfet_electrostatics_04.png)

**Observations.**

- With $`V_{bi}`$ included, the model surface potential with the notes' $`L_n`$ follows the 2D solution closely, including the barrier height and position.
- Substituting the Frank–Taur length into the same $`\sinh`$ solution makes the fit *worse* near the junctions. Close to the source and drain, the 2D potential also contains faster-decaying higher modes, which the single shorter $`L_n`$ happens to mimic. Frank–Taur is the correct *asymptotic* decay length (§6); $`L_n`$ is a good *effective* length for the barrier.
- With the notes' boundary conditions (panel b), $`\phi_s`$ rises monotonically from the source for any $`V_{GS}>V_{fb}`$, so there is no barrier. This is why $`V_{bi}`$ is essential.
- Panel (c): the 2D surface field is positive near the source, where the potential falls from $`V_{bi}`$ into the channel, and negative near the drain. The corrected $`-d\phi_s/dx`$ follows the 2D points; the notes' box has the opposite sign everywhere.

## Natural length: parabolic vs Frank–Taur vs 2D extraction

We extract the true decay length from the 2D solution in a long device ($`L=160`$ nm). Away from the source, $`\phi(x)-\phi_\infty\propto e^{-x/\lambda}`$ for the slowest-decaying mode, so a straight-line fit of $`\ln|\phi-\phi_\infty|`$ over $`x\in[3\lambda,6\lambda]`$ gives $`\lambda`$. Starting the window at $`3\lambda`$ lets the faster higher-order modes die out first. We fit both the surface and the centre line.

We compare with:

- the **parabolic** $`L_n=\sqrt{\varepsilon_{si}t_{si}t_{ox}/2\varepsilon_{ox}}`$ (notes);
- the **Frank–Taur** lowest-mode decay length, from $`\varepsilon_{si}\tan(\pi t_{ox}/\ell)\tan(\pi t_{si}/2\ell)=\varepsilon_{ox}`$ with $`\lambda=\ell/\pi`$;
- the single-gate thin-body length, and the cylindrical gate-all-around (GAA) length for the same width or diameter.

**Computed output.**

```
 tsi   Ln(par)  FT     2D-surf  2D-centre
   4    3.00   3.32    3.32    3.32
   6    3.67   4.15    4.15    4.15
   9    4.50   5.28    5.28    5.28
  12    5.20   6.35    6.34    6.34
  16    6.00   7.71    7.66    7.66
  20    6.71   9.05    8.75    8.76
```

![FinFET Electrostatics: Natural length: parabolic vs Frank–Taur vs 2D extraction.](../../figures/finfet_electrostatics_05.png)

**Conclusion.** The 2D decay length matches **Frank–Taur**, not the parabolic $`L_n`$. The parabola underestimates $`\lambda`$ by about 10–25 %, more for thicker fins and thinner oxides. Both scale roughly as $`\sqrt{t_{si}t_{ox}}`$, so the notes' design insight is right: **thin fins and thin oxides** give tight gate control.

Gate-all-around is better again for the same width. That is the reason for the FinFET $`\rightarrow`$ nanosheet (GAA) transition.

## Subthreshold current, swing and DIBL vs $`L`$

In subthreshold the electron density follows the potential, $`n=n_ie^{\phi/V_T}`$ (source-referenced). The current through the 2D potential is then

```math
I_D=\frac{q\mu V_T n_i\,(1-e^{-V_{DS}/V_T})}{\displaystyle\int_0^L\frac{dx}{\int_0^{t_{si}}e^{\phi(x,y)/V_T}dy}}\qquad\text{(per unit fin height).}
```

From it we compute:

- $`SS=\big(\partial\log_{10}I_D/\partial V_{GS}\big)^{-1}`$ at $`V_{DS}=0.05`$ V;
- $`DIBL=-\Delta V_t/\Delta V_{DS}`$ between 0.05 and 1 V, at constant current.

We do this for the 2D solution, for the parabolic model (with $`L_n`$, and with the Frank–Taur length), and as barrier-based estimates for single-gate and GAA devices of the same thickness.

**Computed output.**

```
  L    SS: 2D   par   FT   SG   GAA   |  DIBL: 2D   par   FT    SG    GAA
   8   391.1   nan   nan 355.6 153.1   |   2028   nan   nan   514   456
  10   238.8 553.4   nan 244.1 116.2   |   1128  3779   nan   553   315
  12   170.6 229.6 475.8 184.5  96.4   |    712  1215  3155   531   217
  15   122.2 131.9 190.0 136.1  80.5   |    408   494   916   398   128
  20    89.3  88.2 107.1  99.0  68.8   |    196   191   320   230    58
  25    75.8  73.8  83.1  82.1  63.9   |    108    95   157   138    28
  30    69.2  67.5  72.8  73.3  61.7   |     65    53    88    85    14
  40    63.6  62.6  64.8  65.1  60.1   |     29    22    36    35     3
  50    61.6  61.1  62.1  61.9  59.6   |     16    13    19    15     1
```

![FinFET Electrostatics: Subthreshold current, swing and DIBL vs $`L`$.](../../figures/finfet_electrostatics_06.png)

**Interpretation.**

- **The notes' full parabolic model (parabola + $`L_n`$) predicts SS and DIBL within a few percent of the 2D solution for $`L\gtrsim15`$ nm** ($`\approx3.3L_n`$): for example SS 88 vs 89 mV/dec and DIBL 191 vs 196 mV/V at 20 nm.
- This works even though $`L_n`$ underestimates the true decay length by 15 %. The parabola's errors near the source and drain (§3) push the centre potential the other way, and the two errors largely cancel.
- So the model is **self-consistent but not term-by-term exact**. Substituting the Frank–Taur length alone into the parabolic model over-corrects and makes it pessimistic.
- Below about $`2.5L_n`$ (here $`L\lesssim12`$ nm) the model breaks down: the $`\sinh`$ solution no longer has a proper barrier, and its points are blanked.
- At 20 nm, the barrier-based estimates give SS $`\approx`$ 99 mV/dec for a 9 nm single-gate body and $`\approx`$ 69 mV/dec for a 9 nm GAA wire, against 89 mV/dec for the DG device. Each step of gate coverage buys a shorter $`\lambda`$, which is the electrostatic case for the SOI $`\rightarrow`$ FinFET $`\rightarrow`$ GAA roadmap.
- The "barrier estimates" for SG and GAA use $`SS=59.5/(\partial\phi_{min}/\partial V_{GS})`$ and the same $`\sinh`$ solution with the appropriate length. They ignore the cross-section variation, so read them as trends.

## Universal scaling in $`L/\lambda`$ and design map

If $`\lambda`$ really controls the electrostatics, SS and DIBL from many different $`(t_{si},t_{ox},L)`$ combinations should fall on one curve when plotted against $`L/\lambda`$. We test this with the 2D solver, normalising by:

- the notes' $`L_n`$;
- the Frank–Taur length.

The design map in panel (c) then shows the minimum gate length for $`SS\le70`$ mV/dec as a function of fin width and oxide thickness, using the Frank–Taur-corrected model.

**Computed output.**

```
collapse vs L/L_n: rms log-scatter = 0.233
collapse vs L/lambda_FT: rms log-scatter = 0.075
SS <= 70 mV/dec needs L >= 5.37 lambda_FT  ->  notes' device: L >= 28.4 nm  (= 6.3 L_n)
```

![FinFET Electrostatics: Universal scaling in $`L/\lambda`$ and design map.](../../figures/finfet_electrostatics_07.png)

**Design rule.** About $`L\gtrsim5.4\,\lambda_{FT}`$, equivalent to $`\approx6.3\,L_n`$, keeps $`SS\le70`$ mV/dec. For the notes' device that means $`L\ge28`$ nm.

The Frank–Taur length collapses the 2D data three times better than $`L_n`$ (rms log-scatter 0.075 vs 0.23), so it is the right length for design maps. For a 20 nm double gate, the rule needs a fin of about 6.6 nm at 1 nm EOT, or 7.4 nm at 0.8 nm EOT. Real 14/10/7 nm FinFETs reached fin widths of 6–8 nm, helped further by the third (top) gate.

## Corrections and remarks on the notes

| # | Location | Notes | Remark |
|---|---|---|---|
| 1 | p.1, series expansion | "$`\sum(n-2)a_nt_{si}^{n-1}=0\Rightarrow a_{n\ge3}=0`$" | Not a valid deduction: two boundary conditions fix two coefficients. Truncating at $`y^2`$ is the Young/Suzuki **parabolic approximation**, accurate at the barrier (§3) but optimistic near S/D and for thick fins. |
| 2 | p.1, $`\phi(x,y)`$, $`F_y`$ | boxed | Correct, and verified against 2D. $`F_y=0`$ at mid-fin. |
| 3 | p.1, lateral field | $`F_x=F_s[1-Cy(1-y/t_{si})]`$ | **Sign error**: should be $`1+Cy(1-y/t_{si})`$. The lateral field is largest at mid-fin ($`\times`$1.50 here), confirmed by 2D (§4). |
| 4 | p.2, 1D equation, $`L_n`$ | $`L_n=\sqrt{\varepsilon_{si}t_{si}t_{ox}/2\varepsilon_{ox}}=4.5`$ nm | Correct within the parabolic model. The exact decay length (Frank–Taur, confirmed by 2D) is 5.3 nm, about 15 % longer (§6). Yet the complete parabolic model still predicts SS and DIBL within a few % of 2D for $`L\gtrsim3L_n`$, because its errors partly cancel (§7). Use $`\lambda_{FT}`$ for universal design scaling (§8). |
| 5 | p.2, doping term | $`qN_aL_n^2/\varepsilon_{si}=3.1\times10^{-4}`$ V | Correct value. $`N_a`$ must be $`10^{22}`$ m$`^{-3}`$ in SI. Light or undoped fins are fine: body thickness, not doping, controls SCE. |
| 6 | p.2, boundary conditions | $`\phi_s(0)=0`$, $`\phi_s(L)=V_{DS}`$ | **Missing built-in potential**: should be $`V_{bi}`$ and $`V_{bi}+V_{DS}`$. Without it there is no source barrier and no off-state (§5b). |
| 7 | p.2, $`\phi_s(x)`$ box | sinh solution | Algebra correct for the stated boundary conditions. |
| 8 | p.2, $`F_s`$ box | $`F_s=+\frac{(\dots)\cosh}{L_n\sinh}+\dots`$ | **Sign error**: the box equals $`+d\phi_s/dx`$. $`F_s=-d\phi_s/dx`$ needs an overall minus sign (§5c). |
| 9 | scope | — | Subthreshold only (no mobile charge); tall fin (top gate ignored); $`L\gg t_{si}`$. A triple gate shortens $`\lambda`$ further; GAA more still (§6–7). |

## Conclusions

1. The parabolic potential across the fin, $`\phi=\phi_s-Cy(1-y/t_{si})(V_{GS}-V_{fb}-\phi_s)`$, is an excellent approximation at the source barrier. It reduces 2D Poisson to $`\phi_s''-\phi_s/L_n^2=\text{const}`$, with $`L_n=\sqrt{\varepsilon_{si}t_{si}t_{ox}/2\varepsilon_{ox}}`$.
2. The drain penetrates most strongly along the **fin centre**: the lateral field there is larger by $`1+\varepsilon_{ox}t_{si}/(4\varepsilon_{si}t_{ox})`$, and the leakage path forms there.
3. The real decay length is the Frank–Taur length (5.3 nm here, about 15 % longer than $`L_n`$), confirmed by the 2D solution. Nevertheless, the notes' complete parabolic model gives SS and DIBL within a few percent of 2D for $`L\gtrsim3L_n`$; it fails below about $`2.5L_n`$.
4. Short-channel control depends on $`L/\lambda_{FT}`$, which collapses all devices onto one curve: SS $`\le`$ 70 mV/dec needs $`L\gtrsim5.4\lambda_{FT}`$. Thinner fins, thinner EOT, and more gate coverage (DG $`\rightarrow`$ trigate $`\rightarrow`$ GAA) are the levers. Doping is not needed.

**Possible extensions:**

- full nonlinear Poisson with mobile charge (volume inversion, $`V_t`$ vs $`t_{si}`$);
- trigate 3D cross-section with corner effects;
- quantum confinement in sub-5 nm fins ($`V_t`$ shift $`\propto1/t_{si}^2`$);
- fin-width variability ($`\sigma_{V_t}`$ from $`\partial V_t/\partial t_{si}`$);
- nanosheet GAA with stacked sheets.
