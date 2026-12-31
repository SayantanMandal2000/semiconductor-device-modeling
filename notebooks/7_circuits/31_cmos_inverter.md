# The CMOS Inverter: From Two Transistors to a Logic Gate

**Abstract.** An n- and a p-MOSFET in series make an inverter, the smallest logic gate. Everything about it follows from the two current–voltage tables of the devices. In this notebook we:

1. Simulate both transistors and find the output voltage from Kirchhoff's current law.
2. Derive the **switching threshold** $`V_M`$ and the width ratio $`W_p/W_n`$ that centres it.
3. Derive the **gain** and check it against the curve; define the **noise margins**.
4. Lower the supply voltage: what is the smallest one that still works?
5. Compute **delay and energy**, and the trade-off between them.
6. Let the p-MOSFET **age** (chapter 24) and see what the gate notices.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 17 (MOSFET Intrinsic Capacitances), Chapter 24 (Transistor Aging), Chapter 30 (Channel Mobility and the p-MOSFET).

## Setup: two tables

Both devices have $`L=100`$ nm, $`t_{ox}=2`$ nm, and gates chosen for $`|V_t|=0.3`$ V. Each is simulated once on a grid of voltages. All the circuits below only read these tables.

**Computed output.**

```
nMOS: gate 4.217 eV, |V_t| = 0.300 V, on-current 470, off-current 1.5e-05 uA/um
pMOS: gate 5.034 eV, |V_t| = 0.300 V, on-current 215, off-current 1.5e-05 uA/um
```

## How it works

The p-MOSFET connects the output to $`V_{DD}`$, the n-MOSFET to ground, and both gates are the input:

```math
V_{GS,n}=V_{in},\quad V_{DS,n}=V_{out},\qquad V_{SG,p}=V_{DD}-V_{in},\quad V_{SD,p}=V_{DD}-V_{out}.
```

In the steady state no current leaves the output, so the two currents are equal:

```math
\boxed{\;W_nI_n(V_{in},V_{out})=W_pI_p(V_{DD}-V_{in},V_{DD}-V_{out})\;}
```

For each $`V_{in}`$ this has one solution $`V_{out}`$: the crossing of a rising and a falling curve. The set of all crossings is the **voltage transfer curve** (VTC).

![CMOS Inverter: Load curves of both transistors, and the transfer curve of the inverter.](../../figures/inverter_01.png)

**Computed output.**

```
W_p/W_n = 1.70: switches at V_M = 0.500 V; current with the input at 0 V: 1.5e-05, at V_M: 23 uA/um
```

**Why CMOS won.** With the input at 0 or $`V_{DD}`$ one of the two transistors is off, and only its leakage flows. Current flows only *while switching*. All earlier logic families burned power all the time.

## The switching threshold and the width ratio

At $`V_M`$ input and output are equal, so both transistors are saturated. With a saturation current $`I=\beta(V_{GS}-V_t)^\alpha`$ ($`\alpha=2`$ for a long channel, towards 1 for a velocity-saturated one, chapter 21) and equal currents:

```math
\beta_n(V_M-V_{tn})^\alpha=\beta_p(V_{DD}-V_M-|V_{tp}|)^\alpha,\qquad r=\Big(\frac{\beta_p}{\beta_n}\Big)^{1/\alpha}
```

```math
\boxed{\;V_M=\frac{V_{tn}+r\,(V_{DD}-|V_{tp}|)}{1+r}\;}
```

For $`r=1`$ and equal thresholds $`V_M=V_{DD}/2`$. Since holes are slower, this needs $`W_p>W_n`$ by the ratio of the currents.

$`V_M`$ depends only weakly on the widths. We test the formula with $`\alpha`$ taken from the tables. It comes out *above* 2, because at $`V_{DD}/2`$ the gate is only 0.2 V above threshold: the current there is still on its way from the exponential to the power law.

![CMOS Inverter: Transfer curves for three width ratios, and the switching threshold against the ratio.](../../figures/inverter_02.png)

**Computed output.**

```
alpha = 2.68 near the threshold; V_M = V_DD/2 needs W_p/W_n = 1.70
  W_p/W_n = 0.50: V_M = 0.459 V, formula 0.455 V
  W_p/W_n = 1.00: V_M = 0.482 V, formula 0.480 V
  W_p/W_n = 1.50: V_M = 0.496 V, formula 0.495 V
  W_p/W_n = 1.70: V_M = 0.500 V, formula 0.500 V
  W_p/W_n = 2.50: V_M = 0.514 V, formula 0.514 V
  W_p/W_n = 4.00: V_M = 0.530 V, formula 0.532 V
  W_p/W_n = 6.00: V_M = 0.544 V, formula 0.546 V
```

## Gain and noise margins

**Gain.** A small change $`v_{in}`$ changes both currents by $`(g_{mn}+g_{mp})v_{in}`$. The output moves until the output conductances compensate:

```math
\boxed{\;A_v=\frac{dV_{out}}{dV_{in}}=-\frac{g_{mn}+g_{mp}}{g_{dsn}+g_{dsp}}\;}
```

**Noise margins.** Where $`|A_v|>1`$ a disturbance grows from gate to gate; where $`|A_v|<1`$ it dies out. The two points with slope $`-1`$ mark the allowed ranges, $`V_{IL}`$ and $`V_{IH}`$. With the outputs $`V_{OH}`$, $`V_{OL}`$ there:

```math
NM_L=V_{IL}-V_{OL},\qquad NM_H=V_{OH}-V_{IH}.
```

A gate accepts that much noise on a 0 or a 1 without passing it on.

![CMOS Inverter: Noise margins of the inverter; the mirrored curve is that of a second inverter.](../../figures/inverter_03.png)

**Computed output.**

```
peak gain: 35.9 from the curve, 36.4 from (g_mn + g_mp)/(g_dsn + g_dsp)
V_IL = 0.457, V_IH = 0.539, V_OL = 0.033, V_OH = 0.969 V  ->  NM_L = 0.424, NM_H = 0.429 V
```

The dashed curve is the same inverter with its axes exchanged: a second one that feeds the first. The two outer crossings are stable, the middle one is not. This pair is the storage cell of an **SRAM**. The open area between the curves (the "butterfly") measures how much noise it survives.

## How low can the supply go?

A logic gate needs $`|A_v|>1`$. Below threshold both currents are exponential, $`I\propto e^{V_{GS}/mV_T}(1-e^{-V_{DS}/V_T})`$, and at $`V_{in}=V_{out}=V_{DD}/2`$ the gain formula gives

```math
|A_v|=\frac{e^{V_{DD}/2V_T}-1}{m}>1\;\Rightarrow\;\boxed{\;V_{DD}>2V_T\ln(1+m)\approx40\ \text{mV}\;}
```

This is the ideal limit of a single gate (Swanson and Meindl, 1972). In practice the spread of $`V_t`$ (chapter 23) and the speed set a much higher one.

![CMOS Inverter: Transfer curves and noise margins at five supply voltages.](../../figures/inverter_04.png)

**Computed output.**

```
V_DD = 1.0 V: V_M/V_DD = 0.50, peak gain  36.1, noise margins 0.42 and 0.43 of V_DD
V_DD = 0.7 V: V_M/V_DD = 0.51, peak gain  44.1, noise margins 0.46 and 0.44 of V_DD
V_DD = 0.5 V: V_M/V_DD = 0.52, peak gain  42.4, noise margins 0.46 and 0.42 of V_DD
V_DD = 0.3 V: V_M/V_DD = 0.53, peak gain  42.6, noise margins 0.43 and 0.38 of V_DD
V_DD = 0.2 V: V_M/V_DD = 0.54, peak gain  28.1, noise margins 0.41 and 0.32 of V_DD
ideal limit with m = 1.2: 41 mV
```

The gate works as an inverter even at 0.2 V, below the threshold voltage of both transistors. What it loses is speed, as the next section shows.

## Delay and energy

**Load.** An output usually drives the gates of the next stage. For a *fan-out* of 4, $`C_L=4(W_n+W_p)\,C_g`$, with the gate capacitance per width $`C_g`$ from the simulated gate charge.

**Delay.** When the input jumps to $`V_{DD}`$, the n-MOSFET discharges $`C_L`$ alone. The time to reach $`V_{DD}/2`$ is

```math
t_{HL}=\int_{V_{DD}/2}^{V_{DD}}\frac{C_L\,dV}{W_nI_n(V_{DD},V)}\approx\frac{C_LV_{DD}}{2I_{on}} .
```

The rising edge uses the p-MOSFET in the same way.

**Energy.** Each full cycle takes the charge $`C_LV_{DD}`$ from the supply at the voltage $`V_{DD}`$:

```math
\boxed{\;E=C_LV_{DD}^2\;}
```

Half of it heats the p-MOSFET, half the n-MOSFET, *whatever their resistance*. Only $`C_L`$ and $`V_{DD}`$ count.

![CMOS Inverter: Delay and energy against the supply voltage, and delay against the width ratio.](../../figures/inverter_05.png)

**Computed output.**

```
C_g: n 1.41, p 1.44 fF/um;  load 15.4 fF;  falling 16.9 ps, rising 21.9 ps, mean 19.4 ps;  energy 15.4 fJ per cycle
from 1.0 to 0.5 V: energy 5.6 times less, delay 6.6 times more
both edges equal at r0 = 2.20; fastest at W_p/W_n = 1.50 (19.3 ps), sqrt(r0) = 1.48
```

**The width ratio again.** A wider p-MOSFET charges the output faster, but it also loads the stage before. Let $`r_0`$ be the ratio that makes both edges equally fast; it is the ratio of the *on-currents*. With $`C_L\propto1+r`$ and the sum of both edges $`\propto1+r_0/r`$, the delay $`\propto(1+r)(1+r_0/r)`$ is smallest at $`r=\sqrt{r_0}`$. So three goals give three ratios here: about 1.5 for the shortest mean delay, 1.7 for $`V_M=V_{DD}/2`$, 2.2 for equal edges. The minimum is flat, so a designer can choose almost freely between them.

## An aged inverter

In chapter 24 a p-MOSFET whose gate is always on shifted by 57 mV in 10 years. We shift its table by that much and look at the gate.

**Computed output.**

```
V_M: 0.500 -> 0.474 V;  NM_L: 0.424 -> 0.407 V, NM_H: 0.429 -> 0.465 V;  rising edge +16 % slower
```

The logic still works: the threshold moves by about half of the shift. What suffers is the **speed** of the rising edge. A designer must leave this margin in the timing from the first day.

## Limits of this model

- **Static tables.** The delay uses the direct current at each voltage and an ideal step at the input. Real input edges are slower and add to the delay.
- **Only gate capacitance.** Wires and the drain junctions also load the output, often as much as the gates.
- **Constant low-field mobility** (300 and 125 cm²/Vs), the default of `pmmd`. With the field-dependent mobility of chapter 30 the holes lose more, and the width ratios become larger.
- **Nominal devices.** Random dopants (chapter 23) make the two halves unequal; that limits SRAM at a low supply.
- **The aged table** has only a shifted threshold, not the lower mobility.

## Conclusions

1. The transfer curve follows from $`W_nI_n=W_pI_p`$ at every input voltage. Two tables are enough.
2. $`V_M=[V_{tn}+r(V_{DD}-|V_{tp}|)]/(1+r)`$ depends weakly on the widths; $`V_M=V_{DD}/2`$ needs a p-MOSFET wider by the ratio of the currents.
3. The gain is $`(g_{mn}+g_{mp})/(g_{dsn}+g_{dsp})`$. It restores the logic levels and gives the noise margins.
4. The gate works far below threshold, down to an ideal limit of about 40 mV. Speed, not function, sets the supply.
5. Energy is $`C_LV_{DD}^2`$, delay about $`C_LV_{DD}/2I_{on}`$. A lower supply saves energy and costs speed.

**Try it:** `pmmd inverter --show`, `pmmd inverter --wp-wn 1,auto,3 --show`, `pmmd inverter --vdd 0.6 --show`.

**Possible extensions:** transient simulation, ring oscillator, SRAM butterfly with random dopants, aged tables from `pmmd aging`.
