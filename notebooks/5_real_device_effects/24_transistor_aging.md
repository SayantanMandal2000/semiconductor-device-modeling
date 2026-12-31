# Transistor Aging: Bias Temperature Instability and Hot Carriers

**Abstract.** A transistor changes while it works. Bonds at the Si/SiO₂ interface break, the broken bonds trap charge, $`V_t`$ rises and the current falls. In this notebook we:

1. Relate the trap density $`N_{it}`$ to the shift of $`V_t`$: $`\Delta V_t=qN_{it}/C_{ox}`$.
2. Derive the time law of **BTI** from the reaction–diffusion model:

```math
N_{it}\propto t^{1/6}
```

and check it by solving the diffusion equation, including the recovery when the stress stops.
3. Derive the energy of **hot carriers** at the drain from an energy balance, and why their damage is localized and grows as $`t^{1/2}`$.
4. Put both kinds of traps into the 2D device, and see why the same number of traps does something different at the drain than in mid-channel.
5. Extrapolate to 10 years: which mechanism wins, and the highest supply voltage.

**Builds on:** Chapter 10 (MOS Capacitor) ($`V_t`$, interface charge), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 21 (Velocity Saturation) (field at the drain), Chapter 23 (Random Dopant Fluctuation) (adjoint method).

**About the numbers.** The time laws and the shapes along the channel are derived here. The *magnitudes* depend on how the oxide was made, by an order of magnitude; the constants are typical values, and real lifetimes need stress data.

## Setup

The device has $`L=100`$ nm, $`t_{ox}=2`$ nm, $`N_A=10^{18}`$ cm⁻³ and is stressed at 398 K (125 °C), the usual worst case of a hot chip.

**Computed output.**

```
10 years = 3.16e+08 s
```

## What traps do to the transistor

**Origin.** At the Si/SiO₂ interface some silicon atoms have no partner in the oxide. The factory ties these bonds up with hydrogen (Si–H). Stress breaks them again:

```math
\text{Si–H}\;\rightarrow\;\text{Si}^\bullet+\text{H}.
```

The dangling bond Si$`^\bullet`$ is a trap. There are about $`N_0\approx5\times10^{12}`$ cm⁻² bonds to break.

**Charge.** A filled trap holds a carrier of the channel: an electron in the nMOS, a hole in the pMOS. The gate has to balance this charge, so in both cases $`|V_t|`$ rises:

```math
\boxed{\;\Delta V_t=\frac{qN_{it}}{C_{ox}}\;}
```

**Mobility.** Charged traps scatter the carriers: $`\mu=\mu_0/(1+\alpha N_{it})`$.

**Scale.** The density of silicon atoms at the surface is $`7\times10^{14}`$ cm⁻². One broken bond per 7000 surface atoms is enough for 9 mV.

**Computed output.**

```
N_it = 1e+10 cm^-2:  Delta V_t =     0.9 mV,  mobility x 0.998
N_it = 1e+11 cm^-2:  Delta V_t =     9.3 mV,  mobility x 0.980
N_it = 5e+11 cm^-2:  Delta V_t =    46.4 mV,  mobility x 0.909
N_it = 5e+12 cm^-2:  Delta V_t =   464.0 mV,  mobility x 0.500
```

## BTI: the reaction–diffusion model

**Reaction.** Bonds break at the rate $`k_F`$ and heal when a hydrogen atom comes back, $`k_R`$:

```math
\frac{dN_{it}}{dt}=k_F(N_0-N_{it})-k_RN_{it}H(0,t).
```

Both terms on the right soon become much larger than their difference. With $`N_{it}\ll N_0`$:

```math
N_{it}\,H(0,t)\approx\frac{k_FN_0}{k_R}\equiv A .
```

**Diffusion.** Hydrogen atoms pair up to H₂, $`H_2(0)=K\,H(0)^2`$, and H₂ diffuses away. After the time $`t`$ it has reached about $`\sqrt{Dt}`$. With a triangular profile, and two broken bonds per molecule:

```math
N_{it}=2\int_0^\infty H_2\,dx\approx H_2(0)\sqrt{Dt}=K\,H(0)^2\sqrt{Dt}.
```

**Eliminate $`H(0)=A/N_{it}`$:**

```math
N_{it}=\frac{KA^2}{N_{it}^2}\sqrt{Dt}\;\Rightarrow\;\boxed{\;N_{it}=(KA^2)^{1/3}\,(Dt)^{1/6}\;}
```

**Physical meaning.** The damage is limited by how fast hydrogen gets out of the way. The more bonds are broken, the more hydrogen waits at the interface and heals them. That is why it slows down so much. If the hydrogen stayed atomic, the same steps would give $`t^{1/4}`$.

**Recovery.** When the stress stops ($`k_F=0`$), the hydrogen near the interface diffuses back and heals bonds. We solve the diffusion equation numerically (in units with $`A=K=D=1`$) to check the exponent and to see the recovery.

![Transistor Aging: Reaction–diffusion model: growth of the traps under stress and their recovery.](../../figures/transistor_aging_01.png)

**Computed output.**

```
exponent from the diffusion equation: 0.1667   (1/6 = 0.1667)
prefactor N / t^(1/6): 1.425   (triangular profile: 1)
after a rest as long as the stress, 46 % of the traps are left
```

**What is still debated.** Measured recovery starts within microseconds and spreads over many decades of time, much wider than panel (b). Today part of BTI is attributed to carriers trapped inside the oxide, which this model does not have. The $`t^{1/6}`$ law for long stress describes measurements well, and that is what is used below.

## BTI: field and temperature

The oxide field pulls on the bond and lowers the barrier for breaking it, so $`k_F`$ rises exponentially with $`E_{ox}`$. Reaction and diffusion are thermally activated. Altogether:

```math
N_{BTI}=N_B\,e^{\Gamma(E_{ox}-E_r)}\,e^{-\frac{E_a}{k}\left(\frac1T-\frac1{T_r}\right)}\Big(\frac{t}{10\text{ years}}\Big)^{1/6}
```

| Constant | Value | |
|---|---|---|
| $`N_B`$ | $`4\times10^{11}`$ cm⁻² (pMOS), $`10^{11}`$ (nMOS) | at $`E_r=5`$ MV/cm, $`T_r=398`$ K, 10 years |
| $`\Gamma`$ | 0.6 cm/MV | field acceleration |
| $`E_a`$ | 0.1 eV | of $`N_{BTI}`$ (that of the lifetime is $`E_a/n=0.6`$ eV) |

The small exponent makes the **lifetime** very sensitive: if a stress factor doubles $`N`$, the lifetime falls by $`2^6=64`$.

**Computed output.**

```
nMOS at 1.2 V: E_ox = 4.76 MV/cm mid-channel, N_BTI = 8.60e+10, highest N_HCI = 2.42e+12 cm^-2
pMOS at 1.2 V: E_ox = 4.56 MV/cm mid-channel, N_BTI = 2.97e+11, highest N_HCI = 5.38e+11 cm^-2
```

## Hot carriers: how much energy do they have?

**Energy balance.** A carrier gains energy from the field and gives it to phonons, which takes the relaxation length $`\ell_e\approx65`$ nm:

```math
\frac{dw}{dx}=qF(x)-\frac{w-w_0}{\ell_e}\;\Rightarrow\;w(x)-w_0=q\int_0^xF(x')\,e^{-(x-x')/\ell_e}\,dx'\equiv q\,\ell_e\,F_e(x).
```

$`F_e`$ is the field *averaged over the way the carrier came*. The energy peaks behind the field peak and can never exceed $`qV_{DS}`$.

**Probability to be hot.** To reach an energy $`\phi`$ a carrier must fly the distance $`\phi/(qF_e)`$ without a collision. With the mean free path $`\lambda`$ the probability is $`e^{-\phi/(q\lambda F_e)}`$. The rate of broken bonds is the current times this probability.

**Time law.** Hot carriers knock the hydrogen away for good, so there is little healing; experiments give $`t^{1/2}`$ approximately. In total:

```math
N_{HCI}=\sum_iN_i\Big[\frac{I_D}{I_r}\,e^{-\frac{\phi_i}{q\lambda}\left(\frac1{F_e}-\frac1{F_r}\right)}\,\frac{t}{10\text{ years}}\Big]^{1/2}
```

**Two ways to break a bond.** One hot carrier with $`\phi_1=1.5`$ eV (the energy of the bond), or many colder ones that shake it loose together, $`\phi_2=0.5`$ eV. The first gives a sharp peak at the drain, the second a shoulder into the channel. The original "lucky electron" model used 3.7 eV and one carrier; stress tests below 3 V showed that this is too strict.

![Transistor Aging: Field, carrier energy and the traps left by both mechanisms along the channel.](../../figures/transistor_aging_02.png)

**Computed output.**

```
largest F_e = 1.34e+05 V/cm: mean energy gained 0.87 eV of the 1.2 eV available
```

## The same traps, a different place

We move a strip of traps, 10 nm wide with $`10^{12}`$ cm⁻², along the channel. With the adjoint method of chapter 23 no new solution is needed: the change of the current is $`-\boldsymbol\lambda\cdot\delta\mathbf R`$, with $`\delta\mathbf R`$ the residual caused by the traps. We look at $`V_t`$ and at the linear on-current.

![Transistor Aging: Effect of a strip of traps against its position in the channel.](../../figures/transistor_aging_03.png)

**Computed output.**

```
strip at 50 nm: 22.9 mV, 2.8 %;   at 90 nm: 1.1 mV, 2.0 %
```

**Threshold** is decided at the top of the barrier, in mid-channel. Traps near the drain hardly move it. **The on-current** flows through the whole channel in series, so every place counts nearly the same. That is why HCI is monitored by the current, and BTI by $`V_t`$.

## Ten years of operation

![Transistor Aging: Loss of the linear current over ten years, nMOS and pMOS.](../../figures/transistor_aging_04.png)

**Computed output.**

```
nMOS after 10 years: V_t shift BTI 8.5, HCI 0.5 mV; current loss BTI 2.1, HCI 1.7 %
pMOS after 10 years: V_t shift BTI 29.6, HCI 0.1 mV; current loss BTI 7.2, HCI 0.4 %
nMOS solved in full: 9.1 mV (linear 9.0), 4.0 % (linear 3.8)
pMOS solved in full: 30.4 mV (linear 29.7), 7.5 % (linear 7.6)
```

**Slopes.** On the log–log plot BTI has the slope 1/6 and HCI 1/2. A short test sees mostly BTI; HCI catches up over the years. Extrapolating the total with one straight line would miss that.

## Lifetime and the accelerated test

**Lifetime** is the time to $`\Delta V_t=50`$ mV or 10 % less current. For one power law $`\Delta=B(V)\,t^n`$:

```math
t_{life}=\Big(\frac{\Delta_{max}}{B(V)}\Big)^{1/n}.
```

**Why tests are done at high voltage.** At the operating voltage nothing visible happens in a week. At a higher voltage $`B`$ is larger and the limit is reached in hours; the lifetime is then extrapolated down in voltage. The small $`n`$ makes the extrapolation risky: an error of 10 % in $`\Delta`$ is an error of $`1.1^6=1.8`$ times in the BTI lifetime.

![Transistor Aging: Lifetime against the supply voltage.](../../figures/transistor_aging_05.png)

**Computed output.**

```
nMOS lifetime (years): 1.0 V: 4.9e+03, 1.2 V: 5.6e+02, 1.4 V: 79, 1.6 V: 12, 1.8 V: 1.5 -> highest V_DD 1.62 V
pMOS lifetime (years): 1.0 V: 6.7e+02, 1.2 V: 50, 1.4 V: 3.6, 1.6 V: 0.23, 1.8 V: 0.013 -> highest V_DD 1.32 V
```

## Worked example: a pMOS that must last 10 years at 1.2 V

**The worst case** is not a switching transistor but one whose gate stays on with no drain current, as in an inverter with a constant input or an SRAM cell that keeps its bit. The oxide field is then high along the *whole* channel. The pMOS suffers most, so if it passes, the others do.

**The question:** which oxide thickness and temperature give 10 years at 1.2 V, and what does it cost in current?

![Transistor Aging: Design study: highest supply voltage and on-current for five oxide and temperature choices.](../../figures/transistor_aging_06.png)

**Computed output.**

```
 t_ox    T      after 10 years at 1.2 V      highest V_DD    I_on (uA/um)
 (nm)   (°C)   V_t shift    current loss    for 10 years    new    aged
 2.0    125        56 mV        13.5 %          1.08 V       332    291
 2.3    125        43 mV         9.9 %          1.20 V       275    249
 2.0     85        41 mV        10.1 %          1.19 V       365    331
 2.1     85        37 mV         9.0 %          1.24 V       341    313
 2.3     85        31 mV         7.4 %          1.33 V       301    280
```

**What we learn.**
- The original device fails. A thicker oxide lowers the field, and traps depend *exponentially* on the field, so 0.3 nm is enough to reach 1.2 V. The price is paid from the first day: about 17 % less current.
- Cooling helps as much and makes the device *faster*. The weak activation energy (0.1 eV) is amplified by the exponent: 28 % fewer traps mean a life $`0.72^{-6}\approx7`$ times longer.
- A supply varies by up to 10 %, so the limit should be near 1.32 V. That needs both.
- The order of the steps is general: find the worst case, try each lever alone, look at its price, combine. The voltages are not: they follow from the typical constants of section 4.

## Limits of this model

- **Magnitudes.** $`N_B`$, $`N_i`$ and $`\phi_i`$ are typical values, not those of a given process. The slope of the HCI lifetime with voltage depends on $`\phi_i`$ and must be fitted too.
- **No recovery.** The device is stressed all the time (direct current). A switching gate recovers in between, so the BTI values are upper limits.
- **Fresh-device stress.** The traps do not change the field that creates them.
- **All traps filled.** In reality the charge depends on the gate voltage, which also raises the subthreshold swing.
- **Not included:** trapping deep in high-k layers (PBTI), oxide breakdown, and the spread from device to device (few traps, as few dopants in chapter 23).

## Conclusions

1. Broken Si–H bonds trap charge: $`\Delta V_t=qN_{it}/C_{ox}`$, about 9 mV per $`10^{11}`$ cm⁻² at $`t_{ox}=2`$ nm.
2. **BTI** needs the oxide field and heat. The diffusion of hydrogen limits it, which gives $`t^{1/6}`$. It acts on the whole channel, moves $`V_t`$, and partly recovers.
3. **HCI** needs current and energy. The carriers' energy follows the field with a delay of $`\ell_e\approx65`$ nm, so the damage sits at the drain. It costs current rather than $`V_t`$, and grows as $`t^{1/2}`$.
4. In this model the pMOS is limited by BTI. In the nMOS both contribute, with HCI catching up over the years.
5. The worst case is a pMOS whose gate stays on. Oxide thickness and temperature buy lifetime, each at its own price.
6. Because $`n`$ is small, lifetimes react extremely strongly to voltage and field. Absolute lifetimes need stress data of the real process.

**Try it:** `pmmd aging --show`, `pmmd aging --type p --show`, `pmmd aging --stress-vds 0 --show` (BTI alone), `pmmd aging --vdd 1.5 --show`.

**Possible extensions:** recovery and duty cycle from the reaction–diffusion model, voltage-dependent trap filling, random numbers of traps, aging of the CMOS inverter.
