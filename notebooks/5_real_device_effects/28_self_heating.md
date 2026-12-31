# Self-Heating: the Transistor Warms Itself

**Abstract.** A transistor that carries current turns the power $`I_DV_{DS}`$ into heat in a volume of a few hundred nm³ per nm of width. In this notebook we:

1. Derive the heat equation and where the heat is released.
2. Derive the thermal resistance of a bulk wafer and of a buried oxide.
3. Derive the feedback of the temperature on the current, and when the output conductance becomes negative.
4. Solve current and temperature together in the 2D device.
5. Estimate how fast the device heats up, and why fast circuits see less of it.

**Builds on:** Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 15 (output conductance), Chapter 21 (Velocity Saturation).

## Setup

**Computed output.**

```
thermal conductivity: Si 1.48 W/(cm K), SiO2 0.014 W/(cm K): the oxide conducts 106 times worse
1 K cm/W = 10 K um/mW, the unit used for the thermal resistance of a device of width W
```

## Heat: where it comes from and where it goes

**Source.** A carrier falling through the potential difference $`-d\phi_n`$ loses the energy $`q\,d\phi_n`$ to the lattice. Per volume this is Joule's heat

```math
H=\mathbf J\cdot\mathbf F,\qquad\mathbf F=-\nabla\phi_n,\qquad\int H\,dA=I_DV_{DS}\ \text{per width}.
```

In saturation most of $`V_{DS}`$ drops near the drain, so most of the heat is released there.

**Flow.** Heat flows down the temperature gradient (Fourier). In the steady state what flows out of a volume is what is released in it:

```math
\boxed{\;\nabla\cdot(k\nabla T)=-H\;},\qquad k_{Si}=1.48\Big(\frac T{300}\Big)^{-1.3}\ \frac{\text W}{\text{cm K}} .
```

It is the same equation as Poisson's, with $`T`$ for $`\psi`$, $`k`$ for $`\varepsilon`$ and $`H`$ for $`\rho`$. So everything known about capacitance can be reused for heat.

## Thermal resistance

$`\Delta T=R_{th}P`$, like $`V=RI`$. We quote $`R'=R_{th}W`$ with the power per width.

**Bulk.** The heat spreads into the wafer from a strip of length $`\ell`$ and width $`W\gg\ell`$. The capacitance of a flat strip gives, through the analogy,

```math
\boxed{\;R'=\frac{\ln(4W/\ell)}{\pi k}\;}
```

A wider device is hotter: at the middle of a wide strip the heat can only leave sideways across the strip.

**Buried oxide (SOI).** The oxide of thickness $`t_{box}`$ is a poor conductor. The heat first runs sideways in the silicon film (thickness $`t_{Si}`$) under source and drain, and leaks through the oxide on the way, like the current in a leaky cable:

```math
k_{Si}t_{Si}\frac{d^2\Delta T}{dx^2}=\frac{k_{ox}}{t_{box}}\Delta T\;\Rightarrow\;\Delta T\propto e^{-x/\ell_h},\qquad\ell_h=\sqrt{\frac{k_{Si}t_{Si}t_{box}}{k_{ox}}} .
```

Each side is a cooling fin with the conductance $`k_{Si}t_{Si}/\ell_h`$:

```math
\boxed{\;R'\approx\frac12\sqrt{\frac{t_{box}}{k_{ox}k_{Si}t_{Si}}}\;}
```



**Computed output.**

```
bulk, strip of 180 nm:
  W =     1 um: R' =   6.7 K um/mW
  W =    10 um: R' =  11.6 K um/mW
  W =   100 um: R' =  16.6 K um/mW
buried oxide, silicon 120 nm thick:
  t_box =  25 nm: R' =  15.9 K um/mW, fin length 0.56 um
  t_box = 145 nm: R' =  38.2 K um/mW, fin length 1.36 um
  t_box = 400 nm: R' =  63.4 K um/mW, fin length 2.25 um
```

## Feedback on the current

Two effects oppose each other:
- mobility and saturation velocity fall ($`\mu\propto T^{-1.5}`$): **less** current;
- $`V_t`$ falls by 0.5–1 mV per K: **more** current.

At low overdrive the second wins, at high overdrive the first. There, write $`I_D=I_0(1-\alpha\Delta T)`$ with $`\Delta T=R'I_DV_{DS}`$:

```math
I_D=\frac{I_0}{1+\alpha R'I_0V_{DS}} .
```

**Output conductance.** Let $`I_0=I_s(1+\lambda V_{DS})`$ be the current without heating. Differentiating, for small corrections:

```math
\boxed{\;g_{ds}\approx\lambda I_s-\alpha R'I_s^2\;}
```

Heating is quadratic in the current. **It turns negative when $`R'>\lambda/(\alpha I_s)`$.**

![Self-Heating: Output curve and channel temperature with self-heating, bulk and buried oxide.](../../figures/self_heating_01.png)

**Computed output.**

```
alpha = 1.98 per 1000 K at V_GS = 1.2 V, V_DS = 1.2 V
bulk                : channel 313 K, peak 316 K, R' = 11.8 K um/mW; I_D 916 uA/um (-2.5 %; formula 916); g_ds 54 -> 34 uS/um
                      heat released / (I_D V_DS) = 1.000000
145 nm buried oxide : channel 344 K, peak 347 K, R' = 42.5 K um/mW; I_D 861 uA/um (-8.4 %; formula 858); g_ds 54 -> -11 uS/um
                      heat released / (I_D V_DS) = 1.000000
```

The simple formula with $`\alpha`$ and $`R'`$ is close to the 2D solution. On the buried oxide the current falls with $`V_{DS}`$: a negative output conductance, the classic sign of self-heating in a measured curve.

## Where it is hot

![Self-Heating: Temperature map of the bulk device, and temperature and heat along the surface.](../../figures/self_heating_02.png)

**Computed output.**

```
half of the heat is released in the last 13 nm of the channel
```

The heat is released in a narrow peak, but the temperature is a wide bump: heat conduction smooths it, as Poisson's equation smooths a point charge.

## How fast?

With the heat capacity $`c`$ per volume, the heat equation gets a time term, $`c\,\partial T/\partial t=\nabla\cdot(k\nabla T)+H`$. Heat spreads over the distance $`r`$ in the time

```math
t\approx\frac{r^2}{D},\qquad D=\frac kc\approx0.9\ \text{cm}^2/\text s\ \text{(silicon)}.
```

We solve the radial equation for a line of heat in bulk silicon, as a model of the transistor in the wafer.

![Self-Heating: Temperature rise after switching on the power.](../../figures/self_heating_03.png)

**Computed output.**

```
 10 % of the rise after 8.8e-12 s
 50 % of the rise after 2.4e-10 s
 90 % of the rise after 2.9e-09 s
```

**What it means.** A logic gate switches in about 10 ps and then rests. The temperature cannot follow the single pulses; it follows the *average* power, which is much lower. Analogue circuits with a constant current see the full effect. And a measurement of $`g_{ds}`$ at low frequency includes the heating, while one at 1 GHz largely does not.

## Limits of this model

- **Fourier's law.** The hot spot is smaller than the free path of the heat-carrying phonons (100–300 nm), so its real temperature is higher.
- **Contacts and neighbours.** Heat leaving through the metal contacts makes the device cooler, neighbouring devices make it hotter. A *measured* $`R_{th}`$ contains both: use `--rth` for absolute numbers.
- **Buried oxide.** `--box` changes only the heat flow. The device stays electrically a bulk one.
- **Energy lag.** Hot electrons give their energy to the lattice a little later, partly inside the drain.

## Conclusions

1. The heat $`I_DV_{DS}`$ is released near the drain, and spreads by the same equation as an electric potential.
2. $`R'=\ln(4W/\ell)/(\pi k)`$ in bulk; on a buried oxide the source and drain act as fins, and $`R'`$ is several times larger.
3. The loss of current is $`\alpha R'I_DV_{DS}`$. When it grows faster than the drain voltage helps, $`g_{ds}`$ becomes negative.
4. The device reaches its temperature only after nanoseconds to microseconds, so fast circuits respond to the average power.

**Try it:** `pmmd heat --show`, `pmmd heat --box 145nm --show`, `pmmd heat --rth 50 --show`.

**Possible extensions:** transient self-heating in the 2D solver, heat through the contacts, FinFET and nanosheet, thermal coupling between devices.
