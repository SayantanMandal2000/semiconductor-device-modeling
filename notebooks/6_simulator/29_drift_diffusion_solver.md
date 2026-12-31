# How the Simulator Works: From Three Equations to an I–V Curve

**Abstract.** Everything computed in part 5 rests on one program, the 2D drift–diffusion solver of `pmmd`. In this notebook we build its main ideas from scratch and test them:

1. The equations: Poisson for the potential, continuity for the electrons.
2. **Finite volumes:** how a differential equation becomes a system of balances between cells.
3. Why the obvious discretization of the current fails, and the **Scharfetter–Gummel** formula that does not.
4. **Newton's method** for the nonlinear Poisson equation.
5. The **Gummel loop** that couples both, and when it becomes slow.
6. Checks: does the current balance, does the grid matter, does an independent theory agree?

**Builds on:** Chapter 11 (Exact MOS Electrostatics), Chapter 14 (MOSFET I–V: Charge-Sheet and GCA), Chapter 19 (Short-Channel Effects).

## The equations

**Poisson.** The charge bends the potential:

```math
\nabla\cdot(\varepsilon\nabla\psi)=-q\,(p-n+N_D-N_A).
```

**Continuity.** In the steady state no electrons pile up. With no generation or recombination in the channel:

```math
\nabla\cdot\mathbf J_n=0,\qquad \mathbf J_n=q\mu_n n\,\mathbf E+qD_n\nabla n=-q\mu_nn\nabla\phi_n .
```

The first form says drift plus diffusion. The second says the same with one driving force, the quasi-Fermi potential $`\phi_n`$, defined by

```math
n=n_ie^{(\psi-\phi_n)/V_T}.
```

**Simplification.** In an n-MOSFET the holes carry almost no current. They stay in equilibrium with the body, $`\phi_p=V_B`$, so their continuity equation is not needed.

**Contacts.** Source and drain: charge neutral, with $`\phi_n=0`$ and $`V_{DS}`$. Body: $`\phi_n=V_B`$. Gate: fixed potential $`V_{GS}`$ minus the work-function term. Everywhere else nothing flows out.

**Computed output.**

```
doping 1e+16 cm^-3: Debye length  40.9 nm
doping 1e+18 cm^-3: Debye length   4.1 nm
doping 1e+20 cm^-3: Debye length   0.4 nm
```

The Debye length is the distance over which the charge screens a disturbance. The grid must resolve it where the potential bends: a fraction of a nm at the oxide, a few nm deep in the body.

## Finite volumes

Cover the device with a grid and give each node the cell around it. Integrate the continuity equation over the cell and use Gauss's theorem:

```math
\int_{cell}\nabla\cdot\mathbf J\,dA=\sum_{\text{neighbours }j}J_{ij}\,w_{ij}=0,
```

where $`w_{ij}`$ is the length of the face between the cells $`i`$ and $`j`$. What leaves one cell enters the next **exactly**, whatever the grid. So the discrete device conserves charge, and the source current equals the drain current. A finite-difference scheme does not guarantee this.

Poisson's equation is treated the same way: the flux is $`\varepsilon(\psi_j-\psi_i)/h_{ij}`$ and the right side is the charge of the cell.

## The current between two nodes

**The obvious way** takes the mean density and the difference quotient. With $`u=(\psi_b-\psi_a)/V_T`$:

```math
J_{ab}=\frac{q\mu V_T}{h}\Big[(n_b-n_a)-\frac{n_a+n_b}2\,u\Big].
```

For $`|u|>2`$ the coefficient of one of the densities changes sign. The solution then oscillates and gives **negative densities**. At a junction $`u`$ reaches 10–40 between neighbouring nodes, so this always happens unless the grid is extremely fine.

**Scharfetter and Gummel (1969).** Along the short edge take the field and the *current* as constant, not the density, and solve

```math
J=q\mu\Big(-n\frac{d\psi}{dx}+V_T\frac{dn}{dx}\Big),\qquad n(0)=n_a,\;n(h)=n_b
```

exactly. It is a linear first-order equation with an exponential solution:

```math
\boxed{\;J_{ab}=\frac{q\mu V_T}{h}\,\big[n_bB(u)-n_aB(-u)\big],\qquad B(u)=\frac u{e^u-1}\;}
```

- $`u\to0`$: pure diffusion, $`B=1`$.
- $`|u|\gg1`$: pure drift, taking the density from the side the carriers *come from* (upwind).
- Both coefficients are always positive, so the densities stay positive.

**Test.** Carriers in a constant field, 20 cells, with a potential step of $`u=5`$ per cell. The exact solution is known.

![The Simulator: Carrier density with the central difference and with Scharfetter–Gummel.](../../figures/simulator_01.png)

**Computed output.**

```
u =  0.5: lowest density: central     1.00, SG 1.00;  largest error: central 7.1e-02, SG 8e-15
u =  5.0: lowest density: central    -2.86, SG 1.00;  largest error: central 3.9e+00, SG 4e-16
u = 40.0: lowest density: central    -9.82, SG 1.00;  largest error: central 1.1e+01, SG 0e+00
```

Scharfetter–Gummel is exact at the nodes, for *any* step. That is the reason why device simulation became practical.

## Newton's method for Poisson's equation

With $`\phi_n`$ fixed, $`n`$ and $`p`$ depend exponentially on $`\psi`$, so Poisson's equation $`F(\psi)=0`$ is nonlinear. Linearize it at the present guess and solve for the correction:

```math
\frac{\partial F}{\partial\psi}\,\delta\psi=-F,\qquad\psi\leftarrow\psi+\delta\psi .
```

$`\partial F/\partial\psi`$ holds the Laplace operator and $`-q(n+p)/V_T`$ on the diagonal: the screening. Near the solution the error is **squared** in every step.

**Damping.** Far from the solution the exponential would overshoot by many decades. The step is limited to 0.3 V.

![The Simulator: Newton's method for Poisson's equation: solution and convergence.](../../figures/simulator_02.png)

**Computed output.**

```
depletion        : 8 steps; the last ones: 3e-04, 6e-07, 4e-12, 4e-17 V
threshold        : 9 steps; the last ones: 3e-03, 4e-05, 1e-08, 2e-15 V
strong inversion : 10 steps; the last ones: 2e-04, 2e-07, 5e-13, 6e-17 V
```

## The Gummel loop

The two equations depend on each other. Gummel's idea (1964) is to solve them in turn:

1. Poisson with $`\phi_n`$ fixed (Newton) → $`\psi`$.
2. Mobility from the new field.
3. Continuity with $`\psi`$ fixed. With Scharfetter–Gummel it is **linear** in $`n`$: one sparse solve.
4. New $`\phi_n=\psi-V_T\ln(n/n_i)`$. Back to 1 until $`\phi_n`$ stops changing.

**Why keep $`\phi_n`$ and not $`n`$ in step 1?** With $`n`$ fixed, Poisson would not see how the electrons screen the field, and the loop would diverge. Holding $`\phi_n`$ lets $`n`$ react.

**Speed.** Below threshold the electrons hardly influence $`\psi`$, and a few turns are enough. In strong inversion with a high $`V_{DS}`$ both equations are strongly coupled, and the loop needs many more. We follow it by hand:

![The Simulator: Convergence of the Gummel loop in the off and on state.](../../figures/simulator_03.png)

**Computed output.**

```
off, 50 mV : change of phi_n below 1 uV after 7 turns
on, 50 mV  : change of phi_n below 1 uV after 9 turns
on, 1 V    : change of phi_n below 1 uV after more than 60 turns
```

**In a sweep** each bias point starts from the previous ones (extrapolated), which saves many turns. If a point does not converge, the step in voltage is halved.

## Can we trust it?

**Check 1: charge balance.** The currents at the source and the drain must agree.

**Check 2: the grid.** A finer grid must not change the answer.

**Check 3: independent theory.** For a long channel at a small $`V_{DS}`$ the current is that of a resistor made of the inversion charge,

```math
I_D=\mu\,\frac WL\,Q_{inv}V_{DS},
```

valid above *and* below threshold. We take $`Q_{inv}`$ from a different program, the 1D solver of the C–V module, which knows nothing of the current equation. It is the mean charge between source ($`V=0`$) and drain, for which a shift of $`V_{DS}/2`$ in the gate voltage stands in.

![The Simulator: The 2D simulator against an independent 1D theory over many decades of current.](../../figures/simulator_04.png)

**Computed output.**

```
check 1 and 2: V_GS = V_DS = 1 V, L = 100 nm
  channel grid    nodes    I_D (uA/um)    |I_S - I_D| / I_D
     4.0 nm        4453        674.2              2e-11
     2.0 nm        6643        671.5              2e-11
     1.0 nm       11023        671.0              6e-12
check 3: over 5.7 decades of current the difference is between -0.2 % and +6.7 %
```

**Reading the checks.**
- The currents at both ends agree to about eleven digits, on every grid: finite volumes at work.
- From 4 to 1 nm the current changes by less than 0.5 %. The default grid (2 nm) is fine for most purposes. A finer one also slows the Gummel loop down: at 0.5 nm this bias point needs more than the 300 turns allowed, although its current (670.8) is already right.
- In strong inversion the two programs agree within 1 %. Below threshold the 2D current is 6–7 % higher. There the source and drain junctions take away a few ten nm of the channel, so the barrier is shorter than the distance between the junctions, which the simple formula does not know. With $`L=100`$ nm the same effect is the short-channel effect of chapter 19.

## What was left out

- **Hole current, generation and recombination.** Leakage is added afterwards (chapter 27); breakdown is not possible.
- **Carrier energy.** The velocity follows the local field, with the saturation of chapter 21. Below about 50 nm the real velocity can overshoot.
- **Boltzmann statistics.** In the source and drain at $`10^{20}`$ cm⁻³ Fermi–Dirac statistics would be more accurate.
- **The third dimension.** The device is the same along its width.

**How the additions of part 5 fit in.** The quantum correction and the poly gate are one more equation inside step 1. Self-heating wraps a third equation around the loop. Random dopants and aging use the same discrete equations, linearized.

## Conclusions

1. Finite volumes conserve the current exactly on any grid.
2. The central difference gives negative densities when the potential changes by more than $`2V_T`$ per cell. Scharfetter–Gummel solves the current equation exactly along each edge and is stable for any step.
3. Newton's method solves Poisson's equation in a few steps, squaring the error in each.
4. The Gummel loop alternates Poisson and continuity. It is robust and quick in the off state, and slower when many carriers and a high $`V_{DS}`$ couple the equations.
5. The program passes three independent tests: charge balance, grid independence, and a comparison with the 1D theory.

**Try it:** `pmmd idvg --log-level DEBUG` writes every turn of the Gummel loop to the log. `--grid normal` (1 nm) and `--grid fine` (0.5 nm) repeat a run on finer grids.

**Possible extensions:** full Newton method for all equations together, hole continuity with generation (breakdown), energy balance, 3D.
