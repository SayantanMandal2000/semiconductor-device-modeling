# Part I: Semiconductor Fundamentals

The statistics, densities of states, carrier concentrations, transport and generation–recombination that every later model builds on.

| # | Notebook | Topic | Main derivations |
|---|---|---|---|
| 01 | [`01_statistical_distributions.ipynb`](01_statistical_distributions.ipynb) | Occupation statistics | Maxwell–Boltzmann, Bose–Einstein and Fermi–Dirac from counting arguments; Stirling's approximation; the classical limit |
| 02 | [`02_density_of_states.ipynb`](02_density_of_states.ipynb) | Density of states | g(E) in 3D, 2D, 1D and 0D; confined structures (wells, wires, dots) |
| 03 | [`03_free_carrier_statistics.ipynb`](03_free_carrier_statistics.ipynb) | Free-carrier statistics | Fermi energy of metals; n = N_c F_1/2(η); Joyce–Dixon; intrinsic carrier density n_i(T) |
| 04 | [`04_extrinsic_semiconductors.ipynb`](04_extrinsic_semiconductors.ipynb) | Extrinsic semiconductors | Hydrogenic donors, ionisation statistics with degeneracy, Fermi-level position vs doping and temperature, freeze-out |
| 05 | [`05_carrier_transport.ipynb`](05_carrier_transport.ipynb) | Carrier transport | Drude mobility, Matthiessen's rule, drift–diffusion, Einstein relation, velocity saturation |
| 06 | [`06_generation_recombination.ipynb`](06_generation_recombination.ipynb) | Generation and recombination | Beer–Lambert generation, the SRH rate, lifetimes, the continuity equation, diffusion lengths |

Each notebook follows the same pattern: theory and derivation (markdown), then a numerical check (code), then plots and a short discussion. The notebook number is the chapter number in the book.

Run one notebook: open it in Jupyter and choose **Kernel → Restart & Run All**.  
Run the whole part: `python scripts/run_notebooks.py 1_fundamentals`
