# Part II: Junctions

Electrostatics and transport of p–n homojunctions and metal–semiconductor contacts.

| # | Notebook | Topic | Main derivations |
|---|---|---|---|
| 07 | [`07_homojunction_electrostatics.ipynb`](07_homojunction_electrostatics.ipynb) | Homojunction electrostatics | Built-in potential, depletion approximation vs exact Poisson, junction capacitance, one-sided and graded junctions |
| 08 | [`08_pn_junction_transport.ipynb`](08_pn_junction_transport.ipynb) | p–n junction transport | Minority-carrier continuity, the ideal diode equation, diffusion capacitance, transit time, switching |
| 09 | [`09_metal_semiconductor.ipynb`](09_metal_semiconductor.ipynb) | Metal–semiconductor junctions | Schottky barriers, Fermi-level pinning, thermionic emission, Richardson plots, tunnelling and ohmic contacts |

Each notebook follows the same pattern: theory and derivation (markdown), then a numerical check (code), then plots and a short discussion. The notebook number is the chapter number in the book.

Run one notebook: open it in Jupyter and choose **Kernel → Restart & Run All**.  
Run the whole part: `python scripts/run_notebooks.py 2_junctions`
