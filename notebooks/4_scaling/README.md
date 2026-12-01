# Part IV: Scaling and Nanoscale MOSFETs

Scaling theory, 2D short-channel electrostatics, parasitics, velocity saturation and the FinFET. Notebooks 19, 20 and 22 run 2D Poisson solvers and take a few minutes each.

| # | Notebook | Topic | Main derivations |
|---|---|---|---|
| 18 | [`18_scaling_theory.ipynb`](18_scaling_theory.ipynb) | Scaling theory | Generalised, constant-field and constant-voltage scaling; what does not scale |
| 19 | [`19_short_channel_effects.ipynb`](19_short_channel_effects.ipynb) | Short-channel effects | 2D Poisson solver, source barrier, DIBL, V_t roll-off, GIDL, FIBL, natural length |
| 20 | [`20_vt_rolloff_parasitics.ipynb`](20_vt_rolloff_parasitics.ipynb) | V_t roll-off and parasitics | Yau charge sharing vs 2D Poisson, halo implants, S/D resistance and capacitance, latch-up |
| 21 | [`21_velocity_saturation.ipynb`](21_velocity_saturation.ipynb) | Velocity saturation | v(F) models, closed-form V_Dsat and I_Dsat, general-n numerical channel solver |
| 22 | [`22_finfet_electrostatics.ipynb`](22_finfet_electrostatics.ipynb) | FinFET electrostatics | Double-gate 2D Poisson, parabolic model, natural length vs Frank–Taur, SS and DIBL |

Each notebook follows the same pattern: theory and derivation (markdown), then a numerical check (code), then plots and a short discussion. The notebook number is the chapter number in the book.

Run one notebook: open it in Jupyter and choose **Kernel → Restart & Run All**.  
Run the whole part: `python scripts/run_notebooks.py 4_scaling`
