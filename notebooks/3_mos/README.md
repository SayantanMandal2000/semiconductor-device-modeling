# Part III: The MOS System and the MOSFET

From the two-terminal MOS capacitor to the four-terminal MOSFET: exact electrostatics, C–V, I–V, subthreshold conduction and intrinsic capacitances.

| # | Notebook | Topic | Main derivations |
|---|---|---|---|
| 10 | [`10_mos_capacitor.ipynb`](10_mos_capacitor.ipynb) | Two-terminal MOS structure | Surface regimes, the Poisson–Boltzmann solution, threshold voltage |
| 11 | [`11_mos_electrostatics.ipynb`](11_mos_electrostatics.ipynb) | Exact MOS electrostatics | The first integral: exact surface field and semiconductor charge Q_s(φ_s) |
| 12 | [`12_mos_capacitances.ipynb`](12_mos_capacitances.ipynb) | MOS capacitances and C–V | Capacitor network, exact C_s(φ_s), region-by-region C–V, high vs low frequency |
| 13 | [`13_mos3t_electrostatics.ipynb`](13_mos3t_electrostatics.ipynb) | Three-terminal MOS | Gated diode, body effect, temperature sensitivity of V_t |
| 14 | [`14_mosfet_iv.ipynb`](14_mosfet_iv.ipynb) | MOSFET I–V: charge sheet and GCA | Bulk-charge model, Taylor expansion to the body-factor (m) model |
| 15 | [`15_mosfet_iv_approaches.ipynb`](15_mosfet_iv_approaches.ipynb) | MOSFET I–V: alternative approaches | Linearised charge, the charge-control picture, pinch-off, channel-length modulation |
| 16 | [`16_mosfet_subthreshold.ipynb`](16_mosfet_subthreshold.ipynb) | Subthreshold conduction | Diffusion current, the body factor m, the 60 mV/dec limit |
| 17 | [`17_mosfet_capacitances.ipynb`](17_mosfet_capacitances.ipynb) | MOSFET intrinsic capacitances | Channel charge, Meyer model, Ward–Dutton partition, f_T |

Each notebook follows the same pattern: theory and derivation (markdown), then a numerical check (code), then plots and a short discussion. The notebook number is the chapter number in the book.

Run one notebook: open it in Jupyter and choose **Kernel → Restart & Run All**.  
Run the whole part: `python scripts/run_notebooks.py 3_mos`
