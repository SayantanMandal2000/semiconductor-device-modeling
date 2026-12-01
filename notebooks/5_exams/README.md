# Part V: Solved Examinations

Derivation questions from the MEL G631 mid- and end-semester papers, each re-derived step by step and checked numerically. Where a result disagrees with the official solution, the notebook explains why; all such cases are listed in [`errata/errata.yaml`](../../errata/errata.yaml).

| # | Notebook | Topic | Main derivations |
|---|---|---|---|
| 23 | [`23_pmmd_midsem_2020_2021_derivations.ipynb`](23_pmmd_midsem_2020_2021_derivations.ipynb) | Mid-semester 2020 and 2021 | FDSOI thickness window, C–V reading, dQ_inv/dV_gb, kinetic energy, surface potential, quantum dot |
| 24 | [`24_pmmd_2020_endsem_derivations.ipynb`](24_pmmd_2020_endsem_derivations.ipynb) | End-semester 2020 | Yau roll-off, generalised scaling, gate underlap, temperature dependence of V_t |
| 25 | [`25_pmmd_2021_endsem_derivations.ipynb`](25_pmmd_2021_endsem_derivations.ipynb) | End-semester 2021 | Velocity saturation, 14 nm FinFET potential, Yau V_t reduction, FDSOI body factor |
| 26 | [`26_pmmd_2022_exam_derivations.ipynb`](26_pmmd_2022_exam_derivations.ipynb) | End- and mid-semester 2022 | Velocity saturation at 7 nm, FinFET cross-section, mobility temperature coefficient, field-assisted diffusion |

Each notebook follows the same pattern: theory and derivation (markdown), then a numerical check (code), then plots and a short discussion. The notebook number is the chapter number in the book.

Run one notebook: open it in Jupyter and choose **Kernel → Restart & Run All**.  
Run the whole part: `python scripts/run_notebooks.py 5_exams`
