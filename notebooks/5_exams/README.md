# Part V: Solved Examinations

Derivation questions from the MEL G631 mid- and end-semester papers, each re-derived step by step and checked numerically. Where a result disagrees with the official solution, the notebook explains why; all such cases are listed in [`errata/errata.yaml`](../../errata/errata.yaml).

Each chapter below has a summary and its key figure. The linked page has the **complete step-by-step derivation, the computed results and every plot**; the notebook reproduces them.

| # | Derivation | Figures | Notebook |
|---|---|---|---|
| 23 | [PMMD Mid-Semester Exams 2020 (8 Jan 2021) and 2021 (23 Oct 2021)](23_pmmd_midsem_2020_2021_derivations.md) | 11 | [`23_pmmd_midsem_2020_2021_derivations.ipynb`](23_pmmd_midsem_2020_2021_derivations.ipynb) |
| 24 | [PMMD 2020 End-Semester Exam (MEL G631)](24_pmmd_2020_endsem_derivations.md) | 9 | [`24_pmmd_2020_endsem_derivations.ipynb`](24_pmmd_2020_endsem_derivations.ipynb) |
| 25 | [PMMD 2021 End-Semester Exam (MEL G631, 24 Dec 2021)](25_pmmd_2021_endsem_derivations.md) | 6 | [`25_pmmd_2021_endsem_derivations.ipynb`](25_pmmd_2021_endsem_derivations.ipynb) |
| 26 | [PMMD 2022](26_pmmd_2022_exam_derivations.md) | 9 | [`26_pmmd_2022_exam_derivations.ipynb`](26_pmmd_2022_exam_derivations.ipynb) |

---

## 23. PMMD Mid-Semester Exams 2020 (8 Jan 2021) and 2021 (23 Oct 2021): Derivations, Checks and Plots

**Source.** A merged PDF of question papers and official detailed solutions. The 2020 end-sem paper in the same file is covered in Chapter 24 (End-Semester 2020).

**For each question:**

1. a derivation from first principles;
2. its physical meaning;
3. a numerical check against the official solution;
4. a plot.

**Corrections to the official solutions**

| Exam | Q | Official | Correct | Cause |
|---|---|---|---|---|
| 2020 mid | 1(a) | $`t_{soi}\le30.1`$ $`\mu`$m | **301 nm** | $`3.01\times10^{-5}`$ cm read as $`\mu`$m |
| 2020 mid | 2(a) | $`W_{dep,max}=8.875`$ $`\mu`$m | **88.75 nm** | same unit slip |
| 2020 mid | 2(b,c) | $`N_a=4.6\times10^{17}`$ from $`\phi_f`$ | — | inconsistent with $`C_{min}`$: that doping gives $`W_{dm}=50`$ nm, $`C_{min}=0.16`$ $`\mu`$F/cm$`^{2}`$ |
| 2020 mid | 7(b) | $`C`$ drops 20 % | 20 % (p-i-n model) / 50 % (lower doping) | model not stated in the question |
| 2021 mid | 9(b) | $`\lambda`$ = 110 nm | **11 nm** | $`E_1`$ written $`1.79\times10^{-18}`$ J instead of $`10^{-17}`$ J |

Everything else checks.

![PMMD Mid-Semester Exams 2020 (8 Jan 2021) and 2021 (23 Oct 2021): Derivations, Checks and Plots](../../figures/pmmd_midsem_2020_2021_derivations_01.png)

**[Full derivation with all 11 figures →](23_pmmd_midsem_2020_2021_derivations.md)**  ·  [Notebook](23_pmmd_midsem_2020_2021_derivations.ipynb)

---

## 24. PMMD 2020 End-Semester Exam (MEL G631): Derivation Questions

**Scope.** This notebook covers the questions of the 2020 end-semester paper (18 Feb 2021) whose answers need a derivation: **Q1, Q2, Q3, Q4(a,b), Q5(a), Q6, Q7, Q8, Q9(b)**. Pure plug-in parts — 2(c)(i), 4(c), 5(b), 9(a) — appear only where a derivation needs them.

**For each question:**

1. a derivation from first principles (markdown);
2. a **numerical check** against the official detailed solution (17 Feb 2021);
3. a plot that shows the physics behind the number.

**Summary of the check against the official solution**

| Q | Official answer | This notebook | Status |
|---|---|---|---|
| 1(a) | −0.3647 V | **−36.5 mV** | arithmetic slip: the $`r_j/L=0.1`$ factor was dropped |
| 1(b) | 0.787 nm | 0.787 nm | ✓ |
| 2(a) | 3.57 | 3.57 ($`\lambda`$ non-scaling) / 0.71 ($`\lambda`$ $`\propto`$ 1/L) | ✓, depends on an assumption |
| 2(b) | 17.86 | **7** | inconsistent: mixes the intrinsic gain with an $`R_L`$-limited bandwidth |
| 2(c) | 15.82 nm, 5.98 nm, 0.110 | same | ✓ |
| 3(a) | 0.583 | 0.583 (per $`WL_{ch}C_{ox}`$) / 0.778 (per $`WL_gC_{ox}`$) | ✓, normalisation ambiguous |
| 3(b) | 0.4 V | **$`V_{ov}/m`$ = 0.2 V (m = 1)** | the official condition gives negative channel charge |
| 4(a,b) | 3.16$`\times`$10$`^{19}`$ cm$`^{-3}`$, −0.877 mV/K | same | ✓ |
| 4(c) | 0.415 V | 0.415 V (linear) / $`\approx`$0.54 V (exact $`V_t(T)`$) | ✓ as asked; the linear extrapolation underestimates the shift |
| 5(a) | 1.2416 | 1.2416 (linearised) / 1.2353 (exact) | ✓ |
| 6 | 0.122 mA | 0.122 mA | ✓, but high-level injection ($`\Delta`$p $`\approx`$ 0.46 n) |
| 7 | 5.5 eV | 5.47 eV | ✓ |
| 8 | 10$`^{19}`$ cm$`^{-3}`$ | 1.006$`\times`$10$`^{19}`$ cm$`^{-3}`$ | ✓ |
| 9(b) | 1.87 eV | 1.87 eV (1D) / 1.12 eV (3D cube) | ✓ for a 1D well |

![PMMD 2020 End-Semester Exam (MEL G631): Derivation Questions](../../figures/pmmd_2020_endsem_derivations_01.png)

**[Full derivation with all 9 figures →](24_pmmd_2020_endsem_derivations.md)**  ·  [Notebook](24_pmmd_2020_endsem_derivations.ipynb)

---

## 25. PMMD 2021 End-Semester Exam (MEL G631, 24 Dec 2021): Derivations, Checks and Plots

**Scope.** All six questions in this paper are derivations. For each one, this notebook gives:

1. a derivation from first principles;
2. a numerical check of the official detailed solution (23 Dec 2021);
3. a plot of the physics.

**Summary of the check against the official solution**

| Q | Official | This notebook | Status |
|---|---|---|---|
| 1(a,b) | $`V_{dsat}`$, $`I_{dsat}`$ closed forms | same; also verified with a numerical channel solver | ✓ |
| 1(c) | $`Q_{inv}`$ expression | same; numerical integral agrees to machine precision | ✓ |
| 2(a) | parabolic $`\phi(x,y)`$ | same | ✓ ($`a_{n\ge3}=0`$ is an assumption, not a deduction) |
| 2(b) | sinh solution, $`\phi_s(0)=0`$, $`\phi_s(L)=V_{DS}`$ | needs $`V_{bi}`$ at the contacts | correction |
| 2(c) | $`Q_s=-C_{ox}(1-2y/t_{si})[\dots]`$ | **$`Q_s=-2C_{ox}(V_{GS}-V_{fb}-\phi_s)`$** | correction: the official form is $`\varepsilon_{si}F_y(y)`$, not a charge |
| 3(a,b) | Yau formula; 75 % | same | ✓ |
| 4(a) | $`\partial V_t/\partial T`$ formula | same | ✓ |
| 4(b) | 0.2 V | 0.22 V (linear) / 0.16 V (same model, exact) | rounding; linear extrapolation is crude at 10 K |
| 5(a,b) | $`\frac23WLC_{ox}`$; $`Q_{inv}=-C_{ox}(V_{gs}-V_t-mV)`$ | same | ✓ |
| 5(c) | $`W'_{dm}`$ formula | algebra ✓, but **no physical solution** under its own assumptions | flagged |
| 6(a,b) | $`\gamma`$, $`m-1`$, subthreshold $`I_d`$ | same | ✓ |
| 6(c) | SS −30.3 %, body sensitivity −90.2 % | **−32.6 %, −96.2 %** | correction: the BOX was treated as silicon; $`t_{ox}=2`$ nm assumed (not given) |

![PMMD 2021 End-Semester Exam (MEL G631, 24 Dec 2021): Derivations, Checks and Plots](../../figures/pmmd_2021_endsem_derivations_01.png)

**[Full derivation with all 6 figures →](25_pmmd_2021_endsem_derivations.md)**  ·  [Notebook](25_pmmd_2021_endsem_derivations.ipynb)

---

## 26. PMMD 2022: End-Semester (23 Dec 2022) and Mid-Semester (2 Nov 2022) Derivations

**Sources.**

- The end-semester question paper.
- A graded student answer script for it (65/80). There is no official end-sem solution, so every end-sem answer here is derived independently and the script is checked against it.
- The official mid-semester solution.

**Contents.**

| Part | Question | Derivation |
|---|---|---|
| E1 | Velocity saturation (7 nm planar) | $`I_D`$ and $`V_{DS}(sat)`$ for $`v=\mu F/(1+F/F_{cr})`$ |
| E2 | FinFET cross-section | $`\phi(x,y)`$, $`F_x`$, $`F_y`$, $`\phi_s(x)`$, natural length $`L_n`$ |
| E3a | Scaling | power and power-delay product, $`\mu`$m-scale vs nm-scale, constant field vs constant voltage |
| E3b | Short-channel | Yau $`L'`$ and $`V_t`$ roll-off; shallow, lightly doped extensions |
| E4 | MOSCAP and subthreshold | exact $`Q_{sem}(\phi_s)`$; $`I_D(sub)`$ vs $`\phi_s`$ and vs $`V_{ov}`$ |
| E5 | Long-channel MOSFET | $`Q_{inv}(x)=-C_{ox}[V_{ov}-mV]`$; full $`I_D`$; $`C_{GS}=\frac23WLC_{ox}`$ |
| M2 | Mid-sem | temperature coefficient of intrinsic conductivity |
| M3 | Mid-sem | electron population at $`E_c+5kT`$ vs peak |
| M7 | Mid-sem | steady-state $`n(x)`$ in a constant field |

**Verdict on the material.**

- **Student script:** all derivations are correct. E3(b)(ii) misses the doping half of the argument, and E5(a) gives only the triode branch. E2 was not attempted.
- **Mid-sem solution:** all numbers check. Two physics caveats:
  - M2 ignores $`\mu(T)`$; with lattice scattering the answer is 5.06 %/K, not 5.55 %/K.
  - M7 ignores recombination.

![PMMD 2022: End-Semester (23 Dec 2022) and Mid-Semester (2 Nov 2022) Derivations](../../figures/pmmd_2022_exam_derivations_01.png)

**[Full derivation with all 9 figures →](26_pmmd_2022_exam_derivations.md)**  ·  [Notebook](26_pmmd_2022_exam_derivations.ipynb)


Run the whole part: `python scripts/run_notebooks.py 5_exams`
