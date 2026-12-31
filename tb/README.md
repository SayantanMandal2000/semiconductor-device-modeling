# pmmd testbench

A regression testbench for the `pmmd` command-line tool, organised like a hardware
verification regression: a list of **test cases** (`cases.yaml`), a **runner** (`run_tb.py`)
that executes the real command for each case, **checks** against golden values and
physical limits, and a **pass/fail report**.

The unit tests in `tests/` check functions from inside Python; this testbench checks the
tool from the outside, exactly as a user runs it: arguments, exit codes, messages, output
files and the numbers in them.

## Running

```bash
python tb/run_tb.py                       # smoke cases (~15 s)
python tb/run_tb.py --tag regression -j 4 # full regression, 4 cases in parallel (~7-14 min)
python tb/run_tb.py --tag all -j 4        # everything
python tb/run_tb.py --tag physics -j 2    # one category
python tb/run_tb.py --case extract_L100   # one case (repeat --case for more)
python tb/run_tb.py --list                # list the cases
```
`make tb` and `make tb-regression` do the same. Exit code 0 means every case passed.

## Cases (173 cases, 791 checks)

| Category tag | Cases | What they cover |
|---|---|---|
| `cli` | 58 | gate stack options (--gate, --qf, --dit; --gate with --phi-m rejected); version and help (every command); an unreachable I_crit gives nan V_t and exit code 3; an empty V_GS sweep is an error; rejection of bad units, ranges, options, commands and missing arguments; error exit codes; single-point and negative voltage ranges; nested `--out`; `--no-plot`; `0.1um` = `100nm` |
| `device` | 14 | **golden figures of merit** (V_t,lin, V_t,sat, SS, DIBL, I_on, I_off) for a device matrix: L = 400, 200, 100, 60, 40 nm; t_ox = 1.5, 3 nm; N_a = 5e17, 2e18; x_j = 10, 35 nm; mu0 = 150 |
| `physics` | 40 | invariants and trends: --vt-at sat with --snap-gate (TaN gives the predicted V_t,sat); compare --fair (a pure V_t change is equal at equal V_t,sat and I_off); --vt-target tunes the work function to V_t = 0.3 V; a low-overdrive warning; fixed oxide charge shifts V_t by q Q_f / C_ox, interface traps raise SS by q D_it / C_ox (long channel); I_on at I_off = 1 nA/um, leakage depth and L_met at it (60 nm); a device without an off-state (1e17 body at 60 nm) is reported with exit code 3 and nan V_t; current ∝ mu0 at low field; no v_sat effect at low field; I_D(V_DS = 0) = 0; output family monotonic and ordered; exponential subthreshold; equilibrium symmetry and drain-side potential; sweeps of L, t_ox, N_a, v_sat, mu0 with the expected trends; long-channel SS = m V_T ln10; cross-device comparisons (DIBL vs L, t_ox, N_a, x_j; V_t shift = SS·log10 2 for half the mobility) |
| `numerics` | 7 | grid convergence (normal vs fast grid); independence of the bias path; bit-identical repeated runs; every bias point converges |
| `consistency` | 3 | idvg = extract I_on; idvd = idvg at the same bias; sweep row = extract |
| `solver` | 4 | `--T` and `--phi-m` accepted and reported; bad temperature rejected; +0.2 eV work function shifts V_t by +0.2 V with SS and DIBL unchanged; SS rises about in proportion to T, V_t falls, I_off rises |
| `mobility` | 7 | `--mobility full` and `doping` against golden values; I_on and g_m lower than with constant mobility; SS and DIBL unchanged by mobility; I_on rises with E_c; unknown model rejected |
| `body` | 4 | `--vbs` on the CLI and in the log; `sweep --param vbs`: V_t up and I_on, I_off down with reverse body bias, SS in range, gamma golden value and below long-channel theory; `mueff`: mu_eff falls with E_eff, golden value, depletion charge = sqrt(2 q eps N_a (2 phi_F + V_SB)) at V_BS = 0 and -2 V |
| `workflow` | 10 | the ten everyday commands exactly as a user runs them (`idvg`, `idvd`, `extract --output`, `profile`, `sweep --param vbs`, `mueff`, `maps`, `ade run`, `rsd`, `ac`): every output file present, golden values, cross-checks between commands (same I_D from `idvg`, `idvd` and `profile`) |
| `ade` | 3 | `ade show` panel from `tb/ade_state.yaml`; `ade run`: operating point and DC sweep, all specs pass, I_D and V_th golden values, I_D = `extract` I_on |
| `compact` | 3 | `rsd`: R_SD golden values (constant and doping-dependent mobility), straight R_tot(L) lines, doping/constant ratio; `vsfit`: MVS parameters (n0, v_x0) and fit error bounds |
| `ac` | 3 | `ac`: C_gg rises with V_GS, f_T golden value, C_gg = `extract` C_gg; long channel in saturation: C_gs = 2/3 and C_dg = 4/15 of C_ox W L; ADE state lists the ac analysis |
| `doping` | 41 | L_met against depth (lmet_depth.csv); `pmmd doping` (profile only, no solve); delta layer (dose kept on the grid), profile from a file (library path, SIMS floor removed, missing file), combined types; doping comparison views (groups, reference added automatically, cut at a depth, maps, doses; unknown highlight rejected); diffusion (erfc with L_D from temperature/time, drive-in, annealed implant, diffused S/D library type, out-of-range temperature rejected; anneal-time sweep raises V_t and lowers I_off); process-style implants (tilted halo, Pearson IV from species and energy), `{v}` templates need a sweep, V_t linear in implant dose; Gaussian implants (`gauss:` on the command line, library halo through mask windows, zero straggle rejected); `--doping-type` from the library (xs/xd boxes follow L); `pmmd compare` of doping types (profiles, figures of merit, L sweep: punch-through stopper keeps DIBL lower; design curves: stopper raises the intrinsic gain), unknown type rejected; `pmmd batch` YAML deck (summary, L_met per variant, bad deck rejected); graded `box:` profiles and metallurgical length; `--lsd`, negative `--ov`, `--sd-sigma`; bad box rejected; larger S/D sigma lowers V_t and raises DIBL and I_on; 6 nm underlap lowers I_on; `--dope uniform:...` surface and buried layers (doping.csv values, I_D golden value); `--body-doping` = `--Na`; depletion-depth warning and `--depth` fix; a +5e17 surface layer raises V_t,lin by 30-90 mV against the default device |
| `smallsignal` | 3 | g_m/I_D, C_gg and f_T against golden values; `idvg` small-signal file (Q_G rising, C_gg near C_ox); `profile`: peak field at the drain junction and rising with V_DS, velocity saturation at the drain end, injection velocity rising with V_DS, profile current = extract I_on, barrier lowered by the drain in subthreshold (DIBL) |
| `pmos` | 7 | p-MOSFET (`--type p`): V_SG/I_SD names in the output and CSV; `bands` refused; golden figures of merit at L = 100 nm; with the electron transport it is the exact mirror of the n-MOSFET (V_t, SS, DIBL, I_on, I_off within 0.1 %); `--vt-target 0.3` (lower φ_m than p⁺ poly, I_off down); hole μ_eff falls with E_eff (Q_inv/3) and stays near the universal hole curve |
| `inverter` | 2 | `pmmd inverter`: single-device options refused; L = 100 nm CMOS inverter: auto W_p/W_n (golden 1.69) puts V_M at V_DD/2, noise margins golden, V_M below V_DD/2 at W_p = W_n, VTC from V_DD to 0 |
| `leakage` | 3 | gate tunnelling: `pmmd ig` high-k against SiO2; unknown dielectric refused; `pmmd leakage` by mechanism |
| `aging` | 2 | BTI and hot carriers: `pmmd aging` of a p-MOSFET with its lifetime; a wrong duty refused |
| `rdf` | 2 | random dopants: `pmmd rdf` with two gate lengths and devices solved in full; a single sample refused |
| `mismatch` | 2 | local variation: `pmmd mismatch` with its three sources; grains with a poly gate refused |
| `heat` | 2 | self-heating: `pmmd heat` over a buried oxide (negative g_ds); `--rth` without `--self-heating` refused |
| `quantum` | 2 | 2D quantum correction and poly depletion: I_D-V_GS value, `pmmd quantum` table and figures |
| `cv` | 8 | `pmmd cv`: three variants in one run (CET ordering, common options reach all); ideal MOS capacitor (V_FB = φ_ms, Mott-Schottky N, V_t, QS back to C_ox, HF plateau); D_it = 2e11 recovered by the high-low method; p-MOSFET gate (n body, real V_G, mirrored V_FB); `--fit` without data refused; poly gate with depletion (T_inv, V_FB unchanged); `--poly-doping` on a metal gate refused; quantum correction (T_inv, V_t shift, V_FB unchanged) |

Run tags: `smoke` (90 cases, ~2 min) on every push, `regression` (83 cases, ~22 min on 2 cores,
~10 min on 4) for sign-off. Categories can be combined: `--tag device,numerics`.

Every case that extracts a subthreshold swing also checks the physical limit
**SS ≥ 59.5 mV/dec** (room-temperature thermionic limit).

**Cross-case checks** (`compare`) relate results of different cases, for example
"DIBL at 60 nm is at least twice DIBL at 100 nm". They run after all cases have finished
and are reported as SKIP when the other case was not part of the run.

## Output (`tb-results/`, ignored by git)

```
tb-results/<tag>_<time>/
├── tb.log            every case, command, check and verdict
├── junit.xml         JUnit report
├── report.md         summary table (and failure details)
└── <case>/           that case's CSV, PNG, run.log, stdout.txt, stderr.txt
```

Each case's `pmmd` run also writes its own `logs/pmmd/` folder (run log and
`history.log`) inside the case folder.

## Adding a case

Append to `cases.yaml`:

```yaml
  - id: extract_L60
    tags: [regression]
    description: figures of merit at L = 60 nm
    args: ["extract", "--L", "60nm", "--vg-step", "0.1"]
    checks:
      - exit_code: 0
      - fom: {quantity: dibl, expected: 60, abs: 10}
      - fom: {quantity: ss_lin, min: 59.5}
```

Check types are listed at the top of `cases.yaml`. Golden values come from a reviewed
run; when a deliberate model change moves them, update the value and say why in the
commit message.

## In CI

The **testbench** workflow runs the smoke cases on every push to `mosfet` and on pull
requests, and the full regression on manual runs (*Actions → testbench → Run workflow*),
weekly, and on `mosfet-v*` tags. Each run shows the case table in the job summary and
uploads `tb-results/` (logs, CSVs, plots) as an artifact.

## In CI

`.github/workflows/tb.yml` runs `smoke,workflow` on every push and pull request (about 3 min), and
`all` weekly, on `mosfet-v*` tags and on demand. The job summary shows the pass/fail table, then
the **CSV results of every workflow case as tables** (`tb/outputs_summary.py`) and **their plots**
(published to the `ci-plots` branch by `scripts/publish_ci_plots.sh`). All case outputs, logs and
plots are in the `tb-results-*` artifact for 30 days.

Run the same locally:

```bash
python tb/run_tb.py --tag smoke,workflow -j 2
python tb/outputs_summary.py            # markdown tables of the workflow outputs
```

## Before you push: `scripts/premerge.sh`

Runs locally what CI runs, and prints a pass/fail table:

```bash
bash scripts/premerge.sh               # same as CI on a push (~25 min): repo checks, ruff, all pytest (slow included),
                                       #   testbench smoke + workflow + compact + ac
bash scripts/premerge.sh --quick       # ~6 min: no slow tests, smoke testbench only
bash scripts/premerge.sh --full        # ~35 min: like a release tag: every testbench case
bash scripts/premerge.sh --install-hook   # run --quick automatically before every git push
```

Repository checks: generated files (`logs/`, `sim-results/`, `tb-results/`, `test-results/`) must not
be tracked, no merge-conflict markers, `pmmd` installed from this checkout, Python 3.10 or newer,
and your branch must not have split from GitHub's (locally premerge first fetches `origin/<branch>`;
commits on both sides, e.g. after amending a pushed commit, would make the push be rejected, so it
stops in about a second with `run git sync`; `--no-fetch` skips the fetch when offline);
warnings for whitespace errors, uncommitted changes, being on `main`, being behind `origin`, and
`src/` changes without a CHANGELOG entry. Everything is saved in `test-results/premerge_<time>/`
(`report.md` with the step table, testbench report and the CSV tables of the workflow, compact and ac
cases; one log per step;
`plots/`). Exit code 0 means ready to push. CI additionally runs pytest on Python 3.10, 3.11 and 3.12.

Shared settings live in `ci/common.cfg`: testbench tags per level (`TB_TAGS_QUICK`, `TB_TAGS_CI`,
`TB_TAGS_FULL`), parallel jobs, lint paths, the quick pytest marker, Python versions, branch rules and
generated folders. `premerge.sh` sources it (`--config FILE` for another one); the workflows load it
with `bash ci/load_config.sh`, which exports every key to the following steps. Change a value once
and the local check and CI follow.

The same script runs in CI: `.github/workflows/premerge.yml` runs `scripts/premerge.sh --ci` on every
push to `mosfet` and every pull request (any level on demand from the Actions tab). In GitHub
Actions it compares with the PR base or the previous commit, shows failures and warnings as
annotations on the commit or PR, writes the report (step table, testbench report, workflow CSV
tables) to the job summary and uploads the logs as the `premerge-*` artifact. Add `premerge` as a
required status check in a branch ruleset to block merging when it fails.

## Updating references after a deliberate change

When a change to the physics or the numerics moves results on purpose, run the whole
testbench and let `tb/update_refs.py` update the expected values of the failing numeric
checks (`csv_value` and `fom` only, by default within 20 %; tolerances are kept). Every other
failure is listed for a human to look at. Review the diff before committing.

```bash
python tb/run_tb.py --tag all -j 2 --out /tmp/tb
python tb/update_refs.py /tmp/tb/all_*/report.md --dry-run
python tb/update_refs.py /tmp/tb/all_*/report.md --max-change 0.7
```
