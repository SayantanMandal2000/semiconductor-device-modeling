# Contributing

## Setup
```bash
pip install -e ".[dev,notebooks]"
nbstripout --install      # strip notebook outputs on commit
pre-commit install        # ruff + yaml checks
```

## Workflow
1. Branch from `main`: `feat/…`, `fix/…`, `docs/…`, `test/…`.
2. Commit with [Conventional Commits](https://www.conventionalcommits.org/):
   `feat(scaling): add GAA natural length`, `fix(exams): correct 2021 end-sem Q4(b)`.
   Name the physics in the subject and explain *why* in the body.
3. Open a pull request. CI must pass (`pytest`, `ruff`, `check_errata.py`).

## Physics checks
Every new model needs at least one test that checks it **in a limit where the answer is known**
(Boltzmann limit, long-channel limit, the 59.5 mV/dec swing, ...). A value copied from the book
is a regression test, not a physics test.

## Reporting an error
Open an issue with the **Correction** template. If it changes an exam answer, add an entry to
`errata/errata.yaml` and a test that reproduces the corrected value.

## Units
`src/pmmd` uses cm, s, V and eV, with temperature in K. Convert at the edges (plots, printouts).
