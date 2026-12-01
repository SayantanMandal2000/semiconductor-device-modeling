# Notebooks

Numbered by book chapter. Each one is self-contained: run it top to bottom with `Kernel → Restart & Run All`.

Outputs are stripped before commit (`nbstripout`). To get executed copies with all plots:

```bash
python scripts/run_notebooks.py            # all, into build/executed/
python scripts/run_notebooks.py 4_scaling  # one part
```

The 2D-solver notebooks (19, 20, 22) take several minutes each.
