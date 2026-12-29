# conda packaging of `pmmd`

Two ways to use `pmmd` with conda.

## 1. Now: pip inside a conda environment

```bash
conda create -n pmmd -c conda-forge python=3.12 numpy scipy matplotlib pyyaml
conda activate pmmd
pip install pmmd            # the dependencies already come from conda; pip adds only pmmd
pmmd --version
```

## 2. Later: `conda install -c conda-forge pmmd`

conda-forge builds packages from a recipe that its reviewers accept once; after that a bot
updates it at every new PyPI version. The recipe is [`recipe/meta.yaml`](recipe/meta.yaml)
(noarch python, built from the PyPI source package).

1. **Publish the version on PyPI first** (docs/INSTALL_AND_RELEASE.md, section 7).
2. **Set the checksum** of the PyPI source package in `recipe/meta.yaml`:
   ```bash
   curl -sL https://pypi.org/packages/source/p/pmmd/pmmd-0.4.0.tar.gz | sha256sum
   ```
3. **Optional local build** (in a conda environment with `conda-build`):
   ```bash
   conda install -c conda-forge conda-build
   conda build conda/recipe -c conda-forge
   ```
4. **Submit:** fork https://github.com/conda-forge/staged-recipes, copy the recipe to
   `recipes/pmmd/meta.yaml`, open a pull request. The CI builds it on Linux, macOS and Windows;
   a reviewer checks it (licence file, tests, maintainers). Review usually takes days to weeks.
5. **After the merge** conda-forge creates `conda-forge/pmmd-feedstock`, and then:
   ```bash
   conda install -c conda-forge pmmd
   ```
   New PyPI versions reach conda-forge through the feedstock's bot pull requests (merge them).

The recipe tests `import pmmd`, `pmmd --version`, `pmmd decks` and `pip check`.
