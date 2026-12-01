# Book

`main.tex` includes `preamble.tex`, `front.tex`, the 26 files in `chapters/`, `appendix.tex` and `back.tex`.

```bash
bash scripts/build_book.sh        # from the repo root; needs XeLaTeX, Latin Modern and TeX Gyre fonts
```

The script links `book/figs` to `../figures` and runs three XeLaTeX passes.
The compiled PDF is attached to each GitHub Release instead of being committed.

## Regenerating chapters from notebooks
```bash
make notebooks                      # executed copies in build/executed/
python book/tools/extract.py        # notebooks -> markdown -> pandoc -> chapters/*.tex
python book/tools/make_main.py      # part openers and main.tex
python book/tools/rerender.py <nb>  # re-draw one notebook's figures in IEEE style
python book/tools/appendix_figs.py  # Part VI / appendix figures
```
