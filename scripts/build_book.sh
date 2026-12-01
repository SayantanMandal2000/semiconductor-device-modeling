#!/usr/bin/env bash
# Build book/main.pdf from the committed LaTeX sources (needs xelatex + Latin Modern / TeX Gyre fonts).
# To regenerate chapters from the notebooks first:  make notebooks && python book/tools/extract.py
set -euo pipefail
cd "$(dirname "$0")/../book"
ln -sfn ../figures figs            # chapters reference figs/<name>.png
for pass in 1 2 3; do
  xelatex -interaction=nonstopmode -halt-on-error main.tex > build.log || { tail -40 build.log; exit 1; }
done
echo "book/main.pdf: $(pdfinfo main.pdf 2>/dev/null | awk '/Pages/{print $2}') pages"
