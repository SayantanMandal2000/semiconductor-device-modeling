.PHONY: install test test-fast notebooks book docs errata clean

install:        ## editable install with dev tools + git hooks
	pip install -e ".[dev,notebooks,docs]"
	nbstripout --install
	pre-commit install

test:           ## full test suite (includes 2D solvers, ~10 s)
	pytest

test-fast:      ## skip the 2D solver tests
	pytest -m "not slow"

notebooks:      ## execute every notebook into build/executed/
	python scripts/run_notebooks.py

book:           ## compile book/main.pdf from the LaTeX sources
	bash scripts/build_book.sh

docs:           ## Jupyter Book website into docs/_build/html
	jupyter-book build docs

errata:         ## print the errata register with test status
	python scripts/check_errata.py

clean:
	rm -rf build docs/_build book/*.aux book/*.log book/*.toc book/*.lof book/figs .pytest_cache
