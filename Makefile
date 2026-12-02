.PHONY: install test test-fast notebooks clean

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




clean:
	rm -rf build .pytest_cache
