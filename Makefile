.PHONY: install test test-fast notebooks clean tb tb-regression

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

tb:             ## pmmd-sim testbench, smoke cases (~15 s)
	python tb/run_tb.py --tag smoke -j 4

tb-regression:  ## pmmd-sim testbench, all cases (~4 min)
	python tb/run_tb.py --tag all -j 4
