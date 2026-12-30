.PHONY: help install test lint type check format clean example

help:
	@echo "install  editable install with dev extras"
	@echo "test     run the test suite with coverage"
	@echo "lint     ruff check"
	@echo "type     mypy"
	@echo "format   ruff format"
	@echo "check    lint, type and test"
	@echo "example  run the bundled example end to end"

install:
	python3 -m pip install -e '.[dev]'

test:
	python3 -m pytest --cov=diplobench --cov-report=term-missing

lint:
	python3 -m ruff check .
	python3 -m ruff format --check .

type:
	python3 -m mypy

format:
	python3 -m ruff format .
	python3 -m ruff check --fix .

check: lint type test

example:
	python3 -m diplobench.cli run \
	  --truth data/truth/example_truth.json \
	  --panel data/panels/example.panel \
	  --calls table=data/example_calls.tsv \
	  --level core --level phenotype \
	  --out runs/example
	@echo
	@cat runs/example/report.md

clean:
	rm -rf build dist .pytest_cache .mypy_cache .ruff_cache htmlcov .coverage runs
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
