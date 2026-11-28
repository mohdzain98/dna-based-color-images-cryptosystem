# Common tasks. Override the interpreter with: make test PYTHON=python3

PYTHON ?= .venv/bin/python
RUNS ?= 5
IMAGE ?= images/fruits.jpg
IMAGES ?=

.PHONY: help setup install package test lint format precommit stats loc baseline encrypt rust-build rust-bench rust-test clean

help:  ## list targets
	@grep -E '^[a-z-]+:.*## ' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*## "} {printf "  %-12s %s\n", $$1, $$2}'

setup:  ## one-time setup: .venv, requirements, pre-commit hook, Rust extension
	bash scripts/setup_dev.sh

install:  ## reinstall requirements and pre-commit hooks into .venv
	$(PYTHON) -m pip install -r requirements.txt
	$(PYTHON) -m pre_commit install

test:  ## run pytest
	$(PYTHON) -m pytest

lint:  ## ruff and black check
	$(PYTHON) -m ruff check .
	$(PYTHON) -m black --check dbcic tests scripts

format:  ## ruff fix and black format
	$(PYTHON) -m ruff check --fix .
	$(PYTHON) -m black dbcic tests scripts

precommit:  ## run all pre-commit hooks on all files
	$(PYTHON) -m pre_commit run --all-files

stats:  ## Python vs notebook byte share
	$(PYTHON) scripts/lang_stats.py

loc:  ## lines of code report (gnost, notebooks, Rust, language bar)
	$(PYTHON) scripts/loc.py

baseline:  ## capture Python step outputs and timings into baseline/ (IMAGES=... for real images)
	$(PYTHON) scripts/capture_baseline.py --out baseline --runs $(RUNS) $(if $(IMAGES),--images $(IMAGES))
	git rev-parse HEAD > baseline/commit.txt
	$(PYTHON) -m pip freeze > baseline/requirements.lock
	-sysctl -n machdep.cpu.brand_string > baseline/cpu.txt 2>/dev/null || uname -m > baseline/cpu.txt
	$(PYTHON) scripts/baseline_report.py --out baseline

encrypt:  ## encrypt IMAGE with the CLI (writes cipher and .key next to it)
	$(PYTHON) -m dbcic encrypt $(IMAGE)

package:  ## install dbcic into .venv (editable) with the Rust core; adds the dbcic command
	$(PYTHON) -m pip install -r requirements.txt maturin
	$(PYTHON) -m pip install -e .
	VIRTUAL_ENV=$(abspath .venv) $(abspath .venv)/bin/maturin develop --release -m rust/Cargo.toml

rust-build:  ## build the dna_core extension into the venv (release)
	cd rust && VIRTUAL_ENV=$(abspath .venv) $(abspath .venv)/bin/maturin develop --release

rust-bench:  ## time Rust steps vs the baseline; writes docs/RUST_BENCHMARKS.md
	$(PYTHON) scripts/rust_benchmark.py --runs $(RUNS)

rust-test:  ## run cargo tests
	cd rust && PYO3_PYTHON=$(abspath $(PYTHON)) cargo test

clean:  ## remove caches and build output
	rm -rf .pytest_cache .ruff_cache rust/target
	find . -name __pycache__ -type d -not -path "./.venv/*" -prune -exec rm -rf {} +
