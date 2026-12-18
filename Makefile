# Common tasks. Everything runs through uv, so no virtualenv needs activating first.
#
# The Rust viewer is built through mise, which pins the toolchain in mise.toml.

PYROSETTA_INDEX := https://west.rosettacommons.org/pyrosetta/quarterly/release
APL ?= data/apl/apl-2000.npz
TARGET ?= 1L2Y
VERSION ?= v0.1.0
STRUCTURE ?= data/targets/$(TARGET).cif.gz

.DEFAULT_GOAL := help
.PHONY: help setup pyrosetta test lint format check watch run benchmark apl release-assets clean

help:  ## Show this help
	@grep -hE '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) \
		| awk -F':.*?## ' '{printf "  \033[36m%-12s\033[0m %s\n", $$1, $$2}'

setup:  ## Create the environment with every extra
	uv sync --all-extras

pyrosetta:  ## Install PyRosetta (1.5 GB; free for non-commercial use only)
	uv pip install pyrosetta --find-links $(PYROSETTA_INDEX)

test:  ## Run the Python tests, then the viewer's
	uv run pytest -q
	cd tui && cargo test --quiet

lint:  ## Check formatting and lints without changing anything
	uv run ruff check .
	uv run ruff format --check .
	cd tui && cargo clippy --quiet -- -D warnings

format:  ## Rewrite files to match the formatters
	uv run ruff format .
	uv run ruff check --fix .
	cd tui && cargo fmt

check: lint test  ## Everything CI would run

watch:  ## Build the terminal viewer
	mise install
	cd tui && cargo build --release

run:  ## Fold a target: make run TARGET=1L2Y
	uv run memetic-psp run --structure $(STRUCTURE) --name $(TARGET) --apl $(APL) \
		--refinement gradient --generations 50

benchmark:  ## Score a target's decoys with every backend: make benchmark TARGET=1L2Y
	uv run memetic-psp benchmark --structure $(STRUCTURE) --name $(TARGET) --apl $(APL) \
		--out results/benchmark-$(TARGET).txt

apl:  ## Rebuild the APL tables from the PDB (slow: ~1.2 GB of downloads)
	uv run memetic-psp cull --max-resolution 1.8 --identity 30 --limit 2000
	uv run memetic-psp build-apl --cull-list data/cull-list.txt --out $(APL)

release-assets:  ## Bundle the files to attach to a release: make release-assets VERSION=v0.1.0
	./tools/build_release_assets.sh $(VERSION)

clean:  ## Remove build artefacts, keeping data and results
	rm -rf .pytest_cache .ruff_cache **/__pycache__
	cd tui && cargo clean
