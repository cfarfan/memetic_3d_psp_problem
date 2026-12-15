# Memetic algorithm for the 3-D protein structure prediction problem

An *ab initio* memetic algorithm that predicts protein tertiary structure by searching over
backbone torsion angles, guided by **Angle Probability Lists (APL)**: phi/psi histograms mined from
the Protein Data Bank and conditioned on each residue's identity and secondary structure.

Originally an undergraduate thesis (Universidad de Santiago de Chile, 2015). This repository is the
ongoing continuation of that work; the thesis itself lives in [`thesis/`](thesis/) and the original
implementations are preserved unchanged in [`legacy/`](legacy/).

## Status

Under active rewrite. The 2015 code is kept for reference only and is not expected to run.

| Component | State |
| --- | --- |
| APL tables (histograms, sampling, fallback chain) | rewritten, tested |
| Backbone geometry and torsion extraction | rewritten, tested |
| Secondary-structure assignment (in-process DSSP) | rewritten, tested |
| APL build pipeline from the PDB | rewritten, needs a full run |
| Search operators, population, engine | not yet ported |
| Energy backends | not yet ported |
| Analysis and experiment harness | not yet ported |

## Layout

```
src/memetic_psp/     the package being built
  protein.py         residue and secondary-structure vocabularies, the Target description
  geometry.py        dihedral maths, backbone chains, phi/psi/omega extraction
  dssp.py            Kabsch-Sander secondary-structure assignment (STRIDE alphabet)
  apl.py             APL tables, sampling, and the specificity fallback chain
  apl_build.py       build APL tables from PDB entries; save/load them
tests/               pytest suite; runs without any structure-prediction toolkit installed
legacy/              the 2015 implementations, unchanged
  amber_sequential/  NAB + AmberTools, the version the thesis results come from
  rosetta_parallel/  PyRosetta + Python threads, the version chapter 6 proposes
thesis/              LaTeX source, figures, and the submitted report
```

## Development

Requires [uv](https://docs.astral.sh/uv/).

```bash
uv sync --all-extras     # create the environment
uv run pytest            # run the tests
uv run ruff check .      # lint
uv run ruff format .     # format
```

## Building the APL tables

The histograms are derived data and are not committed. They are rebuilt from a non-redundant,
high-resolution set of PDB entries (a PISCES-style culled list), from which the pipeline extracts
per-residue phi/psi angles and assigns secondary structure in-process:

```python
from pathlib import Path
from memetic_psp.apl_build import build_from_ids, save

tables = build_from_ids(pdb_ids, cache_dir=Path("data/raw"), min_observations=50)
save(tables, Path("data/apl/apl.npz"))
```

Structure files are downloaded from RCSB and cached under `data/raw/`; both that directory and the
generated tables are gitignored.

## Where this is going

[`FUTURE-WORK.md`](FUTURE-WORK.md) records the research directions and the reasoning behind them,
including one finding worth stating up front: the published method takes its per-residue secondary
structure from STRIDE run on the *experimental* structure, so it is ab initio **given the native
secondary structure**. Making that input swappable, and measuring the cost of predicting it
instead, is the first item on that list.

## Differences from the 2015 implementation

Documented so the published results stay interpretable:

- **One-degree bins over `[-180, 180)` with periodic smoothing.** The original used 361x361 cells
  in which -180 and +180 were distinct and the 3x3 smoothing stopped at the table border.
- **Each histogram is counted once per key.** The original re-appended a file for every repeated
  residue, so probabilities summed past 1 and roulette sampling never reached the rarer bins.
- **Seeded, explicit randomness.** The original reseeded from the OS inside its inner loops, so no
  run could be repeated.
- **Secondary structure assigned in-process** rather than by calling the STRIDE binary.

## Thesis

- `thesis/tesis-pregrado.tex` is the main document; chapters are in `thesis/chapters/`.
- `thesis/references-local/` (gitignored) is where the third-party papers used while writing are
  kept on disk. They are copyrighted and are not redistributed here.

## License

Not yet chosen.
