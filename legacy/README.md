# Legacy implementations (2015)

Preserved exactly as submitted, for reference. Neither is expected to run on a current system:
`amber_sequential` needs AmberTools 14 and the NAB compiler, `rosetta_parallel` needs Python 2
and a PyRosetta build from the same era.

## amber_sequential/

The version the thesis results come from. `memetic.nab` is a template: `run_experiments.py`
substitutes the `#define` values for each protein and run, then compiles one binary per run with
`nab`. Requires `ran.c` and `time.c`, which were not committed, and the `stride` binary.

## rosetta_parallel/

The PyRosetta port proposed as future work in chapter 6, using Python threads with one agent per
thread. Never used for published results. Known issues, documented in the rewrite notes:

- `launch_tests.py` invokes `memetic_paralell.py` (misspelled) with output sent to /dev/null, so
  nothing ever ran and the failure was silent.
- Histogram files were re-read per residue and appended to the same key, so probabilities summed
  past 1 and roulette-wheel sampling could not reach the low-probability bins.
- Local search and initialisation read the APL for different residues (`i-1` versus `i`).
- `random.seed()` inside the inner loops reseeds from the OS, so no run can be reproduced.
- `floatprecision` is undefined on the `USE_ANGLE_RANGE=True` path, and several `except` blocks
  reference names that do not exist, hiding the original error behind a `NameError`.
- The GIL serialises the Python-heavy local search, so the threads do not run in parallel.

## Required input data, not committed

Both versions read data that is not in this repository:

- `Histogramas/PhiPsi1-1/<AA>_<SS>_histogram.dat` - per-residue APL tables
- `Histogramas/HistogramasFinal/`, `FinalDuploVai/`, `FinalDuploVolta/` - context APL tables
- `TXT/<PDB>.txt` - per-protein sequence, secondary structure and angle ranges
- `protein_pdbs/<PDB>.pdb` - experimental structures for RMSD comparison

The rewrite regenerates the histograms from the PDB rather than depending on these files; see the
top-level README.
