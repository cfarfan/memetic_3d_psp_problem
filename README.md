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
| Search operators (crossover, local search, mutation) | rewritten, tested |
| Population, pockets, ternary tree, propagation | rewritten, tested |
| Generational engine with restarts | rewritten, tested |
| Energy backends | OpenMM/AMBER (vacuum and implicit solvent), tested |
| Structure building and torsion driver | rewritten, tested |
| RMSD and superposition | rewritten, tested |
| Run harness and CLI | working; see Running below |
| Parallel refinement across processes | working; reproducible across worker counts ([how that was fixed](results/reproducibility.md)) |
| Experiment sweeps and figures | not yet written |
| Analysis and experiment harness | not yet ported |

## Layout

```
src/memetic_psp/     the package being built
  protein.py         residue and secondary-structure vocabularies, the Target description
  geometry.py        dihedral maths, backbone chains, phi/psi/omega extraction
  dssp.py            Kabsch-Sander secondary-structure assignment (STRIDE alphabet)
  apl.py             APL tables, sampling, and the specificity fallback chain
  apl_build.py       build APL tables from PDB entries; save/load them
  conformation.py    the solution representation: per-residue torsions and circular distance
  operators.py       crossover, mutation, APL sampling, simulated-annealing local search
  population.py      agents, the four pocket rules, the ternary tree, upward propagation
  engine.py          the generational memetic algorithm with adaptive restarts
  energy/            the backend protocol and an analytic surrogate for tests
tests/               pytest suite; runs without any structure-prediction toolkit installed
legacy/              the 2015 implementations, unchanged
  amber_sequential/  NAB + AmberTools, the version the thesis results come from
  rosetta_parallel/  PyRosetta + Python threads, the version chapter 6 proposes
thesis/              LaTeX source, figures, and the submitted report
```

## Development

Requires [uv](https://docs.astral.sh/uv/). `make` with no argument lists every task.

```bash
make setup      # create the environment with every extra
make check      # lint and test, Python and the viewer, as CI would
make format     # rewrite files to match the formatters
make watch      # build the terminal viewer
```

The Rosetta backend needs PyRosetta, which is not a declared dependency: it is a 1.5 GB wheel,
and its licence is free for non-commercial use but not this repository's to accept on anyone's
behalf. Install it separately if you want `--energy rosetta`:

```bash
make pyrosetta
```

## A result worth knowing before you run anything

On 1L2Y, with side chains relaxed and the backbone frozen so that only the fold differs, the
energy function prefers a structure 4.46 angstroms from the native one (-655.1 kcal/mol, GBn2) to
the native backbone expressed in the same representation (-428.3 at 2.15 angstroms). The
experimental coordinates themselves score -623.9, so the force field is not the problem; the
combination of idealised bond geometry and unrelaxed scoring is. The search is working. What it is
being sent toward is not the native fold. See section 0 of [FUTURE-WORK.md](FUTURE-WORK.md).

Every run therefore reports the native backbone's energy in the same representation beside its own
result, so a number is never left without the one thing that makes it readable.

## Running

```bash
# fetch a non-redundant PDB set and build the APL tables from it
uv run memetic-psp cull --limit 2000 --out data/cull-list.txt
uv run memetic-psp -v build-apl --cull-list data/cull-list.txt --out data/apl/apl.npz

# fold a target, taking its sequence and secondary structure from the experimental structure
uv run memetic-psp -v run --structure 1L2Y --apl data/apl/apl.npz --generations 50
```

A run writes `generations.jsonl`, `summary.json` and `best.pdb` into a timestamped directory under
`results/`, and reports CA-RMSD against the native structure when one is available. `--solvent
gbn2` switches on implicit solvent, `--fast` trades bit-reproducibility for about 1.7x throughput,
and `--sequence`/`--secondary` replace `--structure` when predicting without a known answer.

### Making it faster

The thesis ran for two weeks on a university mainframe. Four changes, each measured on 1L2Y:

| change | before | after |
|---|---|---|
| measuring 62 torsions for a rebuild | 15,487 us | 372 us |
| rotating 62 torsion groups | 14,843 us | 2,900 us |
| one full torsion rebuild | 19,147 us | 3,487 us |
| local search, per agent per generation | ~3,400 evaluations | 50-240 |

The first three are ordinary profiling. A rebuild was measuring every torsion it was about to set,
when rotating about one torsion's axis cannot change any other's value, so those can be measured
once for the reference chain and reused; the rotations themselves were spending their time in
NumPy call overhead rather than arithmetic, on arrays of a few dozen atoms.

The fourth is the algorithmic one. A force field computes forces whenever it computes an energy,
and gives them away for nothing: `energy + gradient` costs 1.46x `energy` alone. Those forces
project onto every rotatable torsion at once, so a single evaluation yields a descent direction
for the whole chain, where the thesis spends an evaluation on one trial move of one angle inside a
one-degree cell. Run with `--refinement gradient` to use it:

| start | annealing (thesis) | L-BFGS on the gradient |
|---|---|---|
| 65,676 | 23,587 after 3,384 evaluations | **652** after 178 |
| 1.2e13 | 1.5e10 after 3,572 | **5,060** after 229 |
| 16,546,937 | 995,778 after 3,384 | **691** after 53 |

Between 14 and 64 times fewer evaluations, for energies 36 to 3,000,000 times lower.

It does not reliably improve CA-RMSD, and that is the point of the section above: a better
minimiser of this energy function is not the same thing as a better structure predictor. Use
`--refinement annealing`, the default, to reproduce the thesis.

### Cost and parallelism

On one core, an energy evaluation of a 20-residue peptide takes about 1.5 ms, of which OpenMM is
0.6 ms; the local search spends roughly 1000 evaluations per agent per generation. With the thesis
parameters and 13 agents, one generation costs 69 seconds serially and 11 seconds across 7 worker
processes, a 6.2x speedup on an 8-core machine.

```bash
uv run memetic-psp -v run --structure 1L2Y --apl data/apl/apl.npz --generations 500 --workers 7
```

Memory, not cores, is the binding constraint on how many workers you can use: each holds its own
OpenMM system. The APL library is reduced to the tables the target can reach before the run
starts, which for a 20-residue peptide is 46 tables and 3.8 MB rather than 7669 and 230 MB.

Parallel runs are not an approximation: each agent's local search is independent once crossover
has fixed the starting points, randomness is drawn per (agent, generation, purpose) rather than
from one shared stream, and the coordinate cache is reset before each agent. This is the
difference from the 2015 PyRosetta port, which made the whole algorithm asynchronous and then
could not scale anyway, because the GIL serialised it.

Repeating a run reproduces it, at the same worker count or a different one: same best energy,
same evaluation count, same pocket bookkeeping at every generation. That took a fix. Changing the
worker count used to change the answer, because resetting the coordinate cache between agents left
OpenMM's own context state untouched, and an agent inherited it from whichever agent happened to
precede it in the same worker process. Identical coordinates then scored differently in the eighth
significant figure -- about one evaluation in sixteen -- and a chaotic search turns that into a
different trajectory. `reset_cache` now reinitialises the context as well, at a cost of 0.13% of a
refinement task. [`results/reproducibility.md`](results/reproducibility.md) has the measurements,
the isolated reproducer and what is still not established.

The thesis ran between 800 and 3800 generations per protein, so a faithful single run is still a
matter of hours.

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
- **The thesis pocket-insertion rules are implemented as specified.** The 2015 code used a single
  ad-hoc loop with a diversity threshold of `6 * len(sequence)` degrees, which for a 20-residue
  protein demands 120 degrees of mean per-residue distance and so is almost never satisfied.
- **Local search confines each angle to the one-degree APL cell it starts in**, as chapter 3
  specifies. The original bounded the walk by `point_center(backup) +/- 0.5`, a window whose
  direction depends on the sign of the angle, so the search drifted asymmetrically.
- **The engine is generational and synchronous**, as the thesis specifies. The PyRosetta port ran
  one thread per agent exchanging solutions through queues, which is a different algorithm; an
  asynchronous island engine belongs beside this one, not in place of it.

## Thesis

- `thesis/tesis-pregrado.tex` is the main document; chapters are in `thesis/chapters/`.
- `thesis/references-local/` (gitignored) is where the third-party papers used while writing are
  kept on disk. They are copyrighted and are not redistributed here.

## Releases and citation

`CHANGELOG.md` records what is in each release. [`docs/RELEASING.md`](docs/RELEASING.md) is the
checklist for cutting one.

[`CITATION.cff`](CITATION.cff) carries the citation metadata. **The preferred citation is the
published paper**, which credits all five authors of the research the method came from - that is
what GitHub's "Cite this repository" offers, and what should be cited when using the method. This
software is listed separately under its own authorship, to be cited in addition only when
referring specifically to this implementation, its measurements or its corrections.

Releases carry the derived data the repository does not track - the APL tables, the benchmark
targets and decoy sets, and the measurements with their run logs - as archives, each with a
manifest naming the commit and command that produced it. Build them with
`make release-assets VERSION=v0.1.0`.

[`paper/paper.md`](paper/paper.md) is a draft write-up of this work. Its results section is
deliberately empty pending a multi-seed run; the single-seed numbers in `results/` are not strong
enough to promote into it.

## Licence and scope

The code is under the [MIT licence](LICENSE): `src/`, `tests/`, and the build configuration, plus
the 2015 implementations in `legacy/` as the author's own work.

Not covered by that licence:

- **The thesis document** (`thesis/`) - text, own figures and the submitted report remain the
  author's, all rights reserved. See [`thesis/README.md`](thesis/README.md).
- **Third-party figures** reproduced in the thesis with citation. These are excluded from version
  control rather than redistributed, so a clone does not build the document until they are
  obtained from their original sources.
- **Experimental structures and derived histograms.** Nothing from the PDB is committed; the APL
  tables are rebuilt locally from entries downloaded at build time.

One caveat worth settling before relying on the licence: the thesis was carried out at the
Universidad de Santiago de Chile under FONDECYT Iniciación 11121288 (CONICYT-Chile), and
institutional rules may bear on who holds rights over software produced in that context. Chilean copyright law (Ley 17.336) vests
copyright in the author, and students are not employees, but USACH's Reglamento de Propiedad
Intelectual and the grant's own terms should be checked, and the project's principal investigator
asked to confirm, before treating the licence over `legacy/` as settled. The rewrite in `src/` was
written from the published method and is unambiguously the author's own.

## Acknowledgements

Thesis carried out at the Departamento de Ingeniería Informática, Universidad de Santiago de Chile,
advised by Mario Inostroza-Ponta and co-advised by Márcio Dorn (Institute of Informatics, UFRGS),
who led the research this work forms part of, under FONDECYT Iniciación 11121288 (CONICYT-Chile).

The method was published as L. de Lima Corrêa, B. Borguesan, C. Farfán, M. Inostroza-Ponta and
M. Dorn, "A Memetic Algorithm for 3-D Protein Structure Prediction Problem", IEEE/ACM Transactions
on Computational Biology and Bioinformatics 15(3):690-704, 2018
([IEEE Xplore](https://ieeexplore.ieee.org/document/7765097),
[doi:10.1109/TCBB.2016.2635143](https://doi.org/10.1109/TCBB.2016.2635143)).

The angle-probability-list approach follows Dorn and collaborators; the ternary-tree agent
population follows Buriol and collaborators. Both are cited in the thesis. This repository
reimplements those published methods and carries no code or data from either group: the APL
tables are regenerated from the Protein Data Bank by the pipeline in `src/memetic_psp/apl_build.py`.

## Watching a run

A run prints a line per generation and otherwise says nothing for minutes or hours. It also
writes `events.jsonl` into its output directory: one JSON object per line, flushed as it goes,
with a header, a record per generation including every agent's state, and an end marker.

`tui/` is a terminal viewer for that stream, written in Rust with ratatui:

```sh
cd tui && cargo build --release
./tui/target/release/psp-watch                       # the newest run under ./results
./tui/target/release/psp-watch results/1L2Y-seed7-*  # a particular one
```

It shows the target, progress against whichever budget the run was given, evaluations per second,
a log-scaled chart of the best energy, a table of the agents with their leader in the ternary
tree, and the fold itself: the best candidate's alpha-carbon trace drawn over the experimental
one, in braille, superposed so the two can be compared directly. `hjkl` or the arrow keys turn
the view, `r` spins it, `p` pauses the tail and `q` quits.

Rotation is what conveys depth - there is no shading or perspective, which at this resolution
would read as noise - and both traces are drawn at one scale, so a candidate that is too compact
or too extended looks it. The structure panel appears whenever a run was given `--structure` and
the backend can produce coordinates; below 110 columns the agents table makes way for it.

The viewer only ever reads the file, so it cannot slow or break a search, and it can be started,
stopped and restarted freely - including against a finished run to replay what happened. The
chart plots log10 of each energy's distance above the lowest seen, because a run that starts at
1e13 and ends at a few hundred shows nothing at all on a linear axis.

The Rust toolchain is pinned in `mise.toml`; `mise install` sets it up. Nothing in the Python
package needs it, and the stream is plain JSON Lines, so any other viewer can read it instead.
