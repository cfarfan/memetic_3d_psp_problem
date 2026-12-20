# v0.1.0 — a memetic algorithm for 3-D protein structure prediction, reimplemented

The first release of a rewrite of my 2015 undergraduate thesis (Universidad de Santiago de Chile),
which formed part of the research published as [*A Memetic Algorithm for 3-D Protein Structure
Prediction Problem*](https://ieeexplore.ieee.org/document/7765097) (IEEE/ACM TCBB 15(3):690–704,
2018, [doi:10.1109/TCBB.2016.2635143](https://doi.org/10.1109/TCBB.2016.2635143)) by Corrêa,
Borguesan, Farfán, Inostroza-Ponta and Dorn.

Everything under `src/` was written from the published method. The 2015 implementation is preserved
unchanged in `legacy/` for comparison. **Citing this repository cites that paper** — `CITATION.cff`
makes it the preferred citation, so credit for the method goes to all five authors. The
reimplementation is mine alone; the co-authors did not write this code and are not listed as its
authors.

## What it does

Predicts protein tertiary structure ab initio by searching over backbone torsion angles, guided by
**Angle Probability Lists**: φ/ψ histograms mined from non-redundant PDB entries and conditioned on
each residue's identity and secondary structure. A population of agents in a ternary tree with
bounded pockets combines crossover, mutation, APL jumps with a shrinking radius, and local
refinement.

Added since 2015: an AMBER ff14SB energy backend through OpenMM, gradient-based local search in
torsion space, process-level parallelism, a decoy-discrimination benchmark, a JSON Lines event
stream with a Rust/ratatui viewer, and energy-landscape tooling.

## Findings

Every number traces to a file in `results/`, with the run logs behind it.

**The nonbonded cutoff was degrading the scoring function.** A 0.8 nm cutoff also truncates the
Generalized Born radius calculation, so buried atoms cannot tell they are buried and chains
unravel. Removing it raised score-versus-distance rank correlation on six of seven targets for both
solvent models, and took 1DV0's best prediction from 14.31 Å to 7.82 Å.

**Speed.** The 2015 runs took about two weeks of university mainframe time. The same six targets,
at the same generation counts, now take 4–7 hours on one laptop — but that comes from parallelism
and hardware, not from the new refinement operator. Gradient refinement uses **40× fewer energy
evaluations at 1.05× the wall clock**: a gradient step costs proportionally more than an annealing
trial, and over six targets the two almost exactly cancel. It is a different cost profile, not a
speedup, and an earlier write-up let the two run together.

**Reproduction is partial, and the accuracy claims are narrower than a single seed suggested.**
Over five seeds per arm per target (30 paired runs), the faithful arm is worse than the published
mean by more than the combined spread on three of six targets, indistinguishable on three, and
better on none. Gradient refinement averages **0.99 Å closer to native** pooled over all 30 pairs
(sd 2.00, t = −2.71, df 29, p ≈ 0.011), but **no individual target reaches significance** at five
seeds. An earlier single-seed run suggested both a clean reproduction and a win on four of six
targets; replication supported neither, and reporting rank order as evidence was the error.

**Gradient refinement makes the search repeatable.** Run-to-run variance falls several-fold against
simulated annealing — to zero on two targets, where five different trajectories converge on the
same structure.

## Corrections are recorded, not erased

Write-ups in `results/` carry superseded banners instead of edits. Five claims made during
development were wrong and are marked as such: an energy term reported missing that was present all
along, a native-comparison gap inflated roughly fortyfold by an unfair relaxation, a solvent
conclusion reversed three times by a metric whose sampling noise exceeded the differences it was
asked to resolve, a comparison run against a stale checkout with two search parameters transposed,
and a reproducibility claim that measurement contradicted.

That last one was traced and fixed for this release. Runs at different worker counts diverged
because `reset_cache` cleared this package's coordinate cache but not the OpenMM `Context`'s own
state, so an agent inherited it from whichever agent preceded it in the same worker process;
bit-identical coordinates then scored differently in the eighth significant figure, which a chaotic
search amplifies into another trajectory. `results/reproducibility.md` records the symptom, the
eight candidates ruled out, the isolated reproducer and the fix.

## Known gaps

- `discriminate_prepared` is not wired into the `benchmark` subcommand, so Rosetta rows in the
  committed benchmark tables measure structure preparation rather than scoring.
- The landscape tooling has no CLI subcommand.
- Decoy building is serial.
- The target set has nothing between 20 and 45 residues.
- Rights over `legacy/` are not settled; see the licence section of the README.

## Assets

Derived data the repository deliberately does not track, so that a number can be checked without
first spending ~1.2 GB of downloads and several hours of CPU. Each archive carries a `MANIFEST.txt`
naming the commit and the command that produced it; `SHA256SUMS` covers all three.

| asset | contents |
| --- | --- |
| `apl-tables-v0.1.0.tar.gz` | the APL tables and the PDB cull list they were built from |
| `benchmark-data-v0.1.0.tar.gz` | benchmark targets (mmCIF from RCSB) and the decoy sets |
| `results-v0.1.0.tar.gz` | every write-up and the raw run logs behind it |

The tables are a derived statistical summary of public-domain PDB entries and carry no coordinates.

## Installing

```sh
git clone https://github.com/cfarfan/memetic_3d_psp_problem
cd memetic_3d_psp_problem
make setup          # uv sync --all-extras
make test
```

PyRosetta is optional and installed separately (`make pyrosetta`); it is free for non-commercial use
only. Neither backend is required for the other to work.

Code under the MIT licence. The thesis document itself is not included and is all rights reserved.
