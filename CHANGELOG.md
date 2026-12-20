# Changelog

## v0.1.0 — 2026-12-20

The first release of the rewrite. The 2015 thesis implementation is preserved unchanged in
`legacy/`; everything under `src/` was written from the published method.

### The method, reimplemented

- **Angle Probability Lists** — phi/psi histograms conditioned on residue identity and secondary
  structure, mined from non-redundant PDB entries, with smoothing, a sparse representation and a
  fallback chain from neighbour-conditioned to simpler tables.
- **Memetic search** — an agent population in a ternary tree with bounded pockets and bottom-up
  propagation, crossover, mutation, APL jumps with a shrinking radius, and restarts on stall.
- **Secondary structure** in process, by Kabsch–Sander hydrogen-bond energy, in the STRIDE alphabet.
- **Torsion-space geometry** — build once, then rotate rigid downstream atom groups; proline ring
  bonds detected rather than assumed.

### Added since 2015

- **An energy backend interface** with capability protocols, so a scorer advertises what it can do
  (gradients, side-chain relaxation, full relaxation) rather than being assumed to do everything.
  Two implementations: AMBER ff14SB through OpenMM (vacuum, GBn2 or OBC2, optional ACE nonpolar
  term and Debye salt screening), and `ref2015` through PyRosetta. Selected by name at the command
  line; neither is required for the other to work.
- **Gradient local search** — analytic torsion gradients projected from Cartesian forces,
  minimised with L-BFGS-B. Reaches equal or better structures than simulated annealing using
  45–104× fewer energy evaluations.
- **Process-level parallelism**, by deriving each refinement's random stream from
  `(purpose, agent_id, generation)` rather than from a shared generator. Reproducible whatever the
  worker count, once `reset_cache` was made to clear OpenMM's context state as well as this
  package's own (see the corrections below).
- **A decoy-discrimination benchmark** — rank correlation of score against distance from native,
  native Z-score, native rank and best RMSD in the top tenth, over a few hundred alternative
  conformations per target.
- **A JSON Lines event stream** and a Rust/ratatui viewer that reads it: convergence, agent table,
  and the candidate's alpha-carbon trace drawn over the experimental one, rotatable in braille.
- **Energy-landscape tooling** — torsion slices and funnel scans (library only; no CLI subcommand
  yet).

### Measurements in this release

Every table is in `results/`, with the run logs behind it. Three findings worth naming:

- **The nonbonded cutoff was degrading the scoring function.** A 0.8 nm cutoff also truncates the
  GB Born-radius calculation, so buried atoms cannot tell they are buried and chains unravel.
  Removing it raised score-versus-distance rank correlation on six of seven targets for both
  solvent models, and took 1DV0's best prediction from 14.31 Å to 7.82 Å.
- **Speed.** The 2015 runs took about two weeks of university mainframe time. The same six
  targets, at the same generation counts, now take 4–7 hours on one laptop.
- **Reproduction is partial.** Over five seeds per target, the faithful arm is worse than the
  published mean by more than the combined spread on three of six targets, indistinguishable on
  three, and better on none. An earlier single-seed run suggested a clean reproduction; it did not
  survive replication.
- **Gradient refinement makes the search repeatable.** Run-to-run variance falls several-fold
  against simulated annealing — to zero on two targets, where five different trajectories converge
  on the same structure — and about 1 Å of accuracy comes with it across the target set as a whole
  (p ≈ 0.011 pooled over 30 paired runs), though no single target reaches significance at five
  seeds.

### Corrections recorded rather than erased

Several write-ups in `results/` carry superseded banners instead of edits, and `FUTURE-WORK.md`
carries correction blocks. Four claims made during development were wrong and are marked as such:
an energy term reported missing that was present all along, a native-comparison gap inflated
roughly fortyfold by an unfair relaxation, a solvent conclusion reversed three times by a metric
whose sampling noise exceeded the differences it was asked to resolve, and a comparison run
against a stale checkout with two search parameters transposed. The measurements that replaced
them are in the same directory.

A fifth was carried in this changelog itself. `reset_cache` was documented as making a parallel
run reproduce a serial one exactly; measurement showed runs at different worker counts diverging,
and that was recorded here as an unresolved known gap. It has since been traced and fixed: the
reset cleared this package's coordinate cache but not the OpenMM context's own state, so an agent
inherited it from whichever agent preceded it in the same worker process. The claim is now true
rather than retracted, and `results/reproducibility.md` records both halves.

### Known gaps

- `discriminate_prepared` is implemented but not wired into the `benchmark` subcommand, so Rosetta
  rows in the committed benchmark tables measure structure preparation rather than scoring.
- The landscape tooling has no CLI subcommand.
- Decoy building is serial.
- The target set has nothing between 20 and 45 residues.
- Rights over `legacy/` are not settled; see the licence section of the README.
