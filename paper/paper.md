---
title: "Revisiting a memetic algorithm for ab initio protein structure prediction: gradient refinement in torsion space and a scoring-function defect"
author: Camilo Javier Farfán Pérez
date: DRAFT — not for circulation
status: >-
  Skeleton. The results section is deliberately empty pending the five-seed run; see
  "Open before this can be circulated" at the end. No number appears in this document that is not
  traceable to a file in results/.
---

## Abstract

*To be written last, once the results section exists.*

## 1. Introduction

Predicting a protein's tertiary structure from its sequence alone, without a template, remains
expensive even where it is tractable. The method revisited here — a memetic algorithm searching
backbone torsion space, guided by Angle Probability Lists (APL) mined from the Protein Data Bank —
was published in 2018 [1] and implemented for an undergraduate thesis in 2015. Those original runs
occupied a university mainframe for roughly two weeks.

This work reimplements that method and asks three questions:

1. Does the reimplementation reproduce the published results?
2. What does the search cost now, and where does the cost actually go?
3. Is the scoring function fit for the search that uses it?

The third question turned out to matter most, and not for the reason expected.

## 2. Method

### 2.1 Representation and search

Conformations are backbone torsions — phi, psi and up to four side-chain chi angles per residue —
built to Cartesian coordinates once and thereafter updated by rotating rigid downstream atom
groups about the changed bond. The population is thirteen agents in a ternary tree, each holding a
current conformation and a bounded set of pockets, with improvements propagated bottom-up from
supporters to leaders.

### 2.2 Angle Probability Lists

APL tables are phi/psi histograms at one-degree resolution, conditioned on residue identity and
secondary-structure state, smoothed over a 3×3 neighbourhood and normalised. Sampling falls back
from neighbour-conditioned tables to simpler ones where a cell is unpopulated. Secondary structure
is assigned in process by Kabsch–Sander hydrogen-bond energy.

### 2.3 Local search: annealing versus gradients

The published method refines by simulated annealing confined to a one-degree APL cell. This work
adds an alternative: analytic torsion gradients projected from Cartesian forces,

$$\frac{\partial E}{\partial\theta} = -\hat{u}\cdot\sum_{i\in\text{moving}} (r_i - p)\times F_i$$

minimised with L-BFGS-B. The two differ in what they ask of the force field — a direction once,
versus an accept/reject decision a few hundred times — which is where the cost difference comes
from.

### 2.4 Energy

AMBER ff14SB through OpenMM, in vacuum or with GBn2/OBC2 implicit solvent, optionally with the ACE
nonpolar surface-area term and Debye salt screening. A second backend scores `ref2015` through
PyRosetta. Backends advertise capabilities — gradients, side-chain relaxation, full relaxation —
rather than being assumed to support all of them, so the harness can refuse a comparison a backend
cannot make fairly.

### 2.5 Evaluation

Predictions are compared to the experimental structure by alpha-carbon RMSD after Kabsch
superposition. Scoring functions are assessed separately, on their ability to rank a few hundred
alternative conformations per target by distance from native: Spearman rank correlation with
tie-aware average ranks, native Z-score, native rank, and best RMSD within the top-scoring tenth.

## 3. Results

**Empty pending the five-seed run.** Single-seed numbers exist in `results/thesis-comparison.md`
but are not promoted here: the corrected rerun showed one target moving 5.98 Å between runs, so a
single seed per arm cannot support a claim either way. This section will be written from five
seeds per arm per target, reported as means with spreads comparable to the thesis's own
±0.44–2.1 Å.

Planned subsections, each with its source file named:

- **3.1 Reproduction of the published results** — the six thesis targets at their published
  generation counts, against the thesis's "RMSD at lowest energy" column.
- **3.2 Cost of a generation, then and now** — `results/generation-cost.md`.
- **3.3 Annealing versus gradient refinement** — accuracy and evaluations at matched generation
  counts.
- **3.4 The nonbonded cutoff and the Born radius** — `results/benchmark-nocutoff.md`; the one
  finding already settled across seven targets and two solvent models.
- **3.5 What the discrimination metrics do and do not resolve** — including the retirement of
  enrichment at this sample size, whose binomial standard deviation exceeded the differences it
  was asked to decide.

## 4. Discussion

### 4.1 A configuration default, not chemistry

The clearest result in this work is not about the search or the force field but about a default.
A nonbonded cutoff truncates the generalised-Born radius calculation along with the pairwise
interactions, so an atom in the core of a small protein cannot tell that it is buried. The search,
scoring faithfully against that mistaken picture, extends the chain — correctly, given what it was
told. The fix is a flag.

### 4.2 Potential energy is not free energy

A recurring confusion deserves stating plainly, because it produced a wrong claim during this
work. Anfinsen's hypothesis concerns free energy, $G = H - TS$; the code computes the potential
energy of a single conformation. The hydrophobic effect, which drives burial, is largely water
entropy and is represented only indirectly by an implicit-solvent term. A search that finds a
conformation of lower potential energy than the native structure has therefore not falsified
anything — most often it has found that the scoring function is wrong, or that the two structures
were not treated alike before being compared.

### 4.3 Where the remaining error is

*To be written from section 3.*

## 5. Limitations

- Single force field for the search; the Rosetta backend is implemented but its benchmark rows
  currently measure structure preparation rather than scoring.
- Targets span 12–45 residues with nothing between 20 and 45.
- Decoy sets come from this code's own sampler, so they probe the scoring function over the
  region the sampler reaches, which on the largest target never came within 6 Å of native.
- No comparison against contemporary structure predictors; the question here is what this method
  does, not how it ranks against deep-learning predictors, which it does not approach.

## 6. Reproducing this

Code, measurements and run logs are in the repository; the APL tables, benchmark targets, decoy
sets and logs are attached to the release as archives, each with a manifest naming the commit that
produced it. `make check` runs the test suite.

## Open before this can be circulated

1. **The results section needs the five-seed run.** Nothing else here is blocked on it.
2. **Section 3.3's comparison needs both arms on the same parameters.** The earlier modern arm ran
   with two mutation parameters transposed.
3. **Co-authorship is not decided.** This draft lists one author, which is correct for the
   reimplementation. Whether the paper it reports should be authored more broadly is a
   conversation to have with the people involved, not an assumption to encode here.
4. **Venue and scope.** A reimplementation-and-correction report is a different artefact from a
   methods paper, and the two want different framings.

## References

[1] L. de Lima Corrêa, B. Borguesan, C. Farfán, M. Inostroza-Ponta and M. Dorn, "A Memetic
Algorithm for 3-D Protein Structure Prediction Problem", *IEEE/ACM Transactions on Computational
Biology and Bioinformatics* 15(3):690–704, 2018. doi:10.1109/TCBB.2016.2635143

*Further references to be added: the APL method, the ternary-tree population, AMBER ff14SB, GBn2,
OpenMM, Kabsch superposition, Kabsch–Sander, L-BFGS-B.*
