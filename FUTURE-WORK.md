# Future work

Research directions for the continuation of the thesis, with the reasoning behind each. Ordered
roughly by value per unit of effort. Chapter references point at the 2015 document in `thesis/`.

## 1. Use a predicted secondary structure, not the native one

**The problem.** `legacy/amber_sequential/run_experiments.py` runs STRIDE on the *experimental* PDB
file of each test protein, and the resulting per-residue secondary structure is fed to the
algorithm as input. The PyRosetta version reads the same information from its `TXT/<PDB>.txt`
files. The APL tables are then selected by that secondary structure, so the search is steered by
information taken from the very structure it is trying to predict.

The method as published is therefore not *ab initio* in the strict sense; it is **ab initio given
the native secondary structure**. The thesis never claims otherwise, but it never states the
caveat either, and a reviewer would raise it immediately.

**What to do.** Make the secondary structure an explicit, swappable input with at least three
modes, and report results under each:

1. `native` - STRIDE/DSSP on the experimental structure. Reproduces the thesis numbers.
2. `predicted` - from a sequence-only predictor (ESM-2 embeddings with a small head,
   NetSurfP-style tools, or DSSP run on an ESMFold model of the sequence).
3. `none` - uniform or residue-only APLs, as a lower bound.

The gap between modes 1 and 2 is a result in itself, and one that could not be measured cleanly in
2015: **how much of the method's accuracy depended on knowing the answer's secondary structure?**
This single change converts the weakest point of the original work into a reportable finding.

## 2. Compare against modern structure predictors

Run ESMFold (and, where licensing allows, an AlphaFold-family model) on the same 22 test proteins
from chapter 4 and tabulate RMSD side by side with the memetic algorithm.

This is cheap and it is what makes the work legible to a reader today. It is also not a foregone
conclusion: several of the test proteins are short, flexible, disulfide-stabilised or
proline-rich peptides, which remain a genuine weak spot for single-sequence predictors. Where the
memetic algorithm is competitive, say so with numbers; where it is not, the honest framing is that
this is an interpretable, physics-grounded search method, not a competitor to learned predictors.

## 3. Learned potentials as a second-tier scoring function

**Why ESMFold itself cannot be plugged in.** ESM-2 is a protein language model trained on sequences
alone; ESMFold adds an AlphaFold-style structure module so it predicts a structure from a single
sequence with no multiple-sequence alignment. That mapping is *sequence to structure*. The memetic
algorithm needs the opposite: a function from an arbitrary candidate conformation to a number to
minimise. ESMFold cannot score a conformation it did not produce, so it cannot serve as the energy
function.

**What can.**

- **Inverse folding** (ProteinMPNN, ESM-IF) gives P(sequence | structure). Feed a candidate
  backbone and read the log-likelihood of the actual target sequence: a high value means the
  backbone looks like something that would encode this sequence. This is a true learned energy over
  arbitrary structures and is the cleanest fit.
- **Structure-quality predictors** trained to regress lDDT/GDT on decoys score candidates directly.
  Purpose-built for ranking, but fewer well-maintained open options.
- **Machine-learned force fields** (MACE, AIMNet) replace the physics itself at near-quantum
  accuracy. Aimed at small molecules and short simulations, not protein conformational search.

**Where it belongs in the algorithm.** The inner local search performs millions of energy
evaluations, where a neural network is far too slow. But a memetic algorithm already has two tiers,
and that is the opening:

| Tier | Evaluations | Scorer |
| --- | --- | --- |
| Local search (inner) | millions | AMBER via OpenMM - cheap, differentiable, physical |
| Population / pocket update (outer) | thousands | learned score - slow, protein-like-ness |

Physics finds the local minimum; the learned model judges whether it is a *protein-like* minimum.
Possible forms: re-ranking pocket solutions, deciding which agent's structure survives a restart,
or a second objective in a multi-objective selection. This division of labour is a defensible
contribution on its own, and it fits the memetic structure rather than bolting onto it.

**Hardware note.** The development machine has an integrated AMD Vega APU, so neural models run on
CPU locally. Workable at the outer tier for the short peptides in the test set; anything larger
wants a rented GPU for those runs.

## 4. Extend the APL context (chapter 6's own proposal)

Chapter 6 proposes conditioning the histograms on the adjacent residue as well as the secondary
structure, giving 8 x 20 x 20 = 3200 tables. The rewrite already implements this and goes one step
further with triplet context, behind an explicit specificity fallback chain
(`src/memetic_psp/apl.py`). What remains is the experiment: measure prediction quality against the
`min_observations` threshold, to find where added specificity stops paying for its sparsity.

Worth testing alongside it: sampling from a smoothed kernel-density estimate rather than
one-degree bins, which would let sparse context tables generalise instead of being discarded.

## 5. Preserve conserved regions across the agent population

Also from chapter 6: detect sequence regions whose torsions have converged across the population,
freeze them, and redirect the computational effort to regions that are still disordered. This is a
natural fit for the pocket structure, which already holds several diverse solutions per agent, and
it directly targets the chapter-5 finding that beta sheets and turns converge far more slowly than
helices.

## 6. Mixed force fields by region

Chapter 6 closes by suggesting Rosetta for beta sheets and AMBER for alpha helices, since each
scores its favoured motif better. With the energy backend behind a protocol interface this becomes
straightforward to test: score per-region and combine, or switch scorer by the secondary structure
of the region under modification. The honest first step is to measure whether the two force fields
actually disagree by motif on this test set, before building anything on the assumption.

## 7. The jump radius dies long before the run does (measured)

Found while running the rebuilt code, not stated in the thesis. The APL jump is the only operator
that can move a residue to a distant region of the Ramachandran plot: local search anneals inside
the one-degree cell it starts in, and mutation moves 0.5 degrees with probability 0.05. The jump
radius starts at 90 degrees and is multiplied by 0.85 every generation, so:

| generation | 10 | 20 | 28 | 40 |
|---|---|---|---|---|
| radius (degrees) | 17.7 | 3.5 | 1.0 | 0.14 |

The code disables the jump entirely once the radius falls below one degree, which happens at
generation 28. The thesis ran between 800 and 3800 generations. So for upwards of 96 percent of a
run, no operator can move a residue more than half a degree, and the population can only drift
within the basins it reached in its first half-minute of search. Restarts reset the radius, which
is probably why the algorithm kept improving at all.

A first experiment says the schedule matters, and in the direction the argument predicted. Three
runs on 1L2Y, same seed, same budget of 2.5 million energy evaluations, differing only in the
decay factor. The factors were chosen so that the jump switches off at about 5, 50 and 95 percent
of the budget: copying the thesis constant into a short run would have tested a far more generous
schedule than the thesis itself ever ran, since 0.85 switches off at generation 28 of a run that
lasted 800 to 3800.

| decay factor | exploring until | best energy (kcal/mol) | CA-RMSD (angstrom) |
|---|---|---|---|
| 0.22 | 5% of the budget | 779.58 | 6.19 |
| 0.85 (the thesis constant) | 50% | 730.36 | 6.28 |
| 0.92 | 95% | **692.68** | **4.46** |

No arm restarted, so the radius decayed monotonically in each and nothing reset it. The ordering
is not only in the final numbers: the three curves separate at about 0.5 million evaluations and
never cross again (`figures/compare.png`).

What this does not establish. It is one seed per arm, where the thesis used ten runs per protein,
so the energy gaps could be luck; the RMSD column is weaker still, since 0.22 beats 0.85 there
while losing on energy by 49 kcal/mol, which is what noise looks like. And every arm is far from
folded: 1L2Y sits near +700 kcal/mol where the thesis reported -261.90, at 4.5 to 6.2 angstrom
against its 2.26. A budget of 2.5 million evaluations is roughly 3 percent of a thesis-length run,
which also means this says nothing about a schedule that pays off late.

The follow-up worth running: several seeds per arm at a longer budget, and a schedule tied to the
restart clock rather than the generation counter, so that exploration returns when the population
stops improving instead of expiring on a fixed timetable.

## 8. Real parallelism and scale

The 2015 PyRosetta port used Python threads, which the GIL serialises, so its agents never ran
concurrently. Replacing threads with processes and queue-based migration (an island model) makes
the tree topology from chapter 3 actually parallel. Only then is it meaningful to revisit the
chapter-5 observation that extended proteins converge poorly: part of that result is a budget
problem, not an algorithmic one.

## Resolved: a library per worker was too much memory

The full APL set from 2000 PDB entries is 7669 tables and 230 MB resident, and every worker
process held its own copy: 1.6 GB across 7 workers, on a machine with 6 GB. A run was stopped for
memory pressure before it finished. But one target can only ever reach a few dozen of those
tables, since its keys are fixed by its sequence and secondary structure, so the library is now
reduced to those before the run starts and before the workers are handed theirs: 46 tables and
3.8 MB per worker for 1L2Y, 27 MB across 7. The search consults exactly the same tables either
way, which a test asserts by comparing every lookup against the full library.

## Resolved: refinement runs across processes

The refinement step now runs in a process pool and reproduces a serial run bit for bit; see the
README. One generation of 13 agents on 1L2Y costs 11 seconds across 7 workers against 69 serial.

## Resolved: reproducibility of energies across processes

Recorded here because the cause is worth remembering. Two calls to `build_peptide` for the same
sequence produced reference structures differing by up to 0.18 nm, moving AMBER energies by about
2%: OpenMM's `Modeller.addHydrogens` perturbs methyl and methylene hydrogens randomly on each
build, and seeding Python's `random` only reduced the spread to 8e-4 nm. On top of that, the CPU
platform sums forces across threads in a non-deterministic order, so even identical coordinates
gave energies differing in the last digits.

Both are fixed: the reference chain is built once and cached as a PDB under `data/reference/`, and
the context runs single-threaded when `deterministic=True`, which costs about 1.7x in speed
(0.92 to 1.54 ms per evaluation) and buys bit-identical energies across processes. The torsion
driver was never the problem: incremental updates and full rebuilds agree to 1e-14 nm.
