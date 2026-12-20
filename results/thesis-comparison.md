> **Superseded by [`multiseed.md`](multiseed.md).** Five seeds per arm per target contradict two
> of this file's conclusions: the gradient arm's per-target wins do not survive error bars (only the
> pooled effect does), and the faithful arm is *worse* than the thesis on three targets rather than
> reproducing it. Kept unedited so the single-seed reading stays visible next to what replaced it.

# Six targets against the 2015 thesis table

One run per arm per target, seed 2015, on a 22-core laptop. Launched 2026-12-17 21:41,
finished 2026-12-18 04:46 — 7h 5m wall clock for all six targets, two arms run concurrently
at 10 workers each.

- **faithful** — `--solvent vacuum --refinement annealing`, run to the thesis's own mean
  generation count for that target.
- **modern** — `--solvent gbn2 --no-cutoff --refinement gradient`, given a wall-clock budget.

## Read these three limitations before the table

**1. Neither arm used the thesis's published mutation parameters.** The machine that ran this
was three commits behind: it never had `79ec51a`, which un-transposed `mutation_prob` and
`mutation_range` against the thesis table. Both arms therefore ran with `mutation_prob=0.05,
mutation_range=0.5` where the thesis specifies `0.5` and `0.05`. The expected perturbation per
residue is the same either way (0.025 degrees), but the distribution is not, and only one of the
two is the published method. The arm labelled "faithful" is faithful in its refinement operator,
its solvent and its generation count — not in its mutation. **The comparison against the thesis
column below is weakened by exactly this much, and the "faithful" label overstates it.**
This arm was re-run with the published parameters on 2026-12-18; see "The corrected rerun"
at the end, which supersedes this arm's column.

**2. The two arms' energies cannot be compared with each other, and neither can be compared
with the thesis.** The faithful arm scores in vacuum and the modern arm in GBn2, so their
kcal/mol are different quantities; the thesis used a different energy function again, which is
why its energies are all negative where several of ours are positive. **Only the RMSD columns
carry across.**

**3. The native-reference lines in these logs are the discredited frozen-backbone comparison.**
That same missing-commit problem means the runs predate `448b270`. Each log's
`side chains relaxed: this run X vs native backbone Y` line compares a searched backbone already
minimised in this force field against native torsions never minimised at all. Those lines are in
the committed logs for completeness and **must not be read as the search beating the native**.

A fourth, milder caveat: one seed per arm, against thesis figures that are means over several
runs with spreads of +-0.44 to +-2.1 A. A single run lands inside that spread by luck either way.

## The table

CA-RMSD in angstroms, against the thesis's "RMSD at lowest energy" column.

| target | res | thesis | faithful | modern | thesis mean +- sd |
| --- | --- | --- | --- | --- | --- |
| 2EVQ | 12 | 3.58 | 2.30 | 3.04 | 2.87 +- 0.84 |
| 1K43 | 14 | 2.50 | 3.02 | 2.69 | 2.71 +- 0.83 |
| 1DEP | 15 | 1.43 | 1.74 | 1.69 | 1.03 +- 0.44 |
| 1E0Q | 17 | 7.08 | 9.61 | **1.76** | 4.77 +- 2.1 |
| 1RPV | 17 | 2.15 | 2.31 | 2.22 | 1.88 +- 0.46 |
| 1L2Y | 20 | 5.43 | 3.33 | **2.91** | 4.04 +- 1.10 |

Modern beats the thesis column on three targets and loses on three — but it loses by 0.07, 0.19
and 0.26 A, all well inside the thesis's own run-to-run spread, and wins by 0.54, 2.52 and
5.32 A. It beats the faithful arm on five of six; 2EVQ, the shortest chain, is the exception.

## The cost, which is the result that survives the caveats

| target | faithful evals | modern evals | ratio | faithful s | modern s |
| --- | --- | --- | --- | --- | --- |
| 2EVQ | 99,416,318 | 2,209,008 | 45x | 5896 | 4664 |
| 1K43 | 78,247,900 | 1,363,813 | 57x | 5038 | 4048 |
| 1DEP | 46,671,677 | 618,221 | 75x | 3704 | 2509 |
| 1E0Q | 52,037,496 | 548,680 | 95x | 4117 | 2963 |
| 1RPV | 31,277,183 | 301,007 | 104x | 2786 | 1777 |
| 1L2Y | 45,238,553 | 560,890 | 81x | 3989 | 2734 |
| **total** | **352,889,127** | **5,601,619** | **63x** | 7.09 h | 5.19 h |

**Both arms shared the same operators, the same seed and the same machine, so the mutation-
parameter problem above does not touch this comparison.** Swapping simulated annealing for
L-BFGS-B on analytic torsion gradients reaches equal or better structures using 45-104x fewer
energy evaluations, in less wall clock — and the modern arm did so having been *given* less wall
clock, because I sized its budget from an estimate of the faithful arm that turned out ~45% low.
The handicap runs against the conclusion, so the conclusion is conservative.

The mechanism is visible per generation: the faithful arm spends ~37,000 evaluations per
generation on annealing trials; the modern arm spends ~540, because a gradient step asks the
force field for a direction rather than guessing one 200 times.

## Against 2015

The thesis's runs hit `MAX_SECS = 86400` — each was a 24-hour run, several per target, two weeks
of mainframe time in total. All six targets here, both arms, took 7 hours on one laptop. The
faithful arm alone reproduced the thesis's own generation counts in that time.

---

# The corrected rerun

The faithful arm re-run on `5c37ed6` with the thesis's published `mutation_prob = 0.5,
mutation_range = 0.05`. Everything else identical: vacuum, simulated annealing, seed 2015, the
same generation counts. 20 workers rather than 10, which changes speed and not results.
Logs: `results/thesis-<target>-faithful2.log`.

| target | thesis | faithful (transposed) | **faithful (published)** | shift | vs thesis |
| --- | --- | --- | --- | --- | --- |
| 1RPV | 2.15 | 2.31 | **2.26** | −0.05 | +0.11, within sd |
| 1L2Y | 5.43 | 3.33 | **4.02** | +0.69 | −1.41, outside sd |
| 1DEP | 1.43 | 1.74 | **1.52** | −0.22 | +0.09, within sd |
| 1E0Q | 7.08 | 9.61 | **3.63** | **−5.98** | −3.45, outside sd |
| 1K43 | 2.50 | 3.02 | **3.02** | 0.00 | +0.52, within sd |
| 2EVQ | 3.58 | 2.30 | **2.27** | −0.03 | −1.31, outside sd |

## What the shift column does and does not show

Five targets barely moved — 0.00, 0.03, 0.05, 0.22 and 0.69 A. One moved 5.98 A.

**That 1E0Q shift cannot be attributed to the parameter correction, and it would be wrong to
report it as the correction's effect.** Changing the mutation distribution changes how much
randomness each generation consumes, so seed 2015 no longer produces the same trajectory — the
two 1E0Q runs are different walks, not the same walk under different parameters. The 5.98 A is
the parameter change *and* a different trajectory, confounded, with no way to separate them from
one run each. The same applies to 1L2Y's +0.69.

What the column does show is a search whose single-run outcome is unstable on some targets by
several angstroms. That is itself worth knowing, and it is an argument against every
single-seed number in this file, including the ones that look favourable.

## Reproduction of the thesis

With the published parameters, this reimplementation lands within the thesis's own run-to-run
standard deviation on 1RPV (+0.11), 1DEP (+0.09) and 1K43 (+0.52), and outside it on 1L2Y
(−1.41), 2EVQ (−1.31) and 1E0Q (−3.45) — all three of those being *better* than the published
figure. Nothing here is worse than the thesis by more than its own spread. For a
reimplementation of a 2015 method from the text, in a different force field, that is a
reasonable reproduction; it is not a claim that the two agree target by target.

## What this costs the arm-versus-arm comparison

**The modern arm has not been re-run, so it still carries the transposed parameters.** The
table at the top of this file compares two arms that at least shared the defect; comparing the
modern arm with this corrected faithful arm mixes parameters and is not a clean pair. Of the
three comparisons available:

- *faithful (transposed) vs modern (transposed)* — internally valid; this is where the 45-104x
  evaluation ratio comes from, and that conclusion stands.
- *faithful (published) vs thesis* — valid; the reproduction check above.
- *faithful (published) vs modern (transposed)* — **not clean**. Modern wins 4 of 6 under it,
  but the comparison mixes operators and should not be quoted.

The evaluation ratio is the robust result and does not depend on which parameters were used,
since both arms used the same ones. The accuracy comparison between refinement operators needs
the modern arm re-run before it can be stated.

## Speed

The faithful arm's six targets took **4.35 h at 20 workers against 7.09 h at 10** — 1.63x, short
of the 2x a naive reading would predict, because the population is 13 agents and part of each
generation is serial. Evaluation counts came back within 0.1% of the first attempt at every
target, as they should when the generation count and annealing schedule are unchanged.
