# Five seeds per arm per target

Thirty pairs of runs, finished 2026-12-20 10:28, every one exiting cleanly. Both arms on the
thesis's published parameters, both run to the thesis's own generation count per target, 10 workers
throughout, seeds 2015-2019.

- **faithful** - vacuum, simulated annealing: the published method.
- **modern** - GBn2 without a nonbonded cutoff, gradient refinement.

Logs: `results/multiseed.log` and `results/multiseed/<target>-<arm>-s<seed>.log`.

## What this run overturned

Single-seed numbers from the earlier comparison suggested the gradient arm beat the thesis on four
of six targets, and that the reimplementation reproduced the published results. **Five seeds
support neither claim.** They support two different ones, more narrowly. Tables first; the honest
summary is at the end.

## Accuracy

Runs pair by seed - same seed, same generation count, same machine - so this is a paired test with
`t` on 4 degrees of freedom (critical |t| = 2.776 at p < 0.05).

| target | res | thesis mean | faithful | modern | paired diff | t |
| --- | --- | --- | --- | --- | --- | --- |
| 2EVQ | 12 | 2.87 ± 0.84 | 2.27 ± 0.39 | 2.42 ± 0.00 | +0.15 | +0.84 |
| 1K43 | 14 | 2.71 ± 0.83 | 4.14 ± 1.13 | 3.19 ± 0.67 | -0.95 | -2.53 |
| 1DEP | 15 | 1.03 ± 0.44 | 1.67 ± 0.12 | 1.69 ± 0.00 | +0.02 | +0.29 |
| 1E0Q | 17 | 4.77 ± 2.10 | 6.12 ± 3.68 | 2.23 ± 0.75 | -3.90 | -2.50 |
| 1RPV | 17 | 1.88 ± 0.46 | 2.57 ± 0.38 | 2.15 ± 0.15 | -0.41 | -2.12 |
| 1L2Y | 20 | 4.04 ± 1.10 | 3.90 ± 1.40 | 3.06 ± 0.39 | -0.84 | -1.37 |

**No individual target reaches significance.** 1K43 (t = −2.53), 1E0Q (t = −2.50) and 1RPV
(t = −2.12) all fall short with five seeds, and 1E0Q's per-seed differences range from −0.61 to
−9.58 Å.

**Pooled across all 30 pairs the effect is real**: the gradient arm averages
**0.99 Å closer to native**, sd 2.00, t = -2.71 on 29 degrees
of freedom, p ≈ 0.011. The advantage holds across the target set as a whole and is not resolvable
target by target at this sample size. Reporting it as "better on four of six" was reading rank
order as if it were evidence.

### Every run

| target | arm | s2015 | s2016 | s2017 | s2018 | s2019 | mean | sd |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2EVQ | faithful | 2.23 | 2.48 | 2.61 | 2.43 | 1.62 | **2.27** | 0.39 |
| 2EVQ | modern | 2.42 | 2.42 | 2.42 | 2.42 | 2.42 | **2.42** | 0.00 |
| 1K43 | faithful | 2.95 | 4.28 | 4.11 | 5.92 | 3.45 | **4.14** | 1.13 |
| 1K43 | modern | 2.69 | 2.65 | 2.86 | 4.19 | 3.58 | **3.19** | 0.67 |
| 1DEP | faithful | 1.51 | 1.58 | 1.77 | 1.73 | 1.78 | **1.67** | 0.12 |
| 1DEP | modern | 1.69 | 1.69 | 1.69 | 1.69 | 1.69 | **1.69** | 0.00 |
| 1E0Q | faithful | 3.85 | 2.37 | 8.21 | 4.71 | 11.48 | **6.12** | 3.68 |
| 1E0Q | modern | 1.76 | 1.76 | 3.54 | 2.17 | 1.90 | **2.23** | 0.75 |
| 1RPV | faithful | 2.29 | 2.80 | 2.68 | 2.06 | 3.00 | **2.57** | 0.38 |
| 1RPV | modern | 2.22 | 2.23 | 1.88 | 2.22 | 2.22 | **2.15** | 0.15 |
| 1L2Y | faithful | 4.16 | 4.22 | 5.85 | 3.20 | 2.05 | **3.90** | 1.40 |
| 1L2Y | modern | 3.42 | 3.49 | 2.89 | 2.58 | 2.91 | **3.06** | 0.39 |

## Repeatability - the strongest result here

| target | faithful sd | modern sd | variance ratio |
| --- | --- | --- | --- |
| 2EVQ | 0.39 | 0.00 | infinite |
| 1K43 | 1.13 | 0.67 | 2.8 |
| 1DEP | 0.12 | 0.00 | infinite |
| 1E0Q | 3.68 | 0.75 | 23.9 |
| 1RPV | 0.38 | 0.15 | 6.3 |
| 1L2Y | 1.40 | 0.39 | 13.2 |

Critical F at p < 0.05 with 4 and 4 degrees of freedom is 6.39, so gradient refinement cuts
run-to-run variance past significance on four of six targets. On two of them - 2EVQ and 1DEP - five
different seeds, each demonstrably taking a different path (their evaluation counts all differ),
converge on **the same structure to two decimal places**. Mean standard deviation across targets:
**1.19 Å for annealing against 0.33 Å for gradients.**

This matters more than a fraction of an angstrom in the mean. A method whose answer barely depends
on its seed can be run once and believed. A method with a 3.68 Å spread, as annealing has on 1E0Q,
cannot - and that is the regime the 2015 work was in, which is why it needed many runs per target.

## Cost

| target | faithful evals | modern evals | ratio | faithful s | modern s | modern/faithful |
| --- | --- | --- | --- | --- | --- | --- |
| 2EVQ | 99,425,237 | 2,762,335 | 36x | 6,391 | 5,875 | 0.92 |
| 1K43 | 78,220,454 | 1,962,529 | 40x | 5,592 | 5,818 | 1.04 |
| 1DEP | 46,721,694 | 887,255 | 53x | 3,764 | 3,297 | 0.88 |
| 1E0Q | 52,019,290 | 1,599,821 | 33x | 4,387 | 6,090 | 1.39 |
| 1RPV | 31,259,360 | 492,944 | 63x | 2,891 | 2,679 | 0.93 |
| 1L2Y | 45,218,606 | 1,136,334 | 40x | 4,088 | 4,804 | 1.18 |
| **total** | **352,864,640** | **8,841,217** | **40x** | **27,114** | **28,563** | **1.05** |

**40× fewer energy evaluations at 1.05× the wall clock.** The evaluation saving
does not become a time saving: a gradient step costs proportionally more than an annealing trial,
and across six targets the two almost exactly cancel. Any speedup over 2015 comes from parallelism
and hardware, not from the refinement operator. An earlier write-up let those two run together.

## Reproduction of the thesis - partial

The faithful arm's mean against the thesis's own mean column, difference judged against the
combined spread:

| target | faithful | thesis mean | difference | verdict |
| --- | --- | --- | --- | --- |
| 2EVQ | 2.27 ± 0.39 | 2.87 ± 0.84 | -0.60 | within spread |
| 1K43 | 4.14 ± 1.13 | 2.71 ± 0.83 | +1.43 | **worse** |
| 1DEP | 1.67 ± 0.12 | 1.03 ± 0.44 | +0.64 | **worse** |
| 1E0Q | 6.12 ± 3.68 | 4.77 ± 2.10 | +1.35 | within spread |
| 1RPV | 2.57 ± 0.38 | 1.88 ± 0.46 | +0.69 | **worse** |
| 1L2Y | 3.90 ± 1.40 | 4.04 ± 1.10 | -0.14 | within spread |

**Worse than published on 3 targets, indistinguishable on 3, better on none.** The
earlier single-seed run suggested a clean reproduction; that does not survive five seeds. The
rewrite follows the published method as described and scores in a different force field from the
original, so some gap is expected - but it is a gap, and calling it a reproduction overstated it.

## What stands

1. **Gradient refinement makes the search repeatable.** Variance down several-fold, to zero on two
   targets. Large, significant, and the clearest result in this repository.
2. **40× fewer energy evaluations at equal wall clock.** A different cost profile, not a
   speedup.
3. **About 1 Å better accuracy across the target set as a whole** (p ≈ 0.011 pooled), not
   attributable to any single target at five seeds.
4. **The rewrite does not fully reproduce the thesis.** Three targets are worse than published by
   more than the combined spread.

## What this cannot say

- **Five seeds is few.** Three targets sit just below the significance threshold; a sixth to tenth
  seed could move them either way. The pooled result is the one to lean on.
- ~~**The spread is not purely seed variation.**~~ **Withdrawn; the sd columns are seed variation.**
  This bullet said a seed did not fully determine a run, because worker count changed the result.
  The cause was found afterwards and fixed (`results/reproducibility.md`): at a fixed worker count
  a run always did reproduce exactly, so seed to result was already a deterministic mapping and
  these columns measure the seed alone. All 30 runs used 10 workers. They will not reproduce bit
  for bit against the fixed code, so a rerun should be expected to shift slightly.
- **The thesis's sample size is unknown**, so these comparisons use its published sd as given
  rather than a proper two-sample test.
- **None of this is about absolute quality.** 2-3 Å on a 12-20 residue peptide is not a competitive
  prediction by current standards, and no comparison against a modern predictor was attempted.

