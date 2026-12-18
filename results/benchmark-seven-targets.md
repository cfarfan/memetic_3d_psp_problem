> **Superseded by `benchmark-nocutoff.md`.** Every number here was measured with the 0.8 nm
> cutoff, which degraded the energy landscape on six of seven targets. The enrichment metric
> this write-up reasons from also turns out to be unusable at 200 decoys: its own sampling
> noise is 0.08 to 0.11, larger than most differences it is asked to resolve.

# Seven targets, one scoring benchmark

Every thesis test protein, 200 decoys each plus the native, each scorer given the same
structures. Built and run on 2026-12-17; the whole sweep took 40 minutes.

`corr` is the rank correlation between score and distance from the native, so positive means
funnel shaped. `rank` is where the native came among 201. `enrich` is the share of the
best-scoring tenth that is also among the closest tenth.

## Implicit solvent does not beat vacuum

| target | residues | vacuum enrich | GBn2 enrich | vacuum corr | GBn2 corr |
|---|---|---|---|---|---|
| 2EVQ | 12 | **0.35** | 0.10 | +0.30 | +0.10 |
| 1K43 | 14 | **0.35** | 0.15 | +0.18 | -0.14 |
| 1DEP | 15 | 0.00 | 0.00 | +0.13 | +0.01 |
| 1E0Q | 17 | **0.60** | 0.45 | +0.33 | +0.28 |
| 1RPV | 17 | **0.25** | 0.05 | +0.17 | +0.14 |
| 1L2Y | 20 | 0.15 | **0.40** | +0.27 | +0.30 |
| 1DV0 | 45 | 0.05 | 0.05 | -0.30 | -0.36 |

Vacuum wins on four, GBn2 on one, tied on two.

**This overturns an earlier finding.** On 1L2Y alone, GBn2 enriched more than twice as well as
vacuum, and that was recorded here as "the clearest signal so far that the thesis's vacuum
setting cost it more than speed". 1L2Y turns out to be the only target where it holds. On the
evidence of all seven, the thesis's choice of vacuum was defensible and probably right, and the
earlier claim was a single-protein artifact.

## Nothing works on the largest target

1DV0, at 45 residues, is the only target here big enough to test whether any of this scales, and
every scorer is anti-funnel on it: -0.28 to -0.51, with the closest structure in any scorer's
best tenth 8 angstroms from the native.

Its preparation is suspect, which has to be settled before the result means anything: minimising
the native moved it **6.04 angstroms** from the experimental coordinates, against 0.83 to 2.86
for the other six. Whatever that table is measuring, it is not a 45-residue native.

## Where the scorers do work

1E0Q is the one clear success: the native ranks 2nd or 3rd of 201 for every AMBER setting and for
Rosetta after relaxation, with enrichment up to 0.60. Correlations are positive for six of seven
targets. The machinery is not broken; it is weak, and weakest exactly where the problem gets
harder.

## What this table cannot say

Every row scored structures that AMBER minimised. For the vacuum-versus-GBn2 comparison that is
fair, because both saw the same preparation. For Rosetta it is not: `ref2015` is sharply
sensitive to backbone strain it has not relaxed itself, and its "as given" numbers here (-0.11 to
-0.65) measure preparation rather than scoring. On 1L2Y, relaxing with FastRelax and re-measuring
distances moved it from -0.11 to +0.28 with the native 3rd of 201. The fair comparison exists
(`benchmark-1L2Y-fair.txt`) but is not yet wired into the `benchmark` subcommand, so it has only
been run on one target.

## Cost

| target | residues | seconds |
|---|---|---|
| 2EVQ | 12 | 62 (decoys already built) |
| 1K43 | 14 | 226 |
| 1DEP | 15 | 272 |
| 1E0Q | 17 | 227 |
| 1RPV | 17 | 337 |
| 1L2Y | 20 | 158 (decoys already built) |
| 1DV0 | 45 | 1184 |

1DV0 cost about five times 1K43 for a chain three times longer, so the work grows roughly as the
square root of the cube of chain length rather than worse. On 22 cores the whole sweep was 40
minutes, and it is single-threaded per target: the 200 decoys are independent and could be built
in parallel.
