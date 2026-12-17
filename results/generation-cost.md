# What a generation costs now, against 2015

Measured on the laptop (22 cores), in the thesis's own configuration: vacuum, simulated-annealing
refinement, 13 agents, the parameters from the thesis table with the mutation values
un-transposed. Five generations per measurement, seed 11.

The 2015 column is derived: `MAX_SECS` was 86400, so 24 hours divided by the mean generations each
target reached. It assumes each run used the full cap, which restarts-on-no-improvement do not
cut short.

| target | residues | 2015 s/gen | now, 1 worker | now, 10 workers | 1-core gain | 10-core gain |
|---|---|---|---|---|---|---|
| 2EVQ | 12 | 23.0 | 5.56 | 1.24 | 4.1x | **18.5x** |
| 1L2Y | 20 | 84.1 | 12.08 | 2.66 | 7.0x | **31.6x** |

A thesis-length run, at the same generation count it reached in 2015:

| target | generations | then | now, 10 workers |
|---|---|---|---|
| 2EVQ | 3760 | 24 h | **78 min** |
| 1L2Y | 1027 | 24 h | **46 min** |

## Where the gain comes from

Roughly 4 to 7 times from the machine and the implementation on a single core, and another 4.5
times from using ten of them. The 13 agents of a generation are independent work, which this
laptop does at once and a shared mainframe queue did one after another. The parallel part is the
larger share, and it is the part the 2015 hardware could not have given at any clock speed.

## The parallelism is exact

Both worker counts returned identical results - 867.41 kcal/mol and 7.22 A on 1L2Y, 554.71 and
2.61 A on 2EVQ - so `--workers` changes only how long the answer takes, not what it is. Per-agent
RNG streams are seeded from a SeedSequence keyed by purpose, agent and generation, which is what
makes that hold.

## What this does not measure

The thesis configuration only. Gradient refinement changes what a generation *is* - 200 L-BFGS
iterations per agent against an annealing schedule - so its generations are not comparable with
these and are not included. Implicit solvent without a cutoff is slower again: a gbn2 no-cutoff
gradient run on 1L2Y costs about 95 s/generation on a single core, slower per generation than
2015, while doing different and more work.

Two targets, one seed. The six-protein comparison against the thesis's RMSD results is the next
measurement, and it will carry its own timings.

## One early observation, not yet a result

2EVQ reached 2.61 A after five generations, against the thesis's 3.58 A at lowest energy after
24 hours. One seed, five generations, and the metrics are not strictly the same quantity. It is
the kind of thing the six-protein comparison exists to confirm or kill, not to quote yet.
