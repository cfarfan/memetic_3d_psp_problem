# Seven targets again, without the nonbonded cutoff

Every decoy set rebuilt from scratch and rescored with `--no-cutoff`, after the 1DV0 runs showed
the 0.8 nm default truncates the Born-radius calculation and unravels the chain. Supersedes the
numbers in `benchmark-seven-targets.md`, which were all measured with that cutoff.

## Removing the cutoff improves the funnel almost everywhere

Rank correlation between score and distance from the native, over all 201 structures. Positive
means funnel shaped.

| target | vacuum 0.8 nm | vacuum none | gbn2 0.8 nm | gbn2 none |
|---|---|---|---|---|
| 2EVQ | +0.30 | **+0.54** | +0.10 | **+0.32** |
| 1K43 | +0.18 | **+0.28** | -0.14 | **-0.05** |
| 1DEP | +0.13 | **+0.33** | +0.01 | **+0.45** |
| 1E0Q | +0.33 | **+0.59** | +0.28 | **+0.36** |
| 1RPV | +0.17 | +0.04 | +0.14 | +0.03 |
| 1L2Y | +0.27 | **+0.55** | +0.30 | **+0.36** |
| 1DV0 | -0.30 | **-0.07** | -0.36 | **-0.18** |

Six of seven improve, for both solvent models, by a mean absolute 0.21 for vacuum and 0.17 for
gbn2. 1RPV is the single exception and it worsens in both. 1DV0 moves from clearly anti-funnel to
nearly flat.

This is the clearest result in the repository so far, and it is about a configuration default
rather than about chemistry: the cutoff was degrading the energy landscape on almost every target.

## The enrichment metric cannot support the comparison it was used for

`benchmark-seven-targets.md` concluded from enrichment that vacuum beats gbn2 on four targets of
seven, correcting an earlier claim from 1L2Y alone that gbn2 was better. Rebuilt without the
cutoff, enrichment gives three, three and a tie - and individual targets swing by up to 0.45 under
a change that should not touch the ranking question at all.

| target | vacuum 0.8 nm | vacuum none | gbn2 0.8 nm | gbn2 none |
|---|---|---|---|---|
| 2EVQ | 0.35 | 0.45 | 0.10 | 0.30 |
| 1K43 | 0.35 | 0.30 | 0.15 | 0.15 |
| 1DEP | 0.00 | 0.35 | 0.00 | 0.00 |
| 1E0Q | 0.60 | 0.15 | 0.45 | 0.55 |
| 1RPV | 0.25 | 0.00 | 0.05 | 0.05 |
| 1L2Y | 0.15 | 0.15 | 0.40 | 0.35 |
| 1DV0 | 0.05 | 0.10 | 0.05 | 0.10 |

The reason is arithmetic. Enrichment counts how many of the 20 best-scoring structures are also
among the 20 closest, so it moves in steps of 0.05 and its own sampling noise is a standard
deviation of 0.08 to 0.11 at these rates. Nearly every difference it was asked to resolve is
smaller than that. **Enrichment at 200 decoys is not a usable discriminator between scoring
functions**, and three successive conclusions were drawn from it, each reversing the last.

## What the less noisy metric says

Rank correlation uses all 201 structures rather than the best 20, and separates the two solvents
consistently: without the cutoff, vacuum leads on six of seven, by a margin that exceeds twice the
correlation's own standard error on four of them (2EVQ, 1K43, 1E0Q, 1L2Y), with 1RPV and 1DV0 too
close to call and 1DEP favouring gbn2 by a small margin.

So the thesis's choice of vacuum still looks defensible, which is where
`benchmark-seven-targets.md` landed - but it landed there on a measure that could not support it,
and the right reading was available in a column that was already being printed.

## Cost

| target | residues | no cutoff | with cutoff |
|---|---|---|---|
| 2EVQ | 12 | 272 s | 62 s* |
| 1K43 | 14 | 413 s | 226 s |
| 1DEP | 15 | 457 s | 272 s |
| 1E0Q | 17 | 493 s | 227 s |
| 1RPV | 17 | 674 s | 337 s |
| 1L2Y | 20 | 775 s | 158 s* |
| 1DV0 | 45 | 4647 s | 1184 s |

\* reused committed decoys instead of rebuilding, so not comparable.

About twice the cost on the four that rebuilt decoys both times, and four times on 1DV0.

## Still outstanding

Every Rosetta row in these tables continues to measure preparation rather than scoring, because
`discriminate_prepared` is written but not wired into the subcommand. Those rows should not be
read as a verdict on ref2015.
