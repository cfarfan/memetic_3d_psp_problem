# 1DV0: the cutoff was an artifact, the scoring limit is real

Follow-up to `results/1DV0-search.md`, which reported that the search found a structure 437
kcal/mol below the native and concluded the objective was misspecified. Two of that write-up's
claims were wrong and the conclusion survives anyway, for better reasons.

## The 0.8 nm cutoff was expanding the chain

The first run used the default `--cutoff 0.8`. An 8 angstrom cutoff truncates the Born-radius
calculation as well as the electrostatics, so a buried atom cannot see far enough to know it is
buried, and burial stops being rewarded. The chain unfolded.

| run | solvent, cutoff | CA-RMSD | radius of gyration |
|---|---|---|---|
| first | gbn2, 0.8 nm | 14.31 A | **18.30 A** |
| rerun | vacuum, no cutoff | 10.18 A | 10.93 A |
| rerun | gbn2 + 0.15 M salt, no cutoff | **7.82 A** | **10.49 A** |
| - | the experimental native | - | 9.16 A |

Removing the cutoff fixed the compaction outright: both rerun arms land within 1.5 angstroms of
the native's radius of gyration, with longest spans of 28.7 and 29.2 against the native's 28.4.
The best prediction improved from 14.31 to **7.82 angstroms**. That is a real gain from one
configuration change, and the remaining error is now a wrong fold rather than an unravelled
chain.

Salt matters much less than the cutoff. It shifts scores by a few kcal/mol and never changes a
verdict; it is correct to include and was genuinely absent (every GB term carried `kappa=0`
against this protein's net charge of -5), but it is not what was breaking the runs.

## Two corrections to the earlier write-up

**The nonpolar term was never missing.** `implicit/gbn2.xml` is a script that builds
`GBSAGBn2Force` with `SA='ACE'`, and the built force's second energy term is the ACE surface-area
term. Grepping the XML for the constant found nothing because the constant is in OpenMM's Python
code. The hydrophobic driving force was present the whole time.

**The 437 kcal/mol gap was mostly a measurement artifact.** It came from the run's own relaxation,
which moves side chains only and leaves the backbone frozen, so the native never relieved strain
that the decoys had already relieved. Under equal all-atom minimisation the gap is about 10
kcal/mol. The magnitude should have been the tell: protein folding free energies total 5 to 15
kcal/mol, so 437 was never a physically meaningful number.

## The scoring limit is real, and now measured honestly

Scoring the native against the rerun's 7.82 angstrom structure, both fully minimised, all atoms,
2000 iterations:

| configuration | native | the 7.82 A structure | gap |
|---|---|---|---|
| gbn2, 0.8 nm cutoff | -2088.7 | -2117.8 | native loses by 29.1 |
| gbn2, no cutoff | -1741.8 | -1778.0 | native loses by 36.2 |
| gbn2, no cutoff, 0.15 M salt | -1746.4 | -1778.1 | native loses by 31.7 |
| gbn2, 0.8 nm cutoff, 0.15 M salt | -2080.0 | -2123.8 | native loses by 43.9 |
| vacuum, no cutoff | -868.9 | -930.7 | native loses by 61.8 |

**The native loses under every configuration tested.** Earlier, vacuum appeared to rescue it -
the native beat the first run's structure there by 164 kcal/mol - but that was only because
vacuum punishes an unravelled chain and the opponent was unravelled. Against a properly compact
wrong answer, vacuum fails worst of the five.

So the conclusion of the earlier write-up holds with the confound removed: at 45 residues this
objective does not put the native at its minimum, and no solvent setting tested changes that. The
gap is now 30 to 60 kcal/mol rather than 437, which is a credible force-field accuracy limit
rather than an obvious bug, and it is still the wrong sign.

## Cost, for planning

| arm | generations | evaluations | seconds |
|---|---|---|---|
| vacuum, no cutoff | 4385 | 7,500,624 | 7200 |
| gbn2 + salt, no cutoff | 221 | 235,901 | 7203 |

Implicit solvent without a cutoff is about 32 times more expensive per evaluation, and reached
the better answer on 32 times fewer evaluations. Evaluations per second is the wrong thing to
optimise.

## What this changes about where to go next

Nothing about the direction, and a good deal about the baseline. Predicted contacts are still the
missing information: the native has to become the minimum before a better search can help. But
the honest starting point is now 7.82 angstroms rather than 14.31, every target in the earlier
sweep was measured with the same 0.8 nm cutoff, and the decoy sets were built with it too. The
seven-target tables should be regenerated without it before any of their numbers are quoted
again.
