> **Partly superseded by `1DV0-solvent.md`.** The 437 kcal/mol figure below came from the
> run's side-chain-only relaxation and is about 10 kcal/mol under equal all-atom
> minimisation; the nonpolar term was never missing; and the 14.31 A result was inflated by
> an 0.8 nm cutoff that unravelled the chain, which a rerun without it improved to 7.82 A.
> The conclusion that the objective does not put the native at its minimum survives, and is
> measured more carefully there.

# 1DV0, 45 residues: the search works and the scoring function is wrong

Two arms on the same target, same seed, same APL tables, same implicit solvent, same two-hour
budget, run side by side on 2026-12-17. The question was whether the memetic search can reach
near-native structures at 45 residues, where plain APL sampling never got closer than 6.28
angstroms in 200 draws.

| arm | generations | evaluations | best energy | CA-RMSD |
|---|---|---|---|---|
| gradient (analytic torsion gradients, L-BFGS) | 1173 | 893,925 | **-1874.05** | **14.31 A** |
| annealing (the thesis's own refinement) | 14 | 1,390,378 | +913.72 | 11.73 A |

After side-chain relaxation, so that every structure gets the same treatment:

| structure | energy | distance from native |
|---|---|---|
| gradient arm's best | **-2018.81 kcal/mol** | **14.31 A** |
| annealing arm's best | -1832.46 kcal/mol | 11.73 A |
| the native backbone | -1582.24 kcal/mol | 3.18 A |

## What this settles

The search found a structure **437 kcal/mol below the native** and **11 angstroms further away
from it**. The force field's minimum on this protein is not the native fold, and it is not close
to it.

This separates two failures that the decoy benchmark could not tell apart. The earlier sweep
showed every scorer anti-funnel on 1DV0 and no sampled decoy closer than 6.28 A, which was
consistent either with a search too weak to find the native basin or with a scoring function that
does not have one. It is the second. The search is not weak: it descended 437 kcal/mol past the
right answer.

The decoy set already said as much and nobody read it that way. Among the 200 original decoys,
the best scored -1835.7 against the prepared native's -1809.4 - a random sample at 6 to 18
angstroms already beat the native. No search was needed to show the minimum is misplaced.

## The uncomfortable part

The better optimiser produced the worse structure. The gradient arm did 84 times the generations
on 1.5 times fewer evaluations and reached an energy 2,900 kcal/mol lower, and ended up **2.6
angstroms further from the native** than the arm that barely searched at all. Annealing is closer
only because 14 generations left it near where APL sampling put it; it never descended far enough
to be misled.

So on this target, improving the search makes the prediction worse. That is what optimising a
misspecified objective looks like, and it means speed and accuracy are not on the same axis
here - the faster refinement is still the right engineering, but it cannot be validated by
accuracy on this protein.

## What it does not say

This is one protein, one seed, two hours. It does not show the force field is misspecified at 20
residues or below, where the sweep found six of seven correlations positive and 1E0Q's native
ranked 2nd of 201. The claim is specific: at 45 residues, with APL plus AMBER and no long-range
information, the objective's minimum is in the wrong place, so a better search cannot help.

## Where that points

The missing ingredient is information about which residues contact each other. APL conditions
phi/psi on residue identity and secondary structure, both local; the force field adds physics but
no knowledge of the fold. Neither supplies a reason for residue 5 to sit against residue 40.
Predicted contacts or distances, added as a restraint term, supply exactly that, and are the
reason modern predictors work at this length. Until the objective puts the native at its minimum,
further work on the optimiser is wasted on this target.
