"""Judging a scoring function by how well it tells good structures from bad ones.

A scoring function cannot be chosen by argument, and it cannot be tuned against a number that has
only been looked at once. The standard test is native discrimination: hold a fixed set of decoys
at known distances from the experimental structure, and ask how well a candidate scorer orders
them. Every candidate - vacuum, implicit solvent, scoring after relaxation, a knowledge-based
potential, a composite - is then measured on the same structures.

The decoys are generated once and stored as torsions, so a new scorer is compared against exactly
the structures the previous ones saw.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .apl import APLLibrary
from .conformation import Conformation
from .landscape import _average_ranks
from .protein import Target

log = logging.getLogger(__name__)


@dataclass
class DecoySet:
    """Conformations at known distances from the native structure, with the native among them."""

    target: Target
    angles: np.ndarray  # (n, length, 6)
    rmsd: np.ndarray  # (n,)
    native_index: int

    def __len__(self) -> int:
        return len(self.rmsd)

    def conformation(self, index: int) -> Conformation:
        return Conformation(angles=self.angles[index].copy())

    def save(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            path,
            angles=self.angles,
            rmsd=self.rmsd,
            native_index=self.native_index,
            name=self.target.name,
            sequence=self.target.sequence,
            secondary=self.target.secondary,
        )
        return path

    @classmethod
    def load(cls, path: Path) -> DecoySet:
        data = np.load(path, allow_pickle=False)
        return cls(
            target=Target(
                name=str(data["name"]),
                sequence=str(data["sequence"]),
                secondary=str(data["secondary"]),
            ),
            angles=data["angles"],
            rmsd=data["rmsd"],
            native_index=int(data["native_index"]),
        )


@dataclass
class Discrimination:
    """How well one scorer ordered one decoy set."""

    name: str
    correlation: float  # rank correlation of score with distance; a funnel is positive
    native_z: float  # how many standard deviations the native sits below the decoy mean
    native_rank: int  # where the native came, 1 being best-scoring
    enrichment: float  # share of the best-scoring tenth that is among the closest tenth
    best_rmsd_in_top: float  # closest structure the scorer put in its best tenth
    failures: int  # scores that were not finite

    def row(self) -> str:
        return (
            f"{self.name:22} {self.correlation:+6.2f} {self.native_z:+7.2f} "
            f"{self.native_rank:6d} {self.enrichment:9.2f} {self.best_rmsd_in_top:8.2f}"
            f" {self.failures:6d}"
        )


HEADER = (
    f"{'scorer':22} {'corr':>6} {'nativeZ':>7} {'rank':>6}"
    f" {'enrich':>9} {'bestRMSD':>8} {'fail':>6}"
)


def build_decoys(
    target: Target,
    library: APLLibrary,
    energy,
    native: Conformation,
    native_ca: np.ndarray,
    samples: int = 200,
    seed: int = 0,
    minimise: bool = True,
    descent_iterations: int = 150,
) -> DecoySet:
    """Sample conformations, optionally relax them, and record each one's distance from native.

    The native conformation is included as the last entry, expressed the same way as every decoy -
    its own torsions on ideal geometry - and given the same preparation. That matters more than it
    sounds: an unminimised native judged against minimised decoys is being scored on a treatment
    the others did not receive, and will rank near the bottom whatever the scorer thinks of its
    fold. Relaxing it moves it slightly off the experimental torsions, so its recorded distance is
    measured after the relaxation rather than assumed to be the floor.
    """
    from .analysis import ca_rmsd_to_native
    from .operators import SearchParams, gradient_local_search, initial_conformation

    rng = np.random.default_rng(seed)
    params = SearchParams(descent_iterations=descent_iterations, local_search_prob=0.0)
    angles, distances = [], []

    for index in range(samples):
        conformation = initial_conformation(library, target, rng, energy)
        if minimise:
            gradient_local_search(conformation, library, target, energy, rng, params, 0.0)
        coordinates = energy.coordinates(conformation)
        angles.append(conformation.angles.copy())
        distances.append(ca_rmsd_to_native(energy.topology, coordinates, native_ca))
        if (index + 1) % 50 == 0:
            log.info("%d/%d decoys", index + 1, samples)

    prepared = native.copy()
    if minimise:
        gradient_local_search(prepared, library, target, energy, rng, params, 0.0)
    angles.append(prepared.angles.copy())
    distances.append(ca_rmsd_to_native(energy.topology, energy.coordinates(prepared), native_ca))
    return DecoySet(
        target=target,
        angles=np.array(angles),
        rmsd=np.array(distances),
        native_index=len(angles) - 1,
    )


def discriminate_prepared(
    decoys: DecoySet,
    prepare,
    topology,
    native_ca: np.ndarray,
    name: str,
    top_fraction: float = 0.1,
) -> Discrimination:
    """Let a scorer prepare every structure its own way, then judge what it made of them.

    Scoring one program's minima with another program's function is not a fair test of either:
    the structures carry the first one's idea of what is strained. Here each scorer relaxes every
    decoy itself. Relaxation moves the backbone, so the distance from the native is measured
    again afterwards rather than carried over - otherwise the x axis would describe structures
    that no longer exist.
    """
    from .analysis import ca_rmsd_to_native

    scores, distances = [], []
    for index in range(len(decoys)):
        energy, coordinates = prepare(decoys.conformation(index))
        scores.append(float(energy))
        distances.append(ca_rmsd_to_native(topology, coordinates, native_ca))
        if (index + 1) % 50 == 0:
            log.info("%s: %d/%d prepared", name, index + 1, len(decoys))
    relaxed = DecoySet(
        target=decoys.target,
        angles=decoys.angles,
        rmsd=np.array(distances),
        native_index=decoys.native_index,
    )
    ordered = iter(scores)
    return discriminate(relaxed, lambda _conformation: next(ordered), name, top_fraction)


def discriminate(decoys: DecoySet, scorer, name: str, top_fraction: float = 0.1) -> Discrimination:
    """Score every decoy and report how well the ordering tracks distance from the native."""
    scores = np.array([float(scorer(decoys.conformation(i))) for i in range(len(decoys))])
    finite = np.isfinite(scores)
    failures = int((~finite).sum())
    # A scorer that cannot score a structure should not be rewarded for it: push those last.
    scores = np.where(finite, scores, np.nanmax(scores[finite]) if finite.any() else 0.0)

    ranked_scores = _average_ranks(scores)
    ranked_rmsd = _average_ranks(decoys.rmsd)
    correlation = (
        float(np.corrcoef(ranked_scores, ranked_rmsd)[0, 1])
        if ranked_scores.std() and ranked_rmsd.std()
        else float("nan")
    )

    native = decoys.native_index
    others = np.delete(scores, native)
    spread = others.std()
    native_z = float((scores[native] - others.mean()) / spread) if spread else float("nan")
    native_rank = int((scores < scores[native]).sum()) + 1

    count = max(1, int(round(len(decoys) * top_fraction)))
    best_scoring = np.argsort(scores)[:count]
    closest = set(np.argsort(decoys.rmsd)[:count].tolist())
    enrichment = len(set(best_scoring.tolist()) & closest) / count
    return Discrimination(
        name=name,
        correlation=correlation,
        native_z=native_z,
        native_rank=native_rank,
        enrichment=enrichment,
        best_rmsd_in_top=float(decoys.rmsd[best_scoring].min()),
        failures=failures,
    )
