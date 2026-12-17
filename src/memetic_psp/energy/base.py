"""The energy-function interface the search is written against."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Protocol, runtime_checkable

if TYPE_CHECKING:  # pragma: no cover
    import numpy as np

from ..conformation import Conformation


@dataclass
class EnergyReport:
    """Evaluation counters, so the cost of a run can be compared across backends.

    Energy evaluations dominate the runtime of this algorithm, so wall-clock comparisons between
    backends are meaningless without them: a cheaper scorer buys more evaluations per second.
    """

    evaluations: int = 0
    cache_hits: int = 0
    metadata: dict[str, float] = field(default_factory=dict)

    def merge(self, other: EnergyReport) -> EnergyReport:
        return EnergyReport(
            evaluations=self.evaluations + other.evaluations,
            cache_hits=self.cache_hits + other.cache_hits,
            metadata={**self.metadata, **other.metadata},
        )


@runtime_checkable
class EnergyFunction(Protocol):
    """Scores a conformation. Lower is better, in whatever units the backend uses.

    Implementations must be deterministic: the same torsions must give the same number, or the
    simulated-annealing acceptance test becomes meaningless.
    """

    units: str

    def __call__(self, conformation: Conformation) -> float:
        """Return the energy, and cache it on the conformation."""
        ...

    @property
    def report(self) -> EnergyReport:
        """Evaluation counters accumulated so far."""
        ...


# -- optional capabilities -------------------------------------------------------------------
#
# Scoring a conformation is all the search strictly needs. Everything else here is something one
# backend can do and another cannot: AMBER through OpenMM returns forces, a knowledge-based
# scorer typically does not; a backend that builds Cartesian coordinates can be asked for an RMSD
# or a PDB, one that scores torsions directly cannot. Declaring these as protocols rather than
# discovering them with hasattr at eight call sites means a backend can be checked once, and a
# missing capability produces an explanation instead of an AttributeError.


@runtime_checkable
class SupportsGradient(Protocol):
    """Can report the derivative of the energy with respect to every rotatable torsion."""

    def energy_and_gradient(self, conformation: Conformation) -> tuple[float, np.ndarray]:
        """Return (energy, gradient shaped like conformation.angles, per degree)."""
        ...


@runtime_checkable
class SupportsStructure(Protocol):
    """Can turn torsions into Cartesian coordinates, which RMSD and PDB output need."""

    @property
    def topology(self) -> object: ...

    def coordinates(self, conformation: Conformation) -> np.ndarray: ...

    def write_pdb(self, conformation: Conformation, path: str) -> None: ...


@runtime_checkable
class SupportsRelaxation(Protocol):
    """Can relax the degrees of freedom the search does not control, holding the fold still."""

    def relax_side_chains(
        self, conformation: Conformation, max_iterations: int = ...
    ) -> tuple[float, np.ndarray]: ...


@runtime_checkable
class SupportsFullRelaxation(Protocol):
    """Can relax every degree of freedom, backbone included, so the fold itself may move.

    Distinct from :class:`SupportsRelaxation`, which holds the backbone still. Comparing a
    searched structure with an unsearched one needs this: the searched backbone already sits at a
    minimum of the force field, so freezing both backbones is not symmetric treatment.
    """

    def relax(self, conformation: Conformation) -> tuple[float, np.ndarray]: ...


@runtime_checkable
class SupportsCaching(Protocol):
    """Keeps state between evaluations that may need clearing to keep runs reproducible."""

    def reset_cache(self) -> None: ...


def supports_gradient(energy: object) -> bool:
    """Whether ``--refinement gradient`` can be used with this backend."""
    return isinstance(energy, SupportsGradient)


def supports_structure(energy: object) -> bool:
    """Whether coordinates, RMSD and PDB output are available."""
    return isinstance(energy, SupportsStructure)


def supports_relaxation(energy: object) -> bool:
    return isinstance(energy, SupportsRelaxation)


def supports_full_relaxation(energy: object) -> bool:
    """Whether the backbone can be relaxed too, which a fair native comparison needs."""
    return isinstance(energy, SupportsFullRelaxation)


def require(energy: object, capability: type, reason: str) -> None:
    """Raise a message naming the backend and what it cannot do, rather than AttributeError."""
    if not isinstance(energy, capability):
        raise TypeError(
            f"{type(energy).__name__} does not support {capability.__name__}, needed for {reason}"
        )


def describe(energy: object) -> dict[str, object]:
    """Whatever a backend wants recorded in a run summary.

    A backend may provide ``describe()`` of its own; otherwise the common fields are collected by
    name, so that a new backend records something useful without changing the run harness.
    """
    own = getattr(energy, "describe", None)
    if callable(own):
        return dict(own())
    fields = (
        "solvent",
        "force_field_name",
        "cutoff_nm",
        "deterministic",
        "platform_name",
        "constrained_torsions",
        "score_function",
        "weights",
    )
    described: dict[str, object] = {"class": type(energy).__name__}
    described["units"] = getattr(energy, "units", "unknown")
    for field_name in fields:
        value = getattr(energy, field_name, None)
        if value is not None:
            described[field_name] = value
    return described


def evaluate(energy: EnergyFunction, conformation: Conformation) -> float:
    """Evaluate only if the cached energy is stale, and return it."""
    if conformation.energy is None:
        conformation.energy = energy(conformation)
    return conformation.energy
