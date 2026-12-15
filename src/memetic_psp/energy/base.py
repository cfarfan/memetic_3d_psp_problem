"""The energy-function interface the search is written against."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Protocol, runtime_checkable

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


def evaluate(energy: EnergyFunction, conformation: Conformation) -> float:
    """Evaluate only if the cached energy is stale, and return it."""
    if conformation.energy is None:
        conformation.energy = energy(conformation)
    return conformation.energy
