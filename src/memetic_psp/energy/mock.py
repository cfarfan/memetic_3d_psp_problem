"""A cheap analytic surrogate energy, for testing the search machinery.

No force field is involved. The surface is built to exercise the algorithm the way a real one
does: it has a single global optimum at a hidden target conformation, ripples that create many
local minima for the local search to escape, and a coupling term between neighbouring residues so
that the problem is not separable and crossover has something to recombine.

Energies are in arbitrary units and are not comparable to kcal/mol or Rosetta energy units.
"""

from __future__ import annotations

import numpy as np

from ..conformation import BACKBONE, Conformation, circular_distance
from .base import EnergyReport


class MockEnergy:
    """A deterministic, rugged, coupled toy energy with a known global optimum."""

    units = "arbitrary"

    def __init__(
        self,
        target: Conformation,
        ruggedness: float = 0.35,
        ripple_period: float = 24.0,
        coupling: float = 0.25,
    ) -> None:
        self.target = target
        self.ruggedness = ruggedness
        self.ripple_period = ripple_period
        self.coupling = coupling
        self._report = EnergyReport()

    @classmethod
    def random_target(
        cls, length: int, rng: np.random.Generator, **kwargs: float
    ) -> tuple[MockEnergy, Conformation]:
        """Build a surrogate around a random hidden target, returned alongside it."""
        angles = np.zeros((length, 6))
        angles[:, BACKBONE] = rng.uniform(-180.0, 180.0, size=(length, len(BACKBONE)))
        target = Conformation(angles=angles)
        return cls(target, **kwargs), target  # type: ignore[arg-type]

    @property
    def report(self) -> EnergyReport:
        return self._report

    def __call__(self, conformation: Conformation) -> float:
        if len(conformation) != len(self.target):
            raise ValueError(f"length mismatch: {len(conformation)} vs {len(self.target)}")
        self._report.evaluations += 1

        columns = list(BACKBONE)
        deviation = circular_distance(
            conformation.angles[:, columns], self.target.angles[:, columns]
        )

        # Smooth funnel towards the target, scaled so a random conformation scores near zero and
        # the target scores near its minimum.
        funnel = float(np.sum((deviation / 180.0) ** 2))

        # Ripples: many shallow local minima along each torsion.
        ripple = float(
            self.ruggedness * np.sum(1.0 - np.cos(2.0 * np.pi * deviation / self.ripple_period))
        )

        # Coupling: neighbouring residues prefer to match the target's relative orientation.
        if len(conformation) > 1 and self.coupling:
            own = np.diff(conformation.angles[:, columns], axis=0)
            want = np.diff(self.target.angles[:, columns], axis=0)
            coupling = float(self.coupling * np.sum((circular_distance(own, want) / 180.0) ** 2))
        else:
            coupling = 0.0

        return funnel + ripple + coupling

    def optimum(self) -> float:
        """The energy of the hidden target, i.e. the global minimum."""
        return self(self.target.copy())
