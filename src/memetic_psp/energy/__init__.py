"""Energy backends.

The search only needs a function from a conformation to a number, so the backend sits behind a
protocol. That keeps the algorithm testable without any structure-prediction toolkit installed,
and makes the chapter-6 proposal of combining force fields a matter of adding a backend.

Backends:

* ``MockEnergy`` - a cheap analytic surrogate, for tests and for timing the search itself.
* ``openmm`` - AMBER force field with implicit solvent, the closest match to the thesis.
* ``pyrosetta`` - knowledge-based scoring, for comparison.
"""

from __future__ import annotations

from .base import (
    EnergyFunction,
    EnergyReport,
    SupportsFullRelaxation,
    SupportsGradient,
    SupportsRelaxation,
    SupportsStructure,
    describe,
    supports_full_relaxation,
    supports_gradient,
    supports_relaxation,
    supports_structure,
)
from .mock import MockEnergy
from .registry import available, create, register

__all__ = [
    "EnergyFunction",
    "EnergyReport",
    "MockEnergy",
    "SupportsGradient",
    "SupportsFullRelaxation",
    "SupportsRelaxation",
    "SupportsStructure",
    "available",
    "create",
    "describe",
    "register",
    "supports_gradient",
    "supports_full_relaxation",
    "supports_relaxation",
    "supports_structure",
]
