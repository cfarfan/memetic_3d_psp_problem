"""Choosing an energy backend by name.

A backend is registered under a short name and built on demand. The import happens inside the
factory, so that naming a backend costs nothing until it is asked for and a missing optional
dependency is reported as a message about that backend rather than an ImportError at start-up.

Adding one is a `register` call: nothing in the search, the run harness or the benchmark refers to
a concrete backend class.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

from ..protein import Target

Factory = Callable[..., Any]
_BACKENDS: dict[str, Factory] = {}
_DESCRIPTIONS: dict[str, str] = {}


def register(name: str, factory: Factory, description: str = "") -> None:
    """Make a backend available under ``name``."""
    _BACKENDS[name] = factory
    _DESCRIPTIONS[name] = description


def available() -> dict[str, str]:
    """Registered backend names and what each one is, whether or not it can be imported."""
    return dict(_DESCRIPTIONS)


def create(name: str, target: Target, **options: Any) -> Any:
    """Build the named backend for a target.

    Unknown names list what is available instead of raising KeyError, and a backend whose
    dependency is missing explains how to install it.
    """
    if name not in _BACKENDS:
        known = ", ".join(sorted(_BACKENDS)) or "none"
        raise ValueError(f"unknown energy backend {name!r}; registered: {known}")
    return _BACKENDS[name](target, **options)


def _amber(target: Target, **options: Any) -> Any:
    try:
        from .openmm_backend import OpenMMEnergy
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            "the 'amber' backend needs OpenMM and PeptideBuilder: uv sync --extra openmm"
        ) from exc
    return OpenMMEnergy(target, **options)


def _rosetta(target: Target, **options: Any) -> Any:
    from .rosetta_backend import RosettaEnergy

    return RosettaEnergy(target, **options)


def _mock(target: Target, **options: Any) -> Any:
    import numpy as np

    from ..conformation import Conformation
    from .mock import MockEnergy

    optimum = options.pop("optimum", None)
    if optimum is None:
        # A hidden optimum drawn from the target's length, so the surrogate has a known answer.
        seed = options.pop("seed", 0)
        energy, _ = MockEnergy.random_target(len(target), np.random.default_rng(seed), **options)
        return energy
    if not isinstance(optimum, Conformation):
        raise TypeError("optimum must be a Conformation")
    options.pop("seed", None)
    return MockEnergy(optimum, **options)


register("amber", _amber, "AMBER ff14SB through OpenMM, vacuum or implicit solvent")
register("rosetta", _rosetta, "knowledge-based scoring through PyRosetta")
register("mock", _mock, "analytic surrogate with a known optimum, for tests and timing")
