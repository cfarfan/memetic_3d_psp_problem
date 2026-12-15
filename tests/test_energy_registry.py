"""The backend plug point: a new scorer should need no change to the search."""

from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.conformation import Conformation
from memetic_psp.energy import available, create, describe, register
from memetic_psp.energy.base import (
    EnergyFunction,
    EnergyReport,
    SupportsGradient,
    SupportsRelaxation,
    SupportsStructure,
    require,
    supports_gradient,
    supports_relaxation,
    supports_structure,
)
from memetic_psp.protein import Target

TARGET = Target("t", "AGKW", "CCCC")


def test_the_registry_lists_every_backend_whether_or_not_it_can_be_imported():
    # Naming a backend must not require its dependencies: that is the point of listing them.
    names = available()
    assert {"amber", "rosetta", "mock"} <= set(names)
    assert all(description for description in names.values())


def test_an_unknown_backend_names_the_ones_that_exist():
    with pytest.raises(ValueError, match="registered: amber, mock, rosetta"):
        create("nonsense", TARGET)


def test_a_backend_can_be_added_without_touching_the_search():
    class Constant:
        units = "arbitrary"

        def __init__(self, target):
            self.target = target
            self._report = EnergyReport()

        def __call__(self, conformation):
            self._report.evaluations += 1
            return 1.0

        @property
        def report(self):
            return self._report

    register("constant", Constant, "returns one, for testing the plug point")
    energy = create("constant", TARGET)
    # It satisfies the only contract the search requires, and declares no capability it lacks.
    assert isinstance(energy, EnergyFunction)
    assert energy(Conformation.empty(len(TARGET))) == 1.0
    assert not supports_gradient(energy)
    assert not supports_structure(energy)
    assert not supports_relaxation(energy)


def test_capabilities_are_detected_rather_than_declared():
    class Full:
        units = "kcal/mol"

        @property
        def report(self):
            return EnergyReport()

        def __call__(self, conformation):
            return 0.0

        def energy_and_gradient(self, conformation):
            return 0.0, np.zeros((1, 6))

        def relax_side_chains(self, conformation, max_iterations=10):
            return 0.0, np.zeros((1, 3))

        @property
        def topology(self):
            return object()

        def coordinates(self, conformation):
            return np.zeros((1, 3))

        def write_pdb(self, conformation, path):
            pass

    energy = Full()
    assert supports_gradient(energy)
    assert supports_structure(energy)
    assert supports_relaxation(energy)
    for capability in (SupportsGradient, SupportsStructure, SupportsRelaxation):
        require(energy, capability, "a test")


def test_a_missing_capability_explains_itself():
    class Bare:
        units = "arbitrary"

    with pytest.raises(TypeError) as raised:
        require(Bare(), SupportsGradient, "gradient refinement")
    message = str(raised.value)
    # The reader needs to know which backend, which capability, and what wanted it.
    assert "Bare" in message
    assert "SupportsGradient" in message
    assert "gradient refinement" in message


def test_describe_prefers_a_backend_s_own_account_of_itself():
    class Opinionated:
        units = "REU"

        def describe(self):
            return {"class": "Opinionated", "score_function": "ref2015"}

    assert describe(Opinionated())["score_function"] == "ref2015"

    class Quiet:
        units = "arbitrary"
        solvent = "vacuum"

    described = describe(Quiet())
    assert described["class"] == "Quiet"
    assert described["solvent"] == "vacuum"
    # Fields the backend does not have are left out rather than recorded as null.
    assert "platform_name" not in described


def test_the_rosetta_backend_explains_how_to_get_it():
    pytest.importorskip  # noqa: B018 - the point is that pyrosetta is absent here
    try:
        import pyrosetta  # noqa: F401
    except ImportError:
        with pytest.raises(ImportError, match="free for academic use"):
            create("rosetta", TARGET)
    else:  # pragma: no cover - only where the licence is installed
        energy = create("rosetta", TARGET)
        assert energy.units == "REU"
