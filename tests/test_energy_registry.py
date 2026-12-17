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


def test_the_rosetta_backend_explains_how_to_get_it(monkeypatch):
    import builtins

    real_import = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name == "pyrosetta":
            raise ImportError("No module named 'pyrosetta'")
        return real_import(name, *args, **kwargs)

    # Simulated absence, so the message is tested whether or not the library is installed.
    monkeypatch.setattr(builtins, "__import__", refuse)
    with pytest.raises(ImportError, match="uv pip install pyrosetta"):
        create("rosetta", TARGET)


@pytest.fixture(scope="module")
def rosetta():
    pytest.importorskip("pyrosetta")
    return create("rosetta", TARGET)


def test_rosetta_scores_deterministically_and_tells_conformations_apart(rosetta):
    helix = Conformation.empty(len(TARGET))
    helix.angles[:, 0] = -60.0
    helix.angles[:, 1] = -45.0
    strand = helix.copy()
    strand.angles[:, 0] = -120.0
    strand.angles[:, 1] = 130.0

    first = rosetta(helix)
    assert np.isfinite(first)
    assert rosetta(strand) != first
    # Scoring something else in between must not change the answer for the first.
    assert rosetta(helix) == first
    assert rosetta.units == "REU"


def test_rosetta_torsions_reach_the_pose(rosetta):
    conformation = Conformation.empty(len(TARGET))
    conformation.angles[:, 0] = -70.0
    conformation.angles[:, 1] = 140.0
    rosetta.apply(conformation)
    assert rosetta.pose.phi(2) == pytest.approx(-70.0)
    assert rosetta.pose.psi(2) == pytest.approx(140.0)


def test_rosetta_coordinates_carry_one_alpha_carbon_per_residue(rosetta):
    from memetic_psp.analysis import extract_atoms

    conformation = Conformation.empty(len(TARGET))
    conformation.angles[:, 0] = -60.0
    conformation.angles[:, 1] = -45.0
    coordinates = rosetta.coordinates(conformation)
    alpha, residues = extract_atoms(rosetta.topology, coordinates)
    assert residues == list(range(len(TARGET)))
    # Consecutive alpha carbons sit 3.8 angstroms apart; in nanometres, as the package expects.
    spacing = np.linalg.norm(np.diff(alpha, axis=0), axis=1)
    assert spacing == pytest.approx(0.38, abs=0.01)
    assert supports_structure(rosetta)
    assert not supports_gradient(rosetta)
