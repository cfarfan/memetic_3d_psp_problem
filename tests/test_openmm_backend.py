"""Tests for the AMBER backend. Skipped where OpenMM is not installed."""

from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.conformation import PHI, PSI, Conformation
from memetic_psp.protein import Target

pytest.importorskip("openmm", reason="needs the openmm extra")
pytest.importorskip("PeptideBuilder", reason="needs the openmm extra")

from memetic_psp.energy.openmm_backend import OpenMMEnergy  # noqa: E402

SEQUENCE = "AGPKW"


@pytest.fixture(scope="module", autouse=True)
def reference_dir(tmp_path_factory):
    """Keep built reference structures out of the working tree for the whole module."""
    import memetic_psp.structure as structure

    path = tmp_path_factory.mktemp("reference")
    original = structure.DEFAULT_REFERENCE_DIR
    structure.DEFAULT_REFERENCE_DIR = path
    yield path
    structure.DEFAULT_REFERENCE_DIR = original


@pytest.fixture(scope="module")
def target() -> Target:
    return Target("test", SEQUENCE, "CCCCC")


@pytest.fixture(scope="module")
def energy(target):
    return OpenMMEnergy(target, solvent="vacuum", energy_ceiling=None)


def extended(length: int) -> Conformation:
    """A clash-free extended conformation, the safe starting point for a force field."""
    conformation = Conformation.empty(length)
    conformation.angles[:, PHI] = -120.0
    conformation.angles[:, PSI] = 130.0
    return conformation


def test_energy_is_finite_and_in_kcal_per_mole(energy, target):
    value = energy(extended(len(target)))
    assert np.isfinite(value)
    assert energy.units == "kcal/mol"
    assert energy.report.evaluations >= 1


def test_a_clash_scores_far_worse_than_an_extended_chain(energy, target):
    open_chain = energy(extended(len(target)))
    collapsed = Conformation.empty(len(target))
    collapsed.angles[:, PHI] = 0.0  # eclipsed backbone: atoms drive into each other
    collapsed.angles[:, PSI] = 0.0
    assert energy(collapsed) > open_chain


def test_identical_conformations_give_identical_energies(energy, target):
    conformation = extended(len(target))
    first = energy(conformation)
    conformation.energy = None
    assert energy(conformation) == first


def test_two_instances_agree_bit_for_bit_when_deterministic(target):
    a = OpenMMEnergy(target, solvent="vacuum", energy_ceiling=None, deterministic=True)
    b = OpenMMEnergy(target, solvent="vacuum", energy_ceiling=None, deterministic=True)
    conformation = extended(len(target))
    # Reproducibility across processes rests on this: a cached reference structure and a
    # single-threaded force sum.
    assert a(conformation) == b(Conformation(angles=conformation.angles.copy()))


def test_incremental_evaluation_matches_a_rebuilt_one(energy, target):
    conformation = extended(len(target))
    energy(conformation)

    conformation.angles[2, PSI] = 95.0
    conformation.energy = None
    incremental = energy(conformation)
    assert energy.report.cache_hits >= 1

    # Force the slow path and compare.
    energy._cached_coords = None
    energy._cached_angles = None
    conformation.energy = None
    assert energy(conformation) == pytest.approx(incremental, rel=1e-9)


def test_changing_many_angles_at_once_falls_back_to_a_rebuild(energy, target):
    conformation = extended(len(target))
    energy(conformation)
    hits_before = energy.report.cache_hits

    rng = np.random.default_rng(0)
    conformation.angles[:, PHI] = rng.uniform(-180, 180, len(target))
    conformation.angles[:, PSI] = rng.uniform(-180, 180, len(target))
    conformation.energy = None
    energy(conformation)

    assert energy.report.cache_hits == hits_before  # too many changes to patch incrementally


def test_the_energy_ceiling_caps_a_catastrophic_clash(target):
    capped = OpenMMEnergy(target, solvent="vacuum", energy_ceiling=1e4)
    collapsed = Conformation.empty(len(target))
    collapsed.angles[:, PHI] = 0.0
    collapsed.angles[:, PSI] = 0.0
    assert capped(collapsed) == 1e4


def test_implicit_solvent_changes_the_energy(target):
    vacuum = OpenMMEnergy(target, solvent="vacuum", energy_ceiling=None)
    solvated = OpenMMEnergy(target, solvent="gbn2", energy_ceiling=None)
    conformation = extended(len(target))
    # Solvation adds a large negative term, so the two are not interchangeable; the thesis numbers
    # come from the vacuum setting.
    assert solvated(conformation) < vacuum(Conformation(angles=conformation.angles.copy()))


def test_minimisation_lowers_the_energy(energy, target):
    conformation = extended(len(target))
    before = energy(conformation)
    assert energy.minimize(conformation, max_iterations=50) <= before


def test_minimisation_invalidates_the_coordinate_cache(energy, target):
    conformation = extended(len(target))
    energy(conformation)
    energy.minimize(conformation, max_iterations=10)
    # The minimiser moves atoms off the torsion grid, so the cache must not be trusted after it.
    assert energy._cached_coords is None


def test_unknown_solvent_is_refused(target):
    with pytest.raises(ValueError, match="unknown solvent"):
        OpenMMEnergy(target, solvent="water")  # type: ignore[arg-type]


def test_a_conformation_of_the_wrong_length_is_refused(energy, target):
    with pytest.raises(ValueError, match="length mismatch"):
        energy(extended(len(target) + 1))


def test_writing_a_pdb_produces_a_readable_structure(energy, target, tmp_path):
    from openmm.app import PDBFile

    path = tmp_path / "prediction.pdb"
    energy.write_pdb(extended(len(target)), str(path))

    written = PDBFile(str(path))
    assert written.topology.getNumResidues() == len(target)
    assert written.topology.getNumAtoms() == energy.topology.getNumAtoms()


def test_proline_torsions_are_reported_as_constrained(energy):
    assert (SEQUENCE.index("P"), PHI) in energy.constrained_torsions


def test_relaxing_side_chains_leaves_the_backbone_where_it_was(target):
    energy = OpenMMEnergy(target, energy_ceiling=None)
    conformation = extended(len(target))
    before = energy.coordinates(conformation).copy()
    _, after = energy.relax_side_chains(conformation, max_iterations=100)

    backbone = [
        atom.index for atom in energy.topology.atoms() if atom.name in OpenMMEnergy.BACKBONE_ATOMS
    ]
    # Frozen atoms must not move at all: the point is to compare two backbones, not to change one.
    assert np.allclose(before[backbone], after[backbone], atol=1e-9)
    assert not np.allclose(before, after, atol=1e-9)


def test_relaxing_side_chains_lowers_the_energy(target):
    energy = OpenMMEnergy(target, energy_ceiling=None)
    conformation = extended(len(target))
    relaxed, _ = energy.relax_side_chains(conformation, max_iterations=200)
    assert relaxed < energy(conformation)


def test_relaxation_does_not_disturb_the_search_context(target):
    # It builds its own frozen copy; zeroing masses on the live system would freeze the search.
    energy = OpenMMEnergy(target, energy_ceiling=None)
    conformation = extended(len(target))
    before = energy(conformation)
    energy.relax_side_chains(conformation, max_iterations=50)
    assert energy(conformation) == before
    assert any(
        energy.system.getParticleMass(atom.index)._value > 0
        for atom in energy.topology.atoms()
        if atom.name in OpenMMEnergy.BACKBONE_ATOMS
    )
