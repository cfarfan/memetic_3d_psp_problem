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


def test_reset_cache_clears_openmm_s_own_state_too(target):
    """After a reset the context must carry nothing over from the last evaluation.

    What this pins: ``reset_cache`` used to clear only this module's coordinate cache, while the
    OpenMM ``Context`` kept working structures tied to the positions it last saw. An agent
    refined after another agent in the same worker process then evaluated identical coordinates
    and got an energy differing in its eighth significant figure -- about one task in sixteen on
    a twelve-residue target, which is what stopped two runs at different worker counts from
    matching, since the worker count decides which agent follows which.

    Five residues is too compact for the effect itself to appear, so this checks the mechanism
    rather than the symptom: nothing of the previous evaluation may survive the reset.
    """
    energy = OpenMMEnergy(target)
    energy(extended(len(target)))
    assert energy._cached_coords is not None

    energy.reset_cache()

    positions = energy.context.getState(getPositions=True).getPositions(asNumpy=True)._value
    assert np.array_equal(positions, np.zeros_like(positions))
    assert energy._cached_coords is None
    assert energy._since_rebuild == 0


def test_torsion_gradients_match_finite_differences(target):
    energy = OpenMMEnergy(target, energy_ceiling=None)
    conformation = extended(len(target))
    value, gradient = energy.energy_and_gradient(conformation)
    assert np.isclose(value, energy(conformation))

    def central_difference(residue: int, angle: int, step: float) -> float:
        values = []
        for sign in (1.0, -1.0):
            moved = conformation.copy()
            moved.angles[residue, angle] += sign * step
            moved.energy = None
            # Force a clean rebuild for each side. Comparing two incremental updates taken from
            # different cache states adds noise far larger than the difference being measured.
            energy.reset_cache()
            values.append(energy(moved))
        return (values[0] - values[1]) / (2 * step)

    checked = 0
    for residue in range(1, len(target) - 1):
        for angle in (PHI, PSI):
            # 0.02 degrees: large enough to clear the platform's single precision, small enough
            # that the difference has converged onto the derivative. Intermediate steps are
            # noticeably noisier for reasons this test does not try to model.
            # Filter on the analytic value, not the measured one: where the true slope is near
            # zero the difference is noise, and noise can exceed any threshold set against it.
            if abs(gradient[residue, angle]) <= 0.01:
                continue
            difference = central_difference(residue, angle, 0.02)
            assert gradient[residue, angle] == pytest.approx(difference, rel=0.15)
            checked += 1
    assert checked >= 3


def test_the_gradient_covers_every_rotatable_torsion(target):
    energy = OpenMMEnergy(target, energy_ceiling=None)
    _, gradient = energy.energy_and_gradient(extended(len(target)))
    free = {
        (spec.residue, spec.angle)
        for spec in energy.driver.specs
        if not spec.constrained and spec.moving.size
    }
    # Every torsion the driver can actually turn must get a derivative; proline's phi is held by
    # its ring, so it is not one of them and is correctly left at zero.
    moving_backbone = [
        (r, a) for r in range(1, len(target) - 1) for a in (PHI, PSI) if (r, a) in free
    ]
    assert moving_backbone
    assert all(gradient[r, a] != 0.0 for r, a in moving_backbone)
    held = [(r, a) for r in range(len(target)) for a in (PHI, PSI) if (r, a) not in free]
    assert all(gradient[r, a] == 0.0 for r, a in held)


def test_salt_screening_reaches_openmm_and_changes_the_energy() -> None:
    """Salt molarity has to reach OpenMM's kappa, not merely be stored on the object.

    A charged peptide in implicit solvent is screened by salt, so identical coordinates must
    score differently with it. Without checking the force itself, the flag could look wired up
    while leaving kappa at zero, which is how it was before.
    """
    import openmm

    target = Target("salt", "EEKKEE", "CCCCCC")
    plain = OpenMMEnergy(target, solvent="gbn2", energy_ceiling=None)
    salty = OpenMMEnergy(target, solvent="gbn2", energy_ceiling=None, salt_molar=0.15)

    assert salty.salt_molar == 0.15
    conformation = Conformation.empty(len(target.sequence))
    conformation.angles[:, PHI] = -60.0
    conformation.angles[:, PSI] = -45.0
    assert plain(conformation) != salty(conformation)

    force = next(f for f in salty.system.getForces() if isinstance(f, openmm.CustomGBForce))
    expression, _ = force.getEnergyTermParameters(0)
    assert "kappa=0;" not in expression


def test_salt_without_implicit_solvent_is_refused() -> None:
    with pytest.raises(ValueError, match="needs an implicit solvent"):
        OpenMMEnergy(Target("x", "AAA", "CCC"), solvent="vacuum", salt_molar=0.15)


def test_full_relaxation_reaches_lower_energy_than_freezing_the_backbone() -> None:
    """The two relaxations are not interchangeable, which is the whole point of reporting both.

    Native torsions sit on ideal bond geometry and carry strain only a backbone relaxation can
    shed. If these two ever returned comparable numbers, the frozen-backbone figure could be
    compared with a searched structure; it cannot, and this pins down that it cannot. Reading them
    as like for like is what produced a 437 kcal/mol gap on 1DV0 where the honest one was ~10.
    """
    target = Target("strained", "AEKAAE", "CCCCCC")
    energy = OpenMMEnergy(target, solvent="gbn2", energy_ceiling=None, cutoff_nm=None)

    conformation = Conformation.empty(len(target.sequence))
    conformation.angles[:, PHI] = -139.0
    conformation.angles[:, PSI] = 135.0

    frozen, _ = energy.relax_side_chains(conformation)
    full, coordinates = energy.relax(conformation)

    assert full < frozen, "relaxing the backbone too must not score worse than freezing it"
    assert coordinates.shape == (energy.topology.getNumAtoms(), 3)
