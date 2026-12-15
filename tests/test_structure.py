"""Tests for torsion-space to Cartesian conversion. Skipped where OpenMM is not installed."""

from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.conformation import CHI1, PHI, PSI, Conformation, circular_distance

pytest.importorskip("openmm", reason="structure building needs the openmm extra")
pytest.importorskip("PeptideBuilder", reason="structure building needs the openmm extra")

from memetic_psp.structure import (  # noqa: E402
    TorsionDriver,
    build_peptide,
    reference_path,
)

# A short sequence with a proline ring, a long flexible side chain and a glycine with none.
SEQUENCE = "AGPKW"


@pytest.fixture(scope="module")
def built(tmp_path_factory) -> tuple[object, np.ndarray, TorsionDriver]:
    cache = tmp_path_factory.mktemp("reference")
    topology, coords = build_peptide(SEQUENCE, cache_dir=cache)
    return topology, coords, TorsionDriver(topology, SEQUENCE)


def test_the_chain_has_the_requested_residues_and_hydrogens(built):
    topology, coords, _driver = built
    assert topology.getNumResidues() == len(SEQUENCE)
    assert coords.shape == (topology.getNumAtoms(), 3)
    assert any(atom.element.symbol == "H" for atom in topology.atoms())


def test_proline_ring_torsions_are_reported_as_constrained(built):
    _topology, _coords, driver = built
    constrained = {(spec.residue, spec.angle) for spec in driver.constrained}
    proline = SEQUENCE.index("P")
    # Proline's phi and its chi angles close the ring, so rotating them would break it.
    assert (proline, PHI) in constrained
    assert (proline, CHI1) in constrained
    # Every other residue's phi stays free.
    assert not any(res != proline and angle == PHI for res, angle in constrained)


def test_glycine_has_no_side_chain_torsion(built):
    _topology, _coords, driver = built
    glycine = SEQUENCE.index("G")
    assert not any(spec.residue == glycine and spec.angle >= CHI1 for spec in driver.specs)


def test_terminal_residues_lack_the_torsion_they_cannot_have(built):
    _topology, _coords, driver = built
    present = {(spec.residue, spec.angle) for spec in driver.specs}
    assert (0, PHI) not in present  # no preceding carbonyl
    assert (len(SEQUENCE) - 1, PSI) not in present  # no following nitrogen


def test_applying_then_reading_torsions_round_trips(built):
    _topology, coords, driver = built
    rng = np.random.default_rng(4)
    target = Conformation.empty(len(SEQUENCE))
    target.angles[:, PHI] = rng.uniform(-180, 180, len(SEQUENCE))
    target.angles[:, PSI] = rng.uniform(-180, 180, len(SEQUENCE))

    moved = driver.apply(coords, target)
    recovered = driver.read(moved, len(SEQUENCE))

    for spec in driver.specs:
        if spec.constrained:
            continue
        wanted = target.angles[spec.residue, spec.angle]
        if np.isfinite(wanted):
            got = recovered.angles[spec.residue, spec.angle]
            assert circular_distance(got, wanted) == pytest.approx(0.0, abs=1e-9)


def test_rotations_are_rigid_so_bond_lengths_are_untouched(built):
    topology, coords, driver = built
    conformation = Conformation.empty(len(SEQUENCE))
    conformation.angles[:, PHI] = -70.0
    conformation.angles[:, PSI] = 140.0
    moved = driver.apply(coords, conformation)

    def lengths(xyz: np.ndarray) -> np.ndarray:
        return np.array(
            [
                np.linalg.norm(xyz[bond.atom1.index] - xyz[bond.atom2.index])
                for bond in topology.bonds()
            ]
        )

    assert lengths(moved) == pytest.approx(lengths(coords), abs=1e-12)


def test_an_unset_torsion_keeps_the_builders_value(built):
    _topology, coords, driver = built
    before = driver.read(coords, len(SEQUENCE))
    only_phi = Conformation.empty(len(SEQUENCE))
    only_phi.angles[:, PHI] = -60.0  # chi and psi stay NaN

    moved = driver.apply(coords, only_phi)
    after = driver.read(moved, len(SEQUENCE))

    lysine = SEQUENCE.index("K")
    assert after.angles[lysine, CHI1] == pytest.approx(before.angles[lysine, CHI1], abs=1e-9)


def test_incremental_update_matches_a_full_rebuild(built):
    _topology, coords, driver = built
    specs = driver.spec_index()
    rng = np.random.default_rng(5)
    conformation = Conformation.empty(len(SEQUENCE))
    conformation.angles[:, PHI] = -70.0
    conformation.angles[:, PSI] = 140.0

    incremental = driver.apply(coords, conformation)
    for _ in range(25):
        residue = int(rng.integers(1, len(SEQUENCE) - 1))
        angle = int(rng.choice([PHI, PSI]))
        value = float(rng.uniform(-180, 180))
        conformation.angles[residue, angle] = value
        spec = specs.get((residue, angle))
        if spec is not None:
            driver.apply_one(incremental, spec, value)

    rebuilt = driver.apply(coords, conformation)
    assert incremental == pytest.approx(rebuilt, abs=1e-9)


def test_the_reference_structure_is_cached_and_reused(tmp_path):
    cache = tmp_path / "reference"
    path = reference_path(SEQUENCE, cache)
    assert not path.exists()

    _topology, first = build_peptide(SEQUENCE, cache_dir=cache)
    assert path.is_file()
    _topology, second = build_peptide(SEQUENCE, cache_dir=cache)

    # Identical coordinates every time, which is what makes a seeded run repeatable: OpenMM's
    # addHydrogens perturbs methyl and methylene hydrogens randomly on each build.
    assert np.array_equal(first, second)


def test_building_rejects_unusable_sequences(tmp_path):
    with pytest.raises(ValueError, match="empty sequence"):
        build_peptide("", cache_dir=tmp_path)
    with pytest.raises(ValueError, match="non-standard residues"):
        build_peptide("AGXK", cache_dir=tmp_path)
