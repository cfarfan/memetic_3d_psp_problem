from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.analysis import kabsch_rotation, rmsd, superpose


def random_cloud(n: int = 12, seed: int = 0) -> np.ndarray:
    return np.random.default_rng(seed).uniform(-10, 10, size=(n, 3))


def rotation_about_z(degrees: float) -> np.ndarray:
    t = np.radians(degrees)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


def test_rmsd_of_a_structure_against_itself_is_zero():
    cloud = random_cloud()
    assert rmsd(cloud, cloud) == pytest.approx(0.0, abs=1e-12)


def test_superposition_removes_rigid_rotation_and_translation():
    reference = random_cloud(seed=1)
    moved = reference @ rotation_about_z(37.0).T + np.array([5.0, -2.0, 11.0])
    assert rmsd(moved, reference) == pytest.approx(0.0, abs=1e-9)
    assert superpose(moved, reference) == pytest.approx(reference, abs=1e-9)


def test_rmsd_reports_real_deformation():
    reference = random_cloud(seed=2)
    deformed = reference.copy()
    deformed[0] += np.array([3.0, 0.0, 0.0])  # move one atom 3 A
    # One atom of twelve displaced by 3 A: RMSD is sqrt(9/12) once superposed, a little less.
    assert 0.5 < rmsd(deformed, reference) < 0.9


def test_superposition_never_uses_a_mirror_image():
    reference = random_cloud(seed=3)
    mirrored = reference * np.array([1.0, 1.0, -1.0])
    # A reflection must not be fitted away, or a structure of the wrong handedness would score 0.
    assert rmsd(mirrored, reference) > 1.0
    assert np.linalg.det(kabsch_rotation(mirrored, reference)) == pytest.approx(1.0)


def test_rmsd_is_symmetric():
    a, b = random_cloud(seed=4), random_cloud(seed=5)
    assert rmsd(a, b) == pytest.approx(rmsd(b, a), rel=1e-9)


def test_superposed_flag_skips_fitting():
    reference = random_cloud(seed=6)
    moved = reference + 4.0
    assert rmsd(moved, reference, superposed=True) == pytest.approx(np.sqrt(3 * 16.0))


def test_shape_mismatch_is_refused():
    with pytest.raises(ValueError, match="shape mismatch"):
        superpose(random_cloud(5), random_cloud(6))
