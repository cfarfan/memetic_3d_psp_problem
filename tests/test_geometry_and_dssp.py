from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.dssp import assign_secondary_structure
from memetic_psp.geometry import BackboneChain, dihedral_deg
from memetic_psp.protein import Target, normalize_ss


def test_dihedral_of_a_known_configuration():
    # Four points in a cis (0 degrees) and a trans (180 degrees) arrangement.
    cis = dihedral_deg(
        np.array([1.0, 1.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 0.0]),
        np.array([1.0, 0.0, 0.0]),
    )
    trans = dihedral_deg(
        np.array([1.0, 1.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 0.0]),
        np.array([-1.0, 0.0, 0.0]),
    )
    assert cis == pytest.approx(0.0, abs=1e-9)
    assert abs(trans) == pytest.approx(180.0, abs=1e-9)


def ideal_helix(length: int, phi: float = -57.0, psi: float = -47.0) -> BackboneChain:
    """Build a backbone with constant (phi, psi) using ideal bond geometry (NeRF)."""
    bond = {"N-CA": 1.458, "CA-C": 1.525, "C-N": 1.329, "C-O": 1.231}
    angle = {"N-CA-C": 111.2, "CA-C-N": 116.2, "C-N-CA": 121.7, "CA-C-O": 120.8}

    def place(a: np.ndarray, b: np.ndarray, c: np.ndarray, length_: float, ang: float, tor: float):
        ang_r, tor_r = np.radians(ang), np.radians(tor)
        bc = (c - b) / np.linalg.norm(c - b)
        normal = np.cross(b - a, bc)
        normal /= np.linalg.norm(normal)
        local = np.array(
            [
                -length_ * np.cos(ang_r),
                length_ * np.cos(tor_r) * np.sin(ang_r),
                length_ * np.sin(tor_r) * np.sin(ang_r),
            ]
        )
        basis = np.column_stack((bc, np.cross(normal, bc), normal))
        return c + basis @ local

    n = [np.array([0.0, 0.0, 0.0])]
    ca = [np.array([bond["N-CA"], 0.0, 0.0])]
    c = [place(np.array([0.0, 1.0, 0.0]), n[0], ca[0], bond["CA-C"], angle["N-CA-C"], phi)]
    o: list[np.ndarray] = []
    for _ in range(length - 1):
        n.append(place(n[-1], ca[-1], c[-1], bond["C-N"], angle["CA-C-N"], psi))
        ca.append(place(ca[-1], c[-1], n[-1], bond["N-CA"], angle["C-N-CA"], 180.0))
        c.append(place(c[-1], n[-1], ca[-1], bond["CA-C"], angle["N-CA-C"], phi))
    # O sits anti to the next amide nitrogen: torsion N-CA-C-O = psi + 180.
    for i in range(length):
        o.append(place(n[i], ca[i], c[i], bond["C-O"], angle["CA-C-O"], psi + 180.0))
    return BackboneChain("A" * length, np.array(n), np.array(ca), np.array(c), np.array(o))


def test_torsions_recover_the_angles_the_backbone_was_built_with():
    chain = ideal_helix(12, phi=-57.0, psi=-47.0)
    phi, psi, omega = chain.torsions()
    assert np.isnan(phi[0]) and np.isnan(psi[-1])
    assert phi[1:] == pytest.approx(-57.0, abs=1e-6)
    assert psi[:-1] == pytest.approx(-47.0, abs=1e-6)
    assert np.abs(omega[1:]) == pytest.approx(180.0, abs=1e-6)


def test_torsions_are_blanked_across_a_chain_break():
    chain = ideal_helix(8)
    shifted = BackboneChain(
        chain.sequence,
        chain.n + np.where(np.arange(8)[:, None] >= 4, 50.0, 0.0),
        chain.ca + np.where(np.arange(8)[:, None] >= 4, 50.0, 0.0),
        chain.c + np.where(np.arange(8)[:, None] >= 4, 50.0, 0.0),
        chain.o + np.where(np.arange(8)[:, None] >= 4, 50.0, 0.0),
    )
    phi, psi, _ = shifted.torsions()
    assert np.isnan(phi[4])
    assert np.isnan(psi[3])


def test_an_ideal_alpha_helix_is_assigned_as_helix():
    states = assign_secondary_structure(ideal_helix(16))
    # Ends are frayed by definition; the core must be alpha helix.
    assert set(states[4:-4]) == {"H"}


def test_an_extended_chain_is_not_assigned_as_helix():
    states = assign_secondary_structure(ideal_helix(16, phi=-120.0, psi=130.0))
    assert "H" not in states


def test_target_validates_lengths_and_alphabets():
    target = Target("1L2Y", "NLYIQWLKDGGPSSGRPPPS", "CCHHHHHHHTTGGGGTCCCC")
    assert len(target) == 20
    with pytest.raises(ValueError, match="lengths differ"):
        Target("bad", "ACDE", "CCC")
    with pytest.raises(ValueError, match="non-standard residues"):
        Target("bad", "ACDX", "CCCC")
    assert normalize_ss("S") == "T"
