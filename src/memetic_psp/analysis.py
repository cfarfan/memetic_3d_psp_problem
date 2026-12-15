"""Structural comparison: superposition and RMSD against experimental structures.

Chapter 4 evaluates predictions by RMSD to the experimental structure, computed over backbone
alpha carbons after optimal superposition.
"""

from __future__ import annotations

import numpy as np


def kabsch_rotation(mobile: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """The rotation matrix that best superposes ``mobile`` onto ``reference`` (both centred)."""
    covariance = mobile.T @ reference
    u, _s, vt = np.linalg.svd(covariance)
    # Guard against a reflection, which would superpose onto a mirror image.
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    correction = np.diag([1.0, 1.0, sign])
    return vt.T @ correction @ u.T


def superpose(mobile: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Return ``mobile`` rotated and translated onto ``reference``."""
    if mobile.shape != reference.shape:
        raise ValueError(f"shape mismatch: {mobile.shape} vs {reference.shape}")
    mobile_centre = mobile.mean(axis=0)
    reference_centre = reference.mean(axis=0)
    rotation = kabsch_rotation(mobile - mobile_centre, reference - reference_centre)
    return (mobile - mobile_centre) @ rotation.T + reference_centre


def rmsd(mobile: np.ndarray, reference: np.ndarray, superposed: bool = False) -> float:
    """Root-mean-square deviation, optionally superposing first.

    Units follow the inputs: pass angstroms to get angstroms.
    """
    if not superposed:
        mobile = superpose(mobile, reference)
    return float(np.sqrt(np.mean(np.sum((mobile - reference) ** 2, axis=1))))


def extract_atoms(
    topology, coords: np.ndarray, names: tuple[str, ...] = ("CA",)
) -> tuple[np.ndarray, list[int]]:
    """Pull named atoms out of an OpenMM topology, returning coordinates and residue indices."""
    indices = [(atom.index, atom.residue.index) for atom in topology.atoms() if atom.name in names]
    rows = np.array([coords[i] for i, _ in indices])
    return rows, [r for _, r in indices]


def ca_rmsd_to_native(
    topology,
    coords_nm: np.ndarray,
    native_ca_angstrom: np.ndarray,
    residue_slice: slice | None = None,
) -> float:
    """CA RMSD in angstroms between a predicted structure and a native CA trace.

    ``coords_nm`` is in nanometres, as OpenMM uses; the native trace is in angstroms, as PDB files
    use. Chapter 5 reports RMSD over the whole chain, but terminal residues are often disordered,
    so ``residue_slice`` allows the trimmed comparison some of the literature prefers.
    """
    predicted, _residues = extract_atoms(topology, coords_nm)
    predicted = predicted * 10.0  # nanometres to angstroms
    native = np.asarray(native_ca_angstrom, dtype=float)
    if residue_slice is not None:
        predicted = predicted[residue_slice]
        native = native[residue_slice]
    if predicted.shape != native.shape:
        raise ValueError(
            f"residue count mismatch: predicted {predicted.shape[0]}, native {native.shape[0]}"
        )
    return rmsd(predicted, native)
