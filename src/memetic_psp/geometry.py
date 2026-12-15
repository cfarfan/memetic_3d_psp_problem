"""Backbone geometry: dihedral angles and phi/psi extraction from experimental structures."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """Signed dihedral angle(s) in degrees for four points, following the IUPAC convention.

    Each argument has shape (..., 3); the result has shape (...).
    """
    b0 = np.asarray(p0, dtype=float) - np.asarray(p1, dtype=float)
    b1 = np.asarray(p2, dtype=float) - np.asarray(p1, dtype=float)
    b2 = np.asarray(p3, dtype=float) - np.asarray(p2, dtype=float)

    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - np.sum(b0 * b1n, axis=-1, keepdims=True) * b1n
    w = b2 - np.sum(b2 * b1n, axis=-1, keepdims=True) * b1n
    x = np.sum(v * w, axis=-1)
    y = np.sum(np.cross(b1n, v) * w, axis=-1)
    return np.degrees(np.arctan2(y, x))


@dataclass(frozen=True)
class BackboneChain:
    """One polypeptide chain's backbone, as parallel arrays with NaN for missing data."""

    sequence: str
    n: np.ndarray  # (L, 3) amide nitrogen
    ca: np.ndarray  # (L, 3) alpha carbon
    c: np.ndarray  # (L, 3) carbonyl carbon
    o: np.ndarray  # (L, 3) carbonyl oxygen

    def __len__(self) -> int:
        return len(self.sequence)

    def torsions(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Per-residue (phi, psi, omega) in degrees; NaN at chain ends and across breaks."""
        length = len(self)
        phi = np.full(length, np.nan)
        psi = np.full(length, np.nan)
        omega = np.full(length, np.nan)
        if length < 2:
            return phi, psi, omega

        # phi_i uses C(i-1), N(i), CA(i), C(i); psi_i uses N(i), CA(i), C(i), N(i+1);
        # omega_i uses CA(i-1), C(i-1), N(i), CA(i).
        phi[1:] = dihedral_deg(self.c[:-1], self.n[1:], self.ca[1:], self.c[1:])
        psi[:-1] = dihedral_deg(self.n[:-1], self.ca[:-1], self.c[:-1], self.n[1:])
        omega[1:] = dihedral_deg(self.ca[:-1], self.c[:-1], self.n[1:], self.ca[1:])

        # Blank out torsions that span a chain break (peptide bond C(i-1)-N(i) too long).
        bond = np.linalg.norm(self.n[1:] - self.c[:-1], axis=-1)
        broken = ~np.isfinite(bond) | (bond > 1.8)
        phi[1:][broken] = np.nan
        omega[1:][broken] = np.nan
        psi[:-1][broken] = np.nan
        return phi, psi, omega


def chains_from_structure(path: str) -> list[BackboneChain]:
    """Read a PDB/mmCIF file (optionally gzipped) and return its protein backbone chains."""
    import gemmi

    from .protein import THREE_TO_ONE

    structure = gemmi.read_structure(path)
    structure.remove_alternative_conformations()
    structure.remove_hydrogens()
    structure.remove_ligands_and_waters()
    if len(structure) == 0:
        return []

    chains: list[BackboneChain] = []
    for chain in structure[0]:
        letters: list[str] = []
        coords: dict[str, list[np.ndarray]] = {"N": [], "CA": [], "C": [], "O": []}
        for residue in chain:
            letter = THREE_TO_ONE.get(residue.name)
            if letter is None:
                continue
            atoms = {atom.name: atom.pos for atom in residue}
            if "CA" not in atoms:
                continue
            letters.append(letter)
            for name in coords:
                pos = atoms.get(name)
                coords[name].append(
                    np.array([pos.x, pos.y, pos.z]) if pos is not None else np.full(3, np.nan)
                )
        if len(letters) >= 3:
            chains.append(
                BackboneChain(
                    sequence="".join(letters),
                    n=np.array(coords["N"]),
                    ca=np.array(coords["CA"]),
                    c=np.array(coords["C"]),
                    o=np.array(coords["O"]),
                )
            )
    return chains
