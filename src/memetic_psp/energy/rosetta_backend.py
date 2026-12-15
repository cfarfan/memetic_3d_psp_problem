"""Knowledge-based scoring through PyRosetta.

The thesis's second implementation scored with Rosetta rather than AMBER, and the comparison is
worth having for a specific reason: `ref2015` is built for exactly the representation this search
uses. It expects idealised bond geometry, it carries its own solvation and rotamer terms, and its
weights were fitted to tell native structures from decoys - which is the thing the AMBER backend
was measured and found weak at.

The adapter maps the search's torsion representation onto a Rosetta pose: residue i's phi, psi and
chi are set directly, the pose is scored, and nothing else about the pose is touched.

Status: written against the documented PyRosetta API but not yet exercised against the library,
which is not installed here and needs a licence (free for academic use, from
https://els2.comotion.uw.edu/product/pyrosetta). Everything that can be checked without it is
covered by tests: the import failure, the capability declaration, and the registry entry. The
score path itself is unverified, so treat the first real run as a bring-up rather than a result.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np

from ..conformation import CHI1, N_ANGLES, PHI, PSI, Conformation
from ..protein import Target
from .base import EnergyReport

log = logging.getLogger(__name__)

INSTALL_HINT = (
    "PyRosetta is not installed. It is free for academic use but needs a licence: see "
    "https://els2.comotion.uw.edu/product/pyrosetta . Install it into this environment, then "
    "select it with --energy rosetta."
)


def _import_pyrosetta() -> Any:
    try:
        import pyrosetta
    except ImportError as exc:
        raise ImportError(INSTALL_HINT) from exc
    return pyrosetta


class RosettaEnergy:
    """Scores a conformation with a Rosetta score function.

    Units are Rosetta Energy Units, which are not comparable with kcal/mol or with any other
    backend's numbers. Only orderings can be compared across backends, which is what the
    discrimination benchmark measures.
    """

    units = "REU"

    def __init__(
        self,
        target: Target,
        score_function: str = "ref2015",
        extra_init: str = "-mute all -ignore_unrecognized_res",
    ) -> None:
        pyrosetta = _import_pyrosetta()
        self.target = target
        self.score_function_name = score_function
        self._report = EnergyReport()

        pyrosetta.init(extra_init)
        self.pose = pyrosetta.pose_from_sequence(target.sequence)
        self.score_function = pyrosetta.create_score_function(score_function)
        self._report.metadata["n_residues"] = float(self.pose.total_residue())

    # -- the interface the search needs ----------------------------------------------------

    @property
    def report(self) -> EnergyReport:
        return self._report

    def describe(self) -> dict[str, object]:
        return {
            "class": type(self).__name__,
            "units": self.units,
            "score_function": self.score_function_name,
            "sequence_length": len(self.target),
        }

    def apply(self, conformation: Conformation) -> None:
        """Write a conformation's torsions into the pose. Rosetta numbers residues from one."""
        for index in range(len(conformation)):
            residue = index + 1
            phi = conformation.angles[index, PHI]
            psi = conformation.angles[index, PSI]
            if np.isfinite(phi):
                self.pose.set_phi(residue, float(phi))
            if np.isfinite(psi):
                self.pose.set_psi(residue, float(psi))
            for offset in range(N_ANGLES - CHI1):
                chi = conformation.angles[index, CHI1 + offset]
                if np.isfinite(chi) and offset < self.pose.residue(residue).nchi():
                    self.pose.set_chi(offset + 1, residue, float(chi))

    def __call__(self, conformation: Conformation) -> float:
        if len(conformation) != len(self.target):
            raise ValueError(f"length mismatch: {len(conformation)} vs {len(self.target)}")
        self.apply(conformation)
        energy = float(self.score_function(self.pose))
        self._report.evaluations += 1
        return energy

    # -- optional capabilities --------------------------------------------------------------

    def write_pdb(self, conformation: Conformation, path: str) -> None:
        self.apply(conformation)
        self.pose.dump_pdb(path)

    def coordinates(self, conformation: Conformation) -> np.ndarray:
        """Cartesian coordinates in nanometres, to match the rest of the package.

        Rosetta works in angstroms; the conversion happens here so that analysis code does not
        have to know which backend produced a structure.
        """
        self.apply(conformation)
        positions = []
        for residue in range(1, self.pose.total_residue() + 1):
            target_residue = self.pose.residue(residue)
            for atom in range(1, target_residue.natoms() + 1):
                xyz = target_residue.xyz(atom)
                positions.append((xyz.x, xyz.y, xyz.z))
        return np.array(positions) / 10.0

    @property
    def topology(self) -> Any:
        """An OpenMM-style topology is not available; analysis needing one must say so."""
        raise NotImplementedError(
            "RosettaEnergy exposes no OpenMM topology; use write_pdb and read the structure back"
        )
