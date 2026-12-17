"""Knowledge-based scoring through PyRosetta.

The thesis's second implementation scored with Rosetta rather than AMBER, and the comparison is
worth having for a specific reason: `ref2015` is built for exactly the representation this search
uses. It expects idealised bond geometry, it carries its own solvation and rotamer terms, and its
weights were fitted to tell native structures from decoys - which is the thing the AMBER backend
was measured and found weak at.

The adapter maps the search's torsion representation onto a Rosetta pose: residue i's phi, psi and
chi are set directly, the pose is scored, and nothing else about the pose is touched.

PyRosetta is free for non-commercial use under the Rosetta & PyRosetta Software Non-Commercial
License Agreement and needs no sign-up; commercial use, fee-for-service work included, needs a
paid licence from UW CoMotion (license@uw.edu). It is deliberately not a declared dependency: the
wheel is 1.5 GB and its terms are not this repository's to accept on a user's behalf.

Tests that need the library skip themselves where it is absent.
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
    "PyRosetta is not installed. It is free for non-commercial use (commercial use needs a "
    "licence from UW CoMotion). Install it with: uv pip install pyrosetta --find-links "
    "https://west.rosettacommons.org/pyrosetta/quarterly/release"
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
        extra_init: str = "-mute all -ignore_unrecognized_res -run:constant_seed",
    ) -> None:
        pyrosetta = _import_pyrosetta()
        self.target = target
        self.score_function_name = score_function
        self._report = EnergyReport()

        pyrosetta.init(extra_init)
        self.pose = pyrosetta.pose_from_sequence(target.sequence)
        self.score_function = pyrosetta.create_score_function(score_function)
        self._report.metadata["n_residues"] = float(self.pose.total_residue())
        self._topology = _PoseTopology(self.pose)
        # What every torsion is in the freshly built pose. An undefined angle in a conformation
        # is set back to this, not skipped: skipping would leave whatever the previous
        # conformation put there, and the score would depend on what was scored before it.
        self._defaults = self._measure()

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

    def _measure(self) -> np.ndarray:
        angles = np.full((self.pose.total_residue(), N_ANGLES), np.nan)
        for index in range(self.pose.total_residue()):
            residue = index + 1
            angles[index, PHI] = self.pose.phi(residue)
            angles[index, PSI] = self.pose.psi(residue)
            for offset in range(min(N_ANGLES - CHI1, self.pose.residue(residue).nchi())):
                angles[index, CHI1 + offset] = self.pose.chi(offset + 1, residue)
        return angles

    def apply(self, conformation: Conformation) -> None:
        """Write a conformation's torsions into the pose. Rosetta numbers residues from one."""
        angles = np.where(np.isfinite(conformation.angles), conformation.angles, self._defaults)
        for index in range(len(conformation)):
            residue = index + 1
            self.pose.set_phi(residue, float(angles[index, PHI]))
            self.pose.set_psi(residue, float(angles[index, PSI]))
            for offset in range(min(N_ANGLES - CHI1, self.pose.residue(residue).nchi())):
                self.pose.set_chi(offset + 1, residue, float(angles[index, CHI1 + offset]))

    def __call__(self, conformation: Conformation) -> float:
        if len(conformation) != len(self.target):
            raise ValueError(f"length mismatch: {len(conformation)} vs {len(self.target)}")
        self.apply(conformation)
        energy = float(self.score_function(self.pose))
        self._report.evaluations += 1
        return energy

    # -- optional capabilities --------------------------------------------------------------

    def relax_side_chains(
        self, conformation: Conformation, max_iterations: int = 200
    ) -> tuple[float, np.ndarray]:
        """Repack and minimise the side chains with the backbone held still.

        The counterpart of the AMBER backend's relaxation, by Rosetta's own means: choose
        rotamers, then minimise chi. It works on a copy of the pose and from a fixed seed, so it
        neither disturbs later scores nor gives two answers for one conformation.
        """
        import pyrosetta
        from pyrosetta.rosetta.core.pack.task import TaskFactory, operation
        from pyrosetta.rosetta.protocols.minimization_packing import MinMover, PackRotamersMover

        self.apply(conformation)
        work = self.pose.clone()
        pyrosetta.rosetta.numeric.random.rg().set_seed(1111111)

        tasks = TaskFactory()
        tasks.push_back(operation.RestrictToRepacking())
        tasks.push_back(operation.IncludeCurrent())
        packer = PackRotamersMover(self.score_function)
        packer.task_factory(tasks)
        packer.apply(work)

        movable = pyrosetta.MoveMap()
        movable.set_bb(False)
        movable.set_chi(True)
        minimiser = MinMover(movable, self.score_function, "lbfgs_armijo_nonmonotone", 0.01, True)
        minimiser.max_iter(max_iterations)
        minimiser.apply(work)

        energy = float(self.score_function(work))
        self._report.evaluations += 1
        return energy, _pose_coordinates(work)

    def relax(self, conformation: Conformation, cycles: int = 1) -> tuple[float, np.ndarray]:
        """FastRelax: Rosetta's own protocol, backbone included.

        ref2015 is sharply sensitive to backbone strain that the torsion representation leaves
        behind, so a structure it has not relaxed is not a structure it can be asked to judge.
        The deposited 1L2Y coordinates score +32.34 REU as given and -48.18 after this runs.

        It moves the backbone, so whatever distance was recorded for a conformation no longer
        describes what comes back: callers must measure again from the coordinates returned.
        """
        import pyrosetta
        from pyrosetta.rosetta.protocols.relax import FastRelax

        self.apply(conformation)
        work = self.pose.clone()
        pyrosetta.rosetta.numeric.random.rg().set_seed(1111111)
        FastRelax(self.score_function, cycles).apply(work)
        energy = float(self.score_function(work))
        self._report.evaluations += 1
        return energy, _pose_coordinates(work)

    def write_pdb(self, conformation: Conformation, path: str) -> None:
        self.apply(conformation)
        self.pose.dump_pdb(path)

    def coordinates(self, conformation: Conformation) -> np.ndarray:
        """Cartesian coordinates in nanometres, to match the rest of the package.

        Rosetta works in angstroms; the conversion happens here so that analysis code does not
        have to know which backend produced a structure.
        """
        self.apply(conformation)
        return _pose_coordinates(self.pose)

    @property
    def topology(self) -> Any:
        """Atom names and residue indices in the order ``coordinates`` returns them."""
        return self._topology


def _pose_coordinates(pose: Any) -> np.ndarray:
    positions = []
    for number in range(1, pose.total_residue() + 1):
        residue = pose.residue(number)
        for atom in range(1, residue.natoms() + 1):
            xyz = residue.xyz(atom)
            positions.append((xyz.x, xyz.y, xyz.z))
    return np.array(positions) / 10.0


class _Residue:
    __slots__ = ("index",)

    def __init__(self, index: int) -> None:
        self.index = index


class _Atom:
    __slots__ = ("index", "name", "residue")

    def __init__(self, index: int, name: str, residue: _Residue) -> None:
        self.index = index
        self.name = name
        self.residue = residue


class _PoseTopology:
    """The little of an OpenMM topology that analysis code reads: atoms, names, residues.

    Analysis asks a backend which coordinate rows are alpha carbons. Answering in the shape it
    already expects means RMSD works for a Rosetta pose without analysis learning about Rosetta.
    """

    def __init__(self, pose: Any) -> None:
        self._atoms: list[_Atom] = []
        for number in range(1, pose.total_residue() + 1):
            residue = pose.residue(number)
            holder = _Residue(number - 1)
            for atom in range(1, residue.natoms() + 1):
                self._atoms.append(_Atom(len(self._atoms), residue.atom_name(atom).strip(), holder))

    def atoms(self) -> list[_Atom]:
        return self._atoms
