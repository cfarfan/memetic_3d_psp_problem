"""Cartesian structures from torsion angles.

The search works in torsion space, but a force field needs Cartesian coordinates. Rebuilding the
molecule per evaluation would dominate the runtime, so the chain is built once and every later
evaluation only rotates rigid groups of atoms about their torsion axes:

* ``build_peptide`` constructs the chain once from the sequence, with full side chains and
  hydrogens, giving a fixed topology and a reference set of coordinates.
* ``TorsionDriver`` works out, from the bond graph, which atoms move when each torsion changes,
  and applies target angles by rotating those atoms.

Rotating about a torsion axis leaves every other torsion unchanged, because the moving atoms
travel as a rigid body, so the torsions can be applied in any order.
"""

from __future__ import annotations

import hashlib
import io
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .conformation import CHI1, PHI, PSI, Conformation
from .geometry import dihedral_deg
from .protein import ONE_TO_THREE

if TYPE_CHECKING:  # pragma: no cover - import only for type checking
    from openmm.app import Topology

# Side-chain torsion definitions by residue, as atom-name quadruples (IUPAC heavy atoms).
# Proline's are ring torsions and cannot be rotated freely; they are listed so that the driver
# can report them as constrained rather than silently ignore them.
CHI_ATOMS: dict[str, list[tuple[str, str, str, str]]] = {
    "ARG": [
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "CD"),
        ("CB", "CG", "CD", "NE"),
        ("CG", "CD", "NE", "CZ"),
    ],
    "ASN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "ASP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "CYS": [("N", "CA", "CB", "SG")],
    "GLN": [
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "CD"),
        ("CB", "CG", "CD", "OE1"),
    ],
    "GLU": [
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "CD"),
        ("CB", "CG", "CD", "OE1"),
    ],
    "HIS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "ND1")],
    "ILE": [("N", "CA", "CB", "CG1"), ("CA", "CB", "CG1", "CD1")],
    "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "LYS": [
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "CD"),
        ("CB", "CG", "CD", "CE"),
        ("CG", "CD", "CE", "NZ"),
    ],
    "MET": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "SD"), ("CB", "CG", "SD", "CE")],
    "PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "PRO": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
    "SER": [("N", "CA", "CB", "OG")],
    "THR": [("N", "CA", "CB", "OG1")],
    "TRP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "TYR": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "VAL": [("N", "CA", "CB", "CG1")],
    # Glycine and alanine have no rotatable side-chain torsion.
    "GLY": [],
    "ALA": [],
}


DEFAULT_REFERENCE_DIR = Path("data/reference")


def reference_path(sequence: str, cache_dir: Path | str = DEFAULT_REFERENCE_DIR) -> Path:
    """Where the built reference chain for ``sequence`` is cached."""
    digest = hashlib.sha256(sequence.encode()).hexdigest()[:12]
    return Path(cache_dir) / f"{len(sequence)}aa-{digest}.pdb"


def build_peptide(
    sequence: str,
    add_hydrogens: bool = True,
    cache_dir: Path | str | None = DEFAULT_REFERENCE_DIR,
) -> tuple[Topology, np.ndarray]:
    """Build an extended chain for ``sequence`` and return its topology and coordinates.

    Coordinates are returned in nanometres, the unit OpenMM works in.

    The result is cached to disk, and this matters for more than speed: OpenMM's
    ``Modeller.addHydrogens`` perturbs methylene and methyl hydrogens randomly, so two builds of
    the same sequence differ by up to 0.18 nm and their energies by about 2%. Loading one stored
    structure gives every run of a sequence byte-identical coordinates, which is what makes a
    seeded run reproducible across processes. Pass ``cache_dir=None`` to build without caching.
    """
    from openmm.app import PDBFile

    cached = reference_path(sequence, cache_dir) if cache_dir is not None else None
    if cached is not None and cached.is_file():
        pdb = PDBFile(str(cached))
        return pdb.topology, np.array(
            [[v.x, v.y, v.z] for v in pdb.positions.value_in_unit(_nanometer())], dtype=float
        )

    topology, positions = _build_peptide_uncached(sequence, add_hydrogens)
    if cached is not None:
        cached.parent.mkdir(parents=True, exist_ok=True)
        with cached.open("w") as handle:
            PDBFile.writeFile(topology, positions * _nanometer(), handle)
        # Reload so that callers see exactly what later runs will load, rather than coordinates
        # at a precision the stored file cannot hold.
        return build_peptide(sequence, add_hydrogens, cache_dir)
    return topology, positions


def _build_peptide_uncached(
    sequence: str, add_hydrogens: bool = True
) -> tuple[Topology, np.ndarray]:
    """Construct the chain from scratch. See :func:`build_peptide` for the caching wrapper."""
    import PeptideBuilder
    from Bio.PDB import PDBIO
    from openmm.app import ForceField, Modeller, PDBFile
    from PeptideBuilder import Geometry

    if not sequence:
        raise ValueError("cannot build an empty sequence")
    unknown = set(sequence) - set(ONE_TO_THREE)
    if unknown:
        raise ValueError(f"non-standard residues {sorted(unknown)}")

    structure = PeptideBuilder.initialize_res(Geometry.geometry(sequence[0]))
    for residue in sequence[1:]:
        PeptideBuilder.add_residue(structure, Geometry.geometry(residue))
    PeptideBuilder.add_terminal_OXT(structure)

    buffer = io.StringIO()
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(buffer)
    buffer.seek(0)

    pdb = PDBFile(buffer)
    if not add_hydrogens:
        return pdb.topology, np.array(pdb.positions.value_in_unit_system(_md_units()))

    modeller = Modeller(pdb.topology, pdb.positions)
    modeller.addHydrogens(ForceField("amber14-all.xml"))
    positions = np.array(
        [[v.x, v.y, v.z] for v in modeller.positions.value_in_unit(_nanometer())], dtype=float
    )
    return modeller.topology, positions


def _nanometer():  # pragma: no cover - thin import shim
    from openmm import unit

    return unit.nanometer


def _md_units():  # pragma: no cover - thin import shim
    from openmm import unit

    return unit.md_unit_system


@dataclass(frozen=True)
class TorsionSpec:
    """One rotatable torsion: the four atoms defining it and the atoms that move with it."""

    residue: int
    angle: int
    atoms: tuple[int, int, int, int]
    moving: np.ndarray = field(repr=False)
    constrained: bool = False

    @property
    def axis(self) -> tuple[int, int]:
        return self.atoms[1], self.atoms[2]


class TorsionDriver:
    """Applies torsion angles to a fixed topology by rotating rigid groups of atoms."""

    def __init__(self, topology: Topology, sequence: str) -> None:
        self.topology = topology
        self.sequence = sequence
        self.n_atoms = topology.getNumAtoms()
        self._neighbours = self._bond_graph(topology)
        self._by_residue = self._atom_index(topology)
        self.specs = self._build_specs()
        self.constrained = [spec for spec in self.specs if spec.constrained]
        self._spec_atoms = np.array([spec.atoms for spec in self.specs])
        self._spec_residues = np.array([spec.residue for spec in self.specs])
        self._spec_angles = np.array([spec.angle for spec in self.specs])
        # Most moving sets are contiguous runs of atom indices; those can be rotated as a view.
        self._moving_slices: list[slice | None] = [
            slice(int(spec.moving[0]), int(spec.moving[-1]) + 1)
            if spec.moving.size
            and np.array_equal(spec.moving, np.arange(spec.moving[0], spec.moving[-1] + 1))
            else None
            for spec in self.specs
        ]

    # -- topology analysis ---------------------------------------------------------------

    @staticmethod
    def _bond_graph(topology: Topology) -> list[set[int]]:
        neighbours: list[set[int]] = [set() for _ in range(topology.getNumAtoms())]
        for bond in topology.bonds():
            neighbours[bond.atom1.index].add(bond.atom2.index)
            neighbours[bond.atom2.index].add(bond.atom1.index)
        return neighbours

    @staticmethod
    def _atom_index(topology: Topology) -> list[dict[str, int]]:
        return [
            {atom.name: atom.index for atom in residue.atoms()} for residue in topology.residues()
        ]

    def _downstream(self, proximal: int, distal: int) -> tuple[np.ndarray, bool]:
        """Atoms reachable from ``distal`` without crossing back through ``proximal``.

        The second return value reports whether the bond lies in a ring, in which case rotating
        it would break the ring and the torsion is not free (proline's phi and chi angles).
        """
        seen = {proximal, distal}
        frontier = [distal]
        in_ring = False
        while frontier:
            current = frontier.pop()
            for neighbour in self._neighbours[current]:
                if neighbour == proximal:
                    if current != distal:
                        in_ring = True
                    continue
                if neighbour not in seen:
                    seen.add(neighbour)
                    frontier.append(neighbour)
        seen.discard(proximal)
        seen.discard(distal)
        return np.array(sorted(seen), dtype=np.int64), in_ring

    def _spec(self, residue: int, angle: int, names: tuple[int, int, int, int]) -> TorsionSpec:
        moving, in_ring = self._downstream(names[1], names[2])
        # The fourth atom and everything beyond it must move; the axis atoms must not.
        return TorsionSpec(
            residue=residue, angle=angle, atoms=names, moving=moving, constrained=in_ring
        )

    def _build_specs(self) -> list[TorsionSpec]:
        specs: list[TorsionSpec] = []
        residues = self._by_residue
        for i, atoms in enumerate(residues):
            three_letter = ONE_TO_THREE.get(self.sequence[i], "")

            if i > 0 and {"C"} <= residues[i - 1].keys() and {"N", "CA", "C"} <= atoms.keys():
                specs.append(
                    self._spec(i, PHI, (residues[i - 1]["C"], atoms["N"], atoms["CA"], atoms["C"]))
                )
            if i + 1 < len(residues) and {"N"} <= residues[i + 1].keys():
                specs.append(
                    self._spec(i, PSI, (atoms["N"], atoms["CA"], atoms["C"], residues[i + 1]["N"]))
                )
            for offset, quad in enumerate(CHI_ATOMS.get(three_letter, [])):
                if set(quad) <= atoms.keys():
                    specs.append(self._spec(i, CHI1 + offset, tuple(atoms[name] for name in quad)))
        return specs

    # -- applying angles -----------------------------------------------------------------

    def measure(self, coords: np.ndarray, spec: TorsionSpec) -> float:
        a, b, c, d = spec.atoms
        return float(dihedral_deg(coords[a], coords[b], coords[c], coords[d]))

    def spec_index(self) -> dict[tuple[int, int], TorsionSpec]:
        """Specs keyed by (residue, angle), for incremental updates."""
        return {(spec.residue, spec.angle): spec for spec in self.specs}

    def apply_one(self, coords: np.ndarray, spec: TorsionSpec, target: float) -> None:
        """Set one torsion to ``target`` in place, rotating only the atoms it moves.

        Rotating about a torsion axis leaves every other torsion unchanged, so doing this to the
        current coordinates gives the same structure as rebuilding them all from the reference.
        The local search changes one angle at a time, which makes this the difference between
        rebuilding 62 torsions per energy evaluation and rotating one.
        """
        if spec.constrained or not spec.moving.size or not np.isfinite(target):
            return
        delta = target - self.measure(coords, spec)
        if abs(delta) > 1e-9:
            _rotate(coords, spec.axis, spec.moving, delta)

    def torsion_values(self, coords: np.ndarray) -> np.ndarray:
        """Every spec's torsion value, in degrees, in one vectorised measurement."""
        atoms = self._spec_atoms
        return np.asarray(
            dihedral_deg(
                coords[atoms[:, 0]], coords[atoms[:, 1]], coords[atoms[:, 2]], coords[atoms[:, 3]]
            )
        )

    def apply(
        self,
        coords: np.ndarray,
        conformation: Conformation,
        current: np.ndarray | None = None,
    ) -> np.ndarray:
        """Return a copy of ``coords`` with every free torsion set to its target value.

        ``current`` is ``coords``'s own torsion values, which the caller can measure once and
        reuse for every rebuild from the same reference. It is not an approximation: rotating
        about one torsion's axis moves the atoms defining every other torsion rigidly, so no
        rotation here changes any value in it. Measuring them again each time was most of the
        cost of a rebuild.
        """
        updated = np.array(coords, dtype=float, copy=True)
        buffer = np.empty((3, 3))
        if current is None:
            current = self.torsion_values(coords)
        targets = conformation.angles[self._spec_residues, self._spec_angles]
        for index, spec in enumerate(self.specs):
            if spec.constrained or not spec.moving.size:
                continue
            target = targets[index]
            if not np.isfinite(target):
                continue  # unset: keep the value the builder produced
            delta = target - current[index]
            if abs(delta) > 1e-9:
                _rotate(updated, spec.axis, spec.moving, delta, self._moving_slices[index], buffer)
        return updated

    def read(self, coords: np.ndarray, length: int) -> Conformation:
        """Read the torsions of a Cartesian structure back into a conformation."""
        conformation = Conformation.empty(length)
        for spec in self.specs:
            conformation.angles[spec.residue, spec.angle] = self.measure(coords, spec)
        return conformation


def _rotation_matrix(unit_axis: np.ndarray, degrees: float, out: np.ndarray) -> np.ndarray:
    """Write Rodrigues' formula into ``out`` as a 3x3 matrix, using scalar arithmetic.

    The matrix form matters for speed: the moving atoms are then one matrix product rather than
    four array expressions. Filling a preallocated buffer element by element matters too, because
    on arrays this small NumPy's per-call overhead is most of the cost, and building a 3x3 from a
    nested Python list is one of the more expensive calls available.
    """
    theta = math.radians(degrees)
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    x, y, z = float(unit_axis[0]), float(unit_axis[1]), float(unit_axis[2])
    one = 1.0 - cos_t
    xs, ys, zs = x * sin_t, y * sin_t, z * sin_t
    out[0, 0] = cos_t + x * x * one
    out[0, 1] = x * y * one - zs
    out[0, 2] = x * z * one + ys
    out[1, 0] = y * x * one + zs
    out[1, 1] = cos_t + y * y * one
    out[1, 2] = y * z * one - xs
    out[2, 0] = z * x * one - ys
    out[2, 1] = z * y * one + xs
    out[2, 2] = cos_t + z * z * one
    return out


def _rotate(
    coords: np.ndarray,
    axis: tuple[int, int],
    moving: np.ndarray,
    degrees: float,
    moving_slice: slice | None = None,
    buffer: np.ndarray | None = None,
) -> None:
    """Rotate ``moving`` atoms about the axis through two atoms, in place (Rodrigues' formula).

    ``moving_slice`` is the same atoms expressed as a contiguous range where one exists, which
    lets the rotation read and write a view instead of gathering and scattering a copy.
    """
    origin = coords[axis[0]]
    direction = coords[axis[1]] - origin
    norm = math.sqrt(float(direction @ direction))
    if norm < 1e-12:
        return
    rotation = _rotation_matrix(
        direction / norm, degrees, np.empty((3, 3)) if buffer is None else buffer
    )
    if moving_slice is not None:
        block = coords[moving_slice]
        np.subtract(block, origin, out=block)
        # The transpose is a view; matmul writes straight back into the block.
        np.matmul(block, rotation.T, out=block)
        np.add(block, origin, out=block)
    else:
        coords[moving] = (coords[moving] - origin) @ rotation.T + origin
