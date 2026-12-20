"""AMBER energies through OpenMM.

The topology and the System are created once per sequence. Each evaluation only sets coordinates
and reads back the potential energy, which is the cheapest thing OpenMM can be asked to do.

**Solvent, and what the thesis actually ran.** Chapter 4 states that the AMBER force field was
used, and `legacy/amber_sequential/memetic.nab` loads ff14SB. But its `mm_options` call, the one
that would have enabled generalised Born solvation, is commented out (line 1127), so the published
runs used NAB's defaults: no implicit solvent and an 8 A cutoff. ``solvent="vacuum"`` reproduces
that; ``solvent="gbn2"`` is the better physics and is not comparable to the published numbers.
Vacuum electrostatics over-stabilises salt bridges and compact structures, which is worth keeping
in mind when reading chapter 5.
"""

from __future__ import annotations

import math
from typing import Literal

import numpy as np

from ..conformation import Conformation
from ..protein import Target
from ..structure import TorsionDriver, build_peptide
from .base import EnergyReport

KJ_PER_KCAL = 4.184

KJ_PER_KCAL = 4.184
Solvent = Literal["vacuum", "gbn2", "obc2"]
# OpenMM's implicit-solvent default; the salt conversion has to use the same value.
_SOLVENT_DIELECTRIC = 78.5

_SOLVENT_FILES: dict[str, str | None] = {
    "vacuum": None,
    "gbn2": "implicit/gbn2.xml",
    "obc2": "implicit/obc2.xml",
}


class OpenMMEnergy:
    """Scores conformations with an AMBER force field, in kcal/mol.

    Parameters mirror the choices that matter for comparability: the force field, whether implicit
    solvent is used, and the nonbonded cutoff. The defaults reproduce the thesis runs.
    """

    units = "kcal/mol"

    def __init__(
        self,
        target: Target,
        force_field: str = "amber14-all.xml",
        solvent: Solvent = "vacuum",
        cutoff_nm: float | None = 0.8,
        platform: str | None = None,
        energy_ceiling: float | None = 1e6,
        deterministic: bool = True,
        salt_molar: float = 0.0,
        temperature_k: float = 298.15,
    ) -> None:
        import openmm
        from openmm import app, unit

        if solvent not in _SOLVENT_FILES:
            raise ValueError(f"unknown solvent {solvent!r}; choose from {sorted(_SOLVENT_FILES)}")

        self.target = target
        self.force_field_name = force_field
        self.solvent = solvent
        self.cutoff_nm = cutoff_nm
        self.energy_ceiling = energy_ceiling
        self.salt_molar = salt_molar
        self.temperature_k = temperature_k
        self._report = EnergyReport()

        self.topology, self._reference = build_peptide(target.sequence)
        self.driver = TorsionDriver(self.topology, target.sequence)

        files = [force_field]
        if (solvent_file := _SOLVENT_FILES[solvent]) is not None:
            files.append(solvent_file)
        field = app.ForceField(*files)

        if cutoff_nm is None:
            nonbonded = app.NoCutoff
            cutoff = 1.0 * unit.nanometer  # ignored by NoCutoff
        else:
            nonbonded = app.CutoffNonPeriodic
            cutoff = cutoff_nm * unit.nanometer

        solvent_kwargs = {}
        if salt_molar:
            if solvent == "vacuum":
                raise ValueError("salt_molar needs an implicit solvent; choose gbn2 or obc2")
            # Debye screening from salt concentration, in 1/nm. The constant and the 7.3 factor
            # (0.73 for ion exclusion, 10 for 1/angstrom -> 1/nm) are OpenMM's own conversion in
            # amberprmtopfile.py, so a run here matches one set up through an Amber topology.
            kappa = 50.33355 * math.sqrt(salt_molar / _SOLVENT_DIELECTRIC / temperature_k) * 7.3
            solvent_kwargs["implicitSolventKappa"] = kappa / unit.nanometer

        self.system = field.createSystem(
            self.topology,
            nonbondedMethod=nonbonded,
            nonbondedCutoff=cutoff,
            constraints=None,
            rigidWater=False,
            **solvent_kwargs,
        )
        # A zero-step integrator: the context is only ever used to evaluate the potential.
        integrator = openmm.VerletIntegrator(0.001 * unit.picoseconds)
        chosen = openmm.Platform.getPlatformByName(platform) if platform else None
        if chosen is None and deterministic:
            chosen = openmm.Platform.getPlatformByName("CPU")
        # The CPU platform sums forces across threads in a non-deterministic order, so two
        # evaluations of identical coordinates can differ in the last few digits. One thread makes
        # the sum reproducible, which a seeded run needs to be repeatable.
        properties = {"Threads": "1"} if deterministic and chosen.getName() == "CPU" else {}
        self.context = (
            openmm.Context(self.system, integrator, chosen, properties)
            if chosen is not None
            else openmm.Context(self.system, integrator)
        )
        self.deterministic = deterministic
        self.platform_name = self.context.getPlatform().getName()
        self._report.metadata["n_atoms"] = float(self.topology.getNumAtoms())

        # Incremental-update state: the coordinates currently in the context and the torsions
        # they correspond to, so an evaluation that changes few angles only rotates those.
        self._specs = self.driver.spec_index()
        self._cached_coords: np.ndarray | None = None
        self._cached_angles: np.ndarray | None = None
        self._since_rebuild = 0
        self.rebuild_interval = 500
        self.incremental_limit = 6
        # Built on first use by relax_side_chains, which needs its own frozen-backbone copy.
        self._relax_system = None
        self._gradient_cache = None
        # The reference chain's own torsions. Every rebuild starts from it, and no rotation a
        # rebuild performs changes any of these values, so measuring them once is enough.
        self._reference_torsions = self.driver.torsion_values(self._reference)

    @property
    def report(self) -> EnergyReport:
        return self._report

    @property
    def constrained_torsions(self) -> list[tuple[int, int]]:
        """Torsions the driver cannot rotate, as (residue, angle) pairs: proline rings."""
        return [(spec.residue, spec.angle) for spec in self.driver.constrained]

    def _gradient_layout(self):
        """Precompute what the torsion gradient needs: a membership matrix and the axis atoms.

        dE/dtheta for a rotatable bond is -u . sum_i (r_i - p) x F_i over the atoms that move
        with it, by the scalar triple product. Written that way every torsion's sum is a row of
        one matrix product, instead of a Python loop over moving sets.
        """
        if self._gradient_cache is None:
            specs = [s for s in self.driver.specs if not s.constrained and len(s.moving)]
            membership = np.zeros((len(specs), self.topology.getNumAtoms()))
            for row, spec in enumerate(specs):
                membership[row, spec.moving] = 1.0
            self._gradient_cache = (
                membership,
                np.array([spec.axis[0] for spec in specs]),
                np.array([spec.axis[1] for spec in specs]),
                [(spec.residue, spec.angle) for spec in specs],
            )
        return self._gradient_cache

    def energy_and_gradient(self, conformation: Conformation) -> tuple[float, np.ndarray]:
        """Energy, and its derivative with respect to every rotatable torsion.

        The gradient is returned shaped like ``conformation.angles`` and measured in kcal/mol per
        degree. Forces cost nothing extra: OpenMM computes them for every energy anyway, so one
        call that the blind local search would have spent on a single trial move instead yields a
        descent direction for all of them.
        """

        # The cached path, as __call__ uses: a full torsion rebuild costs 14 ms against the
        # 1.1 ms OpenMM needs, so rebuilding here would hide the whole point of the gradient.
        coordinates = self._coordinates_cached(conformation)
        self.context.setPositions(coordinates)
        state = self.context.getState(getEnergy=True, getForces=True)
        energy = state.getPotentialEnergy()._value / KJ_PER_KCAL
        forces = state.getForces(asNumpy=True)._value / KJ_PER_KCAL

        membership, axis_a, axis_b, keys = self._gradient_layout()
        moments = np.cross(coordinates, forces)
        summed_moments = membership @ moments
        summed_forces = membership @ forces
        origins = coordinates[axis_a]
        # sum (r_i - p) x F_i = sum r_i x F_i - p x sum F_i
        torque = summed_moments - np.cross(origins, summed_forces)
        axes = coordinates[axis_b] - origins
        axes = axes / np.linalg.norm(axes, axis=1, keepdims=True)
        per_radian = -np.sum(axes * torque, axis=1)

        gradient = np.zeros_like(conformation.angles)
        for row, (residue, angle) in enumerate(keys):
            gradient[residue, angle] = per_radian[row] * np.pi / 180.0
        self._report.evaluations += 1
        return float(energy), gradient

    # Backbone atom names. Freezing these leaves exactly the side-chain degrees of freedom free.
    BACKBONE_ATOMS = frozenset(
        {"N", "CA", "C", "O", "H", "HA", "HA2", "HA3", "OXT", "H1", "H2", "H3"}
    )

    def relax_side_chains(
        self, conformation: Conformation, max_iterations: int = 1000
    ) -> tuple[float, np.ndarray]:
        """Minimise with every backbone atom frozen, returning (energy, coordinates).

        The search sets phi and psi but never the side-chain torsions, which are randomised once
        and left there. A single bad rotamer can put two atoms within a quarter of an angstrom and
        send the energy past 1e12, which says nothing about the backbone fold being scored. This
        relaxes that noise away while leaving the fold exactly as it was, so two backbones can be
        compared on their own merits.

        It is a diagnostic, not part of the search: it costs about a second and moves atoms the
        conformation does not represent.
        """
        import openmm
        import openmm.unit as unit

        coordinates = self.coordinates(conformation)
        if self._relax_system is None:
            # A copy: zeroing masses on the live system would freeze the search's own context.
            self._relax_system = openmm.XmlSerializer.deserialize(
                openmm.XmlSerializer.serialize(self.system)
            )
            for atom in self.topology.atoms():
                if atom.name in self.BACKBONE_ATOMS:
                    self._relax_system.setParticleMass(atom.index, 0.0)

        context = openmm.Context(
            self._relax_system,
            openmm.VerletIntegrator(0.001),
            openmm.Platform.getPlatformByName("CPU"),
            {"Threads": "1"},
        )
        context.setPositions(coordinates)
        openmm.LocalEnergyMinimizer.minimize(context, maxIterations=max_iterations)
        state = context.getState(getPositions=True, getEnergy=True)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
        positions = np.array(state.getPositions().value_in_unit(unit.nanometer))
        return float(energy), positions

    def reset_cache(self) -> None:
        """Forget everything the last evaluation left behind, here and inside OpenMM.

        Two kinds of state have to go. Ours is the incremental coordinate cache: incremental
        rotations accumulate a drift of order 1e-14 nm, enough to change an energy in its last
        digits and so to flip a simulated-annealing acceptance.

        OpenMM's is inside the ``Context``, which keeps its own working structures keyed to the
        positions it last saw and refreshes them only when atoms have moved far enough. Carried
        over from whichever conformation was evaluated before, they leave the same coordinates
        with a different energy in the eighth significant figure -- measured at about one task in
        sixteen, and enough for a chaotic search to take a different path. Because which agent
        precedes which in a worker process depends on the number of workers, that was what stopped
        runs at different worker counts from matching. Reinitialising costs 1.4 ms against the
        second or so a refinement task then spends evaluating, and is what makes an agent's
        refinement a function of its own starting point alone.
        """
        self._cached_coords = None
        self._cached_angles = None
        self._since_rebuild = 0
        self.context.reinitialize(preserveState=False)

    def coordinates(self, conformation: Conformation) -> np.ndarray:
        """The Cartesian coordinates, in nanometres, for a conformation.

        Rebuilds every torsion from the reference chain. Prefer the cached path used by
        ``__call__`` when evaluating a sequence of small changes.
        """
        return self.driver.apply(self._reference, conformation, self._reference_torsions)

    def _changed(self, angles: np.ndarray) -> list[tuple[int, int]]:
        """Which (residue, angle) entries differ from the cached coordinates' torsions."""
        assert self._cached_angles is not None
        differs = ~(
            (self._cached_angles == angles) | (np.isnan(self._cached_angles) & np.isnan(angles))
        )
        return [(int(r), int(a)) for r, a in zip(*np.where(differs), strict=True)]

    def _coordinates_cached(self, conformation: Conformation) -> np.ndarray:
        """Coordinates for a conformation, reusing the cached structure where possible."""
        angles = conformation.angles
        if (
            self._cached_coords is None
            or self._cached_angles is None
            or self._since_rebuild >= self.rebuild_interval
        ):
            return self._rebuild(angles)

        changed = self._changed(angles)
        if len(changed) > self.incremental_limit:
            return self._rebuild(angles)

        coords = self._cached_coords
        for key in changed:
            spec = self._specs.get(key)
            if spec is None:
                continue  # a torsion this topology does not have, e.g. chi on glycine
            self.driver.apply_one(coords, spec, float(angles[key]))
        self._cached_angles = angles.copy()
        self._since_rebuild += 1
        self._report.cache_hits += 1
        return coords

    def _rebuild(self, angles: np.ndarray) -> np.ndarray:
        self._cached_coords = self.driver.apply(
            self._reference, Conformation(angles=angles), self._reference_torsions
        )
        self._cached_angles = angles.copy()
        self._since_rebuild = 0
        return self._cached_coords

    def __call__(self, conformation: Conformation) -> float:
        from openmm import unit

        if len(conformation) != len(self.target):
            raise ValueError(f"length mismatch: {len(conformation)} vs {len(self.target)}")

        self.context.setPositions(self._coordinates_cached(conformation))
        state = self.context.getState(getEnergy=True)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
        self._report.evaluations += 1

        # A severe clash can produce an enormous or non-finite energy. Capping keeps the
        # Metropolis test well defined instead of propagating inf through the search.
        if not np.isfinite(energy):
            return float(self.energy_ceiling or 1e6)
        if self.energy_ceiling is not None:
            return float(min(energy, self.energy_ceiling))
        return float(energy)

    def write_pdb(self, conformation: Conformation, path: str) -> None:
        """Write a conformation to a PDB file, for RMSD comparison and visualisation."""
        from openmm import unit
        from openmm.app import PDBFile

        positions = self.coordinates(conformation) * unit.nanometer
        with open(path, "w") as handle:
            PDBFile.writeFile(self.topology, positions, handle)

    def relax(
        self, conformation: Conformation, max_iterations: int = 500
    ) -> tuple[float, np.ndarray]:
        """Minimise every atom and return the energy with the coordinates it belongs to.

        The counterpart of the Rosetta backend's FastRelax, so that a benchmark can offer both
        scorers the same deal: prepare the structure your own way, then be judged on what you
        made of it. Like FastRelax this moves the backbone, so a caller comparing against a
        native structure must measure the distance again from the coordinates returned.
        """
        from openmm import LocalEnergyMinimizer

        self.context.setPositions(self.coordinates(conformation))
        LocalEnergyMinimizer.minimize(self.context, maxIterations=max_iterations)
        state = self.context.getState(getEnergy=True, getPositions=True)
        self._report.evaluations += 1
        # Read the minimised state before resetting: the reset now reinitialises the context,
        # which discards the very positions the minimiser just produced. The reset is for the
        # evaluations that follow, which must not reuse a cache the minimiser has invalidated --
        # it moved atoms off the torsion grid the cache describes.
        self.reset_cache()
        return (
            state.getPotentialEnergy()._value / KJ_PER_KCAL,
            state.getPositions(asNumpy=True)._value,
        )

    def minimize(self, conformation: Conformation, max_iterations: int = 50) -> float:
        """Relax a conformation's Cartesian coordinates and return the relaxed energy.

        The thesis did not do this: its energy call was a single evaluation with no minimisation.
        Offered because a short relaxation is the standard way to keep a torsion-space search from
        being dominated by small clashes, and the comparison is worth measuring.
        """
        from openmm import LocalEnergyMinimizer, unit

        self.context.setPositions(self.coordinates(conformation))
        LocalEnergyMinimizer.minimize(self.context, maxIterations=max_iterations)
        state = self.context.getState(getEnergy=True)
        self._report.evaluations += 1
        # Read first, then reset: the minimiser moved atoms off the torsion grid, so neither the
        # cache nor what the context now holds describes the conformation any more. Clearing both
        # keeps the next evaluation from inheriting either.
        self.reset_cache()
        return float(state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole))
