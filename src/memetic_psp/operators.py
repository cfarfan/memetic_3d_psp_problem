"""The memetic operators, following the algorithms in thesis chapter 3.

Every operator takes an explicit ``numpy.random.Generator``. The 2015 code called
``random.seed()`` inside its inner loops, reseeding from the OS on every residue, which made runs
impossible to reproduce; nothing here touches global random state.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .apl import APLLibrary
from .conformation import BACKBONE, CHI1, PHI, PSI, Conformation, wrap180
from .energy.base import EnergyFunction, SupportsGradient, evaluate, require
from .protein import Target


@dataclass(frozen=True)
class SearchParams:
    """Parameters of the memetic operators, with the thesis defaults (chapter 4, table 4.4)."""

    crossover_prob: float = 0.4  # per-residue probability of taking parent A
    # The thesis table lists MUT_PROB 0.5 and MUT_ADJUSTMENT 0.05, and its algorithm names
    # rango_mutacion as "the value added to or subtracted from the mutated angle". These two were
    # transposed here, so the search mutated a twentieth of the residues by up to half a degree
    # where the thesis mutated half of them by up to a twentieth. The expected perturbation per
    # residue is 0.025 degrees either way, which is why nothing measured so far shifts; the
    # distribution differs, and only one of the two is the published method.
    mutation_prob: float = 0.5
    mutation_range: float = 0.05  # degrees added to or subtracted from a mutated angle
    local_search_prob: float = 0.9  # per-residue probability of refining
    jump_prob: float = 0.3  # probability of relocating to a new APL cell first
    jump_radius: float = 90.0  # initial maximum jump distance, in degrees
    jump_factor: float = 0.85  # per-generation shrink factor
    descent_iterations: int = 200  # L-BFGS iterations, when refining by gradient
    refinement: str = "annealing"  # "annealing" (the thesis) or "gradient"
    temperature: float = 2000.0
    cooling_factor: float = 0.9
    temperature_floor: float = 0.1
    diversity_threshold: float = 10.0  # mean per-residue backbone distance, in degrees
    generations_without_improvement: int = 20

    def annealing_steps(self) -> int:
        """How many neighbours one simulated-annealing run visits, from T(t) = T0 * alpha^t."""
        if not 0.0 < self.cooling_factor < 1.0:
            raise ValueError("cooling_factor must lie in (0, 1)")
        ratio = self.temperature_floor / self.temperature
        return max(1, math.ceil(math.log(ratio) / math.log(self.cooling_factor)))


def sample_residue(
    library: APLLibrary,
    target: Target,
    index: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    """Draw (phi, psi) for one residue from the most specific APL available."""
    _key, table = library.lookup(target.sequence, target.secondary, index, rng)
    phi, psi = table.sample(rng, size=1)[0]
    return float(phi), float(psi)


def initial_conformation(
    library: APLLibrary,
    target: Target,
    rng: np.random.Generator,
    energy: EnergyFunction | None = None,
) -> Conformation:
    """Build a solution by sampling each residue from its APL (chapter 3, 'Poblacion inicial')."""
    conformation = Conformation.empty(len(target))
    for index in range(len(target)):
        phi, psi = sample_residue(library, target, index, rng)
        conformation.set_angle(index, PHI, phi)
        conformation.set_angle(index, PSI, psi)
    if energy is not None:
        evaluate(energy, conformation)
    return conformation


def crossover(
    parent_a: Conformation,
    parent_b: Conformation,
    rng: np.random.Generator,
    params: SearchParams,
    energy: EnergyFunction | None = None,
) -> Conformation:
    """Uniform per-residue recombination (chapter 3, algorithm 'Cruzamiento').

    Each residue is taken whole from parent A with probability ``crossover_prob``, otherwise from
    parent B, so a residue's torsions stay internally consistent.
    """
    if len(parent_a) != len(parent_b):
        raise ValueError(f"length mismatch: {len(parent_a)} vs {len(parent_b)}")
    from_a = rng.random(len(parent_a)) <= params.crossover_prob
    angles = np.where(from_a[:, None], parent_a.angles, parent_b.angles)
    child = Conformation(angles=angles)
    if energy is not None:
        evaluate(energy, child)
    return child


def mutate(
    conformation: Conformation,
    rng: np.random.Generator,
    params: SearchParams,
    energy: EnergyFunction | None = None,
) -> Conformation:
    """Perturb backbone angles in place (chapter 3, algorithm 'Mutacion').

    Each residue is mutated with probability ``mutation_prob`` by adding a value drawn uniformly
    from +/- ``mutation_range`` to its phi and psi.
    """
    chosen = np.flatnonzero(rng.random(len(conformation)) <= params.mutation_prob)
    if chosen.size:
        delta = rng.uniform(-params.mutation_range, params.mutation_range, size=(chosen.size, 2))
        updated = wrap180(conformation.angles[np.ix_(chosen, list(BACKBONE))] + delta)
        conformation.angles[np.ix_(chosen, list(BACKBONE))] = updated
        conformation.energy = None
    if energy is not None:
        evaluate(energy, conformation)
    return conformation


def _cell_bounds(angle: float) -> tuple[float, float]:
    """The one-degree APL cell containing ``angle``, as (low, high).

    Chapter 3, figure 'rango maximo de alcance': neighbour angles are searched without leaving the
    cell the angle currently sits in, so (135.2, 167.7) is confined to [135, 136) x [167, 168).
    """
    low = math.floor(angle)
    return low, low + 1.0


def local_search(
    conformation: Conformation,
    library: APLLibrary,
    target: Target,
    energy: EnergyFunction,
    rng: np.random.Generator,
    params: SearchParams,
    jump_radius: float,
) -> Conformation:
    """Simulated annealing within each residue's APL cell, with optional relocation first.

    Chapter 3, algorithm 'Busqueda Local'. For each residue, with probability
    ``local_search_prob``: optionally jump to a new cell drawn from the APL (only if the jump stays
    within ``jump_radius``), then anneal phi and psi separately, accepting a neighbour when it
    lowers the energy or by the Metropolis criterion exp((E_best - E_new) / T) > U(0, 1).
    """
    steps = params.annealing_steps()
    current = evaluate(energy, conformation)

    for index in range(len(conformation)):
        if rng.random() > params.local_search_prob:
            continue

        if jump_radius > 1.0 and rng.random() <= params.jump_prob:
            phi, psi = sample_residue(library, target, index, rng)
            # Chebyshev distance, as in the original: the jump is accepted only if it lands inside
            # the shrinking search radius for this generation.
            moved = max(
                abs(float(conformation.angles[index, PHI]) - phi),
                abs(float(conformation.angles[index, PSI]) - psi),
            )
            if moved < jump_radius:
                backup = conformation.angles[index].copy()
                conformation.set_angle(index, PHI, phi)
                conformation.set_angle(index, PSI, psi)
                candidate = evaluate(energy, conformation)
                if candidate <= current:
                    current = candidate
                else:
                    # The original kept every jump regardless of its energy; keeping an uphill
                    # relocation only when annealing can work from it wastes fewer evaluations.
                    conformation.angles[index] = backup
                    conformation.energy = current

        for angle in (PHI, PSI):
            low, high = _cell_bounds(float(conformation.angles[index, angle]))
            temperature = params.temperature
            for _ in range(steps):
                previous = float(conformation.angles[index, angle])
                conformation.set_angle(index, angle, float(rng.uniform(low, high)))
                candidate = energy(conformation)
                accepted = candidate < current or (
                    rng.random() < math.exp(min(0.0, (current - candidate) / temperature))
                )
                if accepted:
                    current = candidate
                    conformation.energy = candidate
                else:
                    conformation.set_angle(index, angle, previous)
                    conformation.energy = current
                temperature *= params.cooling_factor

    conformation.energy = current
    return conformation


def gradient_local_search(
    conformation: Conformation,
    library: APLLibrary,
    target: Target,
    energy: EnergyFunction,
    rng: np.random.Generator,
    params: SearchParams,
    jump_radius: float,
) -> Conformation:
    """The same memetic step, but descending the gradient instead of annealing blindly.

    Exploration is unchanged: each residue may still relocate to a cell drawn from its APL, within
    the generation's shrinking radius. What changes is the refinement after it. The thesis anneals
    phi and psi one at a time inside a one-degree cell, spending about 3400 energy evaluations per
    agent per generation to move no angle by more than a degree. A force field returns forces
    along with every energy it computes, at no extra cost, and those forces project onto every
    rotatable torsion at once, so one evaluation yields a descent direction for the whole chain.

    Measured on 1L2Y from APL-sampled starts, this reaches energies between 36 and 3e6 times lower
    using 14 to 64 times fewer evaluations. It does not reliably improve CA-RMSD, which is a
    statement about the energy function rather than about the search: see section 0 of
    FUTURE-WORK.md.
    """
    from scipy.optimize import minimize

    require(energy, SupportsGradient, "gradient refinement (--refinement gradient)")

    for index in range(len(conformation)):
        if rng.random() > params.local_search_prob:
            continue
        if jump_radius > 1.0 and rng.random() <= params.jump_prob:
            phi, psi = sample_residue(library, target, index, rng)
            moved = max(
                abs(float(conformation.angles[index, PHI]) - phi),
                abs(float(conformation.angles[index, PSI]) - psi),
            )
            if moved < jump_radius:
                conformation.set_angle(index, PHI, phi)
                conformation.set_angle(index, PSI, psi)

    rows, columns = np.nonzero(np.isfinite(conformation.angles[:, list(BACKBONE)]))
    if rows.size == 0:
        return conformation
    columns = np.array([BACKBONE[c] for c in columns])

    def objective(x: np.ndarray) -> tuple[float, np.ndarray]:
        conformation.angles[rows, columns] = x
        value, gradient = energy.energy_and_gradient(conformation)
        return value, gradient[rows, columns]

    result = minimize(
        objective,
        conformation.angles[rows, columns].copy(),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": params.descent_iterations, "maxcor": 20},
    )
    conformation.angles[rows, columns] = result.x
    conformation.energy = float(result.fun)
    return conformation


def randomize_side_chains(
    conformation: Conformation, rng: np.random.Generator, n_chi: np.ndarray
) -> Conformation:
    """Draw side-chain torsions uniformly for residues that have them.

    Side chains were searched by the original only when ``USE_CHI_ANGLES`` was set, which it never
    was in the published runs; this keeps the slot usable without pretending it was exercised.
    """
    for index, count in enumerate(n_chi):
        if count:
            conformation.angles[index, CHI1 : CHI1 + int(count)] = rng.uniform(
                -180.0, 180.0, size=int(count)
            )
            conformation.energy = None
    return conformation


__all__ = [
    "SearchParams",
    "crossover",
    "initial_conformation",
    "local_search",
    "mutate",
    "randomize_side_chains",
    "sample_residue",
]
