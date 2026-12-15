"""Looking at the energy landscape the search is actually walking on.

The landscape has one dimension per free torsion - forty for a twenty-residue peptide - so it
cannot be drawn. Two projections of it can:

* a slice, holding every torsion but one residue's phi and psi fixed and scanning those two. This
  is the force field's own Ramachandran plot for that residue in that context, and it can be laid
  beside the APL histogram built from the PDB to see whether the statistics and the physics agree.
* a funnel scan, sampling many whole conformations and plotting each one's energy against its
  distance from the native structure. This is the standard test of whether an energy function can
  guide a search at all: a funnel means lower energy goes with being closer to the answer.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np

from .apl import APLLibrary
from .conformation import PHI, PSI, Conformation
from .protein import Target

log = logging.getLogger(__name__)


@dataclass
class Slice:
    """Energies over a grid of one residue's phi and psi, everything else held still."""

    residue: int
    phi: np.ndarray
    psi: np.ndarray
    energy: np.ndarray  # (len(phi), len(psi)), kcal/mol
    reference: float  # the energy at the starting conformation

    @property
    def minimum(self) -> tuple[float, float, float]:
        """(phi, psi, energy) of the lowest point on the grid."""
        flat = int(np.argmin(self.energy))
        i, j = np.unravel_index(flat, self.energy.shape)
        return float(self.phi[i]), float(self.psi[j]), float(self.energy[i, j])


def torsion_slice(
    conformation: Conformation,
    energy,
    residue: int,
    step: float = 5.0,
) -> Slice:
    """Scan one residue's phi and psi over the full circle, leaving every other torsion alone.

    The cost is (360/step)^2 evaluations, so 5 degrees is about 5,200 of them.
    """
    grid = np.arange(-180.0, 180.0, step)
    values = np.empty((grid.size, grid.size))
    working = conformation.copy()
    original = working.angles[residue].copy()
    reference = float(energy(working))

    for i, phi in enumerate(grid):
        for j, psi in enumerate(grid):
            working.angles[residue, PHI] = phi
            working.angles[residue, PSI] = psi
            working.energy = None
            values[i, j] = energy(working)
    working.angles[residue] = original
    return Slice(residue=residue, phi=grid, psi=grid, energy=values, reference=reference)


def _average_ranks(values: np.ndarray) -> np.ndarray:
    """Ranks of ``values``, with tied entries sharing their average rank."""
    order = np.argsort(values, kind="stable")
    ranks = np.empty(values.size, dtype=float)
    ranks[order] = np.arange(values.size, dtype=float)
    ordered = np.asarray(values)[order]
    start = 0
    while start < values.size:
        stop = start
        while stop + 1 < values.size and ordered[stop + 1] == ordered[start]:
            stop += 1
        if stop > start:
            ranks[order[start : stop + 1]] = (start + stop) / 2.0
        start = stop + 1
    return ranks


@dataclass
class FunnelScan:
    """Energy against distance from the native structure, for many sampled conformations."""

    rmsd: np.ndarray
    energy: np.ndarray
    minimised: bool
    native_energy: float | None = None
    native_rmsd: float | None = None

    def correlation(self) -> float:
        """Spearman correlation between distance and energy; a funnel is positive.

        Rank correlation rather than Pearson, because what matters is whether the function orders
        structures correctly, not whether it does so linearly.

        Ties take their average rank. Ranking them by position instead would hand a perfectly
        flat landscape a correlation of 1.0 - the strongest possible funnel - because the ties
        would come out in the order they were sampled.
        """
        if len(self.rmsd) < 2:
            return float("nan")
        ranked_distance = _average_ranks(self.rmsd)
        ranked_energy = _average_ranks(self.energy)
        if ranked_distance.std() == 0.0 or ranked_energy.std() == 0.0:
            return float("nan")  # one of them says nothing, so neither can correlate with it
        return float(np.corrcoef(ranked_distance, ranked_energy)[0, 1])


def funnel_scan(
    target: Target,
    library: APLLibrary,
    energy,
    native_ca: np.ndarray,
    samples: int = 200,
    seed: int = 0,
    minimise: bool = True,
    descent_iterations: int = 150,
) -> FunnelScan:
    """Sample conformations from the APLs and record where each lands.

    With ``minimise``, each sample is relaxed by gradient descent first, so the scan maps the
    local minima the search can actually reach rather than the raw sampling distribution.
    """
    from .analysis import ca_rmsd_to_native
    from .operators import SearchParams, gradient_local_search, initial_conformation

    rng = np.random.default_rng(seed)
    params = SearchParams(descent_iterations=descent_iterations, local_search_prob=0.0)
    distances, energies = [], []

    for index in range(samples):
        conformation = initial_conformation(library, target, rng, energy)
        if minimise:
            # jump_radius 0 keeps the APL relocation out of it: this measures the landscape, not
            # the search's exploration policy.
            gradient_local_search(conformation, library, target, energy, rng, params, 0.0)
        coordinates = energy.coordinates(conformation)
        distances.append(ca_rmsd_to_native(energy.topology, coordinates, native_ca))
        energies.append(conformation.require_energy())
        if (index + 1) % 25 == 0:
            log.info("%d/%d sampled", index + 1, samples)

    return FunnelScan(rmsd=np.array(distances), energy=np.array(energies), minimised=minimise)
