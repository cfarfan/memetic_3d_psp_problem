"""A self-contained Kabsch-Sander secondary-structure assignment (DSSP), in the STRIDE alphabet.

The thesis used the STRIDE binary. STRIDE adds dihedral-angle propensities on top of the same
hydrogen-bond criterion, so assignments agree on the large majority of residues; keeping the
assignment in-process removes an external binary from the pipeline and makes it testable.

Reference: Kabsch & Sander (1983), Biopolymers 22:2577. Energy of an N-H...O=C hydrogen bond:

    E = 0.084 * (1/r_ON + 1/r_CH - 1/r_OH - 1/r_CN) * 332 kcal/mol

with a bond counted when E < -0.5 kcal/mol.
"""

from __future__ import annotations

import numpy as np

from .geometry import BackboneChain

HBOND_CUTOFF = -0.5
_Q1Q2_F = 0.084 * 332.0
_NH_LENGTH = 1.0


def amide_hydrogens(chain: BackboneChain) -> np.ndarray:
    """Estimate amide H positions: along the bisector opposite the preceding C=O, 1 A from N."""
    h = np.full(chain.n.shape, np.nan)
    if len(chain) < 2:
        return h
    co = chain.c[:-1] - chain.o[:-1]
    norm = np.linalg.norm(co, axis=-1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        h[1:] = chain.n[1:] + _NH_LENGTH * co / norm
    return h


def hbond_energy_matrix(chain: BackboneChain) -> np.ndarray:
    """E[i, j]: energy of the bond donated by residue i's N-H to residue j's C=O."""
    h = amide_hydrogens(chain)
    n, ca, c, o = chain.n, chain.ca, chain.c, chain.o

    def dist(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)

    with np.errstate(invalid="ignore", divide="ignore"):
        energy = _Q1Q2_F * (
            1.0 / dist(o, n).T + 1.0 / dist(c, h).T - 1.0 / dist(o, h).T - 1.0 / dist(c, n).T
        )
    energy = np.where(np.isfinite(energy), energy, 0.0)

    # Proline has no amide hydrogen, and residues cannot bond to themselves or their neighbours.
    length = len(chain)
    idx = np.arange(length)
    too_close = np.abs(idx[:, None] - idx[None, :]) < 2
    energy[too_close] = 0.0
    energy[[i for i, aa in enumerate(chain.sequence) if aa == "P"], :] = 0.0
    # Only residues whose CA atoms are within 9 A can plausibly bond.
    far = dist(ca, ca) > 9.0
    energy[far | ~np.isfinite(far)] = 0.0
    return energy


def assign_secondary_structure(chain: BackboneChain) -> str:
    """Return a per-residue STRIDE-alphabet string (B, C, E, G, H, I, T)."""
    length = len(chain)
    if length < 3:
        return "C" * length

    bonded = hbond_energy_matrix(chain) < HBOND_CUTOFF

    def has_turn(i: int, step: int) -> bool:
        """True if residue i+step donates a bond to residue i (an n-turn at i)."""
        return 0 <= i < length and 0 <= i + step < length and bool(bonded[i + step, i])

    # n-turns, then helices from two consecutive turns of the same size (DSSP rule).
    helix_code = {3: "G", 4: "H", 5: "I"}
    states = [""] * length
    for step in (4, 3, 5):  # alpha first, so it wins where codes overlap
        code = helix_code[step]
        for i in range(length - 1):
            if has_turn(i, step) and has_turn(i + 1, step):
                for k in range(i + 1, min(i + step + 1, length)):
                    if not states[k]:
                        states[k] = code

    # Bridges: parallel or antiparallel bonding between residues i and j.
    def parallel_bridge(i: int, j: int) -> bool:
        return (has_bond(i - 1, j) and has_bond(j, i + 1)) or (
            has_bond(j - 1, i) and has_bond(i, j + 1)
        )

    def antiparallel_bridge(i: int, j: int) -> bool:
        return (has_bond(i, j) and has_bond(j, i)) or (
            has_bond(i - 1, j + 1) and has_bond(j - 1, i + 1)
        )

    def has_bond(donor: int, acceptor: int) -> bool:
        return 0 <= donor < length and 0 <= acceptor < length and bool(bonded[donor, acceptor])

    partners: list[list[int]] = [[] for _ in range(length)]
    for i in range(1, length - 1):
        for j in range(i + 3, length - 1):
            if parallel_bridge(i, j) or antiparallel_bridge(i, j):
                partners[i].append(j)
                partners[j].append(i)

    # A bridge extended by a neighbouring bridge is a strand (E); an isolated one stays B.
    for i in range(length):
        if not partners[i] or states[i] in ("H", "G", "I"):
            continue
        extended = any(
            abs(p - q) == 1
            for neighbour in (i - 1, i + 1)
            if 0 <= neighbour < length
            for p in partners[i]
            for q in partners[neighbour]
        )
        states[i] = "E" if extended else "B"

    # Residues inside any n-turn that are still unassigned are turns.
    for step in (3, 4, 5):
        for i in range(length - 1):
            if has_turn(i, step):
                for k in range(i + 1, min(i + step, length)):
                    if not states[k]:
                        states[k] = "T"

    return "".join(state or "C" for state in states)
