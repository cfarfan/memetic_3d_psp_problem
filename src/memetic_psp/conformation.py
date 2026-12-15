"""The solution representation: per-residue torsion angles plus a cached energy.

Thesis chapter 3, "Representacion de una Solucion":

    sol      = {energia, residuos}
    residuos = [[phi, psi, chi1, chi2, chi3, chi4]_1, ..., [...]_n]

Omega is held separately and fixed at 180 degrees (trans peptide bond) unless a backend changes
it; the original stored it inside the APL records but never searched over it.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

PHI, PSI, CHI1, CHI2, CHI3, CHI4 = range(6)
N_ANGLES = 6
BACKBONE = (PHI, PSI)
OMEGA_TRANS = 180.0


def wrap180(angle: np.ndarray | float) -> np.ndarray:
    """Fold angles into [-180, 180)."""
    return (np.asarray(angle, dtype=float) + 180.0) % 360.0 - 180.0


def circular_distance(a: np.ndarray | float, b: np.ndarray | float) -> np.ndarray:
    """Shortest angular distance in degrees, respecting that -180 and +180 coincide.

    Thesis chapter 3, "Diversidad": the Ramachandran map wraps, so a naive absolute difference
    overstates the distance between angles that sit on opposite borders.
    """
    diff = np.abs(wrap180(np.asarray(a, dtype=float) - np.asarray(b, dtype=float)))
    return np.minimum(diff, 360.0 - diff)


@dataclass
class Conformation:
    """One candidate structure: an (L, 6) array of torsions and its energy, if evaluated."""

    angles: np.ndarray
    energy: float | None = None
    omega: np.ndarray | None = field(default=None, repr=False)

    def __post_init__(self) -> None:
        self.angles = np.asarray(self.angles, dtype=float)
        if self.angles.ndim != 2 or self.angles.shape[1] != N_ANGLES:
            raise ValueError(f"expected an (L, {N_ANGLES}) array, got {self.angles.shape}")
        if self.omega is None:
            self.omega = np.full(len(self), OMEGA_TRANS)

    def __len__(self) -> int:
        return int(self.angles.shape[0])

    @classmethod
    def empty(cls, length: int) -> Conformation:
        """An unevaluated conformation with every torsion unset.

        Unset is NaN rather than zero: zero is a real, and badly strained, torsion value. A
        structure backend leaves an unset torsion at whatever its builder produced, which for side
        chains means a standard rotamer. Setting them all to zero instead eclipses every side
        chain and buries the energy under self-clashes.
        """
        return cls(angles=np.full((length, N_ANGLES), np.nan))

    def copy(self) -> Conformation:
        omega = None if self.omega is None else self.omega.copy()
        return replace(self, angles=self.angles.copy(), omega=omega)

    @property
    def phi(self) -> np.ndarray:
        return self.angles[:, PHI]

    @property
    def psi(self) -> np.ndarray:
        return self.angles[:, PSI]

    @property
    def chi(self) -> np.ndarray:
        return self.angles[:, CHI1:]

    def set_residue(self, index: int, values: np.ndarray) -> None:
        """Overwrite one residue's torsions and invalidate the cached energy."""
        self.angles[index, : len(values)] = values
        self.energy = None

    def set_angle(self, index: int, angle: int, value: float) -> None:
        """Set one torsion and invalidate the cached energy."""
        self.angles[index, angle] = value
        self.energy = None

    def is_evaluated(self) -> bool:
        return self.energy is not None

    def require_energy(self) -> float:
        if self.energy is None:
            raise ValueError("conformation has not been evaluated")
        return self.energy


def distance(a: Conformation, b: Conformation, backbone_only: bool = True) -> float:
    """Mean per-residue backbone angular distance between two conformations, in degrees.

    Thesis chapter 3, equation for D_{A,B}: the circular distances of the backbone angles are
    summed per residue and averaged over the sequence. Two solutions count as diverse when this
    exceeds the diversity threshold.
    """
    if len(a) != len(b):
        raise ValueError(f"length mismatch: {len(a)} vs {len(b)}")
    columns = list(BACKBONE) if backbone_only else list(range(N_ANGLES))
    per_residue = circular_distance(a.angles[:, columns], b.angles[:, columns]).sum(axis=1)
    return float(per_residue.mean())
