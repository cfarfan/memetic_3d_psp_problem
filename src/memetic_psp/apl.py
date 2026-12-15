"""Angle Probability Lists: phi/psi histograms conditioned on residue + secondary structure.

Thesis chapter 3, "Lista de angulos de probabilidades de ocurrencia APL":

    H'(i,j)  = sum_{r=i-1..i+1} sum_{s=j-1..j+1} H(r,s)     3x3 neighbourhood smoothing
    APL(i,j) = H'(i,j) / sum_{x,y} H'(x,y)

Deliberate differences from the 2015 implementation:

* 360x360 one-degree bins over [-180, 180) with periodic wrap-around, rather than 361x361 cells
  in which -180 and +180 were distinct and smoothing stopped dead at the border.
* Tables are sparse. A table is held as the occupied cells only, because the chapter-6 context
  extension needs hundreds of thousands of tables and a dense grid each would need terabytes.
  Smoothing a table with n observations yields at most 9n occupied cells.
* One load per key. The legacy loader re-appended a file for every repeated residue, so the
  probabilities summed above 1 and roulette sampling never reached the low-probability bins.
"""

from __future__ import annotations

from array import array
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

N_BINS = 360
N_CELLS = N_BINS * N_BINS


def angle_to_bin(angle: np.ndarray | float) -> np.ndarray:
    """Map degrees (any range) to bin indices 0..359; bin k covers [k-180, k-179)."""
    wrapped = (np.asarray(angle, dtype=float) + 180.0) % 360.0
    return np.floor(wrapped).astype(np.int64) % N_BINS


def bin_to_angle(index: np.ndarray | int) -> np.ndarray:
    """Lower edge in degrees of the given bin index."""
    return np.asarray(index, dtype=float) - 180.0


def to_flat(phi_bin: np.ndarray, psi_bin: np.ndarray) -> np.ndarray:
    """Combine phi/psi bin indices into one flat cell index."""
    return phi_bin.astype(np.int64) * N_BINS + psi_bin.astype(np.int64)


def from_flat(flat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Split flat cell indices back into phi/psi bin indices."""
    flat = np.asarray(flat, dtype=np.int64)
    return flat // N_BINS, flat % N_BINS


def smooth_sparse(flat: np.ndarray, counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Spread each occupied cell over its 3x3 neighbourhood, wrapping on both angle axes.

    Equivalent to summing the dense histogram with its eight shifted copies, but touching only
    the occupied cells. Returns sorted (flat_index, weight) arrays.
    """
    phi_bin, psi_bin = from_flat(flat)
    shifted_flat = []
    for dphi in (-1, 0, 1):
        for dpsi in (-1, 0, 1):
            shifted_flat.append(to_flat((phi_bin + dphi) % N_BINS, (psi_bin + dpsi) % N_BINS))
    all_flat = np.concatenate(shifted_flat)
    all_counts = np.tile(counts, 9)
    unique, inverse = np.unique(all_flat, return_inverse=True)
    summed = np.zeros(unique.size, dtype=np.int64)
    np.add.at(summed, inverse, all_counts)
    return unique, summed


# Keys are prefixed by context kind. Without the prefix a left-neighbour key ("the residue after
# L:H") and a right-neighbour key ("the residue before K:H") would spell the same string and their
# two different distributions would be merged.
KEY_SINGLE = "1"
KEY_LEFT = "L"
KEY_RIGHT = "R"
KEY_TRIPLET = "T"


def apl_key(residue: str, ss: str) -> str:
    """Key for the single-residue APL, e.g. '1:AH'."""
    return f"{KEY_SINGLE}:{residue}{ss}"


def context_key(prev: str, prev_ss: str, residue: str, ss: str, nxt: str, nxt_ss: str) -> str:
    """Key for a triplet-context APL, e.g. 'T:AH|LH|KC' (the chapter-6 'future work' extension).

    The angles belong to the middle residue.
    """
    return f"{KEY_TRIPLET}:{prev}{prev_ss}|{residue}{ss}|{nxt}{nxt_ss}"


def left_key(prev: str, prev_ss: str, residue: str, ss: str) -> str:
    """Key for a left-neighbour context APL ('FinalDuploVai' in the legacy data).

    The angles belong to the second (right-hand) residue.
    """
    return f"{KEY_LEFT}:{prev}{prev_ss}|{residue}{ss}"


def right_key(residue: str, ss: str, nxt: str, nxt_ss: str) -> str:
    """Key for a right-neighbour context APL ('FinalDuploVolta' in the legacy data).

    The angles belong to the first (left-hand) residue.
    """
    return f"{KEY_RIGHT}:{residue}{ss}|{nxt}{nxt_ss}"


def is_single(key: str) -> bool:
    """True for a plain residue+secondary-structure key."""
    return key.startswith(f"{KEY_SINGLE}:")


@dataclass(frozen=True)
class APL:
    """A sparse, normalised phi/psi probability table with a vectorised sampler.

    ``cells`` holds the flat indices of the occupied bins, ``prob`` their probabilities.
    """

    cells: np.ndarray
    prob: np.ndarray
    n_observations: int
    _cdf: np.ndarray = field(repr=False, compare=False)

    @classmethod
    def from_sparse_counts(cls, flat: np.ndarray, counts: np.ndarray) -> APL:
        """Build from occupied-cell counts, applying the 3x3 smoothing then normalising."""
        n = int(np.sum(counts))
        if n <= 0:
            raise ValueError("cannot build an APL from an empty histogram")
        cells, weights = smooth_sparse(np.asarray(flat), np.asarray(counts))
        prob = weights / float(weights.sum())
        return cls(
            cells=cells.astype(np.int32),
            prob=prob.astype(np.float64),
            n_observations=n,
            _cdf=np.cumsum(prob),
        )

    @classmethod
    def from_counts(cls, counts: np.ndarray, n_observations: int | None = None) -> APL:
        """Build from a dense 360x360 count grid (convenient for tests and small cases)."""
        dense = np.asarray(counts)
        if dense.shape != (N_BINS, N_BINS):
            raise ValueError(f"expected a {N_BINS}x{N_BINS} grid, got {dense.shape}")
        occupied = np.flatnonzero(dense.ravel())
        table = cls.from_sparse_counts(occupied, dense.ravel()[occupied])
        if n_observations is None:
            return table
        return cls(table.cells, table.prob, int(n_observations), table._cdf)

    def dense(self) -> np.ndarray:
        """Materialise the full 360x360 probability grid (for plotting and tests)."""
        grid = np.zeros(N_CELLS, dtype=float)
        grid[self.cells] = self.prob
        return grid.reshape(N_BINS, N_BINS)

    def sample(self, rng: np.random.Generator, size: int = 1) -> np.ndarray:
        """Draw (phi, psi) pairs: choose a cell by probability, then uniformly within the cell.

        Returns an array of shape (size, 2) in degrees.
        """
        draws = rng.random(size) * float(self._cdf[-1])
        picked = np.minimum(np.searchsorted(self._cdf, draws, side="right"), self.cells.size - 1)
        phi_bin, psi_bin = from_flat(self.cells[picked])
        phi = bin_to_angle(phi_bin) + rng.random(size)
        psi = bin_to_angle(psi_bin) + rng.random(size)
        return np.column_stack((phi, psi))

    def mode(self) -> tuple[float, float]:
        """The (phi, psi) centre of the most probable cell."""
        phi_bin, psi_bin = from_flat(self.cells[int(np.argmax(self.prob))])
        return float(bin_to_angle(phi_bin) + 0.5), float(bin_to_angle(psi_bin) + 0.5)


@dataclass
class APLBuilder:
    """Accumulates phi/psi observations per key as flat bin indices, then normalises them.

    Observations are appended to a compact integer array per key, so memory grows with the number
    of observations rather than with the number of keys times the grid size.
    """

    observations: dict[str, array] = field(default_factory=dict)

    def add(self, key: str, phi: Iterable[float], psi: Iterable[float]) -> None:
        phi_arr = np.asarray(list(phi), dtype=float)
        psi_arr = np.asarray(list(psi), dtype=float)
        keep = np.isfinite(phi_arr) & np.isfinite(psi_arr)
        if not keep.any():
            return
        flat = to_flat(angle_to_bin(phi_arr[keep]), angle_to_bin(psi_arr[keep]))
        self.observations.setdefault(key, array("i")).extend(flat.tolist())

    def add_one(self, key: str, phi: float, psi: float) -> None:
        """Fast path for a single observation, avoiding numpy call overhead per residue."""
        if not (-1e6 < phi < 1e6 and -1e6 < psi < 1e6):
            return
        phi_bin = int((phi + 180.0) % 360.0)
        psi_bin = int((psi + 180.0) % 360.0)
        self.observations.setdefault(key, array("i")).append(phi_bin * N_BINS + psi_bin)

    def count(self, key: str) -> int:
        return len(self.observations.get(key, ()))

    @property
    def n_keys(self) -> int:
        """How many distinct keys have been observed so far."""
        return len(self.observations)

    @property
    def n_observations(self) -> int:
        """How many residue observations have been accumulated across all keys."""
        return sum(len(flat) for flat in self.observations.values())

    def build(self, min_observations: int = 1) -> dict[str, APL]:
        """Normalise every key with enough observations into an APL."""
        tables: dict[str, APL] = {}
        for key, flat in self.observations.items():
            if len(flat) < min_observations:
                continue
            cells, counts = np.unique(np.frombuffer(flat, dtype=np.int32), return_counts=True)
            tables[key] = APL.from_sparse_counts(cells, counts)
        return tables


class APLLibrary:
    """APL lookup with the fallback chain the algorithm needs at sampling time.

    Preference order for a residue with both neighbours known: triplet context, then one of the
    two pair contexts, then the plain residue+secondary-structure table. The legacy code built
    this chain out of nested try/except on dictionary keys; here it is explicit and testable.
    """

    def __init__(self, tables: dict[str, APL], min_observations: int = 50) -> None:
        self.tables = tables
        self.min_observations = min_observations

    def __contains__(self, key: str) -> bool:
        table = self.tables.get(key)
        return table is not None and table.n_observations >= self.min_observations

    def get(self, key: str) -> APL | None:
        return self.tables[key] if key in self else None

    @staticmethod
    def candidates(
        sequence: str,
        secondary: str,
        index: int,
        rng: np.random.Generator | None = None,
    ) -> list[str]:
        """The keys the fallback chain will consult for one residue, most specific first."""
        residue, ss = sequence[index], secondary[index]
        keys: list[str] = []
        if 0 < index < len(sequence) - 1:
            prev, prev_ss = sequence[index - 1], secondary[index - 1]
            nxt, nxt_ss = sequence[index + 1], secondary[index + 1]
            keys.append(context_key(prev, prev_ss, residue, ss, nxt, nxt_ss))
            pair = [left_key(prev, prev_ss, residue, ss), right_key(residue, ss, nxt, nxt_ss)]
            # The legacy code tossed a coin between the two pair contexts; keep that behaviour
            # when a generator is supplied, and prefer the left context deterministically if not.
            if rng is not None and rng.random() < 0.5:
                pair.reverse()
            keys.extend(pair)
        keys.append(apl_key(residue, ss))
        return keys

    def keys_for(self, sequence: str, secondary: str) -> set[str]:
        """Every key any lookup for this target could reach, whatever the coin tosses."""
        keys: set[str] = set()
        for index in range(len(sequence)):
            keys.update(self.candidates(sequence, secondary, index))
        return keys

    def subset(self, sequence: str, secondary: str) -> APLLibrary:
        """A library holding only the tables this target can reach.

        A full library is a few hundred megabytes, and every worker process would hold its own
        copy; one target reaches a few dozen tables of it. Subsetting is not an optimisation of
        the search, which consults exactly the same tables either way.
        """
        wanted = self.keys_for(sequence, secondary)
        tables = {key: table for key, table in self.tables.items() if key in wanted}
        return APLLibrary(tables, self.min_observations)

    def lookup(
        self,
        sequence: str,
        secondary: str,
        index: int,
        rng: np.random.Generator | None = None,
    ) -> tuple[str, APL]:
        """Return (key, table) for residue ``index``, walking the fallback chain."""
        residue, ss = sequence[index], secondary[index]
        candidates = self.candidates(sequence, secondary, index, rng)

        for key in candidates:
            table = self.get(key)
            if table is not None:
                return key, table
        raise KeyError(
            f"no APL for residue {residue}{ss} at position {index}; "
            f"tried {candidates} with min_observations={self.min_observations}"
        )
