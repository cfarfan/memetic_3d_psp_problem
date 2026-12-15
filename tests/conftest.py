from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.apl import APL, N_BINS, APLLibrary, angle_to_bin, apl_key
from memetic_psp.protein import SS_STATES, Target


def _table(phi: float, psi: float, spread: int = 25, n: int = 5_000) -> APL:
    """A broad APL table centred on one (phi, psi) region."""
    counts = np.zeros((N_BINS, N_BINS))
    rng = np.random.default_rng(abs(int(phi * 7 + psi * 13)) % 2**31)
    phi_bins = angle_to_bin(rng.normal(phi, spread, n))
    psi_bins = angle_to_bin(rng.normal(psi, spread, n))
    np.add.at(counts, (phi_bins, psi_bins), 1)
    return APL.from_counts(counts)


@pytest.fixture(scope="session")
def library() -> APLLibrary:
    """A synthetic APL library covering every residue in every secondary-structure state.

    Helical states are centred on the alpha region and strands on the beta region, so sampling is
    physically sensible without needing a real build.
    """
    centres = {
        "H": (-60.0, -45.0),
        "G": (-55.0, -30.0),
        "I": (-57.0, -70.0),
        "E": (-120.0, 130.0),
        "B": (-130.0, 140.0),
        "T": (-80.0, 10.0),
        "C": (-90.0, 60.0),
    }
    tables = {}
    for residue in "ACDEFGHIKLMNPQRSTVWY":
        for ss in SS_STATES:
            tables[apl_key(residue, ss)] = _table(*centres[ss])
    return APLLibrary(tables, min_observations=10)


@pytest.fixture
def target() -> Target:
    """Trp-cage (1L2Y), the smallest protein in the thesis test set."""
    return Target("1L2Y", "NLYIQWLKDGGPSSGRPPPS", "CHHHHHHHTTGGGGTCCCCC")


@pytest.fixture
def rng() -> np.random.Generator:
    return np.random.default_rng(20151204)
