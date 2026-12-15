from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.apl import (
    APL,
    N_BINS,
    APLBuilder,
    APLLibrary,
    angle_to_bin,
    apl_key,
    bin_to_angle,
    context_key,
    left_key,
)


def test_angle_binning_covers_the_circle_without_duplicating_the_border():
    assert angle_to_bin(-180.0) == 0
    assert angle_to_bin(179.999) == N_BINS - 1
    # +180 and -180 are the same direction and must land in the same bin.
    assert angle_to_bin(180.0) == angle_to_bin(-180.0)
    assert angle_to_bin(540.0) == angle_to_bin(180.0)
    assert bin_to_angle(angle_to_bin(12.7)) == 12.0


def test_smoothing_wraps_around_both_axes():
    counts = np.zeros((N_BINS, N_BINS))
    counts[0, 0] = 1.0
    table = APL.from_counts(counts)
    dense = table.dense()
    assert table.cells.size == 9
    assert dense.sum() == pytest.approx(1.0)
    # The corner's neighbours include the opposite edges of the table.
    assert dense[-1, -1] == pytest.approx(1 / 9)
    assert dense[1, -1] == pytest.approx(1 / 9)


def test_probabilities_sum_to_one_regardless_of_how_often_a_key_is_observed():
    builder = APLBuilder()
    for _ in range(5):
        builder.add(apl_key("A", "H"), [-60.0], [-45.0])
    table = builder.build()[apl_key("A", "H")]
    assert table.prob.sum() == pytest.approx(1.0)
    assert table.dense().sum() == pytest.approx(1.0)
    assert table.n_observations == 5


def test_sampling_follows_the_distribution_and_stays_in_range():
    counts = np.zeros((N_BINS, N_BINS))
    counts[angle_to_bin(-60.0), angle_to_bin(-45.0)] = 900  # alpha region
    counts[angle_to_bin(-120.0), angle_to_bin(130.0)] = 100  # beta region
    table = APL.from_counts(counts)

    rng = np.random.default_rng(20151204)
    draws = table.sample(rng, size=20_000)
    assert draws.shape == (20_000, 2)
    assert draws.min() >= -180.0
    assert draws.max() <= 180.0

    near_alpha = np.mean((np.abs(draws[:, 0] + 60) <= 2) & (np.abs(draws[:, 1] + 45) <= 2))
    near_beta = np.mean((np.abs(draws[:, 0] + 120) <= 2) & (np.abs(draws[:, 1] - 130) <= 2))
    assert near_alpha == pytest.approx(0.9, abs=0.02)
    assert near_beta == pytest.approx(0.1, abs=0.02)


def test_sampling_is_reproducible_for_a_given_seed():
    counts = np.zeros((N_BINS, N_BINS))
    counts[angle_to_bin(-60.0), angle_to_bin(-45.0)] = 10
    counts[angle_to_bin(60.0), angle_to_bin(45.0)] = 10
    table = APL.from_counts(counts)
    first = table.sample(np.random.default_rng(7), size=50)
    second = table.sample(np.random.default_rng(7), size=50)
    assert np.array_equal(first, second)


def table_with(n_observations: int) -> APL:
    """A one-cell table carrying a chosen observation count, for fallback-chain tests."""
    counts = np.zeros((N_BINS, N_BINS))
    counts[angle_to_bin(-60.0), angle_to_bin(-45.0)] = 1
    return APL.from_counts(counts, n_observations=n_observations)


def test_lookup_prefers_the_most_specific_key_with_enough_observations():
    triplet = context_key("A", "H", "L", "H", "K", "H")
    tables = {
        apl_key("L", "H"): table_with(10_000),
        left_key("A", "H", "L", "H"): table_with(500),
        triplet: table_with(80),
    }
    library = APLLibrary(tables, min_observations=50)
    key, _ = library.lookup("ALK", "HHH", 1)
    assert key == triplet

    # Below the threshold the triplet is skipped and the pair context is used instead.
    sparse = APLLibrary({**tables, triplet: table_with(3)}, min_observations=50)
    key, _ = sparse.lookup("ALK", "HHH", 1)
    assert key == left_key("A", "H", "L", "H")


def test_lookup_falls_back_to_the_residue_table_at_chain_ends():
    tables = {apl_key("A", "C"): table_with(10_000)}
    library = APLLibrary(tables, min_observations=50)
    assert library.lookup("ALK", "CHH", 0)[0] == apl_key("A", "C")


def test_lookup_reports_what_it_tried_when_nothing_matches():
    library = APLLibrary({}, min_observations=50)
    with pytest.raises(KeyError, match="no APL for residue"):
        library.lookup("ALK", "HHH", 1)


def test_a_subset_answers_every_lookup_the_full_library_would(library):
    # The subset is only a memory saving: it must consult exactly the same tables.
    sequence, secondary = "ACDEFG", "CHHHEC"
    small = library.subset(sequence, secondary)
    assert len(small.tables) < len(library.tables)
    for index in range(len(sequence)):
        for seed in range(8):
            rng_full = np.random.default_rng(seed)
            rng_small = np.random.default_rng(seed)
            key_full, table_full = library.lookup(sequence, secondary, index, rng_full)
            key_small, table_small = small.lookup(sequence, secondary, index, rng_small)
            assert key_full == key_small
            assert table_full is table_small


def test_keys_for_covers_every_candidate_whatever_the_coin_says(library):
    sequence, secondary = "ACDEFG", "CHHHEC"
    reachable = library.keys_for(sequence, secondary)
    for index in range(len(sequence)):
        for seed in range(16):
            rng = np.random.default_rng(seed)
            for key in library.candidates(sequence, secondary, index, rng):
                assert key in reachable
