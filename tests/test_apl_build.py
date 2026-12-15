from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.apl import APLBuilder, apl_key, context_key, left_key, right_key
from memetic_psp.apl_build import accumulate, load, save


def test_accumulate_feeds_every_key_a_residue_contributes_to():
    builder = APLBuilder()
    phi = np.array([np.nan, -60.0, -62.0, -120.0])
    psi = np.array([140.0, -45.0, -44.0, np.nan])
    accumulate(builder, "ALKG", "CHHC", phi, psi)

    # Interior residues with finite angles feed the residue table and all three context tables.
    assert builder.count(apl_key("L", "H")) == 1
    assert builder.count(context_key("A", "C", "L", "H", "K", "H")) == 1
    assert builder.count(left_key("A", "C", "L", "H")) == 1
    assert builder.count(right_key("L", "H", "K", "H")) == 1
    # Residues with a missing angle contribute nothing at all.
    assert builder.count(apl_key("A", "C")) == 0
    assert builder.count(apl_key("G", "C")) == 0
    # Chain-terminal residues never feed context tables.
    assert builder.count(left_key("K", "H", "G", "C")) == 0


def test_accumulate_can_skip_context_tables():
    builder = APLBuilder()
    accumulate(
        builder,
        "ALK",
        "HHH",
        np.array([-60.0, -61.0, -62.0]),
        np.array([-45.0, -46.0, -47.0]),
        with_context=False,
    )
    assert builder.count(apl_key("L", "H")) == 1
    assert context_key("A", "H", "L", "H", "K", "H") not in builder.observations


def test_builder_reports_its_progress_counters():
    # build_from_ids logs these while running; a rename here broke a long build once.
    builder = APLBuilder()
    assert (builder.n_keys, builder.n_observations) == (0, 0)
    builder.add_one(apl_key("A", "H"), -60.0, -45.0)
    builder.add_one(apl_key("A", "H"), -61.0, -46.0)
    builder.add_one(apl_key("V", "E"), -120.0, 130.0)
    assert builder.n_keys == 2
    assert builder.n_observations == 3


def test_min_observations_filters_sparse_keys():
    builder = APLBuilder()
    for _ in range(3):
        builder.add_one(apl_key("A", "H"), -60.0, -45.0)
    builder.add_one(apl_key("W", "B"), 60.0, 45.0)
    tables = builder.build(min_observations=2)
    assert set(tables) == {apl_key("A", "H")}


def test_tables_survive_a_save_load_round_trip(tmp_path):
    builder = APLBuilder()
    rng = np.random.default_rng(3)
    builder.add(apl_key("A", "H"), rng.normal(-60, 5, 400), rng.normal(-45, 5, 400))
    builder.add(apl_key("V", "E"), rng.normal(-120, 8, 200), rng.normal(130, 8, 200))
    original = builder.build()

    path = tmp_path / "apl.npz"
    save(original, path)
    restored = load(path)

    assert set(restored) == set(original)
    for key, table in original.items():
        assert restored[key].n_observations == table.n_observations
        assert np.array_equal(restored[key].cells, table.cells)
        # float32 on disk, so compare with a tolerance rather than exactly.
        assert restored[key].prob == pytest.approx(table.prob, rel=1e-6)
        assert restored[key].prob.sum() == pytest.approx(1.0, abs=1e-6)

    # A restored table samples the same region as the original.
    draws = restored[apl_key("A", "H")].sample(np.random.default_rng(1), size=500)
    assert np.median(draws[:, 0]) == pytest.approx(-60.0, abs=3.0)
    assert np.median(draws[:, 1]) == pytest.approx(-45.0, abs=3.0)


def test_saving_an_empty_library_round_trips(tmp_path):
    path = tmp_path / "empty.npz"
    save({}, path)
    assert load(path) == {}
