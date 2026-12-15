"""The figures must come out of the data, and stay readable without colour."""

from __future__ import annotations

import json

import numpy as np
import pytest

from memetic_psp.apl import APL, angle_to_bin, to_flat
from memetic_psp.plots import (
    DARK,
    LIGHT,
    SEQUENTIAL,
    compare,
    comparison_table,
    convergence,
    generations_table,
    ramachandran,
    read_generations,
)

pytest.importorskip("matplotlib", reason="needs the analysis extra")


def an_apl() -> APL:
    phi = angle_to_bin(np.array([-60.0, -62.0, 60.0]))
    psi = angle_to_bin(np.array([-45.0, -47.0, 45.0]))
    cells = to_flat(phi, psi)
    counts = np.array([80, 40, 5])
    return APL.from_sparse_counts(cells, counts)


def some_records() -> list[dict]:
    return [
        {
            "generation": g,
            "best_energy": 1000.0 / g,
            "mean_pocket_energy": 50_000.0 / g,
            "jump_radius": 90.0 * 0.85**g,
            "evaluations": 1000 * g,
            "restarts": 0,
            "seconds": 1.0 * g,
        }
        for g in range(1, 31)
    ]


def test_a_histogram_is_written(tmp_path):
    out = ramachandran(an_apl(), "1:AH", tmp_path / "rama.png")
    assert out.exists() and out.stat().st_size > 1000


def test_a_convergence_figure_is_written_in_both_modes(tmp_path):
    for dark in (False, True):
        out = convergence(some_records(), tmp_path / f"c{dark}.png", dark=dark)
        assert out.exists() and out.stat().st_size > 1000


def test_the_sequential_ramp_darkens_monotonically():
    # A magnitude ramp has to be ordered by lightness, or it stops encoding magnitude.
    luminance = []
    for hex_colour in SEQUENTIAL:
        rgb = np.array([int(hex_colour[i : i + 2], 16) / 255 for i in (1, 3, 5)])
        linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
        luminance.append(float(linear @ (0.2126, 0.7152, 0.0722)))
    assert luminance == sorted(luminance, reverse=True)


def test_light_and_dark_are_separate_palettes_not_an_inversion():
    assert LIGHT["series"] != DARK["series"]
    assert LIGHT["surface"] != DARK["surface"]


def test_the_table_view_carries_the_same_numbers(tmp_path):
    records = some_records()
    table = generations_table(records, every=10)
    assert table.splitlines()[0].startswith("generation,")
    # Readers who cannot use the figure still get the last generation.
    assert str(records[-1]["generation"]) in table


def test_generations_are_read_back_from_a_log(tmp_path):
    path = tmp_path / "generations.jsonl"
    path.write_text("\n".join(json.dumps(r) for r in some_records()) + "\n")
    assert len(read_generations(path)) == 30


def test_a_comparison_overlays_several_runs(tmp_path):
    runs = [(f"f={f}", some_records()) for f in (0.22, 0.85, 0.92)]
    out = compare(runs, tmp_path / "compare.png")
    assert out.exists() and out.stat().st_size > 1000


def test_a_comparison_refuses_to_cycle_hues(tmp_path):
    # A ninth series must not become a generated colour; here the limit is three.
    runs = [(f"f={i}", some_records()) for i in range(len(LIGHT["series"]) + 1)]
    with pytest.raises(ValueError, match="never cycled"):
        compare(runs, tmp_path / "too-many.png")


def test_the_comparison_table_names_what_was_varied():
    summaries = [
        {
            "target": {"name": "1L2Y"},
            "result": {
                "best_energy": -120.5,
                "rmsd_ca_angstrom": 3.4,
                "generations": 57,
                "evaluations": 2_500_000,
            },
            "config": {"params": {"jump_factor": 0.85}},
        }
    ]
    table = comparison_table(summaries)
    assert "jump_factor" in table.splitlines()[0]
    assert "0.85" in table.splitlines()[1]
    assert "3.40" in table.splitlines()[1]


def test_a_funnel_scan_reports_its_rank_correlation():
    from memetic_psp.landscape import FunnelScan

    # A perfect funnel: energy rises monotonically with distance from the native structure.
    rmsd = np.linspace(1.0, 9.0, 40)
    scan = FunnelScan(rmsd=rmsd, energy=rmsd * 10.0, minimised=True)
    assert scan.correlation() == pytest.approx(1.0, abs=1e-9)

    # A landscape that tells the search nothing has no correlation either way.
    flat = FunnelScan(rmsd=rmsd, energy=np.zeros_like(rmsd) + 5.0, minimised=True)
    assert np.isnan(flat.correlation()) or abs(flat.correlation()) < 1e-9


def test_funnel_and_slice_figures_are_written(tmp_path):
    from memetic_psp.landscape import FunnelScan, Slice
    from memetic_psp.plots import energy_slice, funnel

    rng = np.random.default_rng(0)
    scan = FunnelScan(rmsd=rng.uniform(2, 9, 60), energy=rng.normal(-570, 10, 60), minimised=True)
    assert funnel(scan, tmp_path / "f.png", log=False).exists()
    assert funnel(scan, tmp_path / "flog.png").exists()

    grid = np.arange(-180.0, 180.0, 30.0)
    values = rng.normal(100, 10, (grid.size, grid.size))
    sl = Slice(residue=3, phi=grid, psi=grid, energy=values, reference=120.0)
    assert energy_slice(sl, tmp_path / "s.png", apl_mode=(-60.0, -45.0)).exists()
    # The slice knows where its own lowest point is, which the figure marks.
    phi, psi, best = sl.minimum
    assert best == values.min()
    assert phi in grid and psi in grid


def test_discrimination_rewards_a_scorer_that_tracks_distance():
    from memetic_psp.benchmark import DecoySet, discriminate
    from memetic_psp.protein import Target

    rng = np.random.default_rng(5)
    count = 60
    rmsd = np.concatenate([rng.uniform(2, 9, count - 1), [0.0]])
    angles = np.zeros((count, 4, 6))
    decoys = DecoySet(
        target=Target("t", "AAAA", "CCCC"),
        angles=angles,
        rmsd=rmsd,
        native_index=count - 1,
    )

    # A perfect scorer: energy is distance. A blind one: the same number for everything.
    sequence = iter(rmsd)

    def perfect_scorer(_conformation):
        return next(sequence)

    perfect = discriminate(decoys, perfect_scorer, "perfect")
    assert perfect.correlation == pytest.approx(1.0, abs=1e-9)
    assert perfect.native_rank == 1
    assert perfect.enrichment == pytest.approx(1.0)

    blind = discriminate(decoys, lambda c: 1.0, "blind")
    assert np.isnan(blind.correlation)
    # A scorer that says nothing must not come out looking like a good one.
    assert blind.enrichment < 1.0


def test_a_decoy_set_survives_a_round_trip(tmp_path):
    from memetic_psp.benchmark import DecoySet
    from memetic_psp.protein import Target

    decoys = DecoySet(
        target=Target("1ABC", "ACDE", "CHHC"),
        angles=np.arange(2 * 4 * 6, dtype=float).reshape(2, 4, 6),
        rmsd=np.array([3.0, 0.0]),
        native_index=1,
    )
    restored = DecoySet.load(decoys.save(tmp_path / "d.npz"))
    assert restored.target == decoys.target
    assert np.array_equal(restored.angles, decoys.angles)
    assert restored.native_index == 1
