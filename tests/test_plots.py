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
