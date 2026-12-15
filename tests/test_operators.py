from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.conformation import BACKBONE, PHI, PSI, Conformation, circular_distance, distance
from memetic_psp.energy import MockEnergy
from memetic_psp.energy.base import evaluate
from memetic_psp.operators import (
    SearchParams,
    crossover,
    initial_conformation,
    local_search,
    mutate,
)


def test_circular_distance_wraps_at_the_map_border():
    # 179 and -179 are 2 degrees apart, not 358.
    assert circular_distance(179.0, -179.0) == pytest.approx(2.0)
    assert circular_distance(-180.0, 180.0) == pytest.approx(0.0)
    assert circular_distance(0.0, 180.0) == pytest.approx(180.0)


def test_distance_is_zero_for_identical_conformations_and_symmetric(rng):
    a = Conformation(angles=np.zeros((10, 6)))
    a.angles[:, BACKBONE] = rng.uniform(-180, 180, size=(10, 2))
    b = a.copy()
    assert distance(a, b) == pytest.approx(0.0)
    b.angles[3, PHI] += 30.0
    assert distance(a, b) == pytest.approx(distance(b, a))
    assert distance(a, b) == pytest.approx(3.0)  # 30 degrees spread over 10 residues


def test_initial_conformation_samples_every_residue_from_its_state(library, target, rng):
    conformation = initial_conformation(library, target, rng)
    assert len(conformation) == len(target)
    assert np.all(np.abs(conformation.phi) <= 180.0)
    assert np.all(np.abs(conformation.psi) <= 180.0)
    # Helical residues must land near the alpha region the library puts them in.
    helical = [i for i, ss in enumerate(target.secondary) if ss == "H"]
    assert np.median(conformation.phi[helical]) == pytest.approx(-60.0, abs=40.0)


def test_initialization_is_reproducible_and_seed_dependent(library, target):
    first = initial_conformation(library, target, np.random.default_rng(1))
    again = initial_conformation(library, target, np.random.default_rng(1))
    other = initial_conformation(library, target, np.random.default_rng(2))
    # equal_nan, because unset torsions (the side chains here) are NaN by design.
    assert np.array_equal(first.angles, again.angles, equal_nan=True)
    assert not np.array_equal(first.angles, other.angles, equal_nan=True)


def test_crossover_takes_whole_residues_from_one_parent_or_the_other(rng):
    parent_a = Conformation(angles=np.full((20, 6), 1.0))
    parent_b = Conformation(angles=np.full((20, 6), 2.0))
    child = crossover(parent_a, parent_b, rng, SearchParams(crossover_prob=0.5))

    # Every residue is entirely from A or entirely from B; no blending.
    for row in child.angles:
        assert len(set(row.tolist())) == 1
        assert row[0] in (1.0, 2.0)
    taken_from_a = np.mean(child.angles[:, 0] == 1.0)
    assert 0.1 < taken_from_a < 0.9  # both parents contributed


def test_crossover_probability_controls_the_mix(rng):
    parent_a = Conformation(angles=np.full((400, 6), 1.0))
    parent_b = Conformation(angles=np.full((400, 6), 2.0))
    child = crossover(parent_a, parent_b, rng, SearchParams(crossover_prob=0.25))
    assert np.mean(child.angles[:, 0] == 1.0) == pytest.approx(0.25, abs=0.06)


def test_crossover_rejects_mismatched_parents(rng):
    with pytest.raises(ValueError, match="length mismatch"):
        crossover(Conformation.empty(5), Conformation.empty(6), rng, SearchParams())


def test_mutation_perturbs_only_the_backbone_and_only_sometimes(rng):
    conformation = Conformation(angles=np.zeros((500, 6)))
    mutate(conformation, rng, SearchParams(mutation_prob=0.05, mutation_range=0.5))

    changed = np.flatnonzero(np.any(conformation.angles[:, BACKBONE] != 0.0, axis=1))
    assert 10 < changed.size < 50  # about 5% of 500
    assert np.all(np.abs(conformation.angles[:, BACKBONE]) <= 0.5)
    assert np.all(conformation.chi == 0.0)  # side chains untouched


def test_mutation_invalidates_the_cached_energy(rng):
    conformation = Conformation(angles=np.zeros((20, 6)), energy=-5.0)
    mutate(conformation, rng, SearchParams(mutation_prob=1.0, mutation_range=5.0))
    assert conformation.energy is None


def test_annealing_step_count_follows_the_cooling_schedule():
    # T(t) = T0 * alpha^t, stopping below the floor.
    params = SearchParams(temperature=2000.0, cooling_factor=0.9, temperature_floor=0.1)
    steps = params.annealing_steps()
    assert 2000.0 * 0.9 ** (steps - 1) >= 0.1
    assert 2000.0 * 0.9**steps < 0.1


def test_local_search_lowers_the_energy(library, target, rng):
    energy, _hidden = MockEnergy.random_target(len(target), np.random.default_rng(5))
    params = SearchParams(temperature=50.0, cooling_factor=0.6)
    conformation = initial_conformation(library, target, rng, energy)
    before = conformation.require_energy()

    local_search(conformation, library, target, energy, rng, params, jump_radius=90.0)

    assert conformation.require_energy() < before
    # The cached energy must agree with a fresh evaluation, or annealing acceptance is meaningless.
    assert conformation.require_energy() == pytest.approx(energy(conformation))


def test_local_search_confines_angles_to_their_starting_cell_when_jumps_are_off(
    library, target, rng
):
    energy, _hidden = MockEnergy.random_target(len(target), np.random.default_rng(6))
    conformation = initial_conformation(library, target, rng, energy)
    before = conformation.angles.copy()

    local_search(
        conformation,
        library,
        target,
        energy,
        rng,
        SearchParams(jump_prob=0.0, temperature=10.0, cooling_factor=0.5),
        jump_radius=0.0,
    )

    # Chapter 3: neighbours are searched without leaving the one-degree cell of the start angle.
    for column in BACKBONE:
        moved = np.abs(conformation.angles[:, column] - before[:, column])
        assert np.all(moved < 1.0)


def test_mock_energy_is_deterministic_and_minimal_at_its_target():
    energy, hidden = MockEnergy.random_target(15, np.random.default_rng(11))
    assert energy(hidden) == energy(hidden)

    rng = np.random.default_rng(12)
    worse = hidden.copy()
    worse.angles[:, PHI] += rng.uniform(20, 60, size=15)
    worse.angles[:, PSI] += rng.uniform(20, 60, size=15)
    assert energy(hidden) < energy(worse)


def test_energy_evaluation_is_cached(rng):
    energy, hidden = MockEnergy.random_target(10, np.random.default_rng(13))
    conformation = hidden.copy()
    first = evaluate(energy, conformation)
    count = energy.report.evaluations
    second = evaluate(energy, conformation)
    assert first == second
    assert energy.report.evaluations == count  # no re-evaluation


def test_gradient_refinement_needs_a_gradient(library, target, rng):
    from memetic_psp.conformation import Conformation
    from memetic_psp.energy.mock import MockEnergy
    from memetic_psp.operators import SearchParams, gradient_local_search, initial_conformation

    pytest.importorskip("scipy", reason="needs the openmm extra")
    energy = MockEnergy(Conformation.empty(len(target)))
    conformation = initial_conformation(library, target, rng, energy)
    # The surrogate has no forces. The refusal should name the backend and the capability, so
    # the reader learns which flag to drop rather than meeting an AttributeError.
    with pytest.raises(TypeError, match="MockEnergy does not support SupportsGradient"):
        gradient_local_search(
            conformation, library, target, energy, rng, SearchParams(), jump_radius=1.0
        )
