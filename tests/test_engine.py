from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.energy import MockEnergy
from memetic_psp.engine import MemeticSearch, RunConfig
from memetic_psp.operators import SearchParams

FAST = SearchParams(temperature=20.0, cooling_factor=0.5, local_search_prob=0.9)


class FlatEnergy:
    """Scores every conformation the same, so no generation can ever improve.

    A restart needs a stall, and a stall is awkward to arrange with a real surrogate: how often
    the search finds an improvement depends on the operators' own parameters, so a test tuned to
    one set of them breaks when another is corrected. Scoring everything equally makes the stall
    certain and leaves the test about the restart alone.
    """

    units = "arbitrary"

    def __init__(self) -> None:
        from memetic_psp.energy import EnergyReport

        self.report = EnergyReport()

    def __call__(self, conformation) -> float:
        self.report.evaluations += 1
        conformation.energy = 1.0
        return 1.0


def make_search(library, target, *, seed: int = 0, **config: object) -> MemeticSearch:
    """A small, quick search over the surrogate energy."""
    energy, _hidden = MockEnergy.random_target(len(target), np.random.default_rng(99))
    if config.pop("flat_energy", False):
        energy = FlatEnergy()
    defaults: dict[str, object] = {
        "params": FAST,
        "n_agents": 4,
        "n_pockets": 3,
        "seed": seed,
        "max_generations": 6,
    }
    defaults.update(config)
    return MemeticSearch(target, library, energy, RunConfig(**defaults))  # type: ignore[arg-type]


def test_initialization_fills_every_agent(library, target):
    search = make_search(library, target)
    search.initialize()
    assert all(agent.current is not None for agent in search.population.agents)
    assert all(agent.current.is_evaluated() for agent in search.population.agents)
    assert all(agent.pockets for agent in search.population.agents)
    assert search.population.best is not None


def test_a_run_improves_on_the_initial_population(library, target):
    search = make_search(library, target, max_generations=8)
    search.initialize()
    start = search.population.best.require_energy()

    best = search.run()

    assert best is not None
    assert best.require_energy() < start
    assert search.history[-1].best_energy == pytest.approx(best.require_energy())


def test_the_best_energy_never_increases(library, target):
    search = make_search(library, target, max_generations=10)
    search.run()
    energies = [record.best_energy for record in search.history]
    assert energies == sorted(energies, reverse=True) or all(
        later <= earlier + 1e-9 for earlier, later in zip(energies, energies[1:], strict=False)
    )


def test_the_root_holds_the_population_best(library, target):
    search = make_search(library, target, max_generations=6)
    search.run()
    root_best = search.population[0].best
    overall = search.population.best
    assert root_best is not None and overall is not None
    assert root_best.require_energy() == pytest.approx(overall.require_energy())


def test_runs_are_reproducible_for_a_given_seed(library, target):
    first = make_search(library, target, seed=7)
    second = make_search(library, target, seed=7)
    third = make_search(library, target, seed=8)

    a = first.run()
    b = second.run()
    c = third.run()

    assert a is not None and b is not None and c is not None
    assert np.array_equal(a.angles, b.angles, equal_nan=True)
    assert a.require_energy() == b.require_energy()
    assert not np.array_equal(a.angles, c.angles, equal_nan=True)


def test_generation_records_track_the_run(library, target):
    search = make_search(library, target, max_generations=5)
    search.run()

    assert [r.generation for r in search.history] == [1, 2, 3, 4, 5]
    # The jump radius shrinks every generation, so late jumps are local.
    radii = [r.jump_radius for r in search.history]
    assert radii == sorted(radii, reverse=True)
    assert search.history[-1].evaluations > search.history[0].evaluations
    assert all(r.elapsed >= 0 for r in search.history)


def test_a_generation_budget_stops_the_run(library, target):
    search = make_search(library, target, max_generations=3)
    search.run()
    assert search.generation == 3


def test_an_evaluation_budget_stops_the_run(library, target):
    search = make_search(library, target, max_generations=None, max_evaluations=2_000)
    search.run()
    assert search.energy.report.evaluations >= 2_000
    assert search.generation < 100


def test_a_run_without_any_budget_is_refused(library, target):
    search = make_search(library, target, max_generations=None)
    with pytest.raises(ValueError, match="needs max_generations"):
        search.run()


def test_restart_triggers_when_the_population_stops_improving(library, target):
    # A patience of one generation forces restarts as soon as a generation fails to improve.
    params = SearchParams(
        temperature=5.0,
        cooling_factor=0.4,
        local_search_prob=0.1,
        jump_prob=0.0,
        generations_without_improvement=1,
    )
    search = make_search(library, target, params=params, max_generations=12)
    search.run()

    assert search.restarts >= 1
    assert search.history[-1].restarts == search.restarts
    # A restart keeps each agent's best pocket, so the best energy must not get worse.
    energies = [r.best_energy for r in search.history]
    assert all(
        later <= earlier + 1e-9 for earlier, later in zip(energies, energies[1:], strict=False)
    )


def test_the_jump_radius_resets_after_a_restart(library, target):
    # Mutation is pinned off and the patience raised so this turns on the restart alone. With the
    # thesis's MUT_PROB of 0.5 this population improves every generation and never stalls, and
    # with a patience of 1 the restart lands on generation 2, where the reset radius decays
    # straight back to generation 1's value and the reset cannot be seen.
    params = SearchParams(
        temperature=5.0,
        cooling_factor=0.4,
        local_search_prob=0.1,
        jump_prob=0.0,
        generations_without_improvement=4,
    )
    search = make_search(library, target, params=params, max_generations=12, flat_energy=True)
    search.run()

    restarted_at = [
        i for i, r in enumerate(search.history) if i and r.restarts > search.history[i - 1].restarts
    ]
    assert restarted_at
    # After a restart the radius is back near its initial value, not its decayed one.
    index = restarted_at[0]
    assert search.history[index].jump_radius > search.history[index - 1].jump_radius


def test_on_generation_callback_sees_every_generation(library, target):
    seen: list[int] = []
    search = make_search(library, target, max_generations=4)
    search.run(on_generation=lambda record: seen.append(record.generation))
    assert seen == [1, 2, 3, 4]


def test_iterate_yields_records_lazily(library, target):
    search = make_search(library, target, max_generations=50)
    records = []
    for record in search.iterate():
        records.append(record)
        if len(records) == 3:
            break
    assert len(records) == 3
    assert search.generation == 3
