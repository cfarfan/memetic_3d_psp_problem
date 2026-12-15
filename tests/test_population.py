from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.conformation import PHI, Conformation
from memetic_psp.population import Agent, Population, Topology


def solution(energy: float, offset: float = 0.0, length: int = 20) -> Conformation:
    """A conformation with a chosen energy, displaced from the origin by ``offset`` degrees.

    Two solutions built with offsets differing by d have a mean per-residue backbone distance of d.
    """
    angles = np.zeros((length, 6))
    angles[:, PHI] = offset
    return Conformation(angles=angles, energy=energy)


class TestTopology:
    def test_the_thesis_ternary_tree_of_13_agents(self):
        topology = Topology(n_agents=13, n_supporters=3)
        assert topology.supporters(0) == [1, 2, 3]
        assert topology.supporters(1) == [4, 5, 6]
        assert topology.supporters(3) == [10, 11, 12]
        assert topology.supporters(4) == []  # leaves
        assert topology.leader(0) is None
        assert [topology.leader(i) for i in (1, 2, 3)] == [0, 0, 0]
        assert [topology.leader(i) for i in (10, 11, 12)] == [3, 3, 3]

    def test_every_agent_except_the_root_has_exactly_one_leader(self):
        topology = Topology(n_agents=13, n_supporters=3)
        for agent_id in range(1, 13):
            leader = topology.leader(agent_id)
            assert leader is not None
            assert agent_id in topology.supporters(leader)

    def test_leaders_are_returned_deepest_first_so_solutions_can_rise_several_levels(self):
        topology = Topology(n_agents=13, n_supporters=3)
        leaders = topology.leaders()
        assert set(leaders) == {0, 1, 2, 3}
        assert leaders[-1] == 0  # the root is updated last
        assert [topology.depth(i) for i in leaders] == sorted(
            (topology.depth(i) for i in leaders), reverse=True
        )

    def test_topology_adapts_to_other_sizes(self):
        binary = Topology(n_agents=7, n_supporters=2)
        assert binary.supporters(0) == [1, 2]
        assert binary.supporters(2) == [5, 6]
        assert binary.leader(6) == 2


class TestPocketRules:
    """The four insertion rules of thesis chapter 3, 'Actualizacion de pockets'."""

    def test_rule_1_stores_a_diverse_solution_in_a_free_slot(self):
        agent = Agent(id=0, n_pockets=5)
        assert agent.update(solution(-10.0, offset=0.0), diversity_threshold=10.0)
        # Far from the stored one and the agent is not full: stored even though it is worse.
        assert agent.update(solution(-5.0, offset=50.0), diversity_threshold=10.0)
        assert len(agent.pockets) == 2
        assert [p.energy for p in agent.pockets] == [-10.0, -5.0]  # kept best-first

    def test_rule_2_replaces_the_nearest_pocket_when_not_full_and_better_than_the_best(self):
        agent = Agent(id=0, n_pockets=5)
        agent.update(solution(-10.0, offset=0.0), 10.0)
        agent.update(solution(-8.0, offset=100.0), 10.0)

        # Close to the first pocket (5 degrees apart) and better than the best: it takes its place.
        assert agent.update(solution(-20.0, offset=5.0), 10.0)
        assert len(agent.pockets) == 2
        assert sorted(p.energy for p in agent.pockets) == [-20.0, -8.0]

    def test_a_crowding_solution_that_is_not_better_than_the_best_is_rejected(self):
        agent = Agent(id=0, n_pockets=5)
        agent.update(solution(-10.0, offset=0.0), 10.0)
        assert not agent.update(solution(-9.0, offset=2.0), 10.0)
        assert len(agent.pockets) == 1

    def test_rule_3_replaces_the_nearest_pocket_when_full_and_better_than_the_best(self):
        agent = Agent(id=0, n_pockets=3)
        for i, offset in enumerate((0.0, 40.0, 80.0)):
            agent.update(solution(-10.0 - i, offset=offset), 10.0)
        assert agent.is_full()

        # Better than the best; it displaces whichever pocket it most resembles (offset 40).
        assert agent.update(solution(-50.0, offset=42.0), 10.0)
        offsets = sorted(float(p.angles[0, PHI]) for p in agent.pockets)
        assert offsets == [0.0, 42.0, 80.0]
        assert agent.best is not None and agent.best.energy == -50.0

    def test_rule_4_replaces_the_worst_pocket_when_full_diverse_and_better_than_the_worst(self):
        agent = Agent(id=0, n_pockets=3)
        agent.update(solution(-30.0, offset=0.0), 10.0)
        agent.update(solution(-20.0, offset=40.0), 10.0)
        agent.update(solution(-10.0, offset=80.0), 10.0)

        # Not better than the best, but diverse from all and better than the worst (-10).
        assert agent.update(solution(-15.0, offset=150.0), 10.0)
        assert [p.energy for p in agent.pockets] == [-30.0, -20.0, -15.0]

    def test_a_full_agent_rejects_a_solution_that_is_worse_than_its_worst(self):
        agent = Agent(id=0, n_pockets=2)
        agent.update(solution(-30.0, offset=0.0), 10.0)
        agent.update(solution(-20.0, offset=40.0), 10.0)
        assert not agent.update(solution(-1.0, offset=150.0), 10.0)
        assert [p.energy for p in agent.pockets] == [-30.0, -20.0]

    def test_pockets_never_exceed_their_capacity(self):
        agent = Agent(id=0, n_pockets=5)
        rng = np.random.default_rng(0)
        for _ in range(200):
            agent.update(solution(float(rng.uniform(-50, 0)), float(rng.uniform(0, 180))), 10.0)
        assert len(agent.pockets) <= 5

    def test_stored_solutions_are_copies_not_aliases(self):
        agent = Agent(id=0)
        original = solution(-10.0, offset=0.0)
        agent.update(original, 10.0)
        original.angles[0, PHI] = 123.0
        assert agent.pockets[0].angles[0, PHI] == 0.0

    def test_restart_keeps_only_the_best_pocket(self):
        agent = Agent(id=0, n_pockets=5)
        for i, offset in enumerate((0.0, 40.0, 80.0, 120.0, 160.0)):
            agent.update(solution(-10.0 - i, offset=offset), 10.0)
        assert agent.is_full()

        fresh = solution(0.0, offset=5.0)
        agent.restart(fresh)
        assert len(agent.pockets) == 1
        assert agent.pockets[0].energy == -14.0  # the best one survives
        assert agent.current is fresh
        assert agent.restarts == 1


class TestPropagation:
    def test_a_supporters_better_pocket_rises_to_its_leader(self):
        population = Population.create(n_agents=13, n_pockets=5, n_supporters=3)
        population[0].update(solution(-10.0), 10.0)
        population[4].update(solution(-99.0, offset=30.0), 10.0)  # a leaf under agent 1
        population[1].update(solution(-20.0, offset=60.0), 10.0)

        swaps = population.propagate()

        assert swaps >= 1
        # Deepest first, so -99 moves 4 -> 1 and then 1 -> 0 within one call.
        assert population[0].best is not None
        assert population[0].best.energy == -99.0
        best = population.best
        assert best is not None and best.energy == -99.0

    def test_propagation_swaps_rather_than_duplicates(self):
        population = Population.create(n_agents=4, n_pockets=5, n_supporters=3)
        population[0].update(solution(-10.0), 10.0)
        population[1].update(solution(-50.0, offset=30.0), 10.0)

        population.propagate()

        energies = sorted(p.energy for agent in population.agents for p in agent.pockets)
        assert energies == [-50.0, -10.0]  # the leader's solution went down, not away
        assert population[1].best is not None
        assert population[1].best.energy == -10.0

    def test_nothing_moves_when_the_leader_already_holds_the_best(self):
        population = Population.create(n_agents=4, n_pockets=5, n_supporters=3)
        population[0].update(solution(-99.0), 10.0)
        population[1].update(solution(-20.0, offset=30.0), 10.0)
        assert population.propagate() == 0
        assert population[0].best is not None
        assert population[0].best.energy == -99.0

    def test_update_stores_currents_then_propagates(self):
        population = Population.create(n_agents=4, n_pockets=5, n_supporters=3)
        population[0].current = solution(-10.0)
        population[2].current = solution(-77.0, offset=30.0)

        stored, swapped = population.update(diversity_threshold=10.0)

        assert stored == 2
        assert swapped == 1
        assert population[0].best is not None
        assert population[0].best.energy == -77.0

    def test_unevaluated_currents_are_not_stored(self):
        population = Population.create(n_agents=4)
        population[0].current = Conformation.empty(20)  # energy is None
        stored, _ = population.update(diversity_threshold=10.0)
        assert stored == 0
        assert population[0].pockets == []

    def test_an_empty_population_has_no_best(self):
        assert Population.create().best is None


def test_require_energy_rejects_unevaluated_conformations():
    with pytest.raises(ValueError, match="not been evaluated"):
        Conformation.empty(5).require_energy()
