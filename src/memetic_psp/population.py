"""Agents, pockets and the hierarchical population, following thesis chapter 3.

An agent holds one ``current`` solution that the operators modify and a bounded set of ``pockets``
that remember the best solutions it has found. Agents are arranged in a ternary tree: each leader
has three supporters, and the best solutions propagate upward, so the root holds the best solution
in the population.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .conformation import Conformation, distance

N_POCKETS = 5
N_SUPPORTERS = 3
N_AGENTS = 13


@dataclass
class Topology:
    """The leader/supporter relationships of a k-ary tree of agents."""

    n_agents: int = N_AGENTS
    n_supporters: int = N_SUPPORTERS

    def supporters(self, agent_id: int) -> list[int]:
        first = agent_id * self.n_supporters + 1
        return [i for i in range(first, first + self.n_supporters) if i < self.n_agents]

    def leader(self, agent_id: int) -> int | None:
        if agent_id == 0:
            return None
        return (agent_id - 1) // self.n_supporters

    def leaders(self) -> list[int]:
        """Agents that have at least one supporter, deepest first.

        Chapter 3: pocket propagation runs on the lower subpopulations before the upper one, so
        an improvement can travel more than one level in a single generation.
        """
        return sorted(
            (i for i in range(self.n_agents) if self.supporters(i)),
            key=self.depth,
            reverse=True,
        )

    def depth(self, agent_id: int) -> int:
        depth = 0
        while (parent := self.leader(agent_id)) is not None:
            agent_id = parent
            depth += 1
        return depth


@dataclass
class Agent:
    """One agent: a current solution and up to ``n_pockets`` remembered solutions."""

    id: int
    n_pockets: int = N_POCKETS
    current: Conformation | None = None
    pockets: list[Conformation] = field(default_factory=list)
    restarts: int = 0

    @property
    def best(self) -> Conformation | None:
        """The lowest-energy pocket, or None when no solution has been stored yet."""
        return self.pockets[0] if self.pockets else None

    def is_full(self) -> bool:
        return len(self.pockets) >= self.n_pockets

    def sort_pockets(self) -> None:
        self.pockets.sort(key=lambda c: c.require_energy())

    def update(self, solution: Conformation, diversity_threshold: float) -> bool:
        """Try to store ``solution``, applying the four insertion rules of chapter 3.

        With pockets sorted best-first and d the mean per-residue backbone distance:

        1. not full and d(S, P_j) >= threshold for all j  -> store in a free slot
        2. not full, some d(S, P_j) < threshold, E(S) < E(best)  -> replace the nearest pocket
        3. full and E(S) < E(best)                        -> replace the nearest pocket
        4. full, all d >= threshold, E(S) < E(worst)      -> replace the worst pocket

        Returns whether the pockets changed. The 2015 code used a single ad-hoc loop with a
        threshold of ``6 * len(sequence)`` degrees instead, which for a 20-residue protein is 120
        degrees of mean per-residue distance and therefore almost never satisfied; these rules are
        the ones the thesis specifies.
        """
        energy = solution.require_energy()
        if not self.pockets:
            self.pockets.append(solution.copy())
            return True

        distances = np.array([distance(solution, pocket) for pocket in self.pockets])
        nearest = int(np.argmin(distances))
        all_diverse = bool(np.all(distances >= diversity_threshold))
        best_energy = self.pockets[0].require_energy()
        worst_energy = self.pockets[-1].require_energy()

        if not self.is_full():
            if all_diverse:
                self.pockets.append(solution.copy())  # rule 1
            elif energy < best_energy:
                self.pockets[nearest] = solution.copy()  # rule 2
            else:
                return False
        elif energy < best_energy:
            self.pockets[nearest] = solution.copy()  # rule 3
        elif all_diverse and energy < worst_energy:
            self.pockets[-1] = solution.copy()  # rule 4
        else:
            return False

        self.sort_pockets()
        return True

    def restart(self, new_current: Conformation) -> None:
        """Keep only the best pocket and start again (chapter 3, algorithm 'Reinicio')."""
        self.pockets = self.pockets[:1]
        self.current = new_current
        self.restarts += 1


@dataclass
class Population:
    """The whole population, with pocket updating and upward propagation."""

    agents: list[Agent]
    topology: Topology = field(default_factory=Topology)

    @classmethod
    def create(
        cls,
        n_agents: int = N_AGENTS,
        n_pockets: int = N_POCKETS,
        n_supporters: int = N_SUPPORTERS,
    ) -> Population:
        return cls(
            agents=[Agent(id=i, n_pockets=n_pockets) for i in range(n_agents)],
            topology=Topology(n_agents=n_agents, n_supporters=n_supporters),
        )

    def __len__(self) -> int:
        return len(self.agents)

    def __getitem__(self, index: int) -> Agent:
        return self.agents[index]

    @property
    def best(self) -> Conformation | None:
        """The best solution anywhere in the population."""
        stored = [agent.best for agent in self.agents if agent.best is not None]
        return min(stored, key=lambda c: c.require_energy()) if stored else None

    def store_currents(self, diversity_threshold: float) -> int:
        """First update step: every agent tries to store its current solution."""
        return sum(
            agent.update(agent.current, diversity_threshold)
            for agent in self.agents
            if agent.current is not None and agent.current.is_evaluated()
        )

    def propagate(self) -> int:
        """Second update step: swap a supporter's best pocket up when it beats its leader's.

        Runs on the deepest subpopulations first, so a good solution can rise several levels in
        one generation, which is what makes the root hold the population's best solution.
        """
        swaps = 0
        for leader_id in self.topology.leaders():
            leader = self.agents[leader_id]
            if leader.best is None:
                continue
            candidates: list[tuple[Agent, int]] = []
            for supporter_id in self.topology.supporters(leader_id):
                supporter = self.agents[supporter_id]
                candidates.extend((supporter, i) for i in range(len(supporter.pockets)))
            if not candidates:
                continue

            supporter, index = min(
                candidates, key=lambda pair: pair[0].pockets[pair[1]].require_energy()
            )
            if supporter.pockets[index].require_energy() < leader.best.require_energy():
                supporter.pockets[index], leader.pockets[0] = (
                    leader.pockets[0],
                    supporter.pockets[index],
                )
                leader.sort_pockets()
                supporter.sort_pockets()
                swaps += 1
        return swaps

    def update(self, diversity_threshold: float) -> tuple[int, int]:
        """Run both update steps (chapter 3, algorithm 'Actualizacion de la poblacion')."""
        stored = self.store_currents(diversity_threshold)
        swapped = self.propagate()
        return stored, swapped
