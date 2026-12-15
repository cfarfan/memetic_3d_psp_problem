"""The memetic algorithm itself: thesis chapter 3, algorithm 'Algoritmo memetico final'.

One generation is:

1. crossover, upper subpopulation first, then the lower ones: every supporter's current becomes
   the recombination of its leader's best pocket with its own best pocket;
2. local search on every current, with a jump radius that shrinks each generation;
3. mutation;
4. population update: store currents in pockets, then propagate the best pockets upward;
5. restart, if the population has gone too long without improving.

This is synchronous and generational, as the thesis specifies. The 2015 PyRosetta port replaced it
with one thread per agent exchanging solutions through queues, which is a different algorithm and
was never used for published results; an asynchronous island engine belongs beside this one rather
than in place of it.
"""

from __future__ import annotations

import logging
import time
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field

import numpy as np

from .apl import APLLibrary
from .conformation import Conformation
from .energy.base import EnergyFunction
from .operators import (
    SearchParams,
    crossover,
    gradient_local_search,
    initial_conformation,
    local_search,
    mutate,
)
from .population import N_AGENTS, N_POCKETS, N_SUPPORTERS, Population
from .protein import Target

log = logging.getLogger(__name__)

# A refiner applies local search and mutation to each agent's current solution. The serial one is
# the default; a process-backed one lives in refiners.py and returns identical results.
Refiner = Callable[
    ["MemeticSearch", list[tuple[int, Conformation]]],
    "Iterable[tuple[int, Conformation]]",
]


def refine_serially(
    search: MemeticSearch, pending: list[tuple[int, Conformation]]
) -> list[tuple[int, Conformation]]:
    """Refine each agent in turn, in this process."""
    return [(agent_id, search.refine_one(agent_id, current)) for agent_id, current in pending]


@dataclass
class RunConfig:
    """Everything a run needs beyond the target, the APLs and the energy function."""

    params: SearchParams = field(default_factory=SearchParams)
    n_agents: int = N_AGENTS
    n_pockets: int = N_POCKETS
    n_supporters: int = N_SUPPORTERS
    seed: int = 0
    max_generations: int | None = None
    max_seconds: float | None = None
    max_evaluations: int | None = None


@dataclass
class GenerationRecord:
    """One generation's summary, for convergence plots and run logs."""

    generation: int
    best_energy: float
    mean_pocket_energy: float
    jump_radius: float
    evaluations: int
    elapsed: float
    restarts: int
    pockets_stored: int
    pockets_swapped: int


class MemeticSearch:
    """A seeded, restartable run of the memetic algorithm."""

    def __init__(
        self,
        target: Target,
        library: APLLibrary,
        energy: EnergyFunction,
        config: RunConfig | None = None,
        refiner: Refiner | None = None,
    ) -> None:
        self.target = target
        self.library = library
        self.energy = energy
        self.config = config or RunConfig()
        self.params = self.config.params
        self.rng = np.random.default_rng(self.config.seed)
        # Randomness is drawn per (agent, generation, purpose) rather than from one shared
        # stream, so a result does not depend on the order agents are processed in. That is what
        # lets the refinement step run in parallel and still match the serial run bit for bit.
        self._streams: dict[tuple[str, int, int], np.random.Generator] = {}
        self.population = Population.create(
            n_agents=self.config.n_agents,
            n_pockets=self.config.n_pockets,
            n_supporters=self.config.n_supporters,
        )
        self.generation = 0
        self.restarts = 0
        self.history: list[GenerationRecord] = []
        self.jump_radius = self.params.jump_radius
        self.refiner: Refiner = refiner or refine_serially
        self._generations_without_improvement = 0
        self._improvement_window = self.params.generations_without_improvement
        self._last_best: float | None = None
        self._started: float | None = None

    def stream(self, purpose: str, agent_id: int, generation: int) -> np.random.Generator:
        """A generator unique to one agent, generation and purpose, derived from the run seed."""
        key = (purpose, agent_id, generation)
        if key not in self._streams:
            seed = np.random.SeedSequence(
                [self.config.seed, agent_id, generation, sum(purpose.encode())]
            )
            self._streams[key] = np.random.default_rng(seed)
        return self._streams[key]

    # -- setup ---------------------------------------------------------------------------

    def _new_solution(self, agent_id: int = 0) -> Conformation:
        rng = self.stream("init", agent_id, self.generation)
        return initial_conformation(self.library, self.target, rng, self.energy)

    def initialize(self) -> None:
        """Seed every agent's current from the APLs and run the first population update."""
        for agent in self.population.agents:
            agent.current = self._new_solution(agent.id)
        self.population.update(self.params.diversity_threshold)
        best = self.population.best
        self._last_best = None if best is None else best.require_energy()
        self._started = time.monotonic()

    # -- one generation ------------------------------------------------------------------

    def _recombine(self) -> None:
        """Every supporter's current becomes leader's best crossed with its own best."""
        topology = self.population.topology
        for leader_id in sorted(topology.leaders(), key=topology.depth):
            leader_best = self.population[leader_id].best
            if leader_best is None:
                continue
            for supporter_id in topology.supporters(leader_id):
                supporter = self.population[supporter_id]
                own_best = supporter.best
                if own_best is None:
                    continue
                supporter.current = crossover(
                    leader_best,
                    own_best,
                    self.stream("crossover", supporter_id, self.generation),
                    self.params,
                    self.energy,
                )

        # The root has no leader, so it restarts from one of its own pockets.
        root = self.population[0]
        if root.pockets:
            rng = self.stream("root", 0, self.generation)
            choice = int(rng.integers(len(root.pockets)))
            root.current = root.pockets[choice].copy()

    def refine_one(self, agent_id: int, current: Conformation) -> Conformation:
        """Local search then mutation for one agent. Independent of every other agent."""
        reset = getattr(self.energy, "reset_cache", None)
        if reset is not None:
            reset()
            # The stored energy came from the drifted coordinates the reset just discarded, so it
            # must be recomputed from the rebuilt ones. A worker process starts from exactly this
            # state, which is what keeps serial and parallel runs identical.
            current.energy = None
        refine = gradient_local_search if self.params.refinement == "gradient" else local_search
        refine(
            current,
            self.library,
            self.target,
            self.energy,
            self.stream("ls", agent_id, self.generation),
            self.params,
            self.jump_radius,
        )
        mutate(current, self.stream("mut", agent_id, self.generation), self.params, self.energy)
        return current

    def _refine(self) -> None:
        pending = [
            (agent.id, agent.current)
            for agent in self.population.agents
            if agent.current is not None
        ]
        for agent_id, refined in self.refiner(self, pending):
            self.population[agent_id].current = refined

    def _maybe_restart(self) -> bool:
        """Restart when the population has stopped improving.

        The window adapts: the number of generations the last convergence took becomes the next
        patience, as chapter 3 describes.
        """
        best = self.population.best
        if best is None:
            return False
        current_best = best.require_energy()
        if self._last_best is None or current_best < self._last_best - 1e-12:
            self._last_best = current_best
            self._generations_without_improvement = 0
            return False

        self._generations_without_improvement += 1
        if self._generations_without_improvement < self._improvement_window:
            return False

        for agent in self.population.agents:
            agent.restart(self._new_solution(agent.id))
        self.restarts += 1
        self._improvement_window = max(1, self._generations_without_improvement)
        self._generations_without_improvement = 0
        self.jump_radius = self.params.jump_radius
        log.info("restart %d at generation %d", self.restarts, self.generation)
        return True

    def step(self) -> GenerationRecord:
        """Run one generation and return its record."""
        if self._started is None:
            self.initialize()

        self.generation += 1
        self._recombine()
        self._refine()
        stored, swapped = self.population.update(self.params.diversity_threshold)
        self._maybe_restart()
        self.jump_radius *= self.params.jump_factor

        best = self.population.best
        pocket_energies = [
            pocket.require_energy() for agent in self.population.agents for pocket in agent.pockets
        ]
        record = GenerationRecord(
            generation=self.generation,
            best_energy=float("inf") if best is None else best.require_energy(),
            mean_pocket_energy=float(np.mean(pocket_energies)) if pocket_energies else float("nan"),
            jump_radius=self.jump_radius,
            evaluations=self.energy.report.evaluations,
            elapsed=time.monotonic() - (self._started or time.monotonic()),
            restarts=self.restarts,
            pockets_stored=stored,
            pockets_swapped=swapped,
        )
        self.history.append(record)
        return record

    # -- driving a run -------------------------------------------------------------------

    def _budget_exhausted(self, record: GenerationRecord) -> bool:
        config = self.config
        if config.max_generations is not None and record.generation >= config.max_generations:
            return True
        if config.max_seconds is not None and record.elapsed >= config.max_seconds:
            return True
        return config.max_evaluations is not None and record.evaluations >= config.max_evaluations

    def run(
        self, on_generation: Callable[[GenerationRecord], None] | None = None
    ) -> Conformation | None:
        """Run until a budget is exhausted and return the best solution found."""
        for record in self.iterate():
            if on_generation is not None:
                on_generation(record)
        return self.population.best

    def iterate(self) -> Iterator[GenerationRecord]:
        """Yield one record per generation until a budget is exhausted."""
        config = self.config
        if (
            config.max_generations is None
            and config.max_seconds is None
            and config.max_evaluations is None
        ):
            raise ValueError("a run needs max_generations, max_seconds or max_evaluations")
        while True:
            record = self.step()
            yield record
            if self._budget_exhausted(record):
                return
