"""Running the refinement step of a generation across processes.

The expensive part of a generation is local search, and each agent's local search is independent
of every other agent's: crossover has already fixed the starting points, and pockets are not
touched until the update step that follows. So the step parallelises without altering the
algorithm, unlike the 2015 PyRosetta port, which made the whole algorithm asynchronous.

Because randomness is drawn per (agent, generation, purpose), where the work happens does not
change which numbers are drawn. Threads would not help: the work is Python and OpenMM calls
holding the GIL, which is what stopped the original port from scaling.

A run reproduces at any worker count, which took a fix rather than being free. The task a worker
runs is a pure function of its payload only because ``reset_cache`` now clears OpenMM's context
state as well as the coordinate cache; before that an agent inherited whatever the agent before it
in the same process had left in the context, identical coordinates scored differently in the
eighth significant figure, and the chaotic search turned that into another trajectory. Since the
worker count decides which agent follows which, runs at different counts disagreed.
results/reproducibility.md has the reproducer and the measurements.
"""

from __future__ import annotations

import logging
import os
from collections.abc import Iterable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from .conformation import Conformation

if TYPE_CHECKING:  # pragma: no cover
    from .engine import MemeticSearch

log = logging.getLogger(__name__)

# Per-worker state, built once by the initializer: rebuilding an OpenMM system per task would
# cost more than the work itself.
_WORKER: dict[str, Any] = {}


@dataclass(frozen=True)
class WorkerSpec:
    """Everything a worker needs to rebuild the search context for itself.

    Only plain data: an OpenMM context cannot be pickled, so each worker constructs its own.

    ``tables`` holds the APLs this target can reach rather than the whole library, because the
    spec is pickled once per worker and a full library is a few hundred megabytes per copy.
    """

    sequence: str
    secondary: str
    name: str
    tables: dict[str, Any]
    min_observations: int
    backend: str
    options: dict[str, Any]


def _initialize_worker(spec: WorkerSpec) -> None:  # pragma: no cover - runs in a subprocess
    from .apl import APLLibrary
    from .energy import create
    from .protein import Target

    target = Target(name=spec.name, sequence=spec.sequence, secondary=spec.secondary)
    _WORKER["target"] = target
    _WORKER["library"] = APLLibrary(spec.tables, spec.min_observations)
    _WORKER["energy"] = create(spec.backend, target, **spec.options)


def _refine_task(
    payload: tuple[int, np.ndarray, int, int, float, dict[str, Any]],
) -> tuple[int, np.ndarray, float, int]:  # pragma: no cover - runs in a subprocess
    """Local search and mutation for one agent, in a worker process."""
    from .operators import SearchParams, gradient_local_search, local_search, mutate

    agent_id, angles, seed, generation, jump_radius, params_fields = payload
    params = SearchParams(**params_fields)
    energy = _WORKER["energy"]
    reset = getattr(energy, "reset_cache", None)
    if reset is not None:
        reset()
    before = energy.report.evaluations

    conformation = Conformation(angles=angles.copy())
    refine = gradient_local_search if params.refinement == "gradient" else local_search
    refine(
        conformation,
        _WORKER["library"],
        _WORKER["target"],
        energy,
        _stream(seed, agent_id, generation, "ls"),
        params,
        jump_radius,
    )
    mutate(conformation, _stream(seed, agent_id, generation, "mut"), params, energy)
    return (
        agent_id,
        conformation.angles,
        conformation.require_energy(),
        (energy.report.evaluations - before),
    )


def _stream(seed: int, agent_id: int, generation: int, purpose: str) -> np.random.Generator:
    """The same derivation the engine uses, so a worker draws the same numbers it would have."""
    return np.random.default_rng(
        np.random.SeedSequence([seed, agent_id, generation, sum(purpose.encode())])
    )


class ProcessRefiner:
    """Refines each generation's agents across a pool of worker processes.

    The pool is created once and reused, since each worker spends about a second building its
    OpenMM system. Call :meth:`close` when the run is finished, or use it as a context manager.
    """

    def __init__(self, spec: WorkerSpec, workers: int | None = None) -> None:
        self.spec = spec
        self.workers = workers or max(1, (os.cpu_count() or 2) - 1)
        self._pool: ProcessPoolExecutor | None = None

    def _ensure_pool(self) -> ProcessPoolExecutor:
        if self._pool is None:
            log.info("starting %d refinement workers", self.workers)
            self._pool = ProcessPoolExecutor(
                max_workers=self.workers,
                initializer=_initialize_worker,
                initargs=(self.spec,),
            )
        return self._pool

    def __call__(
        self, search: MemeticSearch, pending: list[tuple[int, Conformation]]
    ) -> Iterable[tuple[int, Conformation]]:
        if not pending:
            return []
        pool = self._ensure_pool()
        from dataclasses import asdict

        params_fields = asdict(search.params)
        payloads = [
            (
                agent_id,
                current.angles,
                search.config.seed,
                search.generation,
                search.jump_radius,
                params_fields,
            )
            for agent_id, current in pending
        ]
        results = []
        for agent_id, angles, energy_value, evaluations in pool.map(_refine_task, payloads):
            results.append((agent_id, Conformation(angles=angles, energy=energy_value)))
            # Workers count their own evaluations; fold them into the run's total.
            search.energy.report.evaluations += evaluations
        return results

    def close(self) -> None:
        if self._pool is not None:
            self._pool.shutdown(wait=True)
            self._pool = None

    def __enter__(self) -> ProcessRefiner:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()


def worker_spec_from(target, library, backend: str = "amber", **options: Any) -> WorkerSpec:
    """Build a :class:`WorkerSpec` from a target, its APL library and the backend settings.

    The library is reduced to the tables this target can reach before it is handed over.
    """
    reachable = library.subset(target.sequence, target.secondary)
    return WorkerSpec(
        sequence=target.sequence,
        secondary=target.secondary,
        name=target.name,
        tables=reachable.tables,
        min_observations=library.min_observations,
        backend=backend,
        options=options,
    )
