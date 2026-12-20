"""The parallel refinement step must reproduce the serial one exactly."""

from __future__ import annotations

import numpy as np
import pytest

from memetic_psp.engine import MemeticSearch, RunConfig
from memetic_psp.operators import SearchParams
from memetic_psp.protein import Target

pytest.importorskip("openmm", reason="needs the openmm extra")
pytest.importorskip("PeptideBuilder", reason="needs the openmm extra")

from memetic_psp.apl_build import save  # noqa: E402
from memetic_psp.energy.openmm_backend import OpenMMEnergy  # noqa: E402
from memetic_psp.refiners import ProcessRefiner, worker_spec_from  # noqa: E402
from memetic_psp.run import load_library  # noqa: E402

SEQUENCE = "AGPKW"
FAST = SearchParams(temperature=5.0, cooling_factor=0.3, local_search_prob=1.0)


@pytest.fixture(scope="module", autouse=True)
def reference_dir(tmp_path_factory):
    import memetic_psp.structure as structure

    path = tmp_path_factory.mktemp("reference")
    original = structure.DEFAULT_REFERENCE_DIR
    structure.DEFAULT_REFERENCE_DIR = path
    yield path
    structure.DEFAULT_REFERENCE_DIR = original


@pytest.fixture(scope="module")
def apl_path(tmp_path_factory, library):
    """Persist the synthetic library so worker processes can load it."""
    path = tmp_path_factory.mktemp("apl") / "apl.npz"
    save(library.tables, path)
    return path


@pytest.fixture(scope="module")
def target() -> Target:
    return Target("test", SEQUENCE, "CCCCC")


def config() -> RunConfig:
    return RunConfig(params=FAST, n_agents=4, n_pockets=2, seed=11, max_generations=2)


def test_parallel_refinement_reproduces_the_serial_run_exactly(target, apl_path):
    library = load_library(apl_path, min_observations=10)

    serial = MemeticSearch(target, library, OpenMMEnergy(target), config()).run()
    with ProcessRefiner(worker_spec_from(target, load_library(apl_path, 10)), workers=2) as refiner:
        parallel = MemeticSearch(
            target, library, OpenMMEnergy(target), config(), refiner=refiner
        ).run()

    assert serial is not None and parallel is not None
    # Randomness is drawn per (agent, generation, purpose) and the coordinate cache is reset
    # before each agent, so where the work happens cannot change the answer.
    #
    # Scope, so this test is not read as more than it checks: two generations, four agents, two
    # workers, on a five-residue target. It checks that the parallel path is wired up correctly.
    # Reproducing across worker counts was a real bug, fixed in reset_cache and pinned by
    # test_reset_cache_clears_openmm_s_own_state_too; five residues are too compact to show that
    # effect, so this test would pass either way and is not what guards it.
    assert serial.require_energy() == parallel.require_energy()
    assert np.array_equal(serial.angles, parallel.angles, equal_nan=True)


def test_two_worker_counts_give_the_same_run(target, apl_path):
    library = load_library(apl_path, min_observations=10)

    results = []
    for workers in (2, 3):
        with ProcessRefiner(
            worker_spec_from(target, load_library(apl_path, 10)), workers=workers
        ) as refiner:
            results.append(
                MemeticSearch(
                    target, library, OpenMMEnergy(target), config(), refiner=refiner
                ).run()
            )

    first, second = results
    assert first is not None and second is not None
    # The worker count decides which agent is refined after which in a given process. Nothing
    # about an agent's refinement may depend on that, which is what reset_cache now guarantees
    # by clearing OpenMM's context state along with the coordinate cache.
    assert first.require_energy() == second.require_energy()
    assert np.array_equal(first.angles, second.angles, equal_nan=True)


def test_worker_evaluations_are_counted_in_the_run_total(target, apl_path):
    library = load_library(apl_path, min_observations=10)

    serial_energy = OpenMMEnergy(target)
    MemeticSearch(target, library, serial_energy, config()).run()

    parallel_energy = OpenMMEnergy(target)
    with ProcessRefiner(worker_spec_from(target, load_library(apl_path, 10)), workers=2) as refiner:
        search = MemeticSearch(target, library, parallel_energy, config(), refiner=refiner)
        search.run()

    # Refinement happens in subprocesses. Since the two runs are the same run, folding the
    # workers' counters back must reproduce the serial total exactly; without it, a parallel run
    # would report a small fraction of its true cost.
    assert parallel_energy.report.evaluations == serial_energy.report.evaluations
    assert search.history[-1].evaluations == parallel_energy.report.evaluations


def test_a_refiner_with_nothing_to_do_returns_nothing(target, apl_path):
    refiner = ProcessRefiner(worker_spec_from(target, load_library(apl_path, 10)), workers=2)
    try:
        search = MemeticSearch(target, load_library(apl_path, 10), OpenMMEnergy(target), config())
        assert list(refiner(search, [])) == []
    finally:
        refiner.close()


def test_closing_twice_is_harmless(target, apl_path):
    refiner = ProcessRefiner(worker_spec_from(target, load_library(apl_path, 10)), workers=2)
    refiner.close()
    refiner.close()
