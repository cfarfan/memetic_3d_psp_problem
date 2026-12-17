"""The event stream a viewer reads: it must never be able to interrupt a run."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from memetic_psp.events import SCHEMA, EventStream, agent_snapshot, finite


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def test_every_event_carries_its_kind_and_schema(tmp_path):
    path = tmp_path / "events.jsonl"
    with EventStream(path) as stream:
        stream.emit("run", target="1L2Y", agents=13)
        stream.emit("generation", generation=1, best_energy=912.4)
    events = read(path)
    assert [event["event"] for event in events] == ["run", "generation"]
    assert all(event["schema"] == SCHEMA for event in events)
    assert all("elapsed" in event for event in events)
    assert events[0]["target"] == "1L2Y"


def test_each_event_is_one_complete_line_as_it_is_written(tmp_path):
    # A viewer tails this while the run continues, so every line must be whole and flushed.
    path = tmp_path / "events.jsonl"
    stream = EventStream(path)
    stream.emit("generation", generation=1)
    assert len(read(path)) == 1, "the line must be on disk before the stream is closed"
    stream.emit("generation", generation=2)
    assert len(read(path)) == 2
    stream.close()


def test_a_failing_stream_disables_itself_rather_than_raising(tmp_path, caplog):
    path = tmp_path / "events.jsonl"
    stream = EventStream(path)
    stream.emit("run", target="1L2Y")
    stream._handle.close()  # as if the disk filled or the file went away mid-run

    # Losing the view of a long run must never cost the run itself.
    stream.emit("generation", generation=1)
    assert not stream.enabled
    stream.emit("generation", generation=2)  # still silent on a disabled stream


def test_numpy_values_survive_serialisation(tmp_path):
    path = tmp_path / "events.jsonl"
    with EventStream(path) as stream:
        stream.emit("generation", best_energy=np.float64(912.4), generation=np.int64(3))
    event = read(path)[0]
    assert event["best_energy"] == pytest.approx(912.4)
    assert event["generation"] == 3


def test_values_json_cannot_hold_become_null():
    # The first generations report an infinite best before anything has been stored.
    assert finite(float("inf")) is None
    assert finite(float("-inf")) is None
    assert finite(float("nan")) is None
    assert finite(None) is None
    assert finite(-586.3) == pytest.approx(-586.3)


def test_a_disabled_stream_writes_nothing_and_still_works(tmp_path):
    stream = EventStream.disabled()
    assert not stream.enabled
    stream.emit("run", target="1L2Y")  # must not raise
    stream.close()


def test_the_agent_snapshot_describes_the_population(tmp_path):
    from memetic_psp.conformation import Conformation
    from memetic_psp.population import Population

    population = Population.create(n_agents=4, n_pockets=2, n_supporters=3)
    for agent in population.agents:
        pocket = Conformation.empty(3)
        pocket.energy = 100.0 + agent.id
        agent.pockets = [pocket]
        agent.current = pocket

    snapshot = agent_snapshot(population)
    assert [entry["id"] for entry in snapshot] == [0, 1, 2, 3]
    assert snapshot[0]["best"] == pytest.approx(100.0)
    assert snapshot[0]["leader"] is None, "the root agent answers to nobody"
    assert snapshot[1]["leader"] == 0
    assert all(entry["pockets"] == 1 for entry in snapshot)


def test_a_trace_is_superposed_onto_the_native_so_two_folds_can_be_compared():
    from memetic_psp.analysis import rmsd as rmsd_of
    from memetic_psp.events import ca_trace

    class Backend:
        """A stand-in that returns a fixed structure, in nanometres as the real ones do."""

        def __init__(self, points):
            self.points = np.asarray(points) / 10.0

        def coordinates(self, _conformation):
            return self.points

        @property
        def topology(self):
            class Atom:
                def __init__(self, index):
                    self.index = index
                    self.name = "CA"
                    self.residue = type("R", (), {"index": index})()

            return type("T", (), {"atoms": lambda _s: [Atom(i) for i in range(len(self.points))]})()

    native = np.array([[0.0, 0.0, 0.0], [3.8, 0.0, 0.0], [7.6, 0.0, 0.0], [7.6, 3.8, 0.0]])
    # The same shape, moved and turned: superposition should put it back on top of the native.
    angle = np.pi / 3
    turn = np.array(
        [[np.cos(angle), -np.sin(angle), 0.0], [np.sin(angle), np.cos(angle), 0.0], [0, 0, 1.0]]
    )
    moved = native @ turn.T + np.array([17.0, -4.0, 9.0])

    trace = np.array(ca_trace(Backend(moved), None, native))
    assert trace.shape == native.shape
    assert rmsd_of(trace, native, superposed=True) == pytest.approx(0.0, abs=1e-2)

    # Without a native there is nothing to superpose onto, so the points come back as they are.
    untouched = np.array(ca_trace(Backend(moved), None, None))
    assert untouched == pytest.approx(moved, abs=1e-2)


def test_a_trace_against_a_mismatched_native_is_left_alone_rather_than_failing():
    from memetic_psp.events import ca_trace

    class Backend:
        def coordinates(self, _conformation):
            return np.zeros((2, 3))

        @property
        def topology(self):
            class Atom:
                def __init__(self, index):
                    self.index = index
                    self.name = "CA"
                    self.residue = type("R", (), {"index": index})()

            return type("T", (), {"atoms": lambda _s: [Atom(0), Atom(1)]})()

    # A viewer losing its overlay is better than a run dying over a shape mismatch.
    assert ca_trace(Backend(), None, np.zeros((5, 3))) == [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
