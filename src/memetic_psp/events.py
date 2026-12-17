"""A line-per-event record of a run in progress, for anything watching it.

A run takes minutes to hours and otherwise says nothing until it ends. This writes what it is
doing as JSON Lines, one object per line, flushed as it goes, so a viewer can tail the file while
the search is still working - and so a finished run leaves a record finer-grained than its
summary.

The format is a contract with readers written in other languages, so it is deliberately dull:

* One JSON object per line, no nesting beyond one level of arrays, UTF-8, newline-terminated.
* Every object has ``event`` and ``schema``. A reader should ignore events it does not know and
  fields it does not recognise, so that adding either does not break it.
* Events: ``run`` once at the start, ``generation`` after each one, ``finish`` once at the end.
  A run killed partway simply stops; the file is still valid up to its last complete line.

Nothing here may interrupt a search. A stream that cannot write disables itself and the run
carries on, because losing the view of a two-hour run is a far smaller loss than losing the run.
"""

from __future__ import annotations

import json
import logging
import os
import time
from pathlib import Path
from typing import Any

import numpy as np

log = logging.getLogger(__name__)

SCHEMA = 1


class EventStream:
    """Writes run events as JSON Lines. Use ``EventStream.disabled()`` for a stream that is off."""

    def __init__(self, path: Path | None, flush: bool = True) -> None:
        self.path = path
        self.flush = flush
        self._handle = None
        self._started = time.monotonic()
        self._failed = False
        if path is not None:
            path.parent.mkdir(parents=True, exist_ok=True)
            self._handle = path.open("w", encoding="utf-8")

    @classmethod
    def disabled(cls) -> EventStream:
        return cls(None)

    @property
    def enabled(self) -> bool:
        return self._handle is not None and not self._failed

    def emit(self, event: str, **fields: Any) -> None:
        """Write one event. Failures disable the stream rather than propagating."""
        if not self.enabled:
            return
        record = {
            "event": event,
            "schema": SCHEMA,
            "elapsed": round(time.monotonic() - self._started, 3),
            **fields,
        }
        try:
            assert self._handle is not None
            self._handle.write(json.dumps(record, default=_plain) + "\n")
            if self.flush:
                self._handle.flush()
                os.fsync(self._handle.fileno())
        except (OSError, TypeError, ValueError) as exc:
            # A viewer is a convenience; a run is hours of work. Never let one take the other.
            log.warning("event stream disabled after %s: %s", type(exc).__name__, exc)
            self._failed = True

    def close(self) -> None:
        if self._handle is not None:
            try:
                self._handle.close()
            finally:
                self._handle = None

    def __enter__(self) -> EventStream:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()


def _plain(value: Any) -> Any:
    """Make numpy scalars and Paths serialisable; anything else becomes its repr."""
    item = getattr(value, "item", None)
    if callable(item):
        try:
            return item()
        except (ValueError, TypeError):
            pass
    if isinstance(value, Path):
        return str(value)
    return repr(value)


def finite(value: float) -> float | None:
    """JSON has no infinity: a best-so-far of inf means 'nothing yet', which null says better."""
    return (
        None if value is None or value != value or value in (float("inf"), -float("inf")) else value
    )


def ca_trace(energy: Any, conformation: Any, native_ca: Any = None) -> list[list[float]]:
    """A conformation's alpha-carbon trace in angstroms, ready to draw.

    Superposed onto the native when one is given, because two traces drawn in their own frames
    drift apart on screen and the comparison a viewer wants - this fold against that one - is
    exactly what the superposition reveals.
    """
    from .analysis import extract_atoms, superpose

    coordinates = energy.coordinates(conformation)
    alpha, _residues = extract_atoms(energy.topology, coordinates)
    alpha = np.asarray(alpha) * 10.0  # nanometres to angstroms
    if native_ca is not None:
        native = np.asarray(native_ca, dtype=float)
        if native.shape == alpha.shape:
            alpha = superpose(alpha, native)
    return [[round(float(value), 2) for value in point] for point in alpha]


def agent_snapshot(population: Any) -> list[dict[str, Any]]:
    """Per-agent state: what a viewer needs to show the population rather than one number."""
    snapshot = []
    for agent in population.agents:
        current = getattr(agent, "current", None)
        energies = [finite(pocket.energy) for pocket in agent.pockets if pocket.energy is not None]
        snapshot.append(
            {
                "id": agent.id,
                "current": finite(current.energy) if current is not None else None,
                "best": energies[0] if energies else None,
                "pockets": len(agent.pockets),
                "restarts": agent.restarts,
                "leader": population.topology.leader(agent.id),
            }
        )
    return snapshot
