"""Running an experiment: assembling the pieces, logging a run, writing its results."""

from __future__ import annotations

import json
import logging
import platform
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .apl import APLLibrary
from .apl_build import load as load_apl
from .conformation import Conformation
from .energy.base import (
    describe,
    supports_full_relaxation,
    supports_gradient,
    supports_relaxation,
    supports_structure,
)
from .engine import GenerationRecord, MemeticSearch, RunConfig
from .events import EventStream, agent_snapshot, ca_trace, finite
from .operators import SearchParams
from .protein import Target

log = logging.getLogger(__name__)


@dataclass
class RunResult:
    """What a finished run produced."""

    target: str
    best_energy: float
    generations: int
    evaluations: int
    restarts: int
    seconds: float
    rmsd_ca: float | None
    output_dir: Path
    best_relaxed_energy: float | None = None
    best_fair_energy: float | None = None
    reference: dict[str, Any] | None = None


def load_library(path: Path, min_observations: int = 50) -> APLLibrary:
    """Load APL tables from disk into a library with its fallback chain."""
    tables = load_apl(path)
    if not tables:
        raise ValueError(f"{path} holds no APL tables")
    return APLLibrary(tables, min_observations=min_observations)


def target_from_structure(path: Path, name: str | None = None) -> Target:
    """Read a sequence and assign its secondary structure from an experimental structure.

    Note what this does: the secondary structure comes from the structure being predicted. That
    reproduces the thesis setup, which is ab initio *given* the native secondary structure. For a
    genuine prediction, supply a predicted secondary structure instead. See FUTURE-WORK.md.
    """
    from .dssp import assign_secondary_structure
    from .geometry import chains_from_structure

    chains = chains_from_structure(str(path))
    if not chains:
        raise ValueError(f"{path} holds no usable protein chain")
    chain = chains[0]
    return Target(
        name=name or path.stem.upper(),
        sequence=chain.sequence,
        secondary=assign_secondary_structure(chain),
    )


def native_ca(path: Path) -> np.ndarray:
    """The native alpha-carbon trace, in angstroms, for RMSD comparison."""
    from .geometry import chains_from_structure

    return chains_from_structure(str(path))[0].ca


def native_reference(structure_path: Path, energy, native_ca_trace: np.ndarray) -> dict[str, Any]:
    """Score the native backbone inside the search's own representation.

    A run's best energy means little on its own: it cannot be compared with the thesis's NAB
    numbers, which came from a different force field and implementation. What it can be compared
    with is the native fold expressed the same way the search expresses everything - native phi
    and psi applied to ideal bond geometry.

    Two numbers come back, because the obvious comparison is unfair. Relaxing side chains with the
    backbone frozen treats the two structures alike only in appearance: the search's own best has
    had its backbone driven to a minimum of this force field over thousands of generations, while
    these native torsions sit on ideal bond geometry and have never been minimised at all. The
    strain that leaves behind is worth hundreds of kcal/mol, and reading the frozen-backbone
    numbers as a like-for-like comparison is what first suggested the search had beaten the native
    by 437 kcal/mol on 1DV0, when the honest gap was nearer 10. ``fair_energy`` relaxes everything,
    which is the number to compare; ``relaxed_energy`` is kept because the representation's floor
    with the fold held still is worth knowing, not because it can be compared with a searched
    structure.
    """
    from .analysis import ca_rmsd_to_native

    conformation = conformation_from_structure(structure_path, energy)
    raw = float(energy(conformation))
    relaxed, coordinates = energy.relax_side_chains(conformation)
    reference = {
        "raw_energy": raw,
        "relaxed_energy": relaxed,
        "rmsd_ca_angstrom": ca_rmsd_to_native(energy.topology, coordinates, native_ca_trace),
        "note": (
            "native phi/psi on ideal geometry, side chains relaxed with the backbone frozen; "
            "the representation's floor, not a number to compare with a searched structure"
        ),
    }
    if supports_full_relaxation(energy):
        fair, fair_coordinates = energy.relax(conformation)
        reference["fair_energy"] = fair
        # The backbone moves during a full relaxation, so the distance has to be re-measured
        # rather than carried over from the frozen-backbone pass.
        reference["fair_rmsd_ca_angstrom"] = ca_rmsd_to_native(
            energy.topology, fair_coordinates, native_ca_trace
        )
    return reference


def execute(
    target: Target,
    library: APLLibrary,
    energy,
    config: RunConfig,
    output_dir: Path,
    native_ca_trace: np.ndarray | None = None,
    refiner=None,
    native_structure: Path | None = None,
) -> RunResult:
    """Run the search, logging each generation, and write the results to ``output_dir``."""
    from .analysis import ca_rmsd_to_native

    output_dir.mkdir(parents=True, exist_ok=True)
    search = MemeticSearch(target, library, energy, config, refiner=refiner)

    log_path = output_dir / "generations.jsonl"
    started = time.monotonic()
    # generations.jsonl stays as it is, because the plotting code reads it. events.jsonl is the
    # richer stream a live viewer needs: a header, per-agent state, and an end marker.
    events = EventStream(output_dir / "events.jsonl")
    events.emit(
        "run",
        target=target.name,
        sequence=target.sequence,
        secondary=target.secondary,
        residues=len(target),
        agents=len(search.population.agents),
        seed=config.seed,
        backend=describe(energy),
        units=getattr(energy, "units", "unknown"),
        refinement=config.params.refinement,
        workers=getattr(refiner, "n_workers", 1) if refiner is not None else 1,
        max_generations=config.max_generations,
        max_seconds=config.max_seconds,
        max_evaluations=config.max_evaluations,
        units_note="alpha-carbon traces are in angstroms, superposed onto the native",
        native_trace=(
            [[round(float(v), 2) for v in point] for point in np.asarray(native_ca_trace)]
            if native_ca_trace is not None
            else None
        ),
    )
    with log_path.open("w") as handle:

        def record(entry: GenerationRecord) -> None:
            handle.write(json.dumps(asdict(entry)) + "\n")
            handle.flush()
            best_so_far = search.population.best
            events.emit(
                "generation",
                **{key: finite(value) for key, value in asdict(entry).items()},
                agents=agent_snapshot(search.population),
                trace=(
                    ca_trace(energy, best_so_far, native_ca_trace)
                    if best_so_far is not None and supports_structure(energy)
                    else None
                ),
            )
            log.info(
                "gen %4d  best %12.2f  pockets %10.2f  radius %6.1f  evals %9d",
                entry.generation,
                entry.best_energy,
                entry.mean_pocket_energy,
                entry.jump_radius,
                entry.evaluations,
            )

        best = search.run(on_generation=record)

    elapsed = time.monotonic() - started
    rmsd_value: float | None = None
    if best is not None and supports_structure(energy):
        energy.write_pdb(best, str(output_dir / "best.pdb"))
        if native_ca_trace is not None:
            rmsd_value = ca_rmsd_to_native(
                energy.topology, energy.coordinates(best), native_ca_trace
            )

    reference: dict[str, Any] | None = None
    best_relaxed: float | None = None
    best_fair: float | None = None
    if best is not None and supports_relaxation(energy):
        # The search's own best, with side-chain noise taken out. Not comparable with the
        # native's frozen-backbone number: see native_reference for why.
        best_relaxed, _ = energy.relax_side_chains(best)
        if supports_full_relaxation(energy):
            best_fair, _ = energy.relax(best)
        if native_structure is not None and native_ca_trace is not None:
            reference = native_reference(native_structure, energy, native_ca_trace)

    result = RunResult(
        target=target.name,
        best_energy=float("nan") if best is None else best.require_energy(),
        generations=search.generation,
        evaluations=energy.report.evaluations,
        restarts=search.restarts,
        seconds=elapsed,
        rmsd_ca=rmsd_value,
        output_dir=output_dir,
        best_relaxed_energy=best_relaxed,
        best_fair_energy=best_fair,
        reference=reference,
    )
    events.emit(
        "finish",
        best_energy=finite(result.best_energy),
        best_relaxed_energy=finite(best_relaxed),
        generations=result.generations,
        evaluations=result.evaluations,
        restarts=result.restarts,
        seconds=round(elapsed, 3),
        rmsd_ca=finite(rmsd_value),
        output_dir=str(output_dir),
    )
    events.close()
    _write_summary(result, target, config, energy, output_dir)
    return result


def _write_summary(
    result: RunResult, target: Target, config: RunConfig, energy, output_dir: Path
) -> None:
    """Record everything needed to interpret or repeat the run."""
    summary = {
        "target": {
            "name": target.name,
            "sequence": target.sequence,
            "secondary": target.secondary,
            "length": len(target),
        },
        "result": {
            "best_energy": result.best_energy,
            "energy_units": getattr(energy, "units", "unknown"),
            "rmsd_ca_angstrom": result.rmsd_ca,
            "generations": result.generations,
            "evaluations": result.evaluations,
            "restarts": result.restarts,
            "seconds": result.seconds,
            "best_relaxed_energy": result.best_relaxed_energy,
            "best_fair_energy": result.best_fair_energy,
            "native_reference": result.reference,
            "evaluations_per_second": (
                result.evaluations / result.seconds if result.seconds else None
            ),
        },
        "config": {
            "seed": config.seed,
            "n_agents": config.n_agents,
            "n_pockets": config.n_pockets,
            "n_supporters": config.n_supporters,
            "max_generations": config.max_generations,
            "max_seconds": config.max_seconds,
            "max_evaluations": config.max_evaluations,
            "params": asdict(config.params),
        },
        "energy_backend": describe(energy)
        | {
            "supports_gradient": supports_gradient(energy),
            "supports_relaxation": supports_relaxation(energy),
        },
        "environment": {
            "python": platform.python_version(),
            "machine": platform.machine(),
        },
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def default_params() -> SearchParams:
    """The thesis parameters (chapter 4)."""
    return SearchParams()


def conformation_from_structure(path: Path, energy) -> Conformation:
    """Read a structure's torsions into a conformation, for scoring a known answer."""
    from .conformation import PHI, PSI
    from .geometry import chains_from_structure

    chain = chains_from_structure(str(path))[0]
    phi, psi, _omega = chain.torsions()
    conformation = Conformation.empty(len(chain.sequence))
    conformation.angles[:, PHI] = phi
    conformation.angles[:, PSI] = psi
    return conformation
