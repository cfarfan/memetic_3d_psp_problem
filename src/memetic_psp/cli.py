"""Command-line entry point: ``memetic-psp <command>``."""

from __future__ import annotations

import argparse
import logging
import sys
import time
from pathlib import Path

from . import __version__
from .energy import available as backend_names
from .energy.base import supports_gradient


def cmd_cull(args: argparse.Namespace) -> int:
    from .dataset import CullSpec, fetch_cull_list, write_cull_list

    spec = CullSpec(max_resolution=args.max_resolution, sequence_identity=args.identity)
    ids = fetch_cull_list(spec, limit=args.limit)
    write_cull_list(ids, args.out, spec)
    print(f"{len(ids)} entries written to {args.out}")
    return 0


def cmd_build_apl(args: argparse.Namespace) -> int:
    from .apl_build import build_from_ids, save
    from .dataset import read_cull_list

    ids = read_cull_list(args.cull_list)
    if args.limit is not None:
        ids = ids[: args.limit]
    tables = build_from_ids(
        ids,
        cache_dir=args.cache_dir,
        with_context=not args.no_context,
        min_observations=args.min_observations,
    )
    save(tables, args.out)
    print(f"{len(tables)} APL tables from {len(ids)} entries written to {args.out}")
    return 0


def cmd_inspect_apl(args: argparse.Namespace) -> int:
    from .apl import is_single
    from .apl_build import load

    tables = load(args.path)
    single = {k: v for k, v in tables.items() if is_single(k)}
    print(f"{len(tables)} tables ({len(single)} residue+SS, {len(tables) - len(single)} context)")
    for key in sorted(single, key=lambda k: -tables[k].n_observations)[: args.top]:
        phi, psi = tables[key].mode()
        print(f"  {key:<6} n={tables[key].n_observations:>8}  mode=({phi:7.1f}, {psi:7.1f})")
    return 0


def cmd_assign(args: argparse.Namespace) -> int:
    from .apl_build import decompressed, fetch_structure
    from .dssp import assign_secondary_structure
    from .geometry import chains_from_structure

    path = Path(args.structure)
    if not path.exists():
        fetched = fetch_structure(args.structure, args.cache_dir)
        if fetched is None:
            print(f"could not obtain {args.structure}", file=sys.stderr)
            return 1
        path = decompressed(fetched, args.cache_dir / "unpacked")
    for chain in chains_from_structure(str(path)):
        print(chain.sequence)
        print(assign_secondary_structure(chain))
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    from .apl_build import decompressed, fetch_structure
    from .energy import create as create_energy
    from .engine import RunConfig
    from .operators import SearchParams
    from .run import execute, load_library, native_ca, target_from_structure

    structure_path: Path | None = None
    if args.structure is not None:
        structure_path = Path(args.structure)
        if not structure_path.exists():
            fetched = fetch_structure(args.structure, args.cache_dir)
            if fetched is None:
                print(f"could not obtain {args.structure}", file=sys.stderr)
                return 1
            structure_path = decompressed(fetched, args.cache_dir / "unpacked")
        target = target_from_structure(structure_path, name=args.name)
    else:
        if args.sequence is None or args.secondary is None:
            print("give --structure, or both --sequence and --secondary", file=sys.stderr)
            return 1
        from .protein import Target

        target = Target(args.name or "target", args.sequence.upper(), args.secondary.upper())

    options: dict[str, object] = {}
    if args.energy == "amber":
        options = {
            "solvent": args.solvent,
            "cutoff_nm": None if args.no_cutoff else args.cutoff,
            "deterministic": not args.fast,
            "salt_molar": args.salt,
        }
    try:
        energy = create_energy(args.energy, target, **options)
    except (ImportError, ValueError) as exc:
        # A missing optional dependency or a misspelled backend name is the user's problem to
        # fix, not a bug to show a traceback for.
        print(exc, file=sys.stderr)
        return 1
    if args.refinement == "gradient" and not supports_gradient(energy):
        print(
            f"the {args.energy} backend provides no gradient; use --refinement annealing",
            file=sys.stderr,
        )
        return 1

    # The run only ever consults the tables this target can reach; holding the rest would cost a
    # few hundred megabytes here and again in every worker.
    library = load_library(args.apl, min_observations=args.min_observations).subset(
        target.sequence, target.secondary
    )
    config = RunConfig(
        params=SearchParams(
            temperature=args.temperature,
            cooling_factor=args.cooling,
            generations_without_improvement=args.patience,
            jump_radius=args.jump_radius,
            jump_factor=args.jump_factor,
            refinement=args.refinement,
            descent_iterations=args.descent_iterations,
        ),
        n_agents=args.agents,
        n_pockets=args.pockets,
        n_supporters=args.supporters,
        seed=args.seed,
        max_generations=args.generations,
        max_seconds=args.seconds,
        max_evaluations=args.evaluations,
    )

    refiner = None
    if args.workers and args.workers > 1:
        from .refiners import ProcessRefiner, worker_spec_from

        refiner = ProcessRefiner(
            worker_spec_from(target, library, backend=args.energy, **options),
            workers=args.workers,
        )

    output = args.out / f"{target.name}-seed{args.seed}-{int(time.time())}"
    platform = getattr(energy, "platform_name", None)
    where = f", {platform} platform" if platform else ""
    print(f"{target.name}: {len(target)} residues, {args.energy}{where} -> {output}")
    print(f"  sequence  {target.sequence}")
    print(f"  structure {target.secondary}")

    try:
        result = execute(
            target,
            library,
            energy,
            config,
            output,
            native_ca_trace=native_ca(structure_path) if structure_path else None,
            refiner=refiner,
            native_structure=structure_path,
        )
    finally:
        if refiner is not None:
            refiner.close()
    print(
        f"best {result.best_energy:.2f} {energy.units} after {result.generations} generations, "
        f"{result.evaluations} evaluations in {result.seconds:.1f}s"
        + (f", CA-RMSD {result.rmsd_ca:.2f} A" if result.rmsd_ca is not None else "")
    )
    if result.reference is not None:
        # Only the fully relaxed pair is a like-for-like comparison. The frozen-backbone numbers
        # flatter the searched structure, whose backbone is already at a minimum of this force
        # field, against native torsions that have never been minimised at all.
        fair = result.reference.get("fair_energy")
        if fair is not None and result.best_fair_energy is not None:
            verdict = "native lower" if fair < result.best_fair_energy else "this run lower"
            print(
                f"  fully relaxed: this run {result.best_fair_energy:.2f}"
                f" vs native {fair:.2f} {energy.units}"
                f" (at {result.reference['fair_rmsd_ca_angstrom']:.2f} A) - {verdict}"
            )
        if result.best_relaxed_energy is not None:
            print(
                f"  backbone frozen: this run {result.best_relaxed_energy:.2f}"
                f" vs native {result.reference['relaxed_energy']:.2f} {energy.units}"
                f" (at {result.reference['rmsd_ca_angstrom']:.2f} A)"
                " - not comparable, the native backbone is unminimised"
            )
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    """Score one fixed decoy set with every available scorer and print how each ordered it."""
    from .benchmark import HEADER, DecoySet, build_decoys, discriminate
    from .energy import create as create_energy
    from .energy.base import supports_relaxation
    from .run import conformation_from_structure, load_library, native_ca, target_from_structure

    target = target_from_structure(args.structure, args.name or args.structure.name.split(".")[0])
    # The nonbonded cutoff also truncates the Born-radius calculation, so a buried atom cannot
    # tell it is buried and minimisation unravels the chain. It applies to the decoys as much as
    # to the scoring, so it has to be chosen before they are built, not just before they are read.
    cutoff_nm = None if args.no_cutoff else args.cutoff
    setting = "no cutoff" if cutoff_nm is None else f"{cutoff_nm} nm cutoff"
    store = args.decoys or Path("data/decoys") / f"{target.name}.npz"
    if store.exists() and not args.rebuild:
        decoys = DecoySet.load(store)
        print(f"loaded {len(decoys)} decoys from {store}")
    else:
        library = load_library(args.apl, min_observations=args.min_observations).subset(
            target.sequence, target.secondary
        )
        builder = create_energy(
            "amber", target, solvent="gbn2", energy_ceiling=None, cutoff_nm=cutoff_nm
        )
        native = conformation_from_structure(args.structure, None)
        decoys = build_decoys(
            target,
            library,
            builder,
            native,
            native_ca(args.structure),
            samples=args.samples,
            seed=args.seed,
        )
        decoys.save(store)
        print(f"built {len(decoys)} decoys -> {store}")
    print(f"native after preparation: {decoys.rmsd[decoys.native_index]:.2f} A from experiment")

    candidates = [
        ("AMBER vacuum", "amber", {"solvent": "vacuum", "energy_ceiling": None}),
        ("AMBER gbn2", "amber", {"solvent": "gbn2", "energy_ceiling": None}),
        ("Rosetta ref2015", "rosetta", {}),
    ]
    note = f"# {target.name}, {len(target.sequence)} residues, {len(decoys)} structures, {setting}"
    print(note)
    print(HEADER)
    lines = [note, HEADER]
    for label, backend, options in candidates:
        try:
            if backend == "amber":
                options = {**options, "cutoff_nm": cutoff_nm}
            energy = create_energy(backend, target, **options)
        except ImportError as exc:
            print(f"{label:22} skipped: {str(exc).split('.')[0]}")
            continue
        results = [discriminate(decoys, energy, label)]
        if supports_relaxation(energy):
            results.append(
                discriminate(
                    decoys, lambda c, e=energy: e.relax_side_chains(c)[0], f"{label} relaxed"
                )
            )
        for result in results:
            print(result.row(), flush=True)
            lines.append(result.row())
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text("\n".join(lines) + "\n")
    return 0


def cmd_plot(args: argparse.Namespace) -> int:
    import json

    from .apl_build import load as load_tables
    from .plots import (
        compare,
        comparison_table,
        convergence,
        generations_table,
        ramachandran,
        read_generations,
    )

    args.out.mkdir(parents=True, exist_ok=True)
    made = []
    if args.run is not None:
        records = read_generations(args.run / "generations.jsonl")
        for dark in (False, True):
            suffix = "-dark" if dark else ""
            made.append(
                convergence(
                    records,
                    args.out / f"convergence{suffix}.png",
                    dark=dark,
                    note=args.note,
                )
            )
        table = args.out / "convergence.csv"
        table.write_text(generations_table(records) + "\n")
        made.append(table)
    if args.compare is not None:
        runs, summaries = [], []
        for directory in sorted(d for d in args.compare.iterdir() if d.is_dir()):
            log = directory / "generations.jsonl"
            if not log.exists():
                continue
            summary_path = directory / "summary.json"
            label = directory.name.split("-seed")[0]
            if summary_path.exists():
                summary = json.loads(summary_path.read_text())
                summaries.append(summary)
                label = f"f={summary['config']['params']['jump_factor']}"
            runs.append((label, read_generations(log)))
        if runs:
            for dark in (False, True):
                suffix = "-dark" if dark else ""
                made.append(
                    compare(runs, args.out / f"compare{suffix}.png", dark=dark, note=args.note)
                )
        if summaries:
            table = args.out / "compare.csv"
            table.write_text(comparison_table(summaries) + "\n")
            made.append(table)

    if args.apl is not None:
        tables = load_tables(args.apl)
        for key in args.keys:
            if key not in tables:
                print(f"no table for {key}", file=sys.stderr)
                continue
            name = key.replace(":", "-")
            made.append(ramachandran(tables[key], key, args.out / f"rama-{name}.png"))
    for path in made:
        print(path)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="memetic-psp", description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("-v", "--verbose", action="store_true", help="log progress")
    sub = parser.add_subparsers(dest="command", required=True)

    cull = sub.add_parser("cull", help="fetch a non-redundant PDB entry list from RCSB")
    cull.add_argument("--out", type=Path, default=Path("data/cull-list.txt"))
    cull.add_argument("--max-resolution", type=float, default=1.8)
    cull.add_argument("--identity", type=int, default=30, help="cluster cutoff in percent")
    cull.add_argument("--limit", type=int, default=None)
    cull.set_defaults(func=cmd_cull)

    build = sub.add_parser("build-apl", help="build APL tables from a cull list")
    build.add_argument("--cull-list", type=Path, default=Path("data/cull-list.txt"))
    build.add_argument("--cache-dir", type=Path, default=Path("data/raw"))
    build.add_argument("--out", type=Path, default=Path("data/apl/apl.npz"))
    build.add_argument("--min-observations", type=int, default=50)
    build.add_argument("--no-context", action="store_true", help="residue+SS tables only")
    build.add_argument("--limit", type=int, default=None)
    build.set_defaults(func=cmd_build_apl)

    inspect = sub.add_parser("inspect-apl", help="summarise a built APL file")
    inspect.add_argument("path", type=Path)
    inspect.add_argument("--top", type=int, default=20)
    inspect.set_defaults(func=cmd_inspect_apl)

    run = sub.add_parser("run", help="run the memetic algorithm on a target")
    run.add_argument("--structure", help="a PDB ID or local structure; sets sequence and SS")
    run.add_argument("--sequence", help="one-letter sequence, if no structure is given")
    run.add_argument("--secondary", help="per-residue STRIDE/DSSP codes, if no structure")
    run.add_argument("--name")
    run.add_argument("--apl", type=Path, default=Path("data/apl/apl.npz"))
    run.add_argument("--min-observations", type=int, default=50)
    run.add_argument("--out", type=Path, default=Path("results"))
    run.add_argument("--cache-dir", type=Path, default=Path("data/raw"))
    run.add_argument("--solvent", default="vacuum", choices=["vacuum", "gbn2", "obc2"])
    run.add_argument(
        "--salt",
        type=float,
        default=0.0,
        help="salt molarity for Debye screening; needs an implicit solvent (try 0.15)",
    )
    run.add_argument("--cutoff", type=float, default=0.8, help="nonbonded cutoff in nm")
    run.add_argument("--no-cutoff", action="store_true")
    run.add_argument("--fast", action="store_true", help="multi-threaded, not bit-reproducible")
    run.add_argument("--agents", type=int, default=13)
    run.add_argument("--pockets", type=int, default=5)
    run.add_argument("--supporters", type=int, default=3)
    run.add_argument("--seed", type=int, default=0)
    run.add_argument("--generations", type=int, default=None)
    run.add_argument("--seconds", type=float, default=None)
    run.add_argument("--evaluations", type=int, default=None)
    run.add_argument("--temperature", type=float, default=2000.0)
    run.add_argument("--cooling", type=float, default=0.9)
    run.add_argument("--patience", type=int, default=20)
    run.add_argument("--jump-radius", type=float, default=90.0, help="initial jump radius, deg")
    run.add_argument(
        "--jump-factor",
        type=float,
        default=0.85,
        help="per-generation decay of the jump radius; the thesis used 0.85",
    )
    run.add_argument(
        "--energy",
        default="amber",
        choices=sorted(backend_names()),
        help="which scoring backend to use",
    )
    run.add_argument(
        "--refinement",
        default="annealing",
        choices=["annealing", "gradient"],
        help="annealing reproduces the thesis; gradient descends the force field instead",
    )
    run.add_argument(
        "--descent-iterations",
        type=int,
        default=200,
        help="L-BFGS iterations per agent per generation, when refining by gradient",
    )
    run.add_argument(
        "--workers",
        type=int,
        default=1,
        help="processes for the refinement step; 1 keeps it in this process",
    )
    run.set_defaults(func=cmd_run)

    bench = sub.add_parser(
        "benchmark", help="measure how well each scoring function orders a fixed decoy set"
    )
    bench.add_argument("--structure", type=Path, required=True, help="the native structure")
    bench.add_argument("--name", default=None)
    bench.add_argument("--apl", type=Path, default=Path("data/apl/apl.npz"))
    bench.add_argument("--min-observations", type=int, default=50)
    bench.add_argument("--decoys", type=Path, default=None, help="decoy set to load or create")
    bench.add_argument("--rebuild", action="store_true", help="rebuild even if the set exists")
    bench.add_argument(
        "--cutoff", type=float, default=0.8, help="nonbonded cutoff in nm, for decoys and scoring"
    )
    bench.add_argument(
        "--no-cutoff",
        action="store_true",
        help="no cutoff; correct for implicit solvent, and needs --rebuild to apply to decoys",
    )
    bench.add_argument("--samples", type=int, default=200)
    bench.add_argument("--seed", type=int, default=23)
    bench.add_argument("--out", type=Path, default=None, help="also write the table here")
    bench.set_defaults(func=cmd_benchmark)

    plot = sub.add_parser("plot", help="draw figures from a run or from the APL tables")
    plot.add_argument("--run", type=Path, help="a results directory holding generations.jsonl")
    plot.add_argument("--apl", type=Path, help="an APL file, for Ramachandran histograms")
    plot.add_argument("--keys", nargs="*", default=["1:AH", "1:GC", "1:PC"])
    plot.add_argument("--out", type=Path, default=Path("figures"))
    plot.add_argument("--note", help="caveat printed on the figure, e.g. a truncated run")
    plot.add_argument("--compare", type=Path, help="a directory of run directories to overlay")
    plot.set_defaults(func=cmd_plot)

    assign = sub.add_parser("assign", help="print sequence and secondary structure of a structure")
    assign.add_argument("structure", help="a PDB ID or a local PDB/mmCIF path")
    assign.add_argument("--cache-dir", type=Path, default=Path("data/raw"))
    assign.set_defaults(func=cmd_assign)

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING, format="%(message)s"
    )
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
