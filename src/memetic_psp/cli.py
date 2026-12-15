"""Command-line entry point: ``memetic-psp <command>``."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from . import __version__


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
