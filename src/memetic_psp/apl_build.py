"""Build the APL tables from experimental structures.

Pipeline: a list of PDB entries (a PISCES-style culled list keeps the set non-redundant and
high-resolution) -> mmCIF files from RCSB -> backbone torsions + secondary structure per chain
-> histogram counts per key -> normalised APL tables in one .npz file.
"""

from __future__ import annotations

import gzip
import logging
import shutil
import urllib.request
from collections.abc import Iterable, Iterator
from pathlib import Path

import numpy as np

from .apl import APL, N_CELLS, APLBuilder, apl_key, context_key, left_key, right_key
from .dssp import assign_secondary_structure
from .geometry import chains_from_structure
from .protein import AMINO_ACIDS

log = logging.getLogger(__name__)

RCSB_FILE_URL = "https://files.rcsb.org/download/{pdb_id}.cif.gz"
USER_AGENT = "memetic-psp/0.1 (academic research; structure-prediction histograms)"


def fetch_structure(pdb_id: str, cache_dir: Path, timeout: float = 60.0) -> Path | None:
    """Download one mmCIF.gz from RCSB into ``cache_dir``; return its path, or None on failure."""
    pdb_id = pdb_id.strip().lower()
    cache_dir.mkdir(parents=True, exist_ok=True)
    target = cache_dir / f"{pdb_id}.cif.gz"
    if target.exists() and target.stat().st_size > 0:
        return target

    url = RCSB_FILE_URL.format(pdb_id=pdb_id)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:  # noqa: S310
            partial = target.with_suffix(".part")
            with partial.open("wb") as handle:
                shutil.copyfileobj(response, handle)
        partial.replace(target)
        return target
    except Exception as exc:  # network and parse failures are expected for a few entries
        log.warning("could not download %s: %s", pdb_id, exc)
        target.with_suffix(".part").unlink(missing_ok=True)
        return None


def decompressed(path: Path, scratch_dir: Path) -> Path:
    """gemmi reads plain files most reliably; unpack a .gz into ``scratch_dir``."""
    if path.suffix != ".gz":
        return path
    scratch_dir.mkdir(parents=True, exist_ok=True)
    out = scratch_dir / path.name[: -len(".gz")]
    if not out.exists():
        with gzip.open(path, "rb") as src, out.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    return out


def observations(path: Path) -> Iterator[tuple[str, str, np.ndarray, np.ndarray]]:
    """Yield (sequence, secondary_structure, phi, psi) for each usable chain of a structure."""
    for chain in chains_from_structure(str(path)):
        phi, psi, _omega = chain.torsions()
        yield chain.sequence, assign_secondary_structure(chain), phi, psi


def accumulate(
    builder: APLBuilder,
    sequence: str,
    secondary: str,
    phi: np.ndarray,
    psi: np.ndarray,
    *,
    with_context: bool = True,
) -> None:
    """Add one chain's residues to every key they contribute to."""
    valid = np.isfinite(phi) & np.isfinite(psi)
    last = len(sequence) - 1
    for i in np.flatnonzero(valid):
        residue, ss = sequence[i], secondary[i]
        if residue not in AMINO_ACIDS:
            continue
        phi_i, psi_i = float(phi[i]), float(psi[i])
        builder.add_one(apl_key(residue, ss), phi_i, psi_i)
        if with_context and 0 < i < last:
            prev, prev_ss = sequence[i - 1], secondary[i - 1]
            nxt, nxt_ss = sequence[i + 1], secondary[i + 1]
            if prev in AMINO_ACIDS and nxt in AMINO_ACIDS:
                builder.add_one(context_key(prev, prev_ss, residue, ss, nxt, nxt_ss), phi_i, psi_i)
                builder.add_one(left_key(prev, prev_ss, residue, ss), phi_i, psi_i)
                builder.add_one(right_key(residue, ss, nxt, nxt_ss), phi_i, psi_i)


def build_from_ids(
    pdb_ids: Iterable[str],
    cache_dir: Path,
    *,
    with_context: bool = True,
    min_observations: int = 1,
) -> dict[str, APL]:
    """Download (or reuse) the given entries and build the APL tables from them."""
    builder = APLBuilder()
    scratch = cache_dir / "unpacked"
    for count, pdb_id in enumerate(pdb_ids, start=1):
        path = fetch_structure(pdb_id, cache_dir)
        if path is None:
            continue
        try:
            for sequence, secondary, phi, psi in observations(decompressed(path, scratch)):
                accumulate(builder, sequence, secondary, phi, psi, with_context=with_context)
        except Exception as exc:
            log.warning("could not process %s: %s", pdb_id, exc)
        if count % 100 == 0:
            log.info("processed %d entries, %d keys so far", count, len(builder.counts))
    return builder.build(min_observations=min_observations)


def save(tables: dict[str, APL], path: Path) -> None:
    """Store all tables in one compressed .npz as concatenated sparse cells and probabilities."""
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = list(tables)
    sizes = np.array([tables[k].cells.size for k in keys], dtype=np.int64)
    np.savez_compressed(
        path,
        keys=np.array(keys, dtype=object),
        counts=np.array([tables[k].n_observations for k in keys], dtype=np.int64),
        offsets=np.concatenate(([0], np.cumsum(sizes))),
        cells=(
            np.concatenate([tables[k].cells for k in keys]) if keys else np.empty(0, dtype=np.int32)
        ),
        prob=(
            np.concatenate([tables[k].prob for k in keys]).astype(np.float32)
            if keys
            else np.empty(0, dtype=np.float32)
        ),
    )


def load(path: Path) -> dict[str, APL]:
    """Read tables written by :func:`save`."""
    with np.load(path, allow_pickle=True) as data:
        keys = [str(k) for k in data["keys"]]
        counts, offsets = data["counts"], data["offsets"]
        cells, prob = data["cells"], data["prob"]
        tables: dict[str, APL] = {}
        for i, key in enumerate(keys):
            start, stop = int(offsets[i]), int(offsets[i + 1])
            table_cells = cells[start:stop].astype(np.int32)
            if table_cells.size and int(table_cells.max()) >= N_CELLS:
                raise ValueError(f"{path}: table {key!r} has an out-of-range cell index")
            table_prob = prob[start:stop].astype(np.float64)
            tables[key] = APL(
                cells=table_cells,
                prob=table_prob,
                n_observations=int(counts[i]),
                _cdf=np.cumsum(table_prob),
            )
    return tables
