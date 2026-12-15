"""Select the non-redundant set of PDB entries the APL tables are mined from.

The thesis used a culled PISCES list. The equivalent today is an RCSB search that filters by
experimental method and resolution and returns one representative per sequence-identity cluster,
which keeps over-studied families (lysozyme, haemoglobin) from dominating the histograms.
"""

from __future__ import annotations

import json
import logging
import urllib.request
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
USER_AGENT = "memetic-psp/0.1 (academic research; structure-prediction histograms)"
PAGE_SIZE = 1000


@dataclass(frozen=True)
class CullSpec:
    """Filters defining the non-redundant training set."""

    max_resolution: float = 1.8
    sequence_identity: int = 30  # cluster cutoff in percent: 30, 40, 50, 70, 90, 95 or 100
    method: str = "X-ray"

    def query(self, start: int, rows: int) -> dict:
        return {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": [
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "rcsb_entry_info.experimental_method",
                            "operator": "exact_match",
                            "value": self.method,
                        },
                    },
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "rcsb_entry_info.resolution_combined",
                            "operator": "less_or_equal",
                            "value": self.max_resolution,
                        },
                    },
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "entity_poly.rcsb_entity_polymer_type",
                            "operator": "exact_match",
                            "value": "Protein",
                        },
                    },
                ],
            },
            "return_type": "polymer_entity",
            "request_options": {
                "group_by": {
                    "aggregation_method": "sequence_identity",
                    "similarity_cutoff": self.sequence_identity,
                },
                "group_by_return_type": "representatives",
                "paginate": {"start": start, "rows": rows},
                "results_content_type": ["experimental"],
            },
        }


def fetch_cull_list(spec: CullSpec = CullSpec(), limit: int | None = None) -> list[str]:
    """Return representative PDB entry IDs, one per sequence cluster, newest API call each time."""
    ids: list[str] = []
    seen: set[str] = set()
    start = 0
    while limit is None or len(ids) < limit:
        rows = PAGE_SIZE if limit is None else min(PAGE_SIZE, limit - len(ids))
        payload = json.dumps(spec.query(start, rows)).encode()
        request = urllib.request.Request(
            SEARCH_URL,
            data=payload,
            headers={"Content-Type": "application/json", "User-Agent": USER_AGENT},
        )
        with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
            body = json.load(response)
        batch = body.get("result_set", [])
        if not batch:
            break
        for item in batch:
            # Identifiers are polymer entities ("1L2Y_1"); the APL build works per entry.
            entry = item["identifier"].split("_", 1)[0]
            if entry not in seen:
                seen.add(entry)
                ids.append(entry)
        log.info("cull list: %d entries after %d results", len(ids), start + len(batch))
        start += len(batch)
        if start >= body.get("group_by_count", 0):
            break
    return ids[:limit] if limit is not None else ids


def write_cull_list(ids: list[str], path: Path, spec: CullSpec = CullSpec()) -> None:
    """Save the list so a build is reproducible without re-querying RCSB."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        f"# non-redundant PDB set from RCSB search\n"
        f"# method={spec.method} max_resolution={spec.max_resolution} "
        f"sequence_identity={spec.sequence_identity}%\n"
        f"# entries={len(ids)}\n"
    )
    path.write_text(header + "\n".join(ids) + "\n")


def read_cull_list(path: Path) -> list[str]:
    """Read a list written by :func:`write_cull_list`, ignoring '#' comments."""
    return [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]
