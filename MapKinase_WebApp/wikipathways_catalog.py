"""Pathway IDs and names from the local WikiPathways index files.

Parsing a full index (55 MB for human) briefly needs ~500 MB of memory, but the
pathway dropdown only needs each pathway's ID, name and species. Those rows are
saved next to the index as ``*.catalog.json`` and reused while the index is
unchanged. The Docker build writes them ahead of time (``prebuild``).
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from pathlib import Path

FORMAT_VERSION = 2

_SIGNATURES: dict[tuple, str] = {}


def _signature(index_path: Path) -> str:
    # Based on the file's content, not its modification time: copying files into a
    # Docker image can change the timestamp, which made the prebuilt catalog look
    # stale on the server and forced the 500 MB parse there.
    stat = index_path.stat()
    key = (str(index_path), stat.st_size, stat.st_mtime_ns)
    if key not in _SIGNATURES:
        digest = hashlib.sha256()
        with index_path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                digest.update(chunk)
        _SIGNATURES[key] = f"{FORMAT_VERSION}:{stat.st_size}:{digest.hexdigest()}"
    return _SIGNATURES[key]


def _candidates(index_path: Path):
    name = index_path.stem + ".catalog.json"
    yield index_path.with_name(name)
    yield Path(tempfile.gettempdir()) / "mapkinase" / name


def _parse(index_path: Path) -> dict:
    payload = json.loads(index_path.read_text(encoding="utf-8"))
    pathways = payload.get("pathways") if isinstance(payload, dict) else None
    meta = payload.get("meta") if isinstance(payload, dict) else {}
    rows = []
    for row in pathways if isinstance(pathways, list) else []:
        if isinstance(row, dict):
            path_id = str(row.get("pathway_id") or row.get("id") or row.get("wpid") or "").strip().upper()
            rows.append([path_id, str(row.get("name") or "").strip(), str(row.get("species") or "")])
    return {
        "has_pathways": isinstance(pathways, list),
        "meta_is_dict": isinstance(meta, dict),
        "meta_species": str(meta.get("species") or "") if isinstance(meta, dict) else "",
        "rows": rows,
    }


def index_rows(index_path: Path) -> dict:
    """Return ``{"has_pathways", "meta_is_dict", "meta_species", "rows": [[id, name, species], ...]}`` for one index."""
    signature = _signature(index_path)
    for candidate in _candidates(index_path):
        try:
            data = json.loads(candidate.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if data.get("signature") == signature:
            return data
    data = dict(_parse(index_path), signature=signature)
    for candidate in _candidates(index_path):
        partial = candidate.with_name(f"{candidate.name}.{os.getpid()}.partial")
        try:
            candidate.parent.mkdir(parents=True, exist_ok=True)
            partial.write_text(json.dumps(data, separators=(",", ":")), encoding="utf-8")
            os.replace(partial, candidate)
            break
        except OSError:
            partial.unlink(missing_ok=True)
    return data


def prebuild(index_dir: Path | None = None) -> None:
    """Save the catalog rows for every WikiPathways index (run by the Docker build)."""
    index_dir = Path(index_dir) if index_dir is not None else Path(__file__).resolve().parent / "index_files"
    for index_path in sorted(index_dir.glob("wikipathways_index_*.json")):
        if index_path.name.endswith(".catalog.json"):
            continue
        print(f"{index_path.name}: {len(index_rows(index_path)['rows'])} pathways ready")


if __name__ == "__main__":
    prebuild()
