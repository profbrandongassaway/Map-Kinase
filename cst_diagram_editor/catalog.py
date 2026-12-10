"""Match score rows to current CST sidecar nodes."""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path, PurePosixPath
from typing import Any

from MapKinase_WebApp.mk_cst_curation import original_label, saved_accessions


ROOT = Path(__file__).resolve().parents[1]
CST_ROOT = ROOT / "stored_pathways" / "cst"
SCORE_FILE = Path(__file__).with_name("cst-label-scores.csv")
REVIEW_FILE = Path(__file__).with_name("reviews.json")
PROTEOME_FILE = Path(__file__).with_name("UP000005640_9606.fasta.gz")
NODE_KEY = tuple[str, str]


def load_proteome_sources(path: Path) -> dict[str, str]:
    stat = path.stat()
    return _read_proteome_sources(path.resolve(), stat.st_mtime_ns, stat.st_size)


@lru_cache(maxsize=1)
def _read_proteome_sources(path: Path, mtime_ns: int, size: int) -> dict[str, str]:
    sources = {}
    with gzip.open(path, "rb") as fasta:
        for line in fasta:
            if not line.startswith((b">sp|", b">tr|")):
                continue
            header = line.split(b"|", 2)
            if len(header) != 3 or not header[1]:
                raise ValueError("Invalid UniProt FASTA header.")
            source = "Swiss-Prot" if header[0] == b">sp" else "TrEMBL"
            accession = header[1].decode("ascii").upper()
            if sources.setdefault(accession, source) != source:
                raise ValueError(f"The FASTA lists {accession} under both UniProt sources.")
    if not sources:
        raise ValueError("The FASTA has no Swiss-Prot or TrEMBL headers.")
    return sources


def review_values(node: dict[str, Any]) -> dict[str, Any]:
    values = {
        "display_label": str(node.get("displayLabel") or node.get("display_label") or node.get("label") or node.get("annotation") or original_label(node)).strip(),
        "uniprot_ids": saved_accessions(node),
    }
    if node.get("complex_components"):
        values["complex_components"] = node["complex_components"]
    return values


def is_mapping_node(node: dict[str, Any]) -> bool:
    return (
        str(node.get("mappingType") or node.get("mapping_type") or "").lower() not in {"shape", "text", "metabolite_dataset"}
        and str(node.get("shapeType") or node.get("shape_type") or "").lower() not in {"text", "legend"}
        and not node.get("isCompoundNode")
        and not node.get("isDrawingShape")
    )


@dataclass
class Node:
    id: str
    index: int
    source: dict[str, Any]
    score: dict[str, Any] | None = None

    @property
    def label(self) -> str:
        return original_label(self.source)


@dataclass
class Pathway:
    key: str
    file: Path
    sidecar: Path
    contents: bytes
    state: dict[str, Any]
    nodes: dict[str, Node] = field(default_factory=dict)

    @property
    def name(self) -> str:
        return self.file.stem


class Catalog:
    def __init__(self, root: Path = CST_ROOT):
        self.root = root.resolve(strict=True)
        self.pathways: dict[str, Pathway] = {}
        for file in sorted(self.root.rglob("*.ai"), key=lambda path: (path.stem.casefold(), path.as_posix().casefold())):
            if not file.is_file():
                continue
            sidecar = file.with_suffix(".mapkinase.json")
            if not file.resolve().is_relative_to(self.root) or not sidecar.resolve().is_relative_to(self.root):
                raise ValueError(f"CST file resolves outside the catalog: {file}")
            key = file.relative_to(self.root).as_posix()
            contents = sidecar.read_bytes()
            state = json.loads(contents)
            if not isinstance(state, dict) or not isinstance(state.get("nodes"), list):
                raise ValueError(f"Missing node list in {sidecar}")
            pathway = Pathway(key, file, sidecar, contents, state)
            seen = set()
            for index, source in enumerate(state["nodes"]):
                if not isinstance(source, dict):
                    raise ValueError(f"Invalid node at index {index} in {sidecar}")
                node_id = str(source.get("id") or source.get("node_id") or "").strip()
                if node_id and node_id in seen:
                    raise ValueError(f"Duplicate node ID {node_id!r} in {sidecar}")
                seen.add(node_id)
                if is_mapping_node(source):
                    if not node_id:
                        raise ValueError(f"Missing mapping node ID at index {index} in {sidecar}")
                    pathway.nodes[node_id] = Node(node_id, index, source)
            self.pathways[key] = pathway
        if not self.pathways:
            raise ValueError(f"No CST pathways found in {self.root}")

    def import_scores(self, score_file: Path, reviews: dict[NODE_KEY, dict] | None = None) -> Counter:
        reviews = reviews or {}
        keys = {key.casefold(): key for key in self.pathways}
        stats = Counter(matched=0, unmatched=0, stale=0)
        seen = set()
        for pathway in self.pathways.values():
            for node in pathway.nodes.values():
                node.score = None
        delimiter = "\t" if score_file.suffix.lower() == ".tsv" else ","
        with score_file.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            required = {"pathway_file", "node_id", "node_index", "original_label",
                        "candidate_uniprot_ids", "candidate_gene_symbols", "heuristic_score_0_100"}
            if not required.issubset(reader.fieldnames or []):
                raise ValueError(f"Missing CST score columns in {score_file}")
            for row in reader:
                parts = PurePosixPath(row["pathway_file"].replace("\\", "/")).parts
                markers = [i for i in range(len(parts) - 1) if
                           (parts[i].casefold(), parts[i + 1].casefold()) == ("stored_pathways", "cst")]
                relative = "/".join(parts[markers[-1] + 2:] if markers else parts)
                key = keys.get(relative.casefold())
                node_id = row["node_id"]
                node = self.pathways[key].nodes.get(node_id) if key else None
                if node is None:
                    stats["unmatched"] += 1
                    continue
                identity = (key, node_id)
                if identity in seen:
                    raise ValueError(f"Duplicate score row for {key}, node {node_id}")
                seen.add(identity)
                candidates = _split_csv_list(row["candidate_uniprot_ids"])
                score = int(row["heuristic_score_0_100"])
                if not 0 <= score <= 100:
                    raise ValueError(f"Invalid score for {key}, node {node_id}")
                current = saved_accessions(node.source)
                review = reviews.get(identity, {})
                baseline = review.get("before", {}).get("uniprot_ids")
                assigned = review.get("changes", {}).get("uniprot_ids")
                matching_ids = candidates == current or (candidates == baseline and current == assigned)
                if int(row["node_index"]) != node.index or row["original_label"] != node.label or not matching_ids:
                    stats["stale"] += 1
                    continue
                node.score = {
                    "value": score,
                    "band": row.get("likelihood_band", ""),
                    "reasons": _split_csv_list(row.get("score_reasons")),
                    "genes": _split_csv_list(row["candidate_gene_symbols"]),
                    "accessions": candidates,
                    "mapping_type": row.get("mapping_type", ""),
                    "mapping_confidence": row.get("mapping_confidence", ""),
                    "mapping_notes": row.get("mapping_notes", ""),
                    "flags": _split_csv_list(row.get("flags")),
                    "ledger_status": row.get("ledger_status", ""),
                    "draft_expected_genes": _split_csv_list(row.get("draft_expected_genes")),
                    "draft_forbidden_genes": _split_csv_list(row.get("draft_forbidden_genes")),
                }
                stats["matched"] += 1
        stats["unscored"] = sum(node.score is None for pathway in self.pathways.values() for node in pathway.nodes.values())
        return stats


def _split_csv_list(value: str | None) -> list[str]:
    return [item.strip() for item in (value or "").split("|") if item.strip()]
