"""Inventory and audit CST node mappings without changing production mappings.

This is an observational runner.  It uses the CST catalog, saved overlay state,
and production label resolver, then writes an inventory for independent
adjudication.  It deliberately does not decide that a mapping is biologically
correct: ``audit_status`` is ``unverified`` until an independent truth ledger is
provided.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List

from MapKinase_WebApp.mk_cst_curation import CURATED_LABEL, curated_mapping, saved_accessions
from MapKinase_WebApp.m7_cst_viewer import (
    _map_cst_text_nodes,
    _resolve_cst_label_mapping,
    get_cst_pathway_catalog,
    load_cst_overlay_state,
)


_MODIFICATION_LABEL = re.compile(
    r"(?:\(|\b)(?:ME\d|AC\d|PH\d|UB\d|SUMO\d|P\d+|S\d+|T\d+|Y\d+)(?:[,/) ]|$)",
    re.IGNORECASE,
)
_SHORT_AMBIGUOUS = {"RAC", "HIF1", "CIP1", "CIP", "ME1", "ME2", "ME3", "TAZ", "YAP", "ATM", "ATR"}


def _git(*args: str) -> str:
    try:
        return subprocess.check_output(["git", *args], text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "unavailable"


def _classify_label(label: str, mapping: Dict[str, Any]) -> List[str]:
    text = str(label or "").strip()
    upper = text.upper()
    flags: List[str] = []
    if _MODIFICATION_LABEL.search(text) or re.search(r"\(ME\d|\(AC\d|\(PH\d|\(UB\d", upper):
        flags.append("modification_or_site_label")
    if upper in _SHORT_AMBIGUOUS or len(re.sub(r"[^A-Z0-9]", "", upper)) <= 3:
        flags.append("short_or_alias_prone")
    if str(mapping.get("mapping_type") or "").lower() in {"alias", "family", "ambiguous", "forced_review", "complex_forced"}:
        flags.append("non_exact_mapping")
    if not list(mapping.get("suggested_uniprot_ids") or []):
        flags.append("no_candidate_accession")
    return flags


def _mapping_from_saved_node(node: Dict[str, Any], file_path: Path) -> Dict[str, Any]:
    manual = curated_mapping(node)
    if manual is not None:
        return manual
    mapping_type = str(node.get("mappingType") or node.get("mapping_type") or "").strip()
    ids = saved_accessions(node)
    genes = [str(x).strip().upper() for x in list(node.get("suggested_gene_symbols") or node.get("suggestedGeneSymbols") or []) if str(x).strip()]
    if mapping_type or ids or genes:
        return {
            "mapping_type": mapping_type or ("cst_index" if ids else "unresolved"),
            "suggested_uniprot_ids": ids,
            "suggested_gene_symbols": genes,
            "confidence": node.get("mappingConfidence") or node.get("mapping_confidence"),
            "notes": node.get("mappingNotes") or node.get("notes"),
        }
    return _resolve_cst_label_mapping(str(node.get("originalLabel") or node.get("label") or node.get("displayLabel") or ""), file_path)


def iter_records(base_dir: Path) -> Iterable[Dict[str, Any]]:
    catalog = get_cst_pathway_catalog(base_dir)
    for pathway in catalog:
        file_path = Path(str(pathway.get("file_path") or ""))
        pathway_name = str(pathway.get("name") or file_path.stem)
        state = load_cst_overlay_state(file_path)
        nodes = list(state.get("nodes") or []) if isinstance(state, dict) else []
        source = "saved_overlay" if nodes else "production_pdf_extraction"
        if not nodes:
            nodes = list(_map_cst_text_nodes(str(file_path)))
        for index, raw in enumerate(nodes):
            if not isinstance(raw, dict):
                continue
            if raw.get(CURATED_LABEL):
                label = str(raw.get("originalLabel") or "").strip()
            else:
                label = str(raw.get("originalLabel") or raw.get("displayLabel") or raw.get("label") or raw.get("annotation") or "").strip()
            if (not label and not raw.get(CURATED_LABEL)) or str(raw.get("mappingType") or "").lower() in {"shape", "text"}:
                continue
            mapping = _mapping_from_saved_node(raw, file_path) if source == "saved_overlay" else dict(raw.get("mapping") or {})
            mapping_type = str(mapping.get("mapping_type") or mapping.get("mappingType") or "unresolved")
            ids = [str(x).strip().upper() for x in list(mapping.get("suggested_uniprot_ids") or []) if str(x).strip()]
            genes = [str(x).strip().upper() for x in list(mapping.get("suggested_gene_symbols") or []) if str(x).strip()]
            yield {
                "pathway": pathway_name,
                "pathway_file": str(file_path),
                "node_index": index,
                "node_id": str(raw.get("id") or raw.get("node_id") or f"{pathway.get('id','')}:{index}"),
                "original_label": label,
                "mapping_type": mapping_type,
                "mapping_confidence": mapping.get("confidence"),
                "candidate_uniprot_ids": ids,
                "candidate_gene_symbols": genes,
                "mapping_notes": str(mapping.get("notes") or ""),
                "source": source,
                "flags": _classify_label(label, mapping),
                "audit_status": "unverified",
                "audit_reason": "Independent expected mapping ledger not supplied.",
            }


def run(output_dir: Path, base_dir: Path) -> Dict[str, Any]:
    records = list(iter_records(base_dir))
    output_dir.mkdir(parents=True, exist_ok=True)
    json_path = output_dir / "cst_mapping_audit.json"
    csv_path = output_dir / "cst_mapping_audit.csv"
    summary = {
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_dirty": bool(_git("status", "--porcelain")),
        "base_dir": str(base_dir.resolve()),
        "record_count": len(records),
        "pathway_count": len({r["pathway"] for r in records}),
        "unverified_count": len(records),
        "flag_counts": {},
        "mapping_type_counts": {},
        "records": records,
    }
    for record in records:
        mt = record["mapping_type"]
        summary["mapping_type_counts"][mt] = summary["mapping_type_counts"].get(mt, 0) + 1
        for flag in record["flags"]:
            summary["flag_counts"][flag] = summary["flag_counts"].get(flag, 0) + 1
    json_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    fields = [
        "pathway", "pathway_file", "node_index", "node_id", "original_label",
        "mapping_type", "mapping_confidence", "candidate_uniprot_ids",
        "candidate_gene_symbols", "mapping_notes", "source", "flags",
        "audit_status", "audit_reason",
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            row = dict(record)
            row["candidate_uniprot_ids"] = "|".join(record["candidate_uniprot_ids"])
            row["candidate_gene_symbols"] = "|".join(record["candidate_gene_symbols"])
            row["flags"] = "|".join(record["flags"])
            writer.writerow(row)
    (output_dir / "README.txt").write_text(
        "This is an observational inventory of current CST mappings.\\n"
        "audit_status=unverified is intentional: no independent truth ledger was supplied.\\n"
        "Do not edit production mappings from this file without adjudication.\\n",
        encoding="utf-8",
    )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="Directory for audit JSON/CSV evidence")
    parser.add_argument("--base-dir", type=Path, default=Path("MapKinase_WebApp"), help="Application base directory")
    args = parser.parse_args()
    summary = run(args.output, args.base_dir)
    print(json.dumps({k: summary[k] for k in ("record_count", "pathway_count", "mapping_type_counts", "flag_counts")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
