"""Extract a focused manual-review packet from a CST mapping audit."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path


DEFAULT_PATTERNS = [r"^CaM$", r"^40S$", r"^RIP$", r"^SNAP25$", r"^II$", r"^SR$", r"^--cat$", r"^NF", r"^G$", r"^Ga$", r"^TIM$"]


def build(audit_path: Path, output_dir: Path, patterns: list[str], include_short: bool = True) -> int:
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    compiled = [re.compile(pattern, re.IGNORECASE) for pattern in patterns]
    rows = []
    for record in list(audit.get("records") or []):
        label = str(record.get("original_label") or "")
        flags = set(str(x) for x in list(record.get("flags") or []))
        if not any(rx.search(label) for rx in compiled) and not (include_short and "short_or_alias_prone" in flags and len(label) <= 5):
            continue
        rows.append({
            "pathway": record.get("pathway"),
            "pathway_file": record.get("pathway_file"),
            "node_index": record.get("node_index"),
            "node_id": record.get("node_id"),
            "original_label": label,
            "mapping_type": record.get("mapping_type"),
            "mapping_confidence": record.get("mapping_confidence"),
            "candidate_gene_symbols": "|".join(record.get("candidate_gene_symbols") or []),
            "candidate_uniprot_ids": "|".join(record.get("candidate_uniprot_ids") or []),
            "mapping_notes": record.get("mapping_notes"),
            "flags": "|".join(record.get("flags") or []),
            "audit_status": "needs_manual_context_review",
        })
    rows.sort(key=lambda row: (str(row["original_label"]).casefold(), str(row["pathway"]).casefold(), int(row["node_index"] or 0)))
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else ["original_label", "audit_status"]
    with (output_dir / "manual_review_packet.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    (output_dir / "manual_review_packet.json").write_text(json.dumps({"source_audit": str(audit_path), "patterns": patterns, "record_count": len(rows), "records": rows}, indent=2, ensure_ascii=False), encoding="utf-8")
    return len(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--pattern", action="append", dest="patterns", default=None, help="Regex for labels to include; repeatable")
    parser.add_argument("--include-short", action="store_true", help="Also include all short/alias-prone labels")
    args = parser.parse_args()
    count = build(args.audit, args.output, args.patterns or DEFAULT_PATTERNS, include_short=args.include_short if args.patterns else True)
    print(json.dumps({"record_count": count, "status": "needs_manual_context_review"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
