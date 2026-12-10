"""Create a complete independent-adjudication template from an audit inventory."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def build(audit_path: Path, output_dir: Path) -> int:
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    grouped = defaultdict(lambda: {"pathways": set(), "mapping_types": set(), "genes": set(), "accessions": set(), "count": 0})
    for record in list(audit.get("records") or []):
        label = str(record.get("original_label") or "").strip()
        if not label:
            continue
        item = grouped[label]
        item["count"] += 1
        item["pathways"].add(str(record.get("pathway") or ""))
        item["mapping_types"].add(str(record.get("mapping_type") or ""))
        item["genes"].update(str(x).upper() for x in list(record.get("candidate_gene_symbols") or []) if str(x).strip())
        item["accessions"].update(str(x).upper() for x in list(record.get("candidate_uniprot_ids") or []) if str(x).strip())
    rows = []
    for label in sorted(grouped, key=str.casefold):
        item = grouped[label]
        rows.append({
            "label": label,
            "occurrence_count": item["count"],
            "pathway_count": len(item["pathways"]),
            "current_mapping_types": "|".join(sorted(item["mapping_types"])),
            "current_candidate_genes": "|".join(sorted(item["genes"])),
            "current_candidate_accessions": "|".join(sorted(item["accessions"])),
            "expected_kind": "",
            "expected_gene_symbols": "",
            "expected_accessions": "",
            "forbidden_gene_symbols": "",
            "source_or_citation": "",
            "adjudication_status": "needs_adjudication"
        })
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else ["label", "adjudication_status"]
    with (output_dir / "mapping_ledger_template.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    (output_dir / "mapping_ledger_template.json").write_text(json.dumps({"source_audit": str(audit_path), "unique_label_count": len(rows), "records": rows}, indent=2), encoding="utf-8")
    return len(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    count = build(args.audit, args.output)
    print(json.dumps({"unique_label_count": count, "status": "needs_adjudication"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
