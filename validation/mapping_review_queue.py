"""Rank the complete CST mapping ledger for independent manual adjudication."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def build(audit_path: Path, output_dir: Path) -> int:
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    grouped = defaultdict(lambda: {"count": 0, "pathways": set(), "genes": set(), "types": set(), "flags": set()})
    for record in list(audit.get("records") or []):
        label = str(record.get("original_label") or "").strip()
        if not label:
            continue
        item = grouped[label]
        item["count"] += 1
        item["pathways"].add(str(record.get("pathway") or ""))
        item["genes"].update(str(x).upper() for x in list(record.get("candidate_gene_symbols") or []) if str(x).strip())
        item["types"].add(str(record.get("mapping_type") or ""))
        item["flags"].update(str(x) for x in list(record.get("flags") or []) if str(x).strip())
    rows = []
    for label, item in grouped.items():
        flags = item["flags"]
        score = item["count"] * 2 + len(item["pathways"])
        if "non_exact_mapping" in flags:
            score += 20
        if "short_or_alias_prone" in flags:
            score += 25
        if "modification_or_site_label" in flags:
            score += 25
        if "no_candidate_accession" in flags:
            score += 10
        reasons = []
        if "short_or_alias_prone" in flags: reasons.append("alias/fragment risk")
        if "modification_or_site_label" in flags: reasons.append("modification label")
        if "non_exact_mapping" in flags: reasons.append("non-exact resolver path")
        if "no_candidate_accession" in flags: reasons.append("unresolved")
        rows.append({
            "priority_score": score,
            "label": label,
            "occurrence_count": item["count"],
            "pathway_count": len(item["pathways"]),
            "mapping_types": "|".join(sorted(item["types"])),
            "candidate_genes": "|".join(sorted(item["genes"])),
            "flags": "|".join(sorted(flags)),
            "review_reason": "; ".join(reasons) or "frequency/pathway impact",
            "adjudication_status": "needs_adjudication",
        })
    rows.sort(key=lambda row: (-int(row["priority_score"]), -int(row["occurrence_count"]), str(row["label"]).casefold()))
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else ["priority_score", "label", "adjudication_status"]
    with (output_dir / "mapping_review_queue.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    (output_dir / "mapping_review_queue.json").write_text(json.dumps({"source_audit": str(audit_path), "label_count": len(rows), "records": rows}, indent=2), encoding="utf-8")
    return len(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    count = build(args.audit, args.output)
    print(json.dumps({"label_count": count, "status": "needs_adjudication"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
