"""Classify remaining CST labels into manual-review and lower-risk queues."""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path


MANUAL_TYPES = {"alias", "family", "ambiguous", "unresolved", "forced_review", "complex_forced"}


def build(audit_path: Path, adjudication_path: Path, output_dir: Path) -> dict[str, int]:
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    adjudication = json.loads(adjudication_path.read_text(encoding="utf-8"))
    reviewed_labels = {str(row.get("original_label") or "") for row in adjudication.get("records", []) if str(row.get("status") or "") != "UNREVIEWED"}
    grouped = defaultdict(list)
    for record in audit.get("records", []):
        label = str(record.get("original_label") or "").strip()
        if label and label not in reviewed_labels:
            grouped[label].append(record)
    rows = []
    for label, records in grouped.items():
        types = {str(r.get("mapping_type") or "").lower() for r in records}
        genes = {str(g).upper() for r in records for g in list(r.get("candidate_gene_symbols") or []) if str(g).strip()}
        flags = {str(f) for r in records for f in list(r.get("flags") or []) if str(f).strip()}
        reasons = []
        if types.intersection(MANUAL_TYPES): reasons.append("non-exact/curated/ambiguous resolver path")
        if len(genes) != 1: reasons.append("zero or multiple candidate genes")
        if len(label) <= 3 or not re.fullmatch(r"[A-Za-z0-9α-ωΑ-ΩβγδΔΓ_./()+' -]+", label): reasons.append("short or fragmented label")
        if "modification_or_site_label" in flags: reasons.append("modification/site-like label")
        if "short_or_alias_prone" in flags: reasons.append("alias-prone label")
        manual = bool(reasons)
        rows.append({
            "label": label, "occurrence_count": len(records), "pathway_count": len({str(r.get('pathway') or '') for r in records}),
            "mapping_types": "|".join(sorted(types)), "candidate_genes": "|".join(sorted(genes)),
            "flags": "|".join(sorted(flags)), "queue": "manual_review_required" if manual else "lower_risk_reference_check",
            "review_reasons": "; ".join(reasons) if reasons else "single exact/index candidate without structural warning; still not verified",
        })
    rows.sort(key=lambda r: (r["queue"], -int(r["occurrence_count"]), str(r["label"]).casefold()))
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else ["label", "queue"]
    for queue in ("manual_review_required", "lower_risk_reference_check"):
        subset = [r for r in rows if r["queue"] == queue]
        with (output_dir / f"{queue}.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader(); writer.writerows(subset)
    (output_dir / "triage.json").write_text(json.dumps({"source_audit": str(audit_path), "source_adjudication": str(adjudication_path), "unique_unreviewed_labels": len(rows), "records": rows}, indent=2), encoding="utf-8")
    return {"unique_unreviewed_labels": len(rows), "manual_review_required": sum(r["queue"] == "manual_review_required" for r in rows), "lower_risk_reference_check": sum(r["queue"] == "lower_risk_reference_check" for r in rows)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--adjudication", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(build(args.audit, args.adjudication, args.output), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
