"""Compare the observational CST mapping inventory with an independent ledger."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any, Dict, List


def _load(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def adjudicate(audit_path: Path, ledger_path: Path, output_dir: Path) -> Dict[str, Any]:
    audit = _load(audit_path)
    ledger = _load(ledger_path)
    entries = list(ledger.get("entries") or [])
    rows: List[Dict[str, Any]] = []
    counts = {"CONSISTENT_WITH_LEDGER": 0, "CONFLICT": 0, "UNREVIEWED": 0}
    for record in list(audit.get("records") or []):
        label = str(record.get("original_label") or "")
        genes = {str(x).strip().upper() for x in list(record.get("candidate_gene_symbols") or []) if str(x).strip()}
        matches = [entry for entry in entries if re.search(str(entry.get("label_regex") or "a^"), label, flags=re.IGNORECASE)]
        if not matches:
            status = "UNREVIEWED"
            reason = "No independent ledger entry for this label."
            expected = []
            forbidden = []
            ledger_id = ""
        else:
            entry = matches[0]
            ledger_id = str(entry.get("id") or "")
            expected = [str(x).upper() for x in list(entry.get("expected_gene_symbols") or [])]
            forbidden = [str(x).upper() for x in list(entry.get("forbidden_gene_symbols") or [])]
            expected_kind = str(entry.get("expected_kind") or "")
            forbidden_hit = sorted(genes.intersection(forbidden))
            expected_hit = sorted(genes.intersection(expected))
            if forbidden_hit:
                status = "CONFLICT"
                reason = f"Forbidden candidate gene(s): {', '.join(forbidden_hit)}."
            elif expected_kind == "non_protein_annotation":
                status = "CONSISTENT_WITH_LEDGER" if not genes else "CONFLICT"
                reason = "Modification label remains unmapped." if status == "CONSISTENT_WITH_LEDGER" else "Modification label received protein candidate(s)."
            elif expected_hit:
                status = "CONSISTENT_WITH_LEDGER"
                reason = f"Candidate intersects expected set: {', '.join(expected_hit)}."
            else:
                status = "CONFLICT"
                reason = "No candidate intersects the independent expected gene set."
        counts[status] += 1
        rows.append({
            "pathway": record.get("pathway"), "node_id": record.get("node_id"), "original_label": label,
            "mapping_type": record.get("mapping_type"), "candidate_gene_symbols": "|".join(sorted(genes)),
            "ledger_id": ledger_id, "expected_gene_symbols": "|".join(expected),
            "forbidden_gene_symbols": "|".join(forbidden), "status": status, "reason": reason,
        })
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "mapping_adjudication.json").write_text(json.dumps({"audit": str(audit_path), "ledger": str(ledger_path), "counts": counts, "records": rows}, indent=2), encoding="utf-8")
    with (output_dir / "mapping_adjudication.csv").open("w", encoding="utf-8", newline="") as handle:
        fields = list(rows[0]) if rows else ["status"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--ledger", type=Path, default=Path(__file__).with_name("mapping_expected_ledger.json"))
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    counts = adjudicate(args.audit, args.ledger, args.output)
    print(json.dumps(counts, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
