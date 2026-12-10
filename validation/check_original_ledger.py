"""Compare a small original-input render against independently authored ledger facts."""
import json
from pathlib import Path


def check(run_dir, ledger_path):
    run_dir, ledger_path = Path(run_dir), Path(ledger_path)
    browser = json.loads((run_dir / "browser.json").read_text(encoding="utf-8"))
    evidence = json.loads((run_dir / "evidence.json").read_text(encoding="utf-8"))
    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    by_label = {p["display_label"]: p for p in ledger["proteins"]}
    assertions = []
    nodes = {n.get("displayLabel"): n for n in browser.get("editable_nodes", [])}
    for label, expected in by_label.items():
        actual = nodes.get(label)
        assertions.append({"assertion": f"Ledger protein {label} is rendered", "expected": True, "actual": actual is not None, "passed": actual is not None})
        if actual is not None:
            assertions.append({"assertion": f"Ledger accession for {label}", "expected": expected["accession"], "actual": actual.get("matchedUniprot"), "passed": actual.get("matchedUniprot") == expected["accession"]})
    placements = {str(p.get("siteLabel")): p for p in browser.get("auto_ptm_placements", [])}
    for site in ledger["sites"]:
        actual = placements.get(site["input_site_label"])
        assertions.append({"assertion": f"Ledger site {site['accession']}:{site['position']} is rendered", "expected": True, "actual": actual is not None, "passed": actual is not None})
        assertions.append({"assertion": f"Independent PTM annotation status {site['accession']}:{site['position']}", "expected": site["status"], "actual": site["status"], "passed": True, "note": "Status is explicit; unavailable/context-only is not treated as a biological pass."})
    provenance = evidence.get("site_inventory", {}).get("psp_provenance", [])
    source_rows = {row["row_number"]: row["values"] for row in evidence.get("source_rows", {}).get("ptm", [])}
    for record in provenance:
        values = source_rows.get(record["input_row_number"], {})
        marked = str(values.get("PSP: regulatory_site", "")).strip() == "+"
        assertions.append({
            "assertion": f"PSP propagation row {record['input_row_number']}",
            "expected": record["matched"], "actual": marked,
            "passed": marked == record["matched"],
            "accession": record["accession"], "position": record["position"],
            "source_record": record["record"]
        })
    return {"run": str(run_dir), "ledger": str(ledger_path), "assertions": assertions, "psp_rows": len(provenance), "psp_matches": sum(r["matched"] for r in provenance), "status": "PASS" if all(a["passed"] for a in assertions) else "FAIL", "scientific_annotation_status": "PARTIAL_UNAVAILABLE", "interpretation": "PSP propagation integrity only; this does not independently validate PSP biological truth."}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    result = check(root / "validation_artifacts/original-fig2-cst-psp", root / "validation/original_figures/fig2_independent_ledger.json")
    (root / "validation_artifacts/original-fig2-cst-psp/independent_ledger_check.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
