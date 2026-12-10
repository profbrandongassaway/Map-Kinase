"""Summarize integrated PSP propagation for original-input reproduction runs."""
import json
from pathlib import Path


def check(run_dir):
    run_dir = Path(run_dir)
    evidence = json.loads((run_dir / "evidence.json").read_text(encoding="utf-8"))
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    records = evidence.get("site_inventory", {}).get("psp_provenance", [])
    source = {r["row_number"]: r["values"] for r in evidence["source_rows"]["ptm"]}
    mismatches = []
    for record in records:
        marked = str(source.get(record["input_row_number"], {}).get("PSP: regulatory_site", "")).strip() == "+"
        if marked != record["matched"]:
            mismatches.append({"input_row_number": record["input_row_number"], "accession": record["accession"], "position": record["position"], "expected_mark": record["matched"], "actual_mark": marked})
    psp_resource = next((r for r in manifest["resources"] if r["path"].endswith("Regulatory_sites.gz")), None)
    return {"run": str(run_dir), "status": "PASS" if not mismatches else "FAIL", "input_rows": len(records), "psp_matches": sum(r["matched"] for r in records), "psp_unmatched": sum(not r["matched"] for r in records), "propagation_mismatches": mismatches, "psp_resource": psp_resource, "interpretation": "Propagation integrity only; same-source PSP data is not an independent biological truth oracle."}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    runs = [root / "validation_artifacts" / name for name in ["original-fig1a-cst-psp", "original-fig1b-cst-psp", "original-fig2-cst-psp"]]
    result = {"runs": [check(run) for run in runs]}
    out = root / "validation_artifacts" / "original-figures-psp-summary.json"
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"runs": [{k: v[k] for k in ["run", "status", "input_rows", "psp_matches", "psp_unmatched"]} for v in result["runs"]]}, indent=2))
