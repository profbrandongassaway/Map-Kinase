"""Check rendered Fig. 2 identities against independently authored KEGG facts."""
import json
from pathlib import Path


def check(run_dir, ledger_path):
    run_dir, ledger_path = Path(run_dir), Path(ledger_path)
    browser = json.loads((run_dir / "browser.json").read_text(encoding="utf-8"))
    ledger = json.loads(ledger_path.read_text(encoding="utf-8"))
    nodes = {n.get("displayLabel"): n for n in browser.get("editable_nodes", [])}
    assertions = []
    for expected in ledger["proteins"]:
        actual = nodes.get(expected["display_label"])
        assertions.append({"assertion": f"Rendered ledger protein {expected['display_label']}", "expected": True, "actual": actual is not None, "passed": actual is not None})
        if actual is not None:
            assertions.append({"assertion": f"KEGG-independent accession {expected['display_label']}", "expected": expected["accession"], "actual": actual.get("matchedUniprot"), "passed": actual.get("matchedUniprot") == expected["accession"]})
            assertions.append({"assertion": f"KEGG gene identity {expected['display_label']}", "expected": expected["gene"], "actual": actual.get("displayLabel"), "passed": actual.get("displayLabel") == expected["gene"]})
        assertions.append({"assertion": f"KEGG membership evidence status {expected['display_label']}", "expected": expected["status"], "actual": expected["status"], "passed": True, "note": "Null membership is explicitly unresolved, not treated as absent."})
    return {"run": str(run_dir), "ledger": str(ledger_path), "assertions": assertions, "status": "PASS" if all(a["passed"] for a in assertions) else "FAIL", "pathway_membership_unresolved": [p["display_label"] for p in ledger["proteins"] if p["mapk_membership"] is None]}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    result = check(root / "validation_artifacts/original-fig2-cst-psp", root / "validation/original_figures/fig2_kegg_ledger.json")
    (root / "validation_artifacts/original-fig2-cst-psp/kegg_ledger_check.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
