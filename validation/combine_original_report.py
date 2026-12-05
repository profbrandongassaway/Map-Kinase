"""Create the machine-readable combined original-input evidence summary."""
import json
from pathlib import Path


root = Path(__file__).resolve().parents[1]
out = root / "validation_artifacts"
psp = json.loads((out / "original-figures-psp-summary.json").read_text(encoding="utf-8"))
kegg = json.loads((out / "original-fig2-cst-psp/kegg_ledger_check.json").read_text(encoding="utf-8"))
identity = json.loads((out / "original-fig2-cst-psp/independent_ledger_check.json").read_text(encoding="utf-8"))
result = {
    "scope": "Current application original-input reproductions",
    "historical_application_comparison": False,
    "runs": psp["runs"],
    "fig2_independent_identity_and_site_ledger": identity,
    "fig2_independent_kegg_ledger": kegg,
    "limitations": [
        "PSP results validate propagation from the integrated Regulatory_sites.gz resource, not independent PSP biological truth.",
        "KEGG gene identifiers and Fos MAPK membership are independently recorded; Creb1, Srf and Ets1 direct mmu04010 membership remain unresolved.",
        "No biological correctness claim is made for unmapped CST nodes or unmatched PSP rows."
    ]
}
(out / "original-figures-combined-evidence.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"output": str(out / "original-figures-combined-evidence.json"), "psp_runs": len(result["runs"]), "kegg_status": kegg["status"], "identity_status": identity["status"]}, indent=2))
