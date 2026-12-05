"""Score every observed CST label occurrence for mapping review; scores are uncalibrated."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path

VERSION = "1.0"
BASE_SCORES = {"exact_gene": 75, "cst_index": 60, "alias": 45,
               "family": 40, "forced_review": 40, "complex_forced": 35,
               "ambiguous": 20, "unresolved": 0}


def score_record(record, entries=()):
    label = str(record.get("original_label") or "")
    genes = {str(g).strip().upper() for g in record.get("candidate_gene_symbols", []) if str(g).strip()}
    ids = list(record.get("candidate_uniprot_ids") or [])
    mapping_type = str(record.get("mapping_type") or "unresolved")
    score = BASE_SCORES.get(mapping_type, 20)
    reasons = [f"base {score}: {mapping_type}"]
    if not ids:
        score = 0
        reasons.append("no mapped accession: score 0")
    if not genes:
        score = min(score, 25)
        reasons.append("gene identity unavailable: cap 25")
    if len(genes) > 1:
        score -= 10
        reasons.append("multiple candidate genes: -10; may be a valid family")
    if re.search(r"[\x00-\x1f\ufffd]|--", label):
        score = min(score, 15)
        reasons.append("corrupted/fragmented text: cap 15")
    if "short_or_alias_prone" in record.get("flags", []):
        score -= 10
        reasons.append("short/alias-prone label: -10")
    # A whole modification label differs from a protein name containing a modification suffix.
    if re.fullmatch(r"\s*\(?\s*(?:Me|Ac|Ub|Ph)\d[^)]*\)?\s*", label, re.I):
        score = min(score, 10)
        reasons.append("standalone modification label: cap 10")
    matches = [e for e in entries if re.search(e["label_regex"], label, re.I)]
    expected, forbidden, ledger_ids = set(), set(), []
    ledger_checks = []
    for entry in matches:
        allowed = {g.upper() for g in entry.get("expected_gene_symbols", [])}
        denied = {g.upper() for g in entry.get("forbidden_gene_symbols", [])}
        expected.update(allowed)
        forbidden.update(denied)
        ledger_ids.append(entry["id"])
        if entry.get("expected_kind") == "non_protein_annotation":
            state = "draft_conflict" if ids or genes else "draft_consistent"
        elif genes & denied or (genes and allowed and not genes & allowed):
            state = "draft_conflict"
        elif not ids or not genes:
            state = "identity_unavailable"
        elif genes - allowed:
            state = "draft_extra_candidates"
        elif allowed - genes:
            state = "draft_partial_overlap"
        else:
            state = "draft_exact_set_match"
        ledger_checks.append(state)
    if "draft_conflict" in ledger_checks:
        score = min(score, 5)
        reasons.append("contradicts draft expected rule: cap 5")
    elif "draft_extra_candidates" in ledger_checks:
        score = min(score, 20)
        reasons.append("extra genes outside draft expected set: cap 20")
    elif "draft_partial_overlap" in ledger_checks:
        score = min(score, 40)
        reasons.append("draft expected set incomplete: cap 40")
    score = max(0, score)
    band = "unmapped" if not ids else "very_low" if score < 20 else "low" if score < 40 else "medium" if score < 65 else "higher"
    return {**record, "heuristic_score_0_100": score, "likelihood_band": band,
            "score_kind": "uncalibrated_review_heuristic", "probability_correct": "unavailable",
            "score_reasons": reasons, "ledger_status": "|".join(sorted(set(ledger_checks))) or "unreviewed",
            "ledger_ids": ledger_ids, "draft_expected_genes": sorted(expected),
            "draft_forbidden_genes": sorted(forbidden), "species_validation": "unavailable",
            "accession_gene_validation": "unavailable", "score_version": VERSION}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="New CSV output path (.tsv also supported)")
    parser.add_argument("--audit", type=Path, help="Optional existing audit JSON; omitted means inspect current application")
    parser.add_argument("--base-dir", type=Path, default=Path("MapKinase_WebApp"))
    parser.add_argument("--ledger", type=Path, default=Path(__file__).with_name("mapping_expected_ledger.json"))
    args = parser.parse_args()
    if args.output.suffix.lower() not in {".csv", ".tsv"}:
        parser.error("Output must end in .csv or .tsv.")
    delimiter = "," if args.output.suffix.lower() == ".csv" else "\t"
    # Refuse to overwrite a spreadsheet that may contain the user's annotations.
    if args.output.exists() or args.output.with_suffix(".summary.json").exists():
        parser.error("Choose a new output path; existing review files are preserved.")
    if args.audit:
        audit = json.loads(args.audit.read_text(encoding="utf-8"))
        records = audit["records"]
    else:
        from validation.mapping_audit import iter_records, _git
        audit = {"git_commit": _git("rev-parse", "HEAD"), "git_dirty": bool(_git("status", "--porcelain"))}
        records = list(iter_records(args.base_dir))
    if not records:
        parser.error("No CST label records found; check resources/base directory.")
    ledger_bytes = args.ledger.read_bytes()
    entries = json.loads(ledger_bytes)["entries"]
    rows = [score_record(r, entries) for r in records]
    rows.sort(key=lambda r: (r["heuristic_score_0_100"], r["pathway"], r["node_index"]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter=delimiter)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "|".join(map(str, v)) if isinstance(v, list) else "unavailable" if v is None else v for k, v in row.items()})
    summary = {"score_version": VERSION, "generated_at_utc": datetime.now(UTC).isoformat(),
               "score_kind": "uncalibrated_review_heuristic; not a probability or accuracy estimate",
               "ledger_quality": "draft; references and family policies need independent verification; no positive score bonus",
               "record_count": len(rows), "pathway_count": len({r['pathway'] for r in rows}),
               "bands": dict(Counter(r["likelihood_band"] for r in rows)),
               "source_commit": audit.get("git_commit", "unavailable"), "source_dirty": audit.get("git_dirty", "unavailable"),
               "audit_input": str(args.audit) if args.audit else "current_application",
               "ledger": str(args.ledger), "ledger_sha256": hashlib.sha256(ledger_bytes).hexdigest(),
               "output_format": args.output.suffix.lower().lstrip("."),
               "output_sha256": hashlib.sha256(args.output.read_bytes()).hexdigest(), "base_scores": BASE_SCORES}
    args.output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
