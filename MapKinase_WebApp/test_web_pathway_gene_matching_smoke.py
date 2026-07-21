import sys
import tempfile
from pathlib import Path

import pandas as pd


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.a2_kegg_api import KeggAPI
from MapKinase_WebApp.m4_json import PathwayProcessor


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def _processor(match_mode: str, pathway_source: str = "kegg") -> PathwayProcessor:
    protein_data = pd.DataFrame(
        [
            {
                "Uniprot_ID": "P28482",
                "Gene Symbol": "MAPK1",
                "KEGG_Gene_ID": "hsa:5594",
                "C: Fold Change": 1.25,
            },
            {
                "Uniprot_ID": "P27361",
                "Gene Symbol": "MAPK3",
                "KEGG_Gene_ID": "hsa:5595",
                "C: Fold Change": -2.0,
            },
        ]
    )
    settings = {
        "protein_match_mode": match_mode,
        "pathway_source": pathway_source,
        "hsa_id_column": "KEGG_Gene_ID",
        "prot_uniprot_column": "Uniprot_ID",
        "gene_name_column": "Gene Symbol",
        "main_columns": ["C: Fold Change"],
        "protein_tooltip_columns": ["Gene Symbol", "Uniprot_ID"],
    }
    return PathwayProcessor([], protein_data, [], settings)


def _entry(name: str, label: str) -> dict:
    return {
        "id": "1",
        "name": name,
        "type": "prot_box",
        "label": label,
        "backup_label": label,
        "first_name": label.split(",", 1)[0],
        "x": 10,
        "y": 10,
        "width": 40,
        "height": 20,
    }


def main() -> None:
    default_processor = _processor("uniprot_id")
    _, default_matches = default_processor._build_entry_protein_matches(
        _entry("hsa:5594 hsa:5595", "not-the-dataset-gene")
    )
    _assert_case(
        "default mode preserves identifier matching",
        [match["uniprot_id"] for match in default_matches] == ["P28482", "P27361"],
    )

    gene_processor = _processor("gene_symbol")
    gene_tokens, gene_matches = gene_processor._build_entry_protein_matches(
        _entry("unmatched:pathway-id", "mapk1, MapK3")
    )
    _assert_case("gene mode reads every node label", gene_tokens[:2] == ["mapk1", "MapK3"])
    _assert_case(
        "gene mode matches labels case-insensitively",
        [match["uniprot_id"] for match in gene_matches] == ["P28482", "P27361"],
    )
    _assert_case(
        "KEGG label ellipses do not alter gene symbols",
        gene_processor._split_pathway_gene_labels("MAPK1, MAPK3...") == ["MAPK1", "MAPK3"],
    )
    wiki_processor = _processor("gene_symbol", pathway_source="wikipathways")
    _, wiki_matches = wiki_processor._build_entry_protein_matches(
        _entry("P99999", "mApK1")
    )
    _assert_case(
        "WikiPathways gene mode matches its display label",
        [match["uniprot_id"] for match in wiki_matches] == ["P28482"],
    )
    pathway_payload = gene_processor.process_pathway(
        [_entry("unmatched:pathway-id", "mapk1, MapK3")],
        [],
        [],
        gene_processor.proteomic_data,
        [],
        skip_disk_write=True,
    )
    _assert_case(
        "generated viewer payload uses all gene-symbol matches",
        pathway_payload["protbox_data"][0]["proteins"] == ["P27361", "P28482"],
    )
    _assert_case(
        "generated viewer payload records the selected match mode",
        pathway_payload["general_data"]["settings"]["protein_match_mode"] == "gene_symbol",
    )

    fallback_tokens, fallback_matches = gene_processor._build_entry_protein_matches(
        _entry("hsa:5594", "no_gene_match")
    )
    _assert_case("gene mode falls back to pathway identifiers when labels do not match", fallback_tokens == ["hsa:5594"])
    _assert_case(
        "gene mode fallback resolves the matching UniProt row",
        [match["uniprot_id"] for match in fallback_matches] == ["P28482"],
    )
    _, unmatched_matches = gene_processor._build_entry_protein_matches(
        _entry("hsa:9999", "no_gene_match")
    )
    _assert_case("unmatched labels and identifiers leave the protbox unmatched", unmatched_matches == [])

    kgml = """<?xml version="1.0"?>
<pathway name="path:hsa00000">
  <entry id="1" name="hsa:5594 hsa:5595" type="gene">
    <graphics name="MAPK1, MAPK3" x="10" y="20" width="46" height="17" type="rectangle" />
  </entry>
</pathway>
"""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".xml", encoding="utf-8", delete=False) as handle:
        handle.write(kgml)
        kgml_path = Path(handle.name)
    try:
        entries, _, _ = KeggAPI().parse_pathway(str(kgml_path))
    finally:
        kgml_path.unlink(missing_ok=True)
    _assert_case("KEGG parser preserves the complete multi-protein label", entries[0]["label"] == "MAPK1, MAPK3")
    _assert_case("KEGG parser keeps the first label for display", entries[0]["first_name"] == "MAPK1")


if __name__ == "__main__":
    main()
