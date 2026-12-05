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
        "use_original_protbox_size": False,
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

    legacy_processor = _processor("gene_symbol")
    _assert_case("legacy gene setting is forced to UniProt mode", legacy_processor.protein_match_mode == "uniprot_id")
    _assert_case("original protbox size is always enabled", legacy_processor.settings["use_original_protbox_size"] is True)
    tokens, matches = legacy_processor._build_entry_protein_matches(
        _entry("hsa:5594", "MAPK3")
    )
    _assert_case("pathway identifier is used instead of displayed gene label", tokens == ["hsa:5594"] and
                 [match["uniprot_id"] for match in matches] == ["P28482"])
    pathway_payload = legacy_processor.process_pathway(
        [_entry("hsa:5594", "MAPK3")],
        [],
        [],
        legacy_processor.proteomic_data,
        [],
        skip_disk_write=True,
    )
    _assert_case(
        "generated viewer payload records UniProt mode",
        pathway_payload["general_data"]["settings"]["protein_match_mode"] == "uniprot_id",
    )
    _, unmatched_matches = legacy_processor._build_entry_protein_matches(
        _entry("hsa:9999", "no_gene_match")
    )
    _assert_case("unmatched identifiers leave the protbox unmatched", unmatched_matches == [])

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
