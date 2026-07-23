import contextlib
import io
import sys
from pathlib import Path

import pandas as pd


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp import m4_json


m4_json._load_hmdb_metabolite_reference = lambda: (pd.DataFrame(), {})
m4_json._build_cached_reference_metabolite_index = lambda _source: {}
PathwayProcessor = m4_json.PathwayProcessor


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def _processor() -> PathwayProcessor:
    protein_data = pd.DataFrame(
        [
            {"Uniprot_ID": "P1", "Gene Symbol": "GENE1", "C: FC": 1.0},
            {"Uniprot_ID": "P2", "Gene Symbol": "GENE2", "C: FC": -2.0},
            {"Uniprot_ID": "P3", "Gene Symbol": "GENE3", "C: FC": 0.0},
        ]
    )
    ptm_data = pd.DataFrame(
        [
            {"Uniprot_ID": "P1", "Site": "S1", "C: FC": 1.0, "Reg Site": "+", "Reg Function": ""},
            {"Uniprot_ID": "P2", "Site": "S2", "C: FC": 4.0, "Reg Site": "+", "Reg Function": ""},
            {"Uniprot_ID": "P1", "Site": "S3", "C: FC": -3.0, "Reg Site": "", "Reg Function": ""},
            {"Uniprot_ID": "P2", "Site": "S4", "C: FC": -1.0, "Reg Site": "", "Reg Function": ""},
        ]
    )
    ptm_config = {
        "type": "Phosphorylation",
        "dataframe": ptm_data,
        "uniprot_column": "Uniprot_ID",
        "site_column": "Site",
        "main_columns": [("C: FC", "C: FC")],
        "modulation_column": "Reg Site",
        "tooltip_columns": ["Reg Function"],
        "ptm_symbol_list": [],
        "shape": "Circle",
    }
    settings = {
        "prot_uniprot_column": "Uniprot_ID",
        "gene_name_column": "Gene Symbol",
        "main_columns": ["C: FC"],
        "protein_tooltip_columns": ["Gene Symbol"],
        "ptm_selection_option": 2,
        "ptm_worker_count": 1,
    }
    return PathwayProcessor([], protein_data, [ptm_config], settings)


def main() -> None:
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        processor = _processor()
        p1_sites = processor.prioritize_ptm_sites("P1")
        missing_sites = processor.prioritize_ptm_sites("missing")
        catalog = processor.build_full_protein_catalog()

    _assert_case(
        "PTM rows are indexed once by UniProt ID",
        processor._indexed_ptm_row_count == 4
        and len(processor._ptm_row_indices["ptm_0"]["P1"]) == 2,
    )
    _assert_case(
        "indexed lookup returns only the requested protein",
        list(p1_sites["Uniprot_ID"]) == ["P1", "P1"],
    )
    _assert_case(
        "PTM selection ordering is preserved",
        list(p1_sites["Site"]) == ["S1", "S3"],
    )
    _assert_case("missing UniProt IDs return no PTMs", missing_sites.empty)
    _assert_case(
        "catalog retains indexed PTM summaries",
        set(catalog["P1"]["PTMs"]) == {"P1_S1", "P1_S3"}
        and set(catalog["P2"]["PTMs"]) == {"P2_S2", "P2_S4"}
        and catalog["P3"]["PTMs"] == {},
    )

    captured = output.getvalue()
    _assert_case(
        "catalog logging is aggregated",
        captured.count("Built protein catalog:") == 1
        and "Applying PTM selection option" not in captured
        and "Found 2 PTM sites" not in captured,
    )

    ui_source = (Path(__file__).with_name("m5_main_ui.py")).read_text(encoding="utf-8")
    _assert_case(
        "catalog building runs outside the web event loop",
        "payload = await asyncio.to_thread(" in ui_source
        and "async def _refresh_global_catalog_from_current_async" in ui_source,
    )
    _assert_case(
        "demo and imported-data pipelines await the worker catalog",
        "await _refresh_global_catalog_from_current_async(species_selection=species_choice)" in ui_source
        and "await _refresh_global_catalog_from_current_async()" in ui_source,
    )
    _assert_case(
        "demo catalog and scoring use the explicit demo species",
        "build_inputs = _global_catalog_build_inputs(species_selection=species_selection)" in ui_source
        and "_refresh_pathway_scores(species_selection=species_choice)" in ui_source,
    )
    _assert_case(
        "delayed demo species input is consumed without rescoring",
        "demo_species_sync_target = reactive.Value(None)" in ui_source
        and "if _current_mode() == \"demo\" and current_species == pending_demo_species:" in ui_source,
    )


if __name__ == "__main__":
    main()
