"""Multi-dataset checks against production CST and KGML/GPML payload builders.

These checks establish inventory identity, rank, values and cap behavior. Browser
geometry and the multi-upload workflow are separate implementation checkpoints.
"""
from copy import deepcopy
import contextlib
import io
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import pandas as pd

from MapKinase_WebApp.a1_factory import get_pathway_api
from MapKinase_WebApp import m4_json as web
from MapKinase_WebApp import m7_cst_viewer as cst
from MapKinase_WebApp.d1_transfer_kegg_annotations import annotate_protein_with_kegg
from MapKinase_WebApp.mk_ptm_datasets import prepare_ptm_dataset, ptm_only_protein_table
from validation.check_multi_ptm_datasets import COMPARISONS, fixture_datasets


ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "validation/fixtures"
EXPECTED = [("experiment-a", "30"), ("experiment-b", "20"),
            ("experiment-a", "10"), ("experiment-b", "10"),
            ("experiment-b", "125;127"), ("experiment-a", "70"),
            ("experiment-b", "80")]


def datasets():
    sources = fixture_datasets()
    for source in sources:
        source["headers"].append("PSP: Site Annotations")
        for row in source["rows"]:
            row.append(json.dumps([{"site_position": int(position), "values": {"NOTES": source["name"] + " annotation"}}
                                   for position in str(row[1]).split(";")]))
    return [prepare_ptm_dataset(source) for source in sources]


def protein_dataset(comparisons=COMPARISONS):
    return {"headers": ["UniProt ID", "Gene Symbol", "KEGG_Gene_ID", *comparisons],
            "rows": [["P00001", "Alpha", "hsa:1", *([1, -2] + [1] * len(comparisons))[:len(comparisons)]]], "main_columns": comparisons}


def web_configs(sources, comparisons=COMPARISONS):
    configs = []
    for source in sources:
        config = deepcopy(source)
        config.update(dataframe=pd.DataFrame(source["rows"], columns=source["headers"]),
                      uniprot_column=source["headers"][0], site_column=source["headers"][1],
                      main_columns=[(name, name) for name in comparisons],
                      modulation_column="PSP: regulatory_site", tooltip_columns=["T: Note"],
                      ptm_symbol_list=deepcopy(web.DEFAULT_DATA["ptm"][0]["ptm_symbol_list"]))
        for rule in config["ptm_symbol_list"]:
            for key, value in rule.items():
                value["header_to_search"] = "PSP: regulatory_site" if key == "symbol_label_4_dict" else "PSP: ON_FUNCTION"
        configs.append(config)
    return configs


def build_web(sources, backend="kegg", cap=4, comparisons=COMPARISONS, display=None, protein=None):
    filename = "synthetic.kgml" if backend == "kegg" else "synthetic.gpml"
    entries, groups, arrows = get_pathway_api(backend).parse_pathway(str(FIXTURES / "web" / filename))
    if protein is None:
        protein = protein_dataset(comparisons)
    frame = pd.DataFrame(protein["rows"], columns=protein["headers"])
    configs = web_configs(sources, comparisons)
    settings = {"main_columns": comparisons, "prot_uniprot_column": "UniProt ID",
                "gene_name_column": "Gene Symbol", "hsa_id_column": "KEGG_Gene_ID",
                "pathway_source": backend, "pathway_id": "hsa00000",
                "protein_match_mode": "uniprot_id",
                "ptm_max_display": cap}
    settings.update(display or {})
    with patch.object(web, "_load_hmdb_metabolite_reference", return_value=(pd.DataFrame(), {})), \
         patch.object(web, "_build_cached_reference_metabolite_index", return_value={}):
        processor = web.PathwayProcessor(entries, frame, configs, settings)
        payload = processor.process_pathway(entries, groups, arrows, frame, configs, skip_disk_write=True)
    return processor, payload, configs


def build_cst(sources, cap=4, comparisons=COMPARISONS, display=None, protein=None):
    if protein is None:
        protein = protein_dataset(comparisons)
    return cst.load_cst_pathway_payload(
        "cst_synthetic", base_dir=FIXTURES / "cst", protein_dataset=protein,
        ptm_datasets=sources, ptm_settings={"ptm_max_display": cap, **(display or {})})


def identity_ledger(entries):
    return [(item["dataset_id"], item.get("site_label", item.get("label"))) for item in entries]


class MultiPTMBackendRules(unittest.TestCase):
    def test_nearby_metabolite_blocks_the_slots_it_overlaps(self):
        boxes = {'protein': (0, 0, 50, 20)}
        blocked = web._blocked_ptm_slots(boxes, spacing=4, radius=5, obstacles=[(6, 23, 35, 12)])
        self.assertEqual(blocked, {'protein': {'S1', 'S2', 'S3'}})

    def test_touching_protein_boxes_block_the_shared_edge_slots(self):
        for is_kegg in (True, False):
            with self.subTest(backend="kegg" if is_kegg else "wikipathways"):
                x, y = (125, 112.5) if is_kegg else (100, 100)
                top = {"x": x, "y": y, "width": 50, "height": 25}
                bottom = {**top, "y": y + 25}
                right = {**top, "x": x + 50}
                boxes = {entry_id: web._protein_box_geometry(entry, is_kegg, True)
                         for entry_id, entry in (("top", top), ("bottom", bottom), ("right", right))}
                blocked = web._blocked_ptm_slots(boxes, spacing=4, radius=5)
                self.assertEqual(blocked["top"], {"S1", "S2", "S3", "E1", "E2"})
                self.assertEqual(blocked["bottom"], {"N1", "N2", "N3"})
                self.assertEqual(blocked["right"], {"W1", "W2"})

    def setUp(self):
        self.stack = contextlib.ExitStack()
        self.stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
        self.addCleanup(self.stack.close)
        for variable in (cst._GRADIENT_STOPS_CTX, cst._OUTLINE_GRADIENT_STOPS_CTX):
            token = variable.set(None)
            self.addCleanup(variable.reset, token)

    def test_all_backends_keep_same_site_observations_and_combined_order(self):
        sources = datasets()
        cst_entries = build_cst(sources)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]
        self.assertEqual(identity_ledger(cst_entries), EXPECTED)
        expected_ids = [item["observation_id"] for item in cst_entries]
        for backend in ("kegg", "wikipathways"):
            with self.subTest(backend=backend):
                processor, payload, _ = build_web(sources, backend)
                entries = list(payload["protein_data"]["P00001"]["PTMs"].values())
                summary = processor._build_ptm_summary("P00001")
                catalog = processor.build_full_protein_catalog()["P00001"]["PTMs"]
                self.assertEqual(identity_ledger(entries), EXPECTED)
                self.assertEqual([item["observation_id"] for item in entries], expected_ids)
                self.assertEqual(list(payload["protein_data"]["P00001"]["PTMs"]), expected_ids)
                self.assertEqual(list(summary), expected_ids)
                self.assertEqual(list(catalog), expected_ids)
                self.assertEqual(len(set(expected_ids)), 7)

    def test_ptm_only_viewers_share_accessions_and_choose_display_labels(self):
        sources = datasets()
        regulatory_column = sources[0]["headers"].index("PSP: regulatory_site")
        for row in sources[0]["rows"]:
            if row[0] == "P00002":
                row[regulatory_column] = ""
        for source, name in zip(sources, ("Alpha", "aardvark")):
            source["gene_column"] = "T:Gene Name"
            source["headers"].append(source["gene_column"])
            for row in source["rows"]:
                row.append(name)
        proteins = ptm_only_protein_table(sources)
        self.assertEqual(proteins["rows"], ptm_only_protein_table(list(reversed(sources)))["rows"])
        proteins = annotate_protein_with_kegg(proteins, "hsa", {"P00001": "hsa:1"})
        for backend in ("kegg", "wikipathways"):
            with self.subTest(backend=backend):
                processor, payload, _ = build_web(
                    sources, backend, protein=proteins, display={"gene_name_column": "Gene symbol / label"},
                )
                protein = payload["protein_data"]["P00001"]
                self.assertEqual(payload["protbox_data"][0]["selected_uniprot"], "P00001")
                self.assertEqual(protein["label"], "aardvark")
                self.assertEqual(protein["fc_color_1"], [255, 255, 255])
                self.assertEqual(protein["fc_color_2"], [255, 255, 255])
                self.assertIsNone(protein["fold_change_1"])
                self.assertEqual(identity_ledger(protein["PTMs"].values()), EXPECTED)
                self.assertEqual(processor.build_full_protein_catalog()["P00001"]["label"], "aardvark")
        cst_payload = build_cst(sources, protein=proteins)
        cst_entries = cst_payload["auto_ptm_payload"]["items_by_uniprot"]["P00001"]
        self.assertEqual(identity_ledger(cst_entries), EXPECTED)
        node = next(node for node in cst_payload["initial_editable_nodes"] if node["matchedUniprot"] == "P00001")
        self.assertEqual(node["displayLabel"], "aardvark")
        self.assertEqual(node["fillColor"], "rgb(255, 255, 255)")
        self.assertIsNone(node["fold_change_1"])

    def test_unmatched_protein_boxes_are_white_only_in_ptm_only_mode(self):
        source = prepare_ptm_dataset({
            "dataset_id": "outside-pathway", "type": "phosphorylation", "shape": "Circle",
            "gene_column": "T:Gene Name",
            "headers": ["UniProt ID", "Site", *COMPARISONS, "T: Note", "T:Gene Name"],
            "rows": [["P00004", "S20", 2, -3, "", "Outside"]],
        })
        ptm_only_proteins = annotate_protein_with_kegg(ptm_only_protein_table([source]), "hsa", {})
        abundance = protein_dataset()
        abundance["rows"] = [["P00004", "Outside", "hsa:4", 1, -2]]
        for protein, expected, cst_expected in (
            (ptm_only_proteins, [255, 255, 255], "rgb(255, 255, 255)"),
            (abundance, [128, 128, 128], "rgb(166, 166, 166)"),
        ):
            for backend in ("kegg", "wikipathways"):
                _, payload, _ = build_web([source], backend, protein=protein)
                placeholder = payload["protein_data"]["unknown_node-family"]
                self.assertEqual(placeholder["fc_color_1"], expected, backend)
                self.assertEqual(placeholder["fc_color_2"], expected, backend)
                self.assertIsNone(placeholder["fold_change_1"])
                self.assertEqual(placeholder["PTMs"], {})
                self.assertIsNone(payload["protbox_data"][0]["selected_uniprot"])
            node = build_cst([source], protein=protein)["initial_editable_nodes"][0]
            self.assertEqual(node["fillColor"], cst_expected)
            self.assertFalse(node["hasDatasetMatch"])

    def test_ptm_only_representative_uses_highest_ranked_site_across_proteins(self):
        cases = {
            "regulatory status": (("S10", 9, 15, ""), ("S20", 0.2, 0.1, "+")),
            "largest magnitude across comparisons": (("S10", 9, 15, "+"), ("S20", 0.2, -16, "+")),
            "numeric site position": (("S100", 9, 15, "+"), ("S20", 0.2, -15, "+")),
        }
        for reason, sites in cases.items():
            with self.subTest(priority=reason):
                sources = []
                for index, (site, change_a, change_b, regulatory) in enumerate(sites, 1):
                    sources.append(prepare_ptm_dataset({
                        "dataset_id": f"source-{index}", "type": "phosphorylation", "shape": "Circle",
                        "gene_column": "T:Gene Name",
                        "headers": ["UniProt ID", "Site", *COMPARISONS,
                                    "PSP: regulatory_site", "T: Note", "T:Gene Name"],
                        "rows": [[f"P0000{index}", site, change_a, change_b, regulatory, "", f"Gene{index}"]],
                    }))
                proteins = annotate_protein_with_kegg(
                    ptm_only_protein_table(sources), "hsa", {"P00001": "hsa:1", "P00002": "hsa:2"},
                )
                for backend in ("kegg", "wikipathways"):
                    _, payload, _ = build_web(
                        sources, backend, protein=proteins, cap=0,
                        display={"gene_name_column": "Gene symbol / label", "active_fc_index": 1},
                    )
                    self.assertEqual(payload["protbox_data"][0]["selected_uniprot"], "P00002", backend)
                _, shared_kegg_id, _ = build_web(
                    sources, protein=annotate_protein_with_kegg(
                        ptm_only_protein_table(sources), "hsa", {"P00001": "hsa:1", "P00002": "hsa:1"},
                    ),
                )
                self.assertEqual(shared_kegg_id["protbox_data"][0]["selected_uniprot"], "P00002")
                cst_payload = build_cst(sources, protein=proteins, cap=0)
                node = cst_payload["initial_editable_nodes"][0]
                self.assertEqual(node["matchedUniprot"], "P00002")
                self.assertEqual(node["displayLabel"], "Gene2")
                self.assertIsNone(node["fold_change_1"])

    def test_third_dataset_reaches_web_and_cst_with_its_own_square_shape(self):
        sources = datasets()
        third = deepcopy(sources[0])
        third.update(dataset_id="experiment-c", name="Acetyl", type="other",
                     modification_type="other", shape="Square")
        third["rows"] = [row for row in third["rows"] if row[0] == "P00001" and row[1] == "10"]
        for key in ("source_revision", "source_row_ids", "source_row_numbers"):
            third.pop(key, None)
        sources.append(prepare_ptm_dataset(third))

        _, web_payload, _ = build_web(sources)
        web_entries = [item for item in web_payload["protein_data"]["P00001"]["PTMs"].values()
                       if item.get("label") == "10"]
        cst_entries = [item for item in build_cst(sources)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]
                       if item.get("site_label") == "10"]
        for entries in (web_entries, cst_entries):
            by_dataset = {item["dataset_id"]: item for item in entries}
            self.assertEqual(set(by_dataset), {"experiment-a", "experiment-b", "experiment-c"})
            self.assertEqual(by_dataset["experiment-c"]["shape"], "Square")
            self.assertEqual(len({item["observation_id"] for item in entries}), 3)

    def test_measurements_shapes_annotations_and_outlines_stay_with_each_dataset(self):
        sources = datasets()
        _, payload, _ = build_web(sources)
        inventories = [list(payload["protein_data"]["P00001"]["PTMs"].values()),
                       build_cst(sources)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]]
        for entries in inventories:
            same_site = [item for item in entries if item.get("site_label", item.get("label")) == "10"]
            a, b = same_site
            self.assertEqual([a["fold_change_1"], a["fold_change_2"]], [9, 1])
            self.assertEqual([b["fold_change_1"], b["fold_change_2"]], [2, -7])
            self.assertEqual([a["outline_fold_change_1"], a["outline_fold_change_2"]], [.1, .2])
            self.assertEqual([b["outline_fold_change_1"], b["outline_fold_change_2"]], [.7, .8])
            self.assertEqual((a["shape"], b["shape"]), ("Circle", "Diamond"))
            self.assertEqual((a["modification_type"], b["modification_type"]), ("phosphorylation", "ubiquitination"))
            self.assertEqual(a["site_annotations"][0]["values"]["NOTES"], "Phospho annotation")
            self.assertEqual(b["site_annotations"][0]["values"]["NOTES"], "Ubiquitin annotation")
            self.assertIn("a10", a["tooltip"])
            self.assertIn("b10", b["tooltip"])
            self.assertNotIn("b10", a["tooltip"])

    def test_regulatory_symbols_accept_opaque_dataset_ids(self):
        sources = datasets()
        _, payload, _ = build_web(sources)
        inventories = [list(payload["protein_data"]["P00001"]["PTMs"].values()),
                       build_cst(sources)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]]
        for entries in inventories:
            for entry in entries[:2]:
                self.assertEqual(entry["symbol"], "+")
                self.assertTrue(entry["symbol_icon"])

    def test_one_total_cap_retains_complete_catalog_and_cst_menu_inventory(self):
        sources = datasets()
        for cap in (0, 2, 4, 20):
            with self.subTest(cap=cap):
                processor, payload, _ = build_web(sources, cap=cap)
                summary = processor._build_ptm_summary("P00001")
                visible = [item for item in summary.values() if item["visualize"]]
                self.assertEqual(identity_ledger(visible), EXPECTED[:cap])
                initial = [item for item in payload["protein_data"]["P00001"]["PTMs"].values() if item.get("ptm_position")]
                self.assertEqual(identity_ledger(initial), EXPECTED[:cap])
                index = build_cst(sources, cap=cap)["auto_ptm_payload"]
                self.assertEqual(index["max_display"], cap)
                self.assertEqual(identity_ledger(index["items_by_uniprot"]["P00001"][:cap]), EXPECTED[:cap])
                self.assertEqual(len(index["items_by_uniprot"]["P00001"]), 7)
                self.assertEqual(len(summary), 7)

    def test_dataset_row_order_names_and_shapes_do_not_change_backend_selection(self):
        sources = datasets()
        _, before, _ = build_web(sources)
        ids = list(before["protein_data"]["P00001"]["PTMs"])
        changed = []
        from MapKinase_WebApp.mk_ptm_datasets import select_ptm_source_rows
        for index, source in enumerate(reversed(sources)):
            source = select_ptm_source_rows(source, reversed(range(len(source["rows"]))))
            source.update(name=f"Renamed {index}", shape=("Circle", "Diamond")[index])
            changed.append(source)
        _, after, _ = build_web(changed)
        self.assertEqual(list(after["protein_data"]["P00001"]["PTMs"]), ids)
        cst_entries = build_cst(changed)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]
        self.assertEqual([item["observation_id"] for item in cst_entries], ids)

    def test_duplicate_rows_same_modification_and_full_inventory_are_preserved(self):
        sources = fixture_datasets()
        sources[1]["type"] = "Phosphorylation"
        sources[0]["rows"].append(deepcopy(sources[0]["rows"][0]))
        sources = [prepare_ptm_dataset(source) for source in sources]
        processor, payload, _ = build_web(sources)
        self.assertEqual(len(payload["protein_data"]["P00001"]["PTMs"]), 8)
        self.assertEqual(len(processor._build_ptm_summary("P00001")), 8)
        cst_entries = build_cst(sources)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]
        self.assertEqual(len({item["entry_key"] for item in cst_entries}), 8)

    def test_caller_tables_and_configs_are_unchanged(self):
        sources = datasets()
        original = deepcopy(sources)
        _, _, configs = build_web(sources)
        for config, source in zip(configs, original):
            self.assertNotIn("data", config)
            self.assertEqual(config["rows"], source["rows"])
            self.assertEqual(config["dataframe"].columns.tolist(), source["headers"])
        build_cst(sources)
        self.assertEqual(sources, original)

    def test_mutating_payload_annotations_does_not_change_source_or_other_inventory(self):
        sources = datasets()
        # Use an in-memory nested annotation record as well as the usual JSON
        # string, so a shallow copy cannot pass this ownership check by accident.
        for source in sources:
            for row in source["rows"]:
                row[-1] = json.loads(row[-1])
        original = deepcopy(sources)
        processor, payload, _ = build_web(sources)
        pathway_entry = next(iter(payload["protein_data"]["P00001"]["PTMs"].values()))
        pathway_entry["site_annotations"][0]["values"]["NOTES"] = "edited pathway"
        summary = list(processor._build_ptm_summary("P00001").values())
        self.assertEqual(summary[0]["site_annotations"][0]["values"]["NOTES"], "Phospho annotation")
        cst_entries = build_cst(sources)["auto_ptm_payload"]["items_by_uniprot"]["P00001"]
        cst_entries[0]["site_annotations"][0]["values"]["NOTES"] = "edited CST"
        self.assertEqual(sources, original)

    def test_duplicate_dataset_ids_fail_before_payload_generation(self):
        sources = datasets()
        sources[1]["dataset_id"] = sources[0]["dataset_id"]
        for build in (build_web, build_cst):
            with self.subTest(builder=build.__name__), self.assertRaisesRegex(ValueError, "distinct dataset IDs"):
                build(sources)

    def test_legacy_single_dataset_keys_and_shape_setting_remain_readable(self):
        source = fixture_datasets()[0]
        source.pop("dataset_id")
        processor, _, _ = build_web([source])
        summary = processor._build_ptm_summary("P00001")
        self.assertEqual(list(summary), ["P00001_30", "P00001_10", "P00001_70"])
        index = cst._build_cst_ptm_index(source, {"ptm_shape": "Square"}, [0, 0, 200], [200, 0, 0], -10, 10)
        self.assertEqual([item["entry_key"] for item in index["items_by_uniprot"]["P00001"]], ["30", "10", "70"])
        source.pop("shape")
        index = cst._build_cst_ptm_index(source, {"ptm_shape": "Square"}, [0, 0, 200], [200, 0, 0], -10, 10)
        self.assertEqual({item["shape"] for item in index["items_by_uniprot"]["P00001"]}, {"Square"})

    def test_cst_ortholog_matching_preserves_source_identity_and_fallback(self):
        source = {"dataset_id": "mouse", "headers": ["ID", "Site", "C:A", cst.HUMAN_ORTHOLOG_UNIPROT_COLUMN],
                  "rows": [["M00001", "10", "2", "P00001-2"], ["M00002", "20", "1", ""]]}
        index = cst._build_cst_ptm_index([source], {}, [0, 0, 200], [200, 0, 0], -10, 10)
        self.assertEqual(set(index["items_by_uniprot"]), {"P00001", "M00002"})
        entry = index["items_by_uniprot"]["P00001"][0]
        self.assertEqual(entry["source_accession"], "M00001")
        self.assertEqual(entry["matched_accession"], "P00001-2")

    def test_empty_collection_and_conflicting_legacy_arguments(self):
        self.assertFalse(build_cst([])["auto_ptm_payload"]["enabled"])
        with self.assertRaisesRegex(ValueError, "not both"):
            cst.load_cst_pathway_payload("cst_synthetic", ptm_dataset={}, ptm_datasets=[])


if __name__ == "__main__":
    unittest.main()
