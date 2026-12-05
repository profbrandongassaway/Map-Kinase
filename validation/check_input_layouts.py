"""Focused checks for mapped significance values and layout color decisions."""
import unittest

from MapKinase_WebApp.mk_input_layouts import apply_layout_colors, significance_state
from MapKinase_WebApp.mk_input_layout_ui import layout_selector_card
from MapKinase_WebApp.mk_input_mapping import canonicalize, roles_for
from MapKinase_WebApp.mk_input_mapping_server import _validate_settings_document
from MapKinase_WebApp.m5_main_ui import _apply_color_overrides


class InputLayoutTests(unittest.TestCase):
    def setUp(self):
        self.comparisons = [{"id": "p1", "label": "A"}, {"id": "p2", "label": "B"}]
        self.source = {
            "headers": ["UniProt", "Site", "A FC", "B FC", "A q", "B q", "note"],
            "rows": [["P00015", "185", "1.4", "-0.8", "0.05", "", "top"],
                     ["P00015", "187", "0", "-1.2", "0.051", "0.001", "bottom"]],
            "row_numbers": [2, 3],
        }
        self.roles = ["uniprot", "site", "comparison", "comparison", "pvalue", "pvalue", "tooltip"]

    def test_significance_alignment_and_source_values(self):
        mapped, positions = canonicalize(self.source, "ptm", self.roles, self.comparisons,
                                         {"p1": 2, "p2": 3}, {},
                                         significance={"p1": 4, "p2": 5}, significance_source="p_q")
        self.assertEqual(mapped["headers"][4:6], ["T:__MK_SIGNIFICANCE_1", "T:__MK_SIGNIFICANCE_2"])
        self.assertEqual(mapped["rows"][0][4:6], ["0.05", ""])
        self.assertEqual(mapped["significance_source_headers"], {"1": "A q", "2": "B q"})
        self.assertEqual(positions[4:6], [4, 5])
        self.assertEqual(significance_state("0.05", "p_q", 0.05), "significant")
        self.assertEqual(significance_state("0.051", "p_q", 0.05), "not_significant")
        self.assertEqual(significance_state("", "p_q", 0.05), "unknown")

    def test_missing_comparison_has_no_significance_requirement(self):
        roles = list(self.roles)
        roles[3] = roles[5] = "ignore"
        mapped, _ = canonicalize(self.source, "ptm", roles, self.comparisons,
                                 {"p1": 2, "p2": None}, {},
                                 significance={"p1": 4}, significance_source="p_q")
        self.assertEqual(mapped["rows"][0][3], "NA")
        self.assertNotIn("T:__MK_SIGNIFICANCE_2", mapped["headers"])

    def test_invalid_source_coordinates(self):
        self.source["rows"][1][4] = "1.2"
        with self.assertRaisesRegex(ValueError, r"Source row 3, column 5.*between 0 and 1"):
            canonicalize(self.source, "ptm", self.roles, self.comparisons,
                         {"p1": 2, "p2": 3}, {},
                         significance={"p1": 4, "p2": 5}, significance_source="p_q")
        self.source["rows"][1][4] = "0.2"
        self.roles[4:6] = ["significance", "significance"]
        self.source["rows"][0][4:6] = ["+", ""]
        self.source["rows"][1][4] = "yes"
        with self.assertRaisesRegex(ValueError, r"Source row 3, column 5.*\+ or blank"):
            canonicalize(self.source, "ptm", self.roles, self.comparisons,
                         {"p1": 2, "p2": 3}, {},
                         significance={"p1": 4, "p2": 5}, significance_source="plus")

    def test_layout_colors(self):
        base = {"fold_change_1": 2, "fold_change_2": -1,
                "fold_change_3": 0, "fold_change_4": 0.8,
                "significance_value_1": "0.05", "significance_value_2": "0.001",
                "significance_value_3": "0.02", "significance_value_4": ""}
        apply_layout_colors(base, "static_significance", "p_q", 0.05,
                            [255, 255, 255], [1, 2, 3], [250, 200, 50])
        self.assertEqual([base[f"fc_color_{i}"] for i in range(1, 5)],
                         [[250, 200, 50], [1, 2, 3], [255, 255, 255], [255, 255, 255]])
        self.assertEqual(base["significance_state_4"], "unknown")
        apply_layout_colors(base, "outline_significance", "p_q", 0.05,
                            [255, 255, 255], [1, 2, 3], [250, 200, 50])
        self.assertEqual(base["outline_color_1"], [179, 40, 48])
        self.assertEqual(base["outline_color_4"], [0, 0, 0])
        self.assertEqual(significance_state("+", "plus", 0.05), "significant")
        self.assertEqual(significance_state("", "plus", 0.05), "not_significant")

    def test_layout_preview_scene_and_roles(self):
        markup = str(layout_selector_card())
        for layout in ("basic", "two_dimensions", "outline_significance", "static_significance"):
            self.assertIn(f'data-layout="{layout}"', markup)
        for mode in ('single','multi'):
            for name in ('basic','2D','outline','static'):
                self.assertIn(f'/layout-images/{mode}_{name}.png', markup)
        self.assertTrue({"outline", "pvalue", "significance", "tooltip"}.issubset(roles_for("metabolite")))

    def test_settings_v3_and_legacy_layout_default(self):
        ref = lambda name: {"header": name, "occurrence": 0}
        document = {
            "format": "map-kinase-input-settings", "version": 3,
            "datasets": {"protein": {"columns": {"uniprot": ref("UniProt"),
                         "gene": ref("Gene"), "comparison": [ref("A FC")], "pvalue": [ref("A q")]}}},
            "comparisons": [{"label": "A", "protein": ref("A FC"),
                             "protein_outline": None, "protein_significance": ref("A q"),
                             "ptm_fill": None, "ptm_outline": None, "ptm_significance": None,
                             "ptm2_fill": None, "ptm2_outline": None, "ptm2_significance": None,
                             "metabolite_fill": None, "metabolite_outline": None,
                             "metabolite_significance": None}],
            "layout_options": {"layout": "static_significance", "significance_source": "p_q",
                               "threshold": 0.05, "multi_comparison": True},
        }
        validated = _validate_settings_document(document)
        self.assertEqual(validated["layout_options"], {"fold_cutoff_enabled": False, "fold_cutoff": 1.0, **document["layout_options"]})
        legacy = {**document, "version": 2, "datasets": {"protein": {"columns": {
            "uniprot": ref("UniProt"), "gene": ref("Gene"), "comparison": [ref("A FC")],
            "outline": [ref("A outline")]}}},
            "comparisons": [{"label": "A", "protein": ref("A FC"),
                             "protein_outline": ref("A outline"), "ptm_fill": None,
                             "ptm_outline": None, "ptm2_fill": None, "ptm2_outline": None,
                             "metabolite_fill": None}],
        }
        legacy.pop("layout_options")
        self.assertEqual(_validate_settings_document(legacy)["layout_options"]["layout"], "two_dimensions")

    def test_shared_payload_recolors_protein_ptm_metabolite_and_cst(self):
        entry = {"fold_change_1": 1.2, "significance_value_1": "0.01"}
        payload = {"protein_data": {"P00015": {**entry, "PTMs": {"site": dict(entry)}}},
                   "compound_data": [dict(entry)],
                   "_global_metabolite_catalog": {"HMDB0000001": dict(entry)},
                   "_cst_payload": {"overlay_nodes": [dict(entry)]}}
        _apply_color_overrides(payload, {"negative_color": [1, 2, 3],
                                         "positive_color": [250, 200, 50],
                                         "max_negative": -2, "max_positive": 2,
                                         "input_layout": "outline_significance",
                                         "significance_source": "p_q",
                                         "significance_threshold": 0.05})
        entries = [payload["protein_data"]["P00015"],
                   payload["protein_data"]["P00015"]["PTMs"]["site"],
                   payload["compound_data"][0],
                   payload["_global_metabolite_catalog"]["HMDB0000001"],
                   payload["_cst_payload"]["overlay_nodes"][0]]
        self.assertTrue(all(item["outline_color_1"] == [179, 40, 48] for item in entries))


if __name__ == "__main__":
    unittest.main()
