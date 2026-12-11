"""Appearance editor validation for draft/apply separation and saved settings."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from MapKinase_WebApp.m5_main_ui import (
    _appearance_editor,
    _apply_custom_layout,
    _build_custom_layout_export,
    _sanitize_appearance_settings,
    _sanitize_custom_layout,
)


class AppearanceEditorRules(unittest.TestCase):
    def test_appearance_values_are_bounded_and_validated(self):
        clean = _sanitize_appearance_settings({
            "protein_scale": 999,
            "edge_opacity": -5,
            "ptm_label_size": 11.5,
            "ptm_label_offset": 99,
            "protein_fill": "#aBc123",
            "edge_color": "red; background:url(x)",
            "protein_label_font": "Not a server font",
            "ptm_label_font": "Verdana",
        })
        self.assertEqual(clean["protein_scale"], 175)
        self.assertEqual(clean["edge_opacity"], 10)
        self.assertEqual(clean["ptm_label_size"], 11.5)
        self.assertEqual(clean["ptm_label_offset"], 20)
        self.assertNotIn("protein_fill", clean)
        self.assertNotIn("edge_color", clean)
        self.assertNotIn("protein_label_font", clean)
        self.assertEqual(clean["ptm_label_font"], "Verdana")

    def test_custom_pathway_export_and_import_preserve_appearance(self):
        appearance = _sanitize_appearance_settings({
            "protein_scale": 125,
            "protein_label_font": "Georgia",
            "ptm_scale": 80,
            "ptm_label_offset": 12,
            "edge_width": 4.5,
        })
        payload = {
            "_bookmark_key": "figure",
            "general_data": {"settings": {"pathway_id": "example", "appearance_overrides": {"figure": appearance}}},
            "protbox_data": [], "compound_data": [], "text_data": [], "arrows": [], "groups": [],
        }
        exported = _build_custom_layout_export(payload)
        self.assertEqual(exported["appearance_schema_version"], 1)
        loaded = _sanitize_custom_layout(exported)
        self.assertEqual(loaded["appearance_settings"], appearance)

        target = {"_bookmark_key": "figure", "general_data": {"settings": {}}, "protbox_data": [], "compound_data": [], "text_data": [], "arrows": [], "groups": []}
        _apply_custom_layout(target, loaded)
        self.assertEqual(target["general_data"]["settings"]["appearance_overrides"]["figure"], appearance)
        self.assertNotIn("web", target["general_data"]["settings"]["appearance_overrides"])

    def test_unapplied_drafts_are_separate_from_viewer_apply(self):
        source = (ROOT / "MapKinase_WebApp" / "m5_main_ui.py").read_text(encoding="utf-8-sig")
        self.assertIn("Preview only until applied", source)
        self.assertIn("data-appearance-apply", source)
        self.assertIn("api.applyAppearance(Object.assign({{}}, draft))", source)
        self.assertIn("window.__mkAppearanceDrafts[prefix]", source)
        self.assertIn("viewer_appearance_changed", source)
        self.assertIn("z-index: 1100; pointer-events: auto", source)
        self.assertIn("scrollbar-color: #94a3b8 transparent", source)
        self.assertIn(".pathway-viewer-card:fullscreen .viewer-create-more-section", source)
        self.assertIn("document.fullscreenElement !== viewerCard", source)
        # Editing an input updates the mini preview; viewer mutation is only in
        # the separate Apply button listener.
        input_handler = source.index("addEventListener('input', () => {{", source.index("const applyMini"))
        apply_handler = source.index("querySelector('[data-appearance-apply]')")
        self.assertLess(input_handler, apply_handler)
        self.assertIn("const applyAppearance =", (ROOT / "MapKinase_WebApp" / "m3_svg_viewer.py").read_text(encoding="utf-8-sig"))
        self.assertIn("const applyAppearance =", (ROOT / "MapKinase_WebApp" / "m7_cst_viewer.py").read_text(encoding="utf-8-sig"))

    def test_editor_markup_contains_preview_tabs_and_explicit_apply(self):
        markup = _appearance_editor("figure", "figure_more", "figure_more_close").get_html_string()
        self.assertIn('data-appearance-frame="true"', markup)
        self.assertIn("appearance_preview", markup)
        self.assertIn('Live preview rendered by the pathway viewer', markup)
        self.assertIn("Protein Nodes", markup)
        self.assertIn("PTM Nodes", markup)
        self.assertIn("Metabolite Nodes", markup)
        self.assertIn("Edges", markup)
        self.assertIn("Site label distance", markup)
        self.assertIn("left and right labels move horizontally", markup)
        self.assertNotIn('data-appearance-key="protein_fill"', markup)
        self.assertNotIn('data-appearance-key="ptm_fill"', markup)
        self.assertNotIn('data-appearance-key="metabolite_fill"', markup)
        self.assertIn("Apply to viewer", markup)
        self.assertIn("Preview only until applied", markup)


if __name__ == "__main__":
    unittest.main()
