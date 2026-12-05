"""Independent outline gradients across standard, live, and CST render paths."""
import copy
import unittest
from unittest.mock import patch

import pandas as pd

from MapKinase_WebApp.m4_json import PathwayProcessor
from MapKinase_WebApp.m5_main_ui import _apply_color_overrides, _outline_stops_from_settings
from MapKinase_WebApp.m7_cst_viewer import (
    _GRADIENT_STOPS_CTX, _OUTLINE_GRADIENT_STOPS_CTX,
    _gradient_color_from_fold, _outline_color_from_fold,
)

NODE = [{"value": -2, "color": [0, 0, 255]}, {"value": 0, "color": [255, 255, 255]}, {"value": 2, "color": [255, 0, 0]}]
OUTLINE = [{"value": 0, "color": [0, 255, 0]}, {"value": 1, "color": [128, 0, 128]}]


class OutlineGradientTests(unittest.TestCase):
    def settings(self, linked=False):
        return {"gradient_stops": NODE, "outline_gradient_stops": OUTLINE, "outline_use_node_gradient": linked,
                "negative_color": [0, 0, 255], "positive_color": [255, 0, 0], "max_negative": -2, "max_positive": 2}

    def test_independent_standard_processor_and_linked_default(self):
        for linked in (False, True):
            # Color settings do not depend on the large metabolite reference.
            with patch("MapKinase_WebApp.m4_json._load_hmdb_metabolite_reference", return_value=(pd.DataFrame(), {})), \
                 patch("MapKinase_WebApp.m4_json._build_cached_reference_metabolite_index", return_value={}):
                processor = PathwayProcessor([], pd.DataFrame(), [], self.settings(linked))
            self.assertEqual(processor.get_color(0), [255, 255, 255])
            self.assertEqual(processor.get_outline_color(0), [255, 255, 255] if linked else [0, 255, 0])
            self.assertEqual(processor.get_outline_color(100), [255, 0, 0] if linked else [128, 0, 128])

    def test_missing_or_invalid_custom_stops_fall_back_to_node(self):
        self.assertEqual(_outline_stops_from_settings({"gradient_stops": NODE}), NODE)
        self.assertEqual(_outline_stops_from_settings({"gradient_stops": NODE, "outline_use_node_gradient": False}), NODE)

    def test_live_protein_and_ptm_recolor_only_the_intended_gradient(self):
        payload = {"protein_data": {"P1": {"fold_change_1": 0, "outline_fold_change_1": 0,
                   "PTMs": {"site": {"fold_change_1": 0, "outline_fold_change_1": 1}}}}}
        _apply_color_overrides(payload, self.settings())
        protein = payload["protein_data"]["P1"]
        self.assertEqual(protein["fc_color_1"], [255, 255, 255])
        self.assertEqual(protein["outline_color_1"], [0, 255, 0])
        self.assertEqual(protein["PTMs"]["site"]["fc_color_1"], [255, 255, 255])
        self.assertEqual(protein["PTMs"]["site"]["outline_color_1"], [128, 0, 128])
        _apply_color_overrides(payload, self.settings(linked=True))
        self.assertEqual(protein["outline_color_1"], [255, 255, 255])

    def test_missing_outlines_stay_black(self):
        payload = {"protein_data": {"P1": {"fold_change_1": 0, "outline_fold_change_1": None}}}
        _apply_color_overrides(payload, self.settings())
        self.assertEqual(payload["protein_data"]["P1"]["outline_color_1"], [0, 0, 0])

    def test_cst_contexts_are_independent(self):
        node_token = _GRADIENT_STOPS_CTX.set(NODE)
        outline_token = _OUTLINE_GRADIENT_STOPS_CTX.set(OUTLINE)
        try:
            self.assertEqual(_gradient_color_from_fold(0, [0, 0, 255], [255, 0, 0], -2, 2), [255, 255, 255])
            self.assertEqual(_outline_color_from_fold(0, [0, 0, 255], [255, 0, 0], -2, 2), [0, 255, 0])
        finally:
            _GRADIENT_STOPS_CTX.reset(node_token)
            _OUTLINE_GRADIENT_STOPS_CTX.reset(outline_token)

    def test_live_cst_updates_colors_and_fallback_strokes(self):
        node = {"fold_change_1": 0, "outline_fold_change_1": 0, "fillColor": "old", "stroke": "old"}
        payload = {"_cst_payload": {"initial_editable_nodes": [copy.deepcopy(node)],
                                  "auto_ptm_payload": {"items": [copy.deepcopy(node)]}}}
        settings = dict(self.settings(), use_black_protein_outlines=True)
        _apply_color_overrides(payload, settings)
        protein = payload["_cst_payload"]["initial_editable_nodes"][0]
        site = payload["_cst_payload"]["auto_ptm_payload"]["items"][0]
        self.assertEqual(protein["fillColor"], "rgb(255, 255, 255)")
        self.assertEqual(protein["stroke"], "rgb(0, 0, 0)")
        self.assertEqual(site["stroke"], "rgb(0, 255, 0)")


if __name__ == "__main__":
    unittest.main()
