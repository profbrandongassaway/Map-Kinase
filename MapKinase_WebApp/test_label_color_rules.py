import json
import sys
import unittest
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.mk_label_color_rules import (
    MAX_LABEL_COLOR_RULES, default_label_color_rules, label_rule_color, normalize_label_color_rules,
)


class NormalizeLabelColorRulesTests(unittest.TestCase):
    def test_missing_or_malformed_payload_gives_defaults(self):
        for payload in (None, "", "not json", 5, [], {"rules": "x"}):
            self.assertEqual(normalize_label_color_rules(payload), default_label_color_rules())

    def test_defaults_have_no_thresholds(self):
        self.assertEqual(default_label_color_rules(), {"rules": [], "protein": True, "metabolite": True})

    def test_keeps_good_rules_sorted_and_accepts_json_text(self):
        payload = {"rules": [{"value": 1.6, "color": "#FFFFFF"}, {"value": -1.6, "color": "#ffffff"}],
                   "protein": False, "metabolite": True}
        expected = {"rules": [{"value": -1.6, "color": "#ffffff"}, {"value": 1.6, "color": "#ffffff"}],
                    "protein": False, "metabolite": True}
        self.assertEqual(normalize_label_color_rules(payload), expected)
        self.assertEqual(normalize_label_color_rules(json.dumps(payload)), expected)

    def test_accepts_rules_as_a_tuple_as_shiny_delivers_them(self):
        payload = {"rules": ({"value": -1.6, "color": "#ffffff"},), "protein": True, "metabolite": True}
        self.assertEqual(normalize_label_color_rules(payload)["rules"], [{"value": -1.6, "color": "#ffffff"}])

    def test_drops_zero_non_finite_and_bad_colors(self):
        rules = [{"value": 0, "color": "#ffffff"}, {"value": float("nan"), "color": "#ffffff"},
                 {"value": float("inf"), "color": "#ffffff"}, {"value": "x", "color": "#ffffff"},
                 {"value": -1, "color": "white"}, {"value": -1, "color": "javascript:alert(1)"},
                 {"value": 2, "color": "#12345"}, "bad", {"value": -1.5, "color": "#abcdef"}]
        self.assertEqual(normalize_label_color_rules({"rules": rules})["rules"], [{"value": -1.5, "color": "#abcdef"}])

    def test_duplicate_values_keep_the_last_color(self):
        rules = [{"value": -1.6, "color": "#000000"}, {"value": -1.6, "color": "#ffffff"}]
        self.assertEqual(normalize_label_color_rules({"rules": rules})["rules"], [{"value": -1.6, "color": "#ffffff"}])

    def test_caps_the_number_of_rules(self):
        rules = [{"value": -(index + 1) / 10, "color": "#ffffff"} for index in range(MAX_LABEL_COLOR_RULES + 4)]
        self.assertEqual(len(normalize_label_color_rules({"rules": rules})["rules"]), MAX_LABEL_COLOR_RULES)

    def test_non_boolean_node_types_keep_their_defaults(self):
        result = normalize_label_color_rules({"rules": [], "protein": "no", "metabolite": 0})
        self.assertTrue(result["protein"])
        self.assertTrue(result["metabolite"])


class LabelRuleColorTests(unittest.TestCase):
    config = {"rules": [{"value": -1.6, "color": "#ffffff"}, {"value": -1.0, "color": "#cccccc"},
                        {"value": 1.6, "color": "#eeeeee"}], "protein": True, "metabolite": False}

    def test_threshold_edges_are_inclusive(self):
        self.assertEqual(label_rule_color(self.config, -1.6, "protein"), "#ffffff")
        self.assertEqual(label_rule_color(self.config, 1.6, "protein"), "#eeeeee")

    def test_most_extreme_matching_threshold_wins(self):
        self.assertEqual(label_rule_color(self.config, -1.8, "protein"), "#ffffff")
        self.assertEqual(label_rule_color(self.config, -1.2, "protein"), "#cccccc")

    def test_values_between_thresholds_keep_their_color(self):
        for fold in (-0.9, 0, 1.5):
            self.assertIsNone(label_rule_color(self.config, fold, "protein"))

    def test_missing_fold_change_and_unchecked_node_type(self):
        self.assertIsNone(label_rule_color(self.config, None, "protein"))
        self.assertIsNone(label_rule_color(self.config, "", "protein"))
        self.assertIsNone(label_rule_color(self.config, float("nan"), "protein"))
        self.assertIsNone(label_rule_color(self.config, -2, "metabolite"))


if __name__ == "__main__":
    unittest.main()
