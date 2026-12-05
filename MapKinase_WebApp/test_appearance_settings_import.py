import json
import sys
import unittest
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.mk_appearance_settings import validate_appearance_settings_document


def _document(settings, **overrides):
    document = {
        "format": "map-kinase-viewer-appearance",
        "schema_version": 1,
        "settings": settings,
    }
    document.update(overrides)
    return json.dumps(document)


class AppearanceSettingsImportValidation(unittest.TestCase):
    def test_valid_settings_round_trip(self):
        settings = {
            "protein_scale": 125,
            "protein_handle_north_ptm": 17,
            "protein_label_font": "Arial",
            "protein_outline": "#A1b2C3",
            "protein_outline_enabled": True,
            "edge_opacity": 75,
            "edge_front_trim": 8,
        }
        result = validate_appearance_settings_document(_document(settings))
        self.assertEqual(result["protein_scale"], 125)
        self.assertEqual(result["protein_handle_north_ptm"], 17)
        self.assertEqual(result["protein_label_font"], "Arial")
        self.assertEqual(result["protein_outline"], "#A1B2C3")
        self.assertTrue(result["protein_outline_enabled"])
        self.assertEqual(result["edge_opacity"], 75)
        self.assertEqual(result["edge_front_trim"], 8)

    def test_rejects_invalid_documents(self):
        invalid_documents = [
            "not json",
            "[]",
            _document({}, format="other-format"),
            _document({}, schema_version=2),
            _document({}, unexpected="field"),
            _document({"unknown_setting": "value"}),
            _document({"protein_scale": 176}),
            _document({"edge_width": float("nan")}),
            _document({"protein_text": "javascript:alert(1)"}),
            _document({"protein_label_font": "Comic Sans"}),
            _document({"protein_outline_enabled": "true"}),
            _document({"protein_scale": True}),
            '{"format":"map-kinase-viewer-appearance","format":"map-kinase-viewer-appearance","schema_version":1,"settings":{}}',
        ]
        for raw in invalid_documents:
            with self.subTest(document=raw[:80]):
                with self.assertRaises(ValueError):
                    validate_appearance_settings_document(raw)

    def test_rejects_oversized_documents(self):
        raw = _document({"protein_scale": 100}, padding="x" * (65 * 1024))
        with self.assertRaisesRegex(ValueError, "64 KiB"):
            validate_appearance_settings_document(raw)

    def test_rejects_non_integer_schema_version(self):
        raw = '{"format":"map-kinase-viewer-appearance","schema_version":1.0,"settings":{}}'
        with self.assertRaisesRegex(ValueError, "unsupported version"):
            validate_appearance_settings_document(raw)


if __name__ == "__main__":
    unittest.main()
