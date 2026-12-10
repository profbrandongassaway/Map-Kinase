import json
import sys
import unittest
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.mk_appearance_settings import decode_appearance_code, encode_appearance_code, validate_appearance_settings_document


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


def _raw_code(document, *, prefix="MK3.", corrupt_crc=False):
    """Build an MK3 code by hand (for codes this version would never write itself)."""
    import base64
    from MapKinase_WebApp import mk_appearance_settings as mas

    payload = mas._cbor_encode(document)
    if prefix == "MK3z.":
        payload = mas._deflate(payload)
    crc = mas._crc8(payload) ^ (1 if corrupt_crc else 0)
    return prefix + base64.urlsafe_b64encode(payload + bytes([crc])).decode("ascii").rstrip("=")


class AppearanceSettingsCodes(unittest.TestCase):
    def setUp(self):
        from MapKinase_WebApp import mk_appearance_settings as mas
        self.mas = mas
        self.defaults = mas.appearance_code_defaults()

    def test_defaults_give_the_shortest_code(self):
        code = encode_appearance_code({})
        self.assertEqual(code, encode_appearance_code(self.defaults))
        self.assertEqual(code, "MK3.ggGgoQ")
        self.assertEqual(decode_appearance_code(code), {"settings": self.defaults, "skipped": 0})

    def test_identical_settings_give_identical_codes(self):
        a = {"protein_scale": 135, "edge_color": "#ffff00", "protein_outline_width": 1.5, "ptm_label_font": "Georgia"}
        b = {"ptm_label_font": "Georgia", "protein_outline_width": 1.50, "edge_color": "#FFFF00", "protein_scale": 135.0}
        self.assertEqual(encode_appearance_code(a), encode_appearance_code(b))
        self.assertEqual(encode_appearance_code(a), encode_appearance_code(dict(a)))
        # Values equal to their default are not written at all.
        self.assertEqual(encode_appearance_code({**a, "edge_opacity": 95}), encode_appearance_code(a))

    def test_round_trip_every_setting_at_its_bounds(self):
        mas = self.mas
        for code_id, setting in mas.APPEARANCE_CODE_REGISTRY.items():
            codec = setting.codec
            if isinstance(codec, (mas._Whole, mas._Steps)):
                values = [codec.minimum, codec.maximum]
            elif isinstance(codec, mas._Color):
                values = ["#000000", "#FFFFFF", "#12AB9F"]
            elif isinstance(codec, mas._Font):
                values = list(mas.APPEARANCE_FONT_ORDER)
            else:
                values = [True, False]
            for value in values:
                with self.subTest(setting=setting.name, value=value):
                    settings = decode_appearance_code(encode_appearance_code({setting.name: value}))["settings"]
                    self.assertEqual(settings[setting.name], value)

    def test_round_trip_all_settings_changed(self):
        changed = {
            "protein_scale": 175, "protein_outline_width": 3.5, "protein_text_stroke_width": 2.75,
            "protein_label_font": "Courier New", "protein_outline": "#123456", "protein_outline_enabled": True,
            "ptm_symbol_size": 20, "ptm_label_offset": 17, "metabolite_text_stroke_opacity": 5,
            "edge_width": 7.5, "edge_color": "#777777", "edge_color_enabled": True,
        }
        code = encode_appearance_code(changed)
        result = decode_appearance_code(code)
        self.assertEqual(result["skipped"], 0)
        self.assertEqual(result["settings"], {**self.defaults, **changed})
        # Whitespace and line breaks from pasting are ignored.
        self.assertEqual(decode_appearance_code(code[:8] + "\n  " + code[8:]), result)

    def test_viewer_dependent_setting_is_written_only_when_present(self):
        self.assertNotIn("ptm_symbol_size", decode_appearance_code(encode_appearance_code({}))["settings"])
        settings = decode_appearance_code(encode_appearance_code({"ptm_symbol_size": 8}))["settings"]
        self.assertEqual(settings["ptm_symbol_size"], 8)

    def test_compressed_codes_are_used_only_when_shorter(self):
        short = encode_appearance_code({"protein_scale": 80})
        self.assertTrue(short.startswith("MK3."))
        packed = _raw_code([self.mas.APPEARANCE_CODE_SCHEMA, {1: 80}], prefix="MK3z.")
        self.assertEqual(decode_appearance_code(packed), decode_appearance_code(short))

    def test_old_schema_keeps_its_old_defaults(self):
        mas = self.mas
        setting = mas.APPEARANCE_CODE_REGISTRY[48]  # edge_opacity, 95 since schema 1
        patched = setting._replace(defaults=setting.defaults + ((2, 80),))
        original_schema = mas.APPEARANCE_CODE_SCHEMA
        mas.APPEARANCE_CODE_REGISTRY[48] = patched
        mas.APPEARANCE_CODE_SCHEMA = 2
        try:
            # A schema-1 code leaves edge_opacity out because it was 95 then: it must stay 95.
            self.assertEqual(decode_appearance_code(_raw_code([1, {}]))["settings"]["edge_opacity"], 95)
            self.assertEqual(decode_appearance_code(_raw_code([2, {}]))["settings"]["edge_opacity"], 80)
            # A new code made with 95 must now write it, because the default moved to 80.
            code = mas.encode_appearance_code({"edge_opacity": 95})
            self.assertEqual(decode_appearance_code(code)["settings"]["edge_opacity"], 95)
        finally:
            mas.APPEARANCE_CODE_REGISTRY[48] = setting
            mas.APPEARANCE_CODE_SCHEMA = original_schema

    def test_label_strokes_are_off_by_default(self):
        for kind in ("protein", "ptm", "metabolite"):
            self.assertEqual((self.defaults[f"{kind}_text_stroke_width"], self.defaults[f"{kind}_text_stroke_opacity"]), (0, 100))
        self.assertEqual(self.defaults["ptm_symbol_stroke_width"], 0)

    def test_retired_setting_is_ignored_not_rejected(self):
        mas = self.mas
        setting = mas.APPEARANCE_CODE_REGISTRY[11]  # protein_opacity
        mas.APPEARANCE_CODE_REGISTRY[11] = setting._replace(retired=2)
        try:
            result = decode_appearance_code(_raw_code([1, {11: 50, 1: 120}]))
            self.assertEqual(result["skipped"], 0)
            self.assertNotIn("protein_opacity", result["settings"])
            self.assertEqual(result["settings"]["protein_scale"], 120)
        finally:
            mas.APPEARANCE_CODE_REGISTRY[11] = setting

    def test_codes_from_newer_versions_load_what_they_can(self):
        # Unknown ID 900 (a setting added later, holding a float and text) and a newer schema.
        result = decode_appearance_code(_raw_code([7, {1: 120, 900: [1, 2], 901: b"x"}]))
        self.assertEqual(result["settings"]["protein_scale"], 120)
        self.assertEqual(result["skipped"], 2)
        # Wrongly typed values are skipped; out-of-range ones are clamped.
        result = decode_appearance_code(_raw_code([1, {15: 5, 1: 999, 14: 77}]))
        self.assertEqual(result["skipped"], 2)
        self.assertEqual(result["settings"]["protein_scale"], 175)
        self.assertEqual(result["settings"]["protein_outline"], "#000000")

    def test_rejects_damaged_codes(self):
        good = encode_appearance_code({"protein_scale": 135, "edge_color": "#abcdef"})
        typo = good[:-3] + ("A" if good[-3] != "A" else "B") + good[-2:]
        for bad in ["", "   ", "hello", "MK3.", "MK3.A", "MK3.!!!!", typo,
                    _raw_code([1, {}], corrupt_crc=True), _raw_code([0, {}]), _raw_code({1: 1}),
                    _raw_code([1, []]), "MK3." + "A" * 5000, "MKV1.zAAAA", "MK2.jW10"]:
            with self.subTest(code=bad[:20]):
                with self.assertRaises(ValueError):
                    decode_appearance_code(bad)

    def test_cbor_is_canonical(self):
        mas = self.mas
        # Map keys are written in ascending order whatever order they were given in.
        self.assertEqual(mas._cbor_encode({25: 8, 1: 135}), mas._cbor_encode({1: 135, 25: 8}))
        self.assertEqual(mas._cbor_encode(23), b"\x17")
        self.assertEqual(mas._cbor_encode(24), b"\x18\x18")
        self.assertEqual(mas._cbor_encode(256), b"\x19\x01\x00")
        self.assertEqual(mas._cbor_encode([1, {1: 135}]), bytes.fromhex("8201a1011887"))
        for bad in [b"\x9f\xff", b"\x82\x01", b"\x01\x01", b"\xa2\x01\x01\x01\x01", b"\xc1\x01"]:
            with self.assertRaises(ValueError):
                mas._cbor_decode(bad)

    def test_setting_ids_are_permanent(self):
        mas = self.mas
        # Frozen: changing this table breaks every saved code. Only ever append new IDs.
        frozen = {
            1: "protein_scale", 2: "protein_handle_distance", 3: "protein_handle_north_non_ptm", 4: "protein_handle_north_ptm",
            5: "protein_handle_south_non_ptm", 6: "protein_handle_south_ptm", 7: "protein_handle_west_non_ptm",
            8: "protein_handle_west_ptm", 9: "protein_handle_east_non_ptm", 10: "protein_handle_east_ptm",
            11: "protein_opacity", 12: "protein_outline_width", 13: "protein_label_size", 14: "protein_label_font",
            15: "protein_outline", 16: "protein_outline_enabled", 17: "protein_text", 18: "protein_text_enabled",
            19: "protein_text_stroke_width", 20: "protein_text_stroke_opacity", 21: "protein_text_stroke",
            22: "ptm_scale", 23: "ptm_opacity", 24: "ptm_outline_width", 25: "ptm_symbol_size", 26: "ptm_label_size",
            27: "ptm_label_offset", 28: "ptm_label_font", 29: "ptm_outline", 30: "ptm_outline_enabled", 31: "ptm_text",
            32: "ptm_text_enabled", 33: "ptm_text_stroke_width", 34: "ptm_text_stroke_opacity", 35: "ptm_text_stroke",
            36: "metabolite_scale", 37: "metabolite_opacity", 38: "metabolite_outline_width", 39: "metabolite_label_size",
            40: "metabolite_label_font", 41: "metabolite_outline", 42: "metabolite_outline_enabled", 43: "metabolite_text",
            44: "metabolite_text_enabled", 45: "metabolite_text_stroke_width", 46: "metabolite_text_stroke_opacity",
            47: "metabolite_text_stroke", 48: "edge_opacity", 49: "edge_width", 50: "edge_back_trim",
            51: "edge_front_trim", 52: "edge_color", 53: "edge_color_enabled",
            54: "ptm_symbol_stroke_width", 55: "ptm_symbol_stroke_opacity", 56: "ptm_symbol_stroke",
        }
        registry = {code_id: setting.name for code_id, setting in mas.APPEARANCE_CODE_REGISTRY.items()}
        self.assertEqual({code_id: registry[code_id] for code_id in frozen}, frozen)
        self.assertEqual(len(set(registry.values())), len(registry), "a setting name appears under two IDs")
        self.assertEqual(mas.APPEARANCE_FONT_ORDER[:6], ("Arial", "Georgia", "Verdana", "Tahoma", "Trebuchet MS", "Courier New"))
        # Every validated setting has an ID, and every default lies inside its validated range.
        validated = set(mas.APPEARANCE_RANGES) | mas.APPEARANCE_COLORS | mas.APPEARANCE_FONTS | mas.APPEARANCE_FLAGS
        self.assertEqual(set(registry.values()), validated)
        self.assertEqual(mas.sanitize_appearance_settings(self.defaults), self.defaults)

    def test_label_defaults_match_the_viewer(self):
        from MapKinase_WebApp.m4_json import DEFAULT_SETTINGS
        self.assertEqual(self.defaults["protein_label_size"], DEFAULT_SETTINGS["prot_label_size"])
        self.assertEqual(self.defaults["ptm_label_size"], DEFAULT_SETTINGS["ptm_label_size"])


if __name__ == "__main__":
    unittest.main()
