"""Regression characterization for the current production input validators.

These tests deliberately record the current accepted/rejected spellings while
the project decides whether the policy should change. They are not a substitute
for that policy decision.
"""
import csv
from pathlib import Path
import tempfile
import unittest

from MapKinase_WebApp.m1_file_processor import validate_protein_file, validate_ptm_file
from MapKinase_WebApp.m1_file_processor import is_finite_measurement_value
from MapKinase_WebApp.mk_species_filter import filter_dataset_rows, load_species_accessions


def write_table(path: Path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle).writerows(rows)


def write_tsv(path: Path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle, delimiter="\t").writerows(rows)


class InputValidationRules(unittest.TestCase):
    def test_cst_zero_is_measured_and_white(self):
        from MapKinase_WebApp.m7_cst_viewer import _GRADIENT_STOPS_CTX, _gradient_color_from_fold

        for stops in ([], [
            {"value": -2, "color": [255, 0, 0]},
            {"value": 0, "color": [255, 255, 255]},
            {"value": 2, "color": [0, 0, 255]},
        ]):
            token = _GRADIENT_STOPS_CTX.set(stops)
            try:
                for value in (0, 0.0, -0.0, "0", "0.0"):
                    with self.subTest(value=value, stops=bool(stops)):
                        self.assertEqual(_gradient_color_from_fold(value, [255, 0, 0], [0, 0, 255], -2, 2), [255, 255, 255])
                for value in (None, "", False, "NA", float("nan")):
                    with self.subTest(missing=value, stops=bool(stops)):
                        self.assertEqual(_gradient_color_from_fold(value, [255, 0, 0], [0, 0, 255], -2, 2), [128, 128, 128])
            finally:
                _GRADIENT_STOPS_CTX.reset(token)

    def test_infinite_tokens_rejected_but_large_finite_values_are_valid(self):
        """IN-002: reject literal infinities; finite values beyond scale remain data."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            protein_cases = ["Inf", "+Infinity", "-inf", "1e309"]
            for idx, value in enumerate(protein_cases):
                path = root / f"protein-{idx}.csv"
                write_table(path, [["ID", "Gene", "C:A", "O:A"], ["P00001", "A", value, "0"]])
                self.assertFalse(validate_protein_file(str(path)).valid, value)
            ptm_cases = ["Infinity", "-Inf", "inf", "1e309"]
            for idx, value in enumerate(ptm_cases):
                path = root / f"ptm-{idx}.csv"
                write_table(path, [["ID", "Site", "C:A", "O:A"], ["P00001", "10", "0", value]])
                self.assertFalse(validate_ptm_file(str(path), ["C:A"]).valid, value)
            finite_path = root / "finite-above-scale.csv"
            write_table(finite_path, [["ID", "Gene", "C:A"], ["P00001", "A", "1000000000000"]])
            self.assertTrue(validate_protein_file(str(finite_path)).valid)
        self.assertTrue(is_finite_measurement_value("1e12"))
        self.assertFalse(is_finite_measurement_value("Infinity"))

    def test_finite_values_beyond_gradient_limits_saturate_to_endpoint_colors(self):
        """IN-002: exercise the production gradient helpers with hand-set stops."""
        from MapKinase_WebApp.m4_json import PathwayProcessor
        from MapKinase_WebApp.m5_main_ui import _compute_gradient_color
        from MapKinase_WebApp.m7_cst_viewer import _GRADIENT_STOPS_CTX, _gradient_color_from_fold

        stops = [
            {"value": -2.0, "color": [201, 10, 20]},
            {"value": 0.0, "color": [255, 255, 255]},
            {"value": 2.0, "color": [10, 30, 220]},
        ]
        processor = object.__new__(PathwayProcessor)
        processor.gradient_stops = stops
        self.assertEqual(processor._color_from_gradient_stops(-100.0), [201, 10, 20])
        self.assertEqual(processor._color_from_gradient_stops(100.0), [10, 30, 220])
        self.assertEqual(processor.get_color(float("nan")), [128, 128, 128])

        self.assertEqual(_compute_gradient_color(-100.0, [201, 10, 20], [10, 30, 220], -2.0, 2.0, stops), [201, 10, 20])
        self.assertEqual(_compute_gradient_color(100.0, [201, 10, 20], [10, 30, 220], -2.0, 2.0, stops), [10, 30, 220])
        self.assertEqual(_compute_gradient_color(float("nan"), [201, 10, 20], [10, 30, 220], -2.0, 2.0, stops), [128, 128, 128])

        token = _GRADIENT_STOPS_CTX.set(stops)
        try:
            self.assertEqual(_gradient_color_from_fold(-100.0, [201, 10, 20], [10, 30, 220], -2.0, 2.0), [201, 10, 20])
            self.assertEqual(_gradient_color_from_fold(100.0, [201, 10, 20], [10, 30, 220], -2.0, 2.0), [10, 30, 220])
            self.assertEqual(_gradient_color_from_fold(float("nan"), [201, 10, 20], [10, 30, 220], -2.0, 2.0), [128, 128, 128])
        finally:
            _GRADIENT_STOPS_CTX.reset(token)

    def test_protein_duplicate_accession_is_rejected_with_rows(self):
        """INPUT-PROT-001: exact repeated accessions are rejected, not silently chosen."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "duplicates.csv"
            write_table(path, [
                ["UniProt", "Gene", "C:A"],
                ["P00001", "Alpha", "1"],
                ["P00002", "Beta", "2"],
                ["P00001", "Alpha", "3"],
            ])
            result = validate_protein_file(str(path))
            self.assertFalse(result.valid)
            self.assertTrue(any("P00001" in error and "rows 2, 4" in error for error in result.errors))

    def test_species_filter_excludes_foreign_rows_and_reports_fraction(self):
        """SPEC-INPUT-001: report a majority missing from the local reference."""
        dataset = {"headers": ["UniProt", "Gene", "C:A"], "rows": [
            ["MOUSE1", "A", "1"], ["HUMAN1", "B", "2"], ["UNKNOWN", "C", "3"],
        ]}
        filtered, warning, counts = filter_dataset_rows(dataset, {"MOUSE1"}, "protein")
        self.assertEqual([row[0] for row in filtered["rows"]], ["MOUSE1"])
        self.assertEqual(counts, {"total": 3, "excluded": 2})
        self.assertIn("Excluded 2 of 3 protein rows", warning)
        self.assertIn("2 of 3 unique UniProt IDs", warning)
        self.assertIn("local mapping reference", warning)

    def test_species_warning_requires_strictly_more_than_half_of_unique_ids(self):
        for unmatched in (0, 49, 50, 51, 100):
            with self.subTest(unmatched=unmatched):
                rows = [[f"ID{i}", "A", "1"] for i in range(100)]
                reference = {f"ID{i}" for i in range(unmatched, 100)}
                filtered, warning, counts = filter_dataset_rows(
                    {"headers": ["UniProt", "Gene", "C:A"], "rows": rows}, reference, "protein"
                )
                self.assertEqual(bool(warning), unmatched > 50)
                self.assertEqual(len(filtered["rows"]), 100 - unmatched)
                self.assertEqual(counts["excluded"], unmatched)

    def test_species_warning_counts_distinct_ids_not_repeated_ptm_sites(self):
        for matched_rows, unmatched_rows, expected in (
            ([['M1'], ['M2']], [['X']] * 20, False),
            ([['M1']] * 20, [['X'], ['Y']], True),
        ):
            _, warning, _ = filter_dataset_rows(
                {"headers": ["UniProt"], "rows": matched_rows + unmatched_rows}, {"M1", "M2"}, "PTM"
            )
            self.assertEqual(bool(warning), expected)

    def test_empty_species_input_has_no_warning(self):
        for dataset in (None, {"headers": ["UniProt"], "rows": []}):
            _, warning, _ = filter_dataset_rows(dataset, {"MOUSE1"}, "protein")
            self.assertEqual(warning, "")

    def test_species_membership_uses_only_selected_local_table(self):
        """SPEC-INPUT-003: absent IDs are not searched in any other species file."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_tsv(root / "mmu_mapping_table.txt", [["Uniprot_ID", "KEGG_Gene_ID"], ["MOUSE1", "mmu:x"]])
            write_tsv(root / "hsa_id_mapping_table.txt", [["Uniprot_ID", "KEGG_Gene_ID"], ["HUMAN1", "hsa:y"]])
            self.assertEqual(load_species_accessions("mmu", root), {"MOUSE1"})
            filtered, warning, counts = filter_dataset_rows(
                {"headers": ["UniProt", "Gene", "C:A"], "rows": [["HUMAN1", "A", "1"]]},
                load_species_accessions("mmu", root),
                "protein",
            )
            self.assertEqual(filtered["rows"], [])
            self.assertIn("Excluded 1 of 1 protein rows", warning)
            self.assertEqual(counts, {"total": 1, "excluded": 1})

    def test_species_filter_control_keeps_matching_species(self):
        """SPEC-INPUT-002: matching species rows remain unchanged."""
        dataset = {"headers": ["UniProt", "Gene", "C:A"], "rows": [["MOUSE1", "A", "1"]]}
        filtered, warning, counts = filter_dataset_rows(dataset, {"MOUSE1"}, "protein")
        self.assertEqual(filtered["rows"], dataset["rows"])
        self.assertEqual(warning, "")
        self.assertEqual(counts, {"total": 1, "excluded": 0})

    def test_ptm_one_positive_integer_site_per_row(self):
        """INPUT-PTM-001: support single or explicit semicolon-delimited site sets."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cases = {
                "single_positive_integer_control": ("10", True),
                "explicit_double_site": ("125;127", True),
                "zero_position": ("0", False),
                "negative_position": ("-2", False),
                "decimal_position": ("10.5", False),
                "residue_prefixed_position": ("S10", True),
                "trailing_semicolon": ("10;", False),
                "comma_multiple_positions": ("10,12", False),
                "uncertain_position_marker": ("10?", False),
                "empty_list_element": ("10;;12", False),
            }
            actual = {}
            for name, (site, _) in cases.items():
                path = root / f"{name}.csv"
                write_table(path, [["ID", "Site Position", "C:A"], ["P00001", site, "1"]])
                actual[name] = validate_ptm_file(str(path), ["C:A"]).valid
            expected = {name: valid for name, (_, valid) in cases.items()}
            self.assertEqual(actual, expected)

    def test_input_rows_are_never_combined_into_composite_sites(self):
        """INPUT-PTM-002: two ordinary rows do not synthesize an explicit peptide row."""
        from MapKinase_WebApp.mk_selection_rules import parse_site_positions
        separate_rows = ["125", "127"]
        self.assertEqual([parse_site_positions(site) for site in separate_rows], [[125], [127]])
        self.assertNotIn("125;127", separate_rows)

    def test_protein_current_missing_value_matrix(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cases = {
                "C_NA": [["ID", "Gene", "C:A"], ["P00001", "Alpha", "NA"]],
                "C_NaN": [["ID", "Gene", "C:A"], ["P00001", "Alpha", "NaN"]],
                "O_NA": [["ID", "Gene", "C:A", "O:A"], ["P00001", "Alpha", "1", "NA"]],
                "O_NaN": [["ID", "Gene", "C:A", "O:A"], ["P00001", "Alpha", "1", "NaN"]],
            }
            actual = {}
            for name, rows in cases.items():
                path = root / f"{name}.csv"
                write_table(path, rows)
                actual[name] = validate_protein_file(str(path)).valid
            self.assertEqual(actual, {"C_NA": True, "C_NaN": True, "O_NA": True, "O_NaN": True})

    def test_ptm_current_missing_value_matrix(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cases = {
                "C_NA": [["ID", "Site", "C:A"], ["P00001", "10", "NA"]],
                "C_NaN": [["ID", "Site", "C:A"], ["P00001", "10", "NaN"]],
                "O_NA": [["ID", "Site", "C:A", "O:A"], ["P00001", "10", "1", "NA"]],
                "O_NaN": [["ID", "Site", "C:A", "O:A"], ["P00001", "10", "1", "NaN"]],
            }
            actual = {}
            for name, rows in cases.items():
                path = root / f"{name}.csv"
                write_table(path, rows)
                actual[name] = validate_ptm_file(str(path), ["C:A"]).valid
            self.assertEqual(actual, {"C_NA": True, "C_NaN": True, "O_NA": True, "O_NaN": True})

    def test_example_settings_reference_bundled_columns(self):
        from collections import Counter
        import json
        from MapKinase_WebApp.mk_input_mapping import read_source
        from MapKinase_WebApp.mk_input_mapping_server import INPUT_EXAMPLES, _validate_settings_document

        sample_dir = Path(__file__).resolve().parents[1] / "sample_input_files"
        self.assertEqual(len(INPUT_EXAMPLES), 5)
        self.assertEqual(INPUT_EXAMPLES["gassaway"][2]["ptm"], "gassaway_phospho_wPPN.txt")
        for label, preset, files in INPUT_EXAMPLES.values():
            document = _validate_settings_document(json.loads((sample_dir / preset).read_text(encoding="utf-8")))
            self.assertEqual(set(document["datasets"]), set(files))
            for role, filename in files.items():
                with self.subTest(example=label, role=role):
                    headers = Counter(read_source(sample_dir / filename, filename)["headers"])
                    for value in document["datasets"][role]["columns"].values():
                        for ref in value if isinstance(value, list) else [value]:
                            self.assertGreater(headers[ref["header"]], ref["occurrence"], ref["header"])


if __name__ == "__main__":
    unittest.main()
