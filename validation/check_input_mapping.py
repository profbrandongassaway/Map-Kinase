"""Mapping invariants that protect measurement identity across datasets."""
import csv
from pathlib import Path
import tempfile
import unittest

from MapKinase_WebApp.m1_file_processor import validate_protein_file, validate_ptm_file
from MapKinase_WebApp.mk_input_mapping import (
    canonicalize, read_source, roles_from_categories, source_error, suggest_matches, suggest_roles,
)


def source(headers, rows):
    return {"headers": headers, "rows": rows, "row_numbers": list(range(2, len(rows) + 2))}


class InputMappingTests(unittest.TestCase):
    def test_uniprot_header_matching_ignores_case_and_whitespace(self):
        for header in ("UniProt ID", "uniprot id", "UNIPROT ID", "UnIpRoT iD", "UniProtID",
                       "  UniProt   ID  ", "Uni\tProt\tID", "UniProt\u00a0ID", " U n i P r o t I D ",
                       "T: UniprotID", "T : UniProt ID"):
            for dataset_role in ("protein", "ptm"):
                with self.subTest(header=header, dataset_role=dataset_role):
                    data = source(["Notes", header], [["example", "P27361"]])
                    self.assertEqual(suggest_roles(data, dataset_role)[1], "uniprot")

    def test_category_choices_support_single_and_multiple_columns(self):
        data = source(["Notes", "A", "Gene", "ID", "B", "q", "Unused"], [])
        roles = roles_from_categories(data, "protein", {
            "uniprot": "3", "gene": "2", "comparison": ("1", "4"), "outline": ["5"], "tooltip": ["0"],
        })
        self.assertEqual(roles, ["tooltip", "comparison", "gene", "uniprot", "comparison", "outline", "ignore"])

    def test_category_choices_reject_conflicting_assignments(self):
        data = source(["ID", "Gene", "A"], [])
        with self.assertRaisesRegex(ValueError, "both"):
            roles_from_categories(data, "protein", {"uniprot": "0", "gene": "1", "comparison": ["0", "2"]})

    def test_identifier_category_accepts_only_one_column(self):
        with self.assertRaisesRegex(ValueError, "only one"):
            roles_from_categories(source(["ID1", "ID2"], []), "protein", {"uniprot": ["0", "1"]})

    def test_empty_categories_ignore_unselected_columns(self):
        data = source(["ID", "Gene", "A"], [])
        self.assertEqual(roles_from_categories(data, "protein", {"uniprot": "", "comparison": [], "tooltip": None}), ["ignore"] * 3)

    def test_category_selection_preserves_duplicate_header_identity(self):
        data = source(["ID", "Site", "FC", "FC"], [])
        self.assertEqual(roles_from_categories(data, "ptm", {"uniprot": "0", "site": "1", "comparison": ["3"]}),
                         ["uniprot", "site", "ignore", "comparison"])

    def test_arbitrary_order_and_ignored_text(self):
        data = source(["Notes", "Drug_A", "Gene", "Accession"], [["anything", "1.2", "MAPK3", "P27361"]])
        mapped, provenance = canonicalize(data, "protein", ["ignore", "comparison", "gene", "uniprot"],
                                          [{"id": "a", "label": "A"}], {"a": 1}, {})
        self.assertEqual(mapped, {"headers": ["UniProt ID", "Gene symbol / label", "C:A"], "rows": [["P27361", "MAPK3", "1.2"]], "measured_comparison_indices": [1]})
        self.assertEqual(provenance, [3, 2, 1])

    def test_duplicate_headers_are_independent_columns(self):
        data = source(["ID", "Gene", "FC", "FC"], [["P27361", "MAPK3", "1", "2"]])
        mapped, _ = canonicalize(data, "protein", ["uniprot", "gene", "comparison", "comparison"],
                                  [{"id": "a", "label": "A"}, {"id": "b", "label": "B"}], {"a": 3, "b": 2}, {})
        self.assertEqual(mapped["rows"][0][-2:], ["2", "1"])

    def test_partial_coverage_is_na_in_protein_order(self):
        data = source(["value", "site", "ID"], [["-1", "202", "P27361"]])
        comparisons = [{"id": "a", "label": "A"}, {"id": "b", "label": "B"}]
        mapped, _ = canonicalize(data, "ptm", ["comparison", "site", "uniprot"], comparisons, {"a": None, "b": 0}, {})
        self.assertEqual(mapped["rows"], [["P27361", "202", "NA", "-1"]])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "mapped.csv"
            with path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(mapped["headers"])
                writer.writerows(mapped["rows"])
            self.assertTrue(validate_ptm_file(str(path), ["C:A", "C:B"]).valid)

    def test_missing_comparison_requires_explicit_choice(self):
        data = source(["ID", "Site", "A"], [["P27361", "202", "1"]])
        with self.assertRaisesRegex(ValueError, "explicitly"):
            canonicalize(data, "ptm", ["uniprot", "site", "comparison"], [{"id": "a", "label": "A"}], {}, {})

    def test_unused_measurement_is_not_silently_dropped(self):
        data = source(["ID", "Gene", "A", "B"], [["P27361", "MAPK3", "1", "2"]])
        with self.assertRaisesRegex(ValueError, "unused"):
            canonicalize(data, "protein", ["uniprot", "gene", "comparison", "comparison"], [{"id": "a", "label": "A"}], {"a": 2}, {})

    def test_source_reuse_rejected(self):
        data = source(["ID", "Site", "A"], [["P27361", "202", "1"]])
        with self.assertRaisesRegex(ValueError, "multiple"):
            canonicalize(data, "ptm", ["uniprot", "site", "comparison"], [{"id": "a", "label": "A"}, {"id": "b", "label": "B"}], {"a": 2, "b": 2}, {})

    def test_outline_is_attached_to_intended_fill(self):
        data = source(["ID", "Gene", "A", "q"], [["P27361", "MAPK3", "1", "0.01"]])
        mapped, _ = canonicalize(data, "protein", ["uniprot", "gene", "comparison", "outline"], [{"id": "a", "label": "A"}], {"a": 2}, {"a": 3})
        self.assertEqual(mapped["headers"][-2:], ["C:A", "O:A"])

    def test_no_outline_on_missing_fill(self):
        data = source(["ID", "Site", "A", "q"], [["P27361", "202", "1", "0.01"]])
        with self.assertRaisesRegex(ValueError, "needs a measured"):
            canonicalize(data, "ptm", ["uniprot", "site", "comparison", "outline"], [{"id": "a", "label": "A"}, {"id": "b", "label": "B"}], {"a": 2, "b": None}, {"b": 3})

    def test_closest_normalized_name_is_selected_deterministically(self):
        result = suggest_matches({"a": "Drug A"}, {"0": "Drug_A", "1": "Drug-A"})
        self.assertEqual(result["a"]["selected"], "0")

    def test_two_targets_cannot_claim_one_source(self):
        result = suggest_matches({"a": "Drug A", "b": "Drug_A"}, {"0": "Drug-A"})
        self.assertTrue(all(item["selected"] is None for item in result.values()))

    def test_closest_safe_similar_name_is_selected(self):
        result = suggest_matches({"a": "DrugA vs vehicle"}, {"0": "DrugAa vs vehicle"})
        self.assertEqual(result["a"]["selected"], "0")
        self.assertGreater(result["a"]["candidates"][0]["score"], .8)

    def test_normalized_names_prefill(self):
        result = suggest_matches({"a": "DrugA_vs_vehicle_log2FC"}, {"0": "DrugA-vs-vehicle"})
        self.assertEqual(result["a"]["selected"], "0")

    def test_reversed_contrast_and_doses_and_scales_not_prefilled(self):
        for left, right in [("A vs B", "B vs A"), ("Drug 5 min", "Drug 50 min"), ("DrugA_log2FC", "DrugA_FC"), ("Drug + 5", "Drug - 5")]:
            with self.subTest(left=left, right=right):
                self.assertIsNone(suggest_matches({"a": left}, {"0": right})["a"]["selected"])

    def test_numeric_headers_not_automatically_measurements(self):
        data = source(["UniProt", "Gene", "count", "q_value", "Drug_log2FC"], [["P27361", "MAPK3", "5", ".01", "1"]])
        self.assertEqual(suggest_roles(data, "protein"), ["uniprot", "gene", "ignore", "ignore", "comparison"])

    def test_label_collision_rejected(self):
        data = source(["ID", "Gene", "A", "B"], [["P27361", "MAPK3", "1", "2"]])
        with self.assertRaisesRegex(ValueError, "unique"):
            canonicalize(data, "protein", ["uniprot", "gene", "comparison", "comparison"], [{"id": "a", "label": "A"}, {"id": "b", "label": " a "}], {"a": 2, "b": 3}, {})

    def test_errors_use_source_coordinates(self):
        data = source(["measurement", "ID", "Gene"], [["bad", "P27361", "MAPK3"]])
        data["row_numbers"] = [7]
        error = source_error("Row 2, Column 3 (Comparison) must be a finite number.", data, [1, 2, 0])
        self.assertIn("Source row 7", error)
        self.assertIn("source column 1 (measurement)", error)

    def test_full_file_parse_rejects_late_malformed_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "source.csv"
            path.write_text("ID,Gene,A\n" + "P27361,MAPK3,1\n" * 150 + "bad,row\n")
            with self.assertRaisesRegex(ValueError, "expected 3"):
                read_source(str(path), "source.csv")

    def test_legacy_sample_protein_values_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "legacy_protein.csv"
            path.write_text("UniProt ID,Gene Symbol,C:A,C:B,O:A,T:Note\nP27361,MAPK3,1.25,-1.5,0.75,Note\n", encoding="utf-8")
            data = read_source(str(path), path.name)
            self.assertTrue(validate_protein_file(str(path)).valid)
        roles = suggest_roles(data, "protein")
        # Comparison and tooltip roles are deliberately user assigned; a C:/T:
        # prefix alone must not silently select them.
        roles = ["comparison" if header.startswith("C:") else role
                 for header, role in zip(data["headers"], roles)]
        comparisons = [{"id": str(i), "label": header[2:].strip()} for i, header in enumerate(data["headers"]) if roles[i] == "comparison"]
        assignments = {item["id"]: int(item["id"]) for item in comparisons}
        outlines = {}
        for index, role in enumerate(roles):
            if role == "outline":
                for item in comparisons:
                    if data["headers"][index][2:].strip().casefold() == item["label"].casefold():
                        outlines[item["id"]] = index
        mapped, _ = canonicalize(data, "protein", roles, comparisons, assignments, outlines)
        for row, original in zip(mapped["rows"], data["rows"]):
            self.assertEqual(row[:2], [str(value).strip() for value in original[:2]])
            self.assertEqual(row[2:2 + len(comparisons)], [original[int(item["id"])].strip() for item in comparisons])


if __name__ == "__main__":
    unittest.main()
