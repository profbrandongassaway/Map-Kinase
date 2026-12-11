"""PTMs whose protein is not in the protein file still get a node (with a label)."""
import math
import sys
import unittest
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.mk_ptm_datasets import (
    merge_protein_tables, ptm_only_protein_table, ptm_protein_labels, ptm_supplement_protein_table,
)
from MapKinase_WebApp.mk_selection_rules import (
    PTM_SUPPLEMENT_PROTEIN_COLUMN, is_ptm_supplement_row, representative_row,
)


def _ptm(rows, gene=True):
    headers = ["UniProt ID", "Site Position", *(["T:Gene Name"] if gene else []), "C:d12"]
    dataset = {"headers": headers, "rows": [list(row) for row in rows]}
    if gene:
        dataset["gene_column"] = "T:Gene Name"
    return dataset


PROTEIN = {
    "headers": ["UniProt ID", "Gene symbol / label", "C:d12", "T:Description"],
    "rows": [["P27361", "MAPK3", "0.8", "ERK1"], ["Q99999", "NAPROT", None, "all NA"]],
}


class PtmProteinLabels(unittest.TestCase):
    def test_first_gene_name_alphabetically_ignoring_case(self):
        labels = ptm_protein_labels([
            _ptm([["P28482", "S29", "mapk1", "1"], ["P28482", "T185", "ERK2", "2"]]),
            _ptm([["P28482", "Y187", "Erk", "3"]]),
        ])
        self.assertEqual(labels, {"P28482": "Erk"})

    def test_blank_or_na_gene_names_are_ignored(self):
        labels = ptm_protein_labels([_ptm([["P28482", "S29", "NA", "1"], ["P28482", "T185", "MAPK1", "2"],
                                           ["O15530", "S241", "", "1"]])])
        self.assertEqual(labels, {"P28482": "MAPK1", "O15530": "O15530"})

    def test_without_a_gene_column_the_uniprot_id_is_the_label(self):
        labels = ptm_protein_labels([_ptm([["p28482", "S29", "1"]], gene=False)])
        self.assertEqual(labels, {"P28482": "P28482"})

    def test_a_gene_name_from_any_ptm_file_wins_over_the_fallback(self):
        labels = ptm_protein_labels([_ptm([["P28482", "S29", "1"]], gene=False),
                                     _ptm([["P28482", "T185", "MAPK1", "2"]])])
        self.assertEqual(labels, {"P28482": "MAPK1"})

    def test_rows_listing_several_proteins_are_skipped(self):
        self.assertEqual(ptm_protein_labels([_ptm([["P28482;P27361", "S29", "MAPK1", "1"]])]), {})

    def test_ptm_only_table_uses_the_same_rules(self):
        table = ptm_only_protein_table([_ptm([["P28482", "S29", "mapk1", "1"], ["P28482", "T185", "ERK2", "2"]])])
        self.assertEqual(table["rows"][0][:2], ["P28482", "ERK2"])


class SupplementTable(unittest.TestCase):
    def test_only_proteins_missing_from_the_protein_file(self):
        table = ptm_supplement_protein_table(PROTEIN, [_ptm([
            ["P27361", "T202", "ERK1", "1"],       # in the protein file: no extra row
            ["P27361-2", "S5", "ERK1", "1"],       # an isoform of a listed protein: no extra row
            ["Q99999", "S1", "OTHER", "1"],        # listed with NA values: keeps the protein file's row
            ["P28482", "T185", "MAPK1", "2"],      # not listed: extra row labelled from the PTM file
        ])])
        self.assertEqual(table["headers"], ["UniProt ID", "Gene symbol / label", "C:d12", PTM_SUPPLEMENT_PROTEIN_COLUMN])
        self.assertEqual(table["rows"], [["P28482", "MAPK1", None, True]])

    def test_nothing_to_add(self):
        self.assertIsNone(ptm_supplement_protein_table(PROTEIN, [_ptm([["P27361", "T202", "ERK1", "1"]])]))

    def test_merge_aligns_columns_by_name(self):
        supplement = ptm_supplement_protein_table(PROTEIN, [_ptm([["P28482", "T185", "MAPK1", "2"]])])
        merged = merge_protein_tables(PROTEIN, supplement)
        self.assertEqual(merged["headers"], PROTEIN["headers"] + [PTM_SUPPLEMENT_PROTEIN_COLUMN])
        self.assertEqual(merged["rows"][0], ["P27361", "MAPK3", "0.8", "ERK1", None])
        self.assertEqual(merged["rows"][-1], ["P28482", "MAPK1", None, None, True])
        self.assertTrue(is_ptm_supplement_row(dict(zip(merged["headers"], merged["rows"][-1]))))
        self.assertFalse(is_ptm_supplement_row(dict(zip(merged["headers"], merged["rows"][0]))))
        self.assertIs(merge_protein_tables(PROTEIN, None), PROTEIN)


class Representative(unittest.TestCase):
    columns = ["C:d12"]

    def row(self, accession, value):
        return {"UniProt ID": accession, "C:d12": value}

    def test_a_measured_protein_wins(self):
        rows = [self.row("P1", None), self.row("P2", "0.1")]
        chosen = representative_row(rows, self.columns, "UniProt ID", ptm_priorities={"P1": (False, -5.0)})
        self.assertEqual(chosen["UniProt ID"], "P2")

    def test_an_unmeasured_protein_with_ptms_is_shown(self):
        rows = [self.row("P1", None), self.row("P2", "NA")]
        chosen = representative_row(rows, self.columns, "UniProt ID", ptm_priorities={"P2": (False, -1.0)})
        self.assertEqual(chosen["UniProt ID"], "P2")

    def test_unmeasured_proteins_are_ranked_by_their_top_ptm(self):
        rows = [self.row("P1", None), self.row("P2", None)]
        priorities = {"P1": (True, -9.0), "P2": (False, -1.0)}  # P2's top PTM is regulatory
        self.assertEqual(representative_row(rows, self.columns, "UniProt ID", ptm_priorities=priorities)["UniProt ID"], "P2")

    def test_unmeasured_protein_without_ptms_is_not_chosen(self):
        self.assertIsNone(representative_row([self.row("P1", None)], self.columns, "UniProt ID", ptm_priorities={}))

    def test_accession_key_normalizes_isoforms(self):
        rows = [self.row("P1-2", None)]
        chosen = representative_row(rows, self.columns, "UniProt ID", ptm_priorities={"P1": (False, -math.inf)},
                                    accession_key=lambda value: value.split("-", 1)[0])
        self.assertEqual(chosen["UniProt ID"], "P1-2")


if __name__ == "__main__":
    unittest.main()
