"""Synthetic controls for the observational label scoring harness."""
import unittest
from validation.score_cst_labels import score_record


class LabelScores(unittest.TestCase):
    def record(self, label="TP53", genes=None, ids=None, mapping="exact_gene"):
        return {"original_label": label, "candidate_gene_symbols": genes if genes is not None else ["TP53"],
                "candidate_uniprot_ids": ids if ids is not None else ["CONTROL_ID"], "mapping_type": mapping, "flags": []}

    def test_unmapped_is_never_high(self):
        result = score_record(self.record(ids=[]))
        self.assertEqual(result["heuristic_score_0_100"], 0)
        self.assertEqual(result["likelihood_band"], "unmapped")

    def test_corrupt_exact_match_cannot_hide_fragment_risk(self):
        result = score_record(self.record(label="--cat", genes=["CAT"]))
        self.assertLessEqual(result["heuristic_score_0_100"], 15)

    def test_one_matching_gene_does_not_clear_extra_gene(self):
        entry = {"id": "control", "label_regex": "^TP53$", "expected_gene_symbols": ["TP53"]}
        result = score_record(self.record(genes=["TP53", "UNRELATED"]), [entry])
        self.assertEqual(result["ledger_status"], "draft_extra_candidates")
        self.assertLessEqual(result["heuristic_score_0_100"], 20)

    def test_missing_family_members_are_explicit(self):
        entry = {"id": "control", "label_regex": "^FAMILY$", "expected_gene_symbols": ["A", "B"]}
        result = score_record(self.record(label="FAMILY", genes=["A"]), [entry])
        self.assertEqual(result["ledger_status"], "draft_partial_overlap")

    def test_valid_control_is_higher_but_probability_unavailable(self):
        result = score_record(self.record())
        self.assertEqual(result["likelihood_band"], "higher")
        self.assertEqual(result["probability_correct"], "unavailable")

    def test_forbidden_gene_overrides_allowed_overlap(self):
        entry = {"id": "control", "label_regex": "^TP53$", "expected_gene_symbols": ["TP53"], "forbidden_gene_symbols": ["BAD"]}
        result = score_record(self.record(genes=["TP53", "BAD"]), [entry])
        self.assertEqual(result["ledger_status"], "draft_conflict")
        self.assertLessEqual(result["heuristic_score_0_100"], 5)


if __name__ == "__main__":
    unittest.main()
