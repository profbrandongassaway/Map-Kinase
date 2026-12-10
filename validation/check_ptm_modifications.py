"""PTM modification isolation checks included in the current-version PDF run."""

import gzip
from pathlib import Path
import tempfile
import unittest

from MapKinase_WebApp.d2_psp_regulatorysites import annotate_ptm_dataset, load_regulatory_sites
from MapKinase_WebApp.d2_psp_kinasesubstrates import annotate_ptm_dataset_with_kinases
from MapKinase_WebApp.mk_ptm_annotations import annotate_selected_ptm_dataset
from MapKinase_WebApp.mk_selection_rules import decode_site_annotations


class PTMModificationRules(unittest.TestCase):
    def test_same_lysine_annotations_match_only_selected_modification_and_species(self):
        dataset = {"headers": ["UniProt ID", "Site Position", "C:Comparison"],
                   "rows": [["P00001", "42", "1.2"]]}
        with tempfile.TemporaryDirectory() as folder:
            resource = Path(folder) / "annotation_files" / "phosphositeplus_files" / "Regulatory_sites.gz"
            resource.parent.mkdir(parents=True)
            with gzip.open(resource, "wt", encoding="utf-8") as handle:
                handle.write("GENE\tPROTEIN\tACC_ID\tMOD_RSD\tORGANISM\tON_FUNCTION\n")
                handle.write("GENE\tP00001\tP00001\tK42-ub\tmouse\tubiquitin mark\n")
                handle.write("GENE\tP00001\tP00001\tK42-ac\tmouse\tacetyl mark\n")
                handle.write("GENE\tP00001\tP00001\tK42-m1\tmouse\tmethyl mark\n")
                handle.write("GENE\tP00001\tP00001\tK42-ac\thuman\thuman mark\n")
            mapping = load_regulatory_sites(folder)
        self.assertEqual(len(mapping), 4)
        for modification, expected in (("ubiquitination", "ubiquitin mark"),
                                       ("acetylation", "acetyl mark"),
                                       ("methylation", "methyl mark")):
            with self.subTest(modification=modification):
                annotated = annotate_ptm_dataset(dataset, "mouse", mapping, modification)
                row = dict(zip(annotated["headers"], annotated["rows"][0]))
                self.assertEqual(row["PSP: ON_FUNCTION"], expected)
                self.assertEqual(row["PSP: regulatory_site"], "+")
                annotations = decode_site_annotations(row["PSP: Site Annotations"])
                self.assertEqual(len(annotations), 1)
                self.assertEqual(annotations[0]["values"]["ON_FUNCTION"], expected)

    def test_other_has_no_psp_or_kinase_annotations(self):
        dataset = {"headers": ["UniProt ID", "Site Position", "C:Comparison"],
                   "rows": [["P00001", "42", "1.2"]]}
        regulatory = {("P00001", "42", "mouse", "ubiquitination"):
                      {"MOD_RSD": "K42-ub", "ON_FUNCTION": "ubiquitin mark"}}
        untouched = annotate_selected_ptm_dataset(
            dataset, "mouse", "other",
            lambda: self.fail("Other must not read PSP regulatory records"),
            lambda: self.fail("Other must not read kinase-substrate records"),
        )
        self.assertIs(untouched, dataset)
        self.assertEqual(untouched["headers"], ["UniProt ID", "Site Position", "C:Comparison"])
        annotated = annotate_ptm_dataset(dataset, "mouse", regulatory, "other")
        row = dict(zip(annotated["headers"], annotated["rows"][0]))
        self.assertEqual(row["PSP: regulatory_site"], "")
        self.assertEqual(row["PSP: ON_FUNCTION"], "")
        self.assertEqual(decode_site_annotations(row["PSP: Site Annotations"]), [])
        kinase_map = {("P00001", "42", "mouse"):
                      [{"KINASE": "Example kinase", "KIN_ACC_ID": "Q00001", "IN_VIVO_RXN": "X"}]}
        kinase_annotated = annotate_ptm_dataset_with_kinases(dataset, "mouse", kinase_map, "other")
        kinase_row = dict(zip(kinase_annotated["headers"], kinase_annotated["rows"][0]))
        self.assertEqual(kinase_row["PSP: in_vivo_kinases"], "")

    def test_non_phosphorylation_does_not_read_kinase_data(self):
        dataset = {"headers": ["UniProt ID", "Site Position", "C:Comparison"],
                   "rows": [["P00001", "42", "1.2"]]}
        annotated = annotate_selected_ptm_dataset(
            dataset, "mouse", "ubiquitination", lambda: {},
            lambda: self.fail("Ubiquitination must not read kinase-substrate records"),
        )
        self.assertNotIn("PSP: in_vivo_kinases", annotated["headers"])
