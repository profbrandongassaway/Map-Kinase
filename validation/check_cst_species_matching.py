"""Check that CST rodent datasets match the pathway's saved orthologs."""

import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from MapKinase_WebApp import apply_cst_pathway_changes as apply_cst
from MapKinase_WebApp import m7_cst_viewer as cst
from MapKinase_WebApp.mk_cst_curation import normalize_cst_node_mappings
from MapKinase_WebApp.mk_species_filter import filter_dataset_rows


class CSTSpeciesMatchingTests(unittest.TestCase):
    def test_diopt_prefers_accession_usable_by_local_enrichment(self):
        from ortholog_mapping.diopt_best_orthologs import target_uniprot

        def entry(accession, reviewed):
            return {
                "primaryAccession": accession,
                "entryType": "UniProtKB reviewed (Swiss-Prot)" if reviewed else "UniProtKB unreviewed (TrEMBL)",
                "annotationScore": 3,
                "proteinExistence": "2: Evidence at transcript level",
                "uniProtKBCrossReferences": [{"database": "GeneID", "id": "114851"}],
            }

        class Response:
            def raise_for_status(self):
                pass

            def json(self):
                return {"results": [entry("P99999", True), entry("Q64315", False)]}

        class Client:
            def get(self, *args, **kwargs):
                return Response()

        self.assertEqual(
            target_uniprot(Client(), "114851", "10116", {"Q64315": {"114851"}}),
            ("Q64315", "unreviewed", "compatible"),
        )
        self.assertEqual(
            target_uniprot(Client(), "114851", "10116", None),
            ("P99999", "reviewed", "not_available"),
        )

    def test_diopt_best_matches_feed_saved_cst_orthologs(self):
        with TemporaryDirectory() as directory:
            output = Path(directory) / "diopt.tsv"
            columns = ["Human UniProt", "Species", "Target NCBI Gene ID", "Target gene",
                       "Target UniProt", "DIOPT score", "Rank", "AGR sources supporting match", "Status"]
            rows = [
                ["P38936", "Mouse", "12575", "Cdkn1a", "P39689", "10", "high", "Compara, OMA", "mapped"],
                ["P38936", "Rat", "114851", "Cdkn1a", "", "9", "high", "Compara", "gene_only"],
            ]
            output.write_text("\n".join("\t".join(row) for row in [columns, *rows]) + "\n", encoding="utf-8")
            mapped = apply_cst.read_orthologs(output, ["P38936"])
            self.assertEqual(mapped["P38936"]["Mouse"][0]["original_uniprot"], "P39689")
            self.assertEqual(mapped["P38936"]["Mouse"][0]["ortholog_source"], "diopt_v10_agr_best")
            self.assertEqual(mapped["P38936"]["Mouse"][0]["target_gene_id"], "12575")
            self.assertEqual(mapped["P38936"]["Rat"][0]["original_uniprot"], None)
            self.assertEqual(cst._cst_species_candidates([
                {"human_uniprot": "P38936", **mapped["P38936"]["Mouse"][0],
                 "added_swiss_prot_ids": ["P99999"]}
            ]), {"P38936": ["P39689"]})
            with self.assertRaisesRegex(ValueError, "incomplete"):
                output.write_text("\t".join(columns) + "\n" + "\t".join(rows[0]) + "\n", encoding="utf-8")
                apply_cst.read_orthologs(output, ["P38936"])

    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory())) / "cst"
        self.root.mkdir()
        self.artwork = self.root / "Synthetic.ai"
        copyfile(Path(__file__).parent / "fixtures" / "cst" / "Synthetic.ai", self.artwork)
        self.sidecar = self.artwork.with_suffix(".mapkinase.json")
        nodes = [
            {"id": "regular", "label": "Alpha", "mappingType": "manual_review",
             "curatedUniprotAssignment": True, "suggested_uniprot_ids": ["O14733", "P31749"],
             "selectedUniprot": "O14733"},
            {"id": "complex", "label": "Complex", "mappingType": "complex_forced",
             "suggested_uniprot_ids": ["O14733", "P31749"],
             "complex_components": [{"component_label": "Complex", "member_groups": [
                 {"candidate_uniprot_ids": ["O14733"]}, {"candidate_uniprot_ids": ["P31749"]},
             ]}]},
            {"id": "isoform", "label": "Isoform", "mappingType": "manual_review",
             "curatedUniprotAssignment": True, "suggested_uniprot_ids": ["P00001-2"]},
            {"id": "gene_only", "label": "Missing", "mappingType": "synonym",
             "suggested_uniprot_ids": ["P00002"], "suggested_gene_symbols": ["Alpha"]},
        ]
        embedded = {
            "O14733": {"Mouse": [{"original_uniprot": "Q8CE90", "added_swiss_prot_ids": []}], "Rat": [
                {"original_uniprot": "A0A8L2UMW0", "added_swiss_prot_ids": ["Q4KSH7"]},
                {"original_uniprot": "A6KQ63", "added_swiss_prot_ids": []},
            ]},
            "P31749": {"Mouse": [], "Rat": [{"original_uniprot": "P47196", "added_swiss_prot_ids": []}]},
            "P00001-2": {"Mouse": [], "Rat": [{"original_uniprot": "Q00001-2", "added_swiss_prot_ids": []}]},
            "P00002": {"Mouse": [], "Rat": [{"original_uniprot": None, "added_swiss_prot_ids": [], "target_gene": "Alpha"}]},
        }
        self.legacy = {"nodes": nodes, "disable_pdf_reader": True, "orthologs_by_human_uniprot": embedded}
        self.raw = json.loads(json.dumps(self.legacy))
        normalize_cst_node_mappings(self.raw)
        self.sidecar.write_text(json.dumps(self.raw), encoding="utf-8")

    def view(self, species, rows, **options):
        protein = {"headers": ["UniProt ID", "Gene symbol", "C:A", cst.HUMAN_ORTHOLOG_UNIPROT_COLUMN],
                   "rows": rows}
        return cst.load_cst_pathway_payload("cst_synthetic", base_dir=self.root, species_code=species,
                                            protein_dataset=protein, **options)

    def test_species_candidates_use_saved_groups_and_native_rows(self):
        rat = self.view("rno", [
            ["Q4KSH7", "Map2k7", 2, "P00002"],
            ["P47196", "Akt1", 4, ""],
            ["Q00001-3", "Isoform", 8, "P00001-2"],
            ["Q00001-2", "Isoform", -1, ""],
        ])
        nodes = {node["id"]: node for node in rat["initial_editable_nodes"]}
        self.assertEqual(nodes["regular"]["candidateUniprotIds"], ["A0A8L2UMW0", "Q4KSH7", "A6KQ63", "P47196"])
        self.assertEqual(nodes["regular"]["matchedUniprot"], "P47196")
        self.assertEqual({option["uniprot"] for option in nodes["regular"]["proteinOptions"]}, {"Q4KSH7", "P47196"})
        self.assertEqual([member["matched_uniprot"] for member in nodes["complex"]["complexDisplayMembers"]], ["Q4KSH7", "P47196"])
        self.assertEqual([member["label"] for member in nodes["complex"]["complexDisplayMembers"]], ["Map2k7", "Akt1"])
        self.assertEqual(nodes["isoform"]["matchedUniprot"], "Q00001-2")
        self.assertEqual(nodes["isoform"]["fold_change_1"], -1)
        self.assertEqual(nodes["gene_only"]["candidateUniprotIds"], [])
        self.assertFalse(nodes["gene_only"]["hasDatasetMatch"])

        mouse = self.view("mmu", [["Q8CE90", "Map2k7", 1, ""]])["initial_editable_nodes"][0]
        self.assertEqual(mouse["candidateUniprotIds"], ["Q8CE90"])
        self.assertEqual(mouse["matchedUniprot"], "Q8CE90")

    def test_native_ptm_identity_and_session_save(self):
        ptms = {"dataset_id": "rat-ptm", "headers": ["UniProt ID", "Site", "C:A", cst.HUMAN_ORTHOLOG_UNIPROT_COLUMN],
                "matched_uniprot_column": cst.HUMAN_ORTHOLOG_UNIPROT_COLUMN,
                "rows": [["Q4KSH7", "10", 2, "O14733"], ["Q00001-2", "20", -1, "P00001"],
                         ["Q00001-3", "30", 8, "P00001"]]}
        rat = self.view("rno", [["Q4KSH7", "Map2k7", 2, ""]], ptm_datasets=[ptms])
        inventory = rat["auto_ptm_payload"]["items_by_uniprot"]
        self.assertEqual(set(inventory), {"Q4KSH7", "Q00001"})
        self.assertEqual(inventory["Q4KSH7"][0]["matched_accession"], "Q4KSH7")
        self.assertEqual({entry["matched_accession"] for entry in inventory["Q00001"]}, {"Q00001-2", "Q00001-3"})
        nodes = rat["initial_editable_nodes"]
        nodes[0].update(selectedUniprot="Q4KSH7", selectedUniprotSpecies="rno")
        overlay = self.root.parent / "session.json"
        saved = cst.save_cst_overlay_state(self.artwork, "cst_synthetic", "Synthetic", nodes, state_file_path=overlay)
        self.assertEqual(saved["nodes"][0]["human_uniprot_ids"], ["O14733", "P31749"])
        self.assertEqual(saved["nodes"][0]["rat_orthologs"], self.raw["nodes"][0]["rat_orthologs"])
        self.assertTrue(all("label" in node and "originalLabel" not in node and "displayLabel" not in node for node in saved["nodes"]))
        self.assertEqual(saved["nodes"][1]["complex_components"], self.raw["nodes"][1]["complex_components"])
        rat = self.view("rno", [["Q4KSH7", "Map2k7", 2, ""]], overlay_state_path=overlay)
        self.assertEqual(rat["initial_editable_nodes"][0]["matchedUniprot"], "Q4KSH7")
        human = self.view("hsa", [["O14733", "MAP2K7", 2, "O14733"]], overlay_state_path=overlay)
        self.assertEqual(human["initial_editable_nodes"][0]["matchedUniprot"], "O14733")

    def test_no_embedded_group_means_no_rodent_candidates(self):
        for node in self.raw["nodes"]:
            node["rat_orthologs"] = []
        self.sidecar.write_text(json.dumps(self.raw), encoding="utf-8")
        rat = self.view("rno", [["Q4KSH7", "Map2k7", 2, "O14733"]])["initial_editable_nodes"][0]
        self.assertEqual(rat["candidateUniprotIds"], [])
        self.assertFalse(rat["hasDatasetMatch"])

    def test_legacy_view_and_node_local_records(self):
        self.sidecar.write_text(json.dumps(self.legacy), encoding="utf-8")
        row = ["Q4KSH7", "Map2k7", 2, ""]
        legacy = self.view("rno", [row])
        self.assertEqual(legacy["initial_editable_nodes"][0]["matchedUniprot"], "Q4KSH7")
        self.raw["nodes"][0]["rat_orthologs"] = []
        self.sidecar.write_text(json.dumps(self.raw), encoding="utf-8")
        session_overlay = self.root.parent / "legacy-session.json"
        session_overlay.write_text(json.dumps({"nodes": self.legacy["nodes"], "disable_pdf_reader": True}), encoding="utf-8")
        updated = self.view("rno", [row], overlay_state_path=session_overlay)["initial_editable_nodes"]
        self.assertEqual(updated[0]["candidateUniprotIds"], [])
        self.assertEqual(updated[1]["complexDisplayMembers"][0]["matched_uniprot"], "Q4KSH7")

    def test_apply_keeps_multiple_additions_paired_with_their_originals(self):
        self.raw["nodes"][0]["mappingConfidence"] = None
        self.sidecar.write_text(json.dumps(self.raw), encoding="utf-8")
        reviews_path = self.root.parent / "review.json"
        reviews_path.write_text('{"schema_version": 1, "reviews": []}', encoding="utf-8")
        groups = self.legacy["orthologs_by_human_uniprot"]
        groups["O14733"]["Rat"][0]["added_swiss_prot_ids"].append("Q99999")
        groups["O14733"]["Rat"][1]["added_swiss_prot_ids"] = ["Q99998"]
        read_pathways = apply_cst.read_pathways
        with (patch.object(apply_cst, "run_ortholog_mapper", return_value=groups),
              patch.object(apply_cst, "read_pathways", side_effect=lambda root: read_pathways(root, through=None))):
            apply_cst.run(reviews_path, self.root, write=True)
        applied = json.loads(self.sidecar.read_bytes())
        self.assertNotIn("orthologs_by_human_uniprot", applied)
        node = applied["nodes"][0]
        self.assertNotIn("suggested_uniprot_ids", node)
        self.assertNotIn("mappingConfidence", node)
        self.assertEqual(node["human_uniprot_ids"], ["O14733", "P31749"])
        self.assertEqual(node["rat_orthologs"][:2],
                         [{"human_uniprot": "O14733", **record} for record in groups["O14733"]["Rat"]])

    def test_apply_writes_diopt_workbook_with_pathways(self):
        from openpyxl import load_workbook

        reviews_path = self.root.parent / "review.json"
        reviews_path.write_text('{"schema_version": 1, "reviews": []}', encoding="utf-8")
        report_path = self.root.parent / "orthologs.xlsx"
        groups = self.legacy["orthologs_by_human_uniprot"]
        rows = [
            {"Human UniProt": human, "Species": species, "Target UniProt": "P39689",
             "DIOPT score": "10", "Weighted score": "10.5", "Rank": "high",
             "AGR sources supporting match": "Compara, OMA", "Status": "mapped",
             "AGR sources selected": "Compara, OMA", "DIOPT result: HGNCID": "1784"}
            for human in groups for species in ("Mouse", "Rat")
        ]
        read_pathways = apply_cst.read_pathways
        with (patch.object(apply_cst, "run_ortholog_mapper", return_value=apply_cst.OrthologMappings(groups, rows)),
              patch.object(apply_cst, "read_pathways", side_effect=lambda root: read_pathways(root, through=None))):
            apply_cst.run(reviews_path, self.root, write=True, report_path=report_path)
        workbook = load_workbook(report_path, read_only=True)
        try:
            self.assertEqual(workbook.sheetnames, ["Best orthologs", "DIOPT result table", "Run details"])
            self.assertEqual(workbook["Best orthologs"].max_row, len(rows) + 1)
            self.assertEqual(workbook["DIOPT result table"]["C1"].value, "HGNCID")
        finally:
            workbook.close()

    def test_protein_label_follows_the_representative_dataset_gene(self):
        self.raw["nodes"][0]["curatedDisplayLabel"] = True
        self.sidecar.write_text(json.dumps(self.raw), encoding="utf-8")
        rows = [["Q4KSH7", "Uploaded Map2k7", 5, ""], ["P47196", "Uploaded Akt1", 2, ""]]
        node = self.view("rno", rows)["initial_editable_nodes"][0]
        self.assertEqual(node["displayLabel"], "Uploaded Map2k7")
        self.assertEqual(node["label"], "Alpha")

        node.update(selectedUniprot="P47196", selectedUniprotSpecies="rno", displayLabel="Uploaded Akt1")
        overlay = self.root.parent / "session.json"
        saved = cst.save_cst_overlay_state(self.artwork, "cst_synthetic", "Synthetic", [node], state_file_path=overlay)
        self.assertEqual(saved["nodes"][0]["label"], "Alpha")
        reloaded = self.view("rno", rows, overlay_state_path=overlay)["initial_editable_nodes"][0]
        self.assertEqual((reloaded["matchedUniprot"], reloaded["displayLabel"]), ("P47196", "Uploaded Akt1"))

        unnamed = self.view("rno", [["Q4KSH7", "", 5, ""]])["initial_editable_nodes"][0]
        self.assertEqual((unnamed["matchedUniprot"], unnamed["displayLabel"]), ("Q4KSH7", ""))
        unmatched = self.view("rno", [])["initial_editable_nodes"][0]
        self.assertEqual(unmatched["displayLabel"], "Alpha")

    def test_upload_filter_can_retain_pathway_candidates_absent_from_the_organism_reference(self):
        accessions = {"P47196"} | cst.load_cst_species_accessions("rno", self.root)
        dataset = {"headers": ["UniProt ID", "Gene", "C:A"],
                   "rows": [["Q00001-2", "Isoform", 1], ["Q8CE90", "Mouse", 2], ["Q4KSH7", "Map2k7", 3]]}
        filtered, _, stats = filter_dataset_rows(dataset, accessions, "protein")
        self.assertEqual([row[0] for row in filtered["rows"]], ["Q00001-2", "Q4KSH7"])
        self.assertEqual(stats["excluded"], 1)


if __name__ == "__main__":
    unittest.main()
