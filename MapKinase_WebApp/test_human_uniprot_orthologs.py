"""Regression tests for exact protein checks in the ortholog mapper."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from MapKinase_WebApp import map_human_uniprot_orthologs as mapper


def uniprot_entry(accession, taxon, sequence, gene, *, reviewed=True):
    return {
        "primaryAccession": accession,
        "organism": {"taxonId": taxon},
        "entryType": "UniProtKB reviewed (Swiss-Prot)" if reviewed else "UniProtKB unreviewed (TrEMBL)",
        "genes": [{"geneName": {"value": "EXAMPLE"}}],
        "sequence": {"value": sequence},
        "uniProtKBCrossReferences": [{
            "database": "Ensembl", "properties": [{"key": "GeneId", "value": gene + ".3"}],
        }],
    }


class OrthologMappingTests(unittest.TestCase):
    def test_pipeline_verifies_sequences_and_keeps_gene_only_orthologs(self):
        human_gene, mouse_gene, rat_gene = "ENSG00000000001", "ENSMUSG00000000001", "ENSRNOG00000000001"
        other_rat_gene = "ENSRNOG00000000002"
        mouse_protein, rat_protein = "ENSMUSP00000000001", "ENSRNOP00000000001"
        source = {"id": human_gene, "protein_id": "ENSP00000000001", "seq": "MABC"}
        mouse = {"id": mouse_gene, "protein_id": mouse_protein, "seq": "MADC", "perc_id": 75}
        rat = {"id": rat_gene, "protein_id": rat_protein, "seq": "MAEC", "perc_id": 75}
        rat_without_xref = {**rat, "id": other_rat_gene, "protein_id": "ENSRNOP00000000002"}
        mouse_candidates = {
            "P11111": [uniprot_entry("P11111", 10090, "MDDD", mouse_gene)],
            "P22222": [uniprot_entry("P22222", 10090, "MADC", "ENSMUSG00000000002")],
            "A0A000": [uniprot_entry("A0A000", 10090, "MADC", mouse_gene, reviewed=False)],
        }
        targets = {**mouse_candidates, "P33333": [uniprot_entry("P33333", 10116, "MAEC", rat_gene)]}
        homolog = lambda target: {"source": source, "target": target, "type": "ortholog_one2many"}

        with tempfile.TemporaryDirectory() as dirname:
            root = Path(dirname)
            inputs = root / "human.txt"
            inputs.write_text("Q12345-2\nQ12345\n", encoding="utf-8")
            with (patch.object(mapper, "fetch_uniprot_entries",
                               side_effect=[{"Q12345": [uniprot_entry("Q12345", 9606, "MABC", human_gene)]}, targets]),
                  patch.object(mapper, "uniprot_isoform_sequence", return_value="MXYZ"),
                  patch.object(mapper, "fetch_gene_orthologs", return_value={
                      "mouse": ([homolog(mouse)], ""), "rat": ([homolog(rat), homolog(rat_without_xref)], ""),
                  }) as homology,
                  patch.object(mapper, "fetch_display_name_map", return_value={
                      mouse_gene: "Example", rat_gene: "Example", other_rat_gene: "Example2",
                  }),
                  patch.object(mapper, "fetch_protein_uniprot_map", return_value={
                      mouse_protein: list(mouse_candidates), rat_protein: ["P33333"],
                  })):
                output, _ = mapper.run_pipeline(inputs, root / "orthologs", log=lambda message: None)
            table = pd.read_csv(output, sep="\t", keep_default_na=False)
        homology.assert_called_once_with(human_gene)
        canonical = table[table["Human UniProt (input)"] == "Q12345"]
        self.assertEqual(set(canonical["Mouse UniProt"]), {"A0A000"})
        self.assertEqual(set(canonical["Rat UniProt"]), {"", "P33333"})
        self.assertEqual(set(canonical["Mouse Ensembl protein"]), {mouse_protein})
        isoform = table[table["Human UniProt (input)"] == "Q12345-2"]
        self.assertEqual(set(isoform["Rat Ensembl gene"]), {rat_gene, other_rat_gene})
        self.assertEqual(set(isoform["Rat UniProt"]), {""})
        self.assertEqual(set(isoform["Mouse % identity"]), {""})
        self.assertEqual(set(isoform["Mouse protein mapping status"]), {"human_sequence_differs_from_ensembl_peptide"})

    def test_peptide_linked_isoform_can_supply_exact_match(self):
        gene = "ENSMUSG00000000001"
        protein = "ENSMUSP00000000001"
        entry = uniprot_entry("P11111", 10090, "MDDD", gene)
        ref = entry["uniProtKBCrossReferences"][0]
        ref["isoformId"] = "P11111-2"
        ref["properties"].append({"key": "ProteinId", "value": protein + ".4"})
        with patch.object(mapper, "uniprot_isoform_sequence", return_value="MADC") as sequence:
            result = mapper.verified_target_accessions(
                {"id": gene, "protein_id": protein, "seq": "MADC"}, "mouse", ["P11111"], {"P11111": [entry]},
            )
        sequence.assert_called_once_with("P11111-2")
        self.assertEqual(result, ["P11111-2"])


if __name__ == "__main__":
    unittest.main()
