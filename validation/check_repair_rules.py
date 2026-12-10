"""Approved-rule regression tests against production payloads and selectors."""
import contextlib
import ast
import copy
import gzip
import io
import itertools
import json
from pathlib import Path
import sys
import tempfile
import types
from typing import Any, Dict, List, Optional
import unittest
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from MapKinase_WebApp import m7_cst_viewer as cst
from MapKinase_WebApp.m4_json import PathwayProcessor, DEFAULT_DATA, classify_phosphosite_function
from validation.runner import build_cst
from MapKinase_WebApp.mk_selection_rules import aligned_columns, comparison_headers, decode_site_annotations, is_regulatory, maximum_change, parse_site_positions, site_annotation_tooltip_html, site_priority
from MapKinase_WebApp.d2_psp_regulatorysites import annotate_ptm_dataset, load_regulatory_sites


class ApprovedRules(unittest.TestCase):
    def setUp(self):
        self.quiet=contextlib.redirect_stdout(io.StringIO());self.quiet.__enter__()

    def tearDown(self):
        self.quiet.__exit__(None,None,None)

    def load(self, protein="family.csv", ptm=None, annotations=False):
        config=json.loads((ROOT/"validation/example_cst.json").read_text())
        config["_config_dir"]=str(ROOT/"validation")
        config["inputs"]={"protein":"fixtures/"+protein}
        if ptm:config["inputs"]["ptm"]="fixtures/"+ptm
        if annotations:config["regulatory_annotations"]="fixtures/regulatory.json"
        with contextlib.redirect_stdout(io.StringIO()):
            return build_cst(config,[])[0]

    def processor(self, rows, ptm=None, metabolites=None):
        frame=pd.DataFrame(rows,columns=["UniProt ID","Gene Symbol","C:A","C:B","O:A","O:B"])
        settings={"main_columns":["C:A","C:B"],"prot_uniprot_column":"UniProt ID","gene_name_column":"Gene Symbol",
                  "hsa_id_column":"UniProt ID","protein_selection_option":2,"ptm_selection_option":2}
        with contextlib.redirect_stdout(io.StringIO()), patch("MapKinase_WebApp.m4_json._load_hmdb_metabolite_reference",return_value=(pd.DataFrame(),{})),patch("MapKinase_WebApp.m4_json._build_cached_reference_metabolite_index",return_value={}):
            return PathwayProcessor([],frame,[ptm] if ptm else [],settings,
                metabolite_data=metabolites,metabolite_config={"main_columns":["C:B","C:A"]} if metabolites is not None else None)

    def test_cst_fixed_representative(self):
        node=self.load()["initial_editable_nodes"][0]
        self.assertEqual(node["matchedUniprot"],"P00001")
        self.assertEqual(node["displayLabel"],"Alpha")
        self.assertEqual(node["multiProteinCount"],2)
        self.assertEqual([node[f"matched_uniprot_{i}"] for i in [1,2]],["P00001","P00001"])
        self.assertEqual([node[f"fold_change_{i}"] for i in [1,2]],[1,4])
        self.assertEqual([node[f"outline_fold_change_{i}"] for i in [1,2]],[.1,.4])

    def test_psp_duplicate_records_are_preserved(self):
        dataset = {"headers": ["ID", "Site", "C:A"], "rows": [["P00001", "10", "1"]]}
        with tempfile.TemporaryDirectory() as tmp:
            resource = Path(tmp) / "annotation_files" / "phosphositeplus_files" / "Regulatory_sites.gz"
            resource.parent.mkdir(parents=True)
            with gzip.open(resource, "wt", encoding="utf-8") as handle:
                handle.write("GENE\tPROTEIN\tACC_ID\tMOD_RSD\tORGANISM\tON_FUNCTION\n")
                handle.write("GENE\tP00001\tP00001\tS10-p\tmouse\tactivation\n")
                handle.write("GENE\tP00001\tP00001\tS10-ac\tmouse\tbinding\n")
            regulatory_map = load_regulatory_sites(tmp)
        annotated = annotate_ptm_dataset(dataset, "mouse", regulatory_map, "phosphorylation")
        row = dict(zip(annotated["headers"], annotated["rows"][0]))
        self.assertEqual(row["PSP: regulatory_site"], "+")
        self.assertEqual(row["PSP: MOD_RSD"], "S10-p")
        self.assertEqual(row["PSP: ON_FUNCTION"], "activation")
        acetylated = annotate_ptm_dataset(dataset, "mouse", regulatory_map, "acetylation")
        acetyl_row = dict(zip(acetylated["headers"], acetylated["rows"][0]))
        self.assertEqual(acetyl_row["PSP: MOD_RSD"], "S10-ac")
        self.assertEqual(acetyl_row["PSP: ON_FUNCTION"], "binding")

    def test_psp_annotations_are_associated_with_each_explicit_composite_site(self):
        dataset = {"headers": ["ID", "Site", "C:A"], "rows": [["P00001", "125;127", "1"]]}
        mapping = {
            ("P00001", "125", "human"): {"MOD_RSD": "Ser-125", "ON_FUNCTION": "activating"},
            ("P00001", "127", "human"): {"MOD_RSD": "Thr-127", "ON_FUNCTION": "inhibiting"},
        }
        annotated = annotate_ptm_dataset(dataset, "human", mapping)
        annotations = decode_site_annotations(annotated["rows"][0][-1])
        self.assertEqual([item["site_position"] for item in annotations], [125, 127])
        self.assertEqual(annotations[0]["values"]["MOD_RSD"], "Ser-125")
        self.assertEqual(annotations[1]["values"]["MOD_RSD"], "Thr-127")
        tooltip = site_annotation_tooltip_html(annotations)
        self.assertIn("ptm-site-annotation-pair", tooltip)
        self.assertLess(tooltip.index("Site 125"), tooltip.index("Site 127"))

    def test_psp_annotation_on_only_one_composite_site_names_that_site(self):
        dataset = {"headers": ["ID", "Site", "C:A"], "rows": [["P00001", "125;127", "1"]]}
        mapping = {("P00001", "127", "human"): {"MOD_RSD": "Thr-127", "ON_FUNCTION": "activating"}}
        annotated = annotate_ptm_dataset(dataset, "human", mapping)
        annotations = decode_site_annotations(annotated["rows"][0][-1])
        self.assertEqual([item["site_position"] for item in annotations], [127])
        tooltip = site_annotation_tooltip_html(annotations)
        self.assertIn("Site 127", tooltip)
        self.assertNotIn("Site 125", tooltip)

    def test_cst_tie_is_accession_order_independent(self):
        headers=["ID","Gene","C:A","C:B"]
        for rows in itertools.permutations([dict(zip(headers,["P00002","Beta",-4,1])),dict(zip(headers,["P00001","Alpha",1,4]))]):
            chosen,_=cst._choose_cst_display_row(rows,headers,"C:A",{},1)
            self.assertEqual(chosen["ID"],"P00001")

    def test_cst_no_ptm_value_substitution(self):
        headers=["ID","Gene","C:A","C:B"]
        rows=[dict(zip(headers,["P00001","Alpha","nan","nan"]))]
        ptms={"enabled":True,"items_by_uniprot":{"P00001":[{"symbol":"+","fold_change_1":9}]}}
        row,value=cst._choose_cst_display_row(rows,headers,"C:A",ptms,1)
        self.assertIsNone(row);self.assertIsNone(value)

    def test_cst_missing_current_comparison_keeps_representative(self):
        headers=["ID","Gene","C:A","C:B"]
        rows=[dict(zip(headers,["P00001","Alpha","nan",4])),dict(zip(headers,["P00002","Beta",3,2]))]
        row,value=cst._choose_cst_display_row(rows,headers,"C:A",{},1)
        self.assertEqual(row["ID"],"P00001");self.assertIsNone(value)

    def test_cst_regulatory_ptm_does_not_choose_protein(self):
        headers=["ID","Gene","C:A","C:B"]
        rows=[dict(zip(headers,["P00001","Alpha",1,4])),dict(zip(headers,["P00002","Beta",3,2]))]
        ptms={"enabled":True,"items_by_uniprot":{"P00002":[{"symbol":"+","fold_change_1":9}]}}
        row,value=cst._choose_cst_display_row(rows,headers,"C:A",ptms,1)
        self.assertEqual(row["ID"],"P00001");self.assertEqual(value,1)

    def test_cst_all_ranked_sites_retained(self):
        payload=self.load("protein.csv","sites.csv",True)
        self.assertEqual([p["site_label"] for p in payload["auto_ptm_payload"]["items_by_uniprot"]["P00001"]],["50","20","30","40","10"])

    def test_cst_optional_ptm_identity_metadata_is_preserved(self):
        dataset = {
            "headers": ["ID", "Site", "T: Residue", "T: PTM Type", "C:A"],
            "rows": [["P00001", "10", "S", "phosphorylation", "1"]],
            "main_columns": ["C:A"],
            "tooltip_columns": ["T: Residue", "T: PTM Type"],
        }
        index = cst._build_cst_ptm_index(dataset, {}, [0, 0, 200], [200, 0, 0], -10, 10)
        entry = index["items_by_uniprot"]["P00001"][0]
        self.assertEqual(entry["residue_letter"], "S")
        self.assertEqual(entry["modification_type"], "phosphorylation")
        self.assertIsNone(entry["annotation_source"])

    def test_cst_explicit_double_site_row_is_one_shape_and_separate_rows_stay_separate(self):
        composite = {"headers": ["ID", "Site", "C:A"], "rows": [["P00001", "125;127", "1"]], "main_columns": ["C:A"]}
        composite_index = cst._build_cst_ptm_index(composite, {}, [0, 0, 200], [200, 0, 0], -10, 10)
        composite_entries = composite_index["items_by_uniprot"]["P00001"]
        self.assertEqual(len(composite_entries), 1)
        self.assertEqual(composite_entries[0]["site_positions"], [125, 127])
        separate = {"headers": ["ID", "Site", "C:A"], "rows": [["P00001", "125", "1"], ["P00001", "127", "1"]], "main_columns": ["C:A"]}
        separate_index = cst._build_cst_ptm_index(separate, {}, [0, 0, 200], [200, 0, 0], -10, 10)
        separate_entries = separate_index["items_by_uniprot"]["P00001"]
        self.assertEqual([entry["site_label"] for entry in separate_entries], ["125", "127"])
        self.assertEqual([entry["site_positions"] for entry in separate_entries], [[125], [127]])

    def test_cst_configured_subset_determines_representative(self):
        headers=["ID","Gene","C:A","C:B"]
        rows=[dict(zip(headers,["P00001","Alpha",1,99])),dict(zip(headers,["P00002","Beta",3,2]))]
        row,value=cst._choose_cst_display_row(rows,headers,"C:A",{},1,comparison_headers=["C:A"])
        self.assertEqual(row["ID"],"P00002");self.assertEqual(value,3)

    def test_cst_explicit_member_selection_survives_save_reload(self):
        payload=self.load();node=payload["initial_editable_nodes"][0]
        node.update(selectedUniprot="P00002",matchedUniprot="P00002",displayLabel="Beta",forcedAutoPtmKeysByUniprot={"P00002":["10"]})
        source=ROOT/"validation/fixtures/cst/Synthetic.ai"
        with tempfile.TemporaryDirectory() as tmp:
            state=Path(tmp)/"state.json"
            cst.save_cst_overlay_state(source,"cst_synthetic","Synthetic",[node],state_file_path=state)
            saved=json.loads(state.read_text())["nodes"][0]
            self.assertEqual(set(saved["human_uniprot_ids"]),{"P00001","P00002"})
            dataset={"headers":["ID","Gene","C:A","C:B","O:A","O:B"],"rows":[["P00001","Alpha",1,4,.1,.4],["P00002","Beta",3,2,.3,.2]]}
            rebuilt=cst._build_editable_node_from_saved_entry(source,saved,cst._build_dataset_index(dataset),{},[0,0,200],[200,0,0],-10,10)
            self.assertEqual(rebuilt["matchedUniprot"],"P00002")
            self.assertEqual(rebuilt["forcedAutoPtmKeysByUniprot"],{"P00002":["10"]})
            self.assertEqual([rebuilt[f"fold_change_{i}"] for i in [1,2]],[3,2])
            self.assertEqual([rebuilt[f"outline_fold_change_{i}"] for i in [1,2]],[.3,.2])

    def test_cst_manual_metabolite_survives_save_and_rebinds_current_values(self):
        source=ROOT/"validation/fixtures/cst/Synthetic.ai"
        node={"id":"compound-1","displayLabel":"HMDB9999999","label":"HMDB9999999",
              "isDrawingShape":True,"isCompoundNode":True,"compoundHmdbId":"HMDB9999999",
              "compoundWikiId":"","compoundKeggId":"","mappingType":"metabolite_dataset",
              "cx":321.0,"cy":123.0,"rx":8.0,"ry":8.0,"shapeType":"ellipse",
              "fillColor":"rgb(140, 140, 200)","fold_change_1":-3,"fold_change_2":7}
        catalog=[{"hmdbId":"HMDB9999999","displayLabel":"HMDB9999999",
                  "fold_change_1":-3,"fc_color_1":[140,140,200],
                  "fold_change_2":7,"fc_color_2":[200,60,60]}]
        with tempfile.TemporaryDirectory() as tmp:
            state=Path(tmp)/"state.json"
            cst.save_cst_overlay_state(source,"cst_synthetic","Synthetic",[node],state_file_path=state)
            saved=json.loads(state.read_text())["nodes"][0]
            self.assertEqual(saved["compoundHmdbId"],"HMDB9999999")
            self.assertEqual((saved["cx"],saved["cy"]),(321.0,123.0))
            self.assertNotIn("fold_change_1",saved)
            rebuilt=cst._build_editable_node_from_saved_entry(
                source,saved,cst._build_dataset_index(None),{},[0,0,200],[200,0,0],-10,10,
                metabolite_catalog=catalog,
            )
        self.assertTrue(rebuilt["isCompoundNode"])
        self.assertEqual(rebuilt["compoundHmdbId"],"HMDB9999999")
        self.assertEqual((rebuilt["cx"],rebuilt["cy"]),(321.0,123.0))
        self.assertEqual([rebuilt["fold_change_1"],rebuilt["fold_change_2"]],[-3,7])

    def test_cst_missing_first_value_keeps_identity_in_saved_node(self):
        entry=json.loads((ROOT/"validation/fixtures/cst/Synthetic.mapkinase.json").read_text())["nodes"][0]
        dataset={"headers":["ID","Gene","C:A","C:B"],"rows":[["P00001","Alpha","nan",4],["P00002","Beta",3,2]]}
        node=cst._build_editable_node_from_saved_entry(ROOT/"validation/fixtures/cst/Synthetic.ai",entry,cst._build_dataset_index(dataset),{},[0,0,200],[200,0,0],-10,10)
        self.assertEqual(node["displayLabel"],"Alpha");self.assertIsNone(node["fold_change_1"])
        self.assertEqual(node["fold_change_2"],4)
        self.assertEqual([node[f"matched_uniprot_{i}"] for i in (1,2)],["P00001","P00001"])

    def test_cst_site_tie_is_numeric_position_not_row_order(self):
        for sites in [[40,10],[10,40]]:
            dataset={"headers":["ID","Site","C:A","C:B"],"rows":[["P00001",str(s),-9,1] for s in sites],"main_columns":["C:A","C:B"]}
            index=cst._build_cst_ptm_index(dataset,{},[0,0,200],[200,0,0],-10,10)
            self.assertEqual([p["site_label"] for p in index["items_by_uniprot"]["P00001"]],["10","40"])

    def test_web_representative_and_accession_ties(self):
        for rows in itertools.permutations([["P00002","Beta",-4,1,.2,.1],["P00001","Alpha",1,4,.1,.4]]):
            processor=self.processor(list(rows))
            self.assertEqual(processor.choose_protein(["P00002","P00001"])["uniprot_id"],"P00001")

    def test_web_no_usable_protein_is_not_selected(self):
        processor=self.processor([["P00001","Alpha",float('nan'),float('inf'),.1,.4]])
        self.assertIsNone(processor.choose_protein(["P00001"]))

    def test_web_ptm_alignment_and_rank(self):
        dataset=copy.deepcopy(DEFAULT_DATA["ptm"][0])
        dataset.update(type="Phosphorylation",uniprot_column="ID",site_column="Site",modulation_column="PSP: regulatory_site",tooltip_columns=["PSP: ON_FUNCTION"],main_columns=[("C:B","C:B"),("C:A","C:A")])
        dataset["dataframe"]=pd.DataFrame([["P00001",10,1,9,""],["P00001",20,8,2,"+"],["P00001",30,.5,-3,"+"],["P00001",40,10,1,""],["P00001",50,-9,.1,"+"]],columns=["ID","Site","C:B","C:A","PSP: regulatory_site"])
        processor=self.processor([["P00001","Alpha",1,-2,.25,-.75]],dataset)
        self.assertEqual(processor.ptm_datasets["ptm_0"]["main_columns"],[("C:A","C:A"),("C:B","C:B")])
        self.assertEqual(processor.prioritize_ptm_sites("P00001")["Site"].tolist(),[50,20,30,40,10])
        summary=processor._build_ptm_summary("P00001")
        self.assertEqual(len(summary),5)
        self.assertEqual(summary["P00001_50"]["fold_change_1"],.1)
        self.assertEqual(summary["P00001_50"]["fold_change_2"],-9)

    def test_web_explicit_double_site_is_one_ptm_entry_with_site_annotations(self):
        annotations = json.dumps([
            {"site_position": 125, "annotation_source": "PhosphoSitePlus", "values": {"MOD_RSD": "Ser-125", "ON_FUNCTION": "activating"}},
            {"site_position": 127, "annotation_source": "PhosphoSitePlus", "values": {"MOD_RSD": "Thr-127", "ON_FUNCTION": "inhibiting"}},
        ])
        dataset = copy.deepcopy(DEFAULT_DATA["ptm"][0])
        dataset.update(type="Phosphorylation", uniprot_column="ID", site_column="Site", modulation_column="PSP: regulatory_site", tooltip_columns=["PSP: ON_FUNCTION"], main_columns=[("C:A", "C:A"), ("C:B", "C:B")])
        dataset["dataframe"] = pd.DataFrame(
            [["P00001", "125;127", 1, 2, "+", annotations]],
            columns=["ID", "Site", "C:A", "C:B", "PSP: regulatory_site", "PSP: Site Annotations"],
        )
        processor = self.processor([["P00001", "Alpha", 1, -2, .25, -.75]], dataset)
        summary = processor._build_ptm_summary("P00001")
        self.assertEqual(list(summary), ["P00001_125;127"])
        entry = summary["P00001_125;127"]
        self.assertEqual(entry["site_positions"], [125, 127])
        self.assertEqual([item["site_position"] for item in entry["site_annotations"]], [125, 127])
        self.assertIn("ptm-site-annotation-pair", entry["tooltip_html"])
        separate = dataset.copy()
        separate["dataframe"] = pd.DataFrame(
            [["P00001", "125", 1, 2, "", "[]"], ["P00001", "127", 1, 2, "", "[]"]],
            columns=["ID", "Site", "C:A", "C:B", "PSP: regulatory_site", "PSP: Site Annotations"],
        )
        separate_processor = self.processor([["P00001", "Alpha", 1, -2, .25, -.75]], separate)
        self.assertEqual(set(separate_processor._build_ptm_summary("P00001")), {"P00001_125", "P00001_127"})

    def test_web_metabolite_columns_align_by_name(self):
        frame=pd.DataFrame([["HMDB_TEST",3,-4]],columns=["HMDB ID","C:B","C:A"])
        processor=self.processor([["P00001","Alpha",1,-2,.25,-.75]],metabolites=frame)
        self.assertEqual(processor.metabolite_main_columns,["C:A","C:B"])

    def test_web_compound_payload_preserves_named_values(self):
        for backend in ['kegg','wikipathways']:
            with self.subTest(backend=backend):
                frame=pd.DataFrame([['HMDB_TEST',3,-4]],columns=['HMDB ID','C:B','C:A'])
                processor=self.processor([['P00001','Alpha',1,-2,.25,-.75]],metabolites=frame)
                processor.settings['pathway_source']=backend;processor.pathway_source=backend
                processor.hmdb_reference_map={'hmdb test':{'accession':'HMDB_TEST','name':'Met','wikipedia_id':'Met','kegg_id':'C00001'}}
                processor.metabolite_index=processor._build_metabolite_index()
                entry={'id':'met1','type':'compound','name':'cpd:C00001' if backend=='kegg' else 'Met','first_name':'Met','label':'Met','x':100,'y':100,'width':8,'height':8}
                payload=processor.process_pathway([entry],[],[],processor.proteomic_data,[],skip_disk_write=True)
                compound=payload['compound_data'][0]
                self.assertEqual(compound['hmdb_id'],'HMDB_TEST')
                self.assertEqual([compound[f'fold_change_{i}'] for i in [1,2]],[-4,3])

    def test_web_family_payload_has_one_selected_member_and_alternatives(self):
        entry={'id':'1','type':'prot_box','name':'P00002 P00001','first_name':'Family','label':'Family','backup_label':'Family','x':100,'y':100,'width':46,'height':17}
        for backend in ('kegg', 'wikipathways'):
            with self.subTest(backend=backend):
                processor=self.processor([['P00002','Beta',3,2,.3,.2],['P00001','Alpha',1,4,.1,.4]])
                processor.settings['pathway_source']=backend
                processor.pathway_source=backend
                payload=processor.process_pathway([entry],[],[],processor.proteomic_data,[],skip_disk_write=True)
                box=payload['protbox_data'][0]
                self.assertEqual(box['proteins'],['P00001','P00002'])
                self.assertEqual(box['candidate_protein_count'],2)
                self.assertEqual(box['selected_uniprot'],'P00001')
                selected=payload['protein_data'][box['selected_uniprot']]
                self.assertEqual(selected['label'],'Alpha')
                self.assertEqual([selected[f'fold_change_{i}'] for i in [1,2]],[1,4])
                self.assertEqual([selected[f'outline_fold_change_{i}'] for i in [1,2]],[.1,.4])

    def test_web_missing_values_do_not_fall_back_to_first_member(self):
        processor=self.processor([["P00001","Alpha",float('nan'),float('nan'),.1,.4]])
        entry={"id":"1","type":"prot_box","name":"P00001","label":"Family","backup_label":"Family","first_name":"Family","x":100,"y":100,"width":46,"height":17}
        payload=processor.process_pathway([entry],[],[],processor.proteomic_data,[],skip_disk_write=True)
        primary=payload['protbox_data'][0]['proteins'][0]
        self.assertEqual(primary,"unknown_1")
        self.assertIsNone(payload['protein_data'][primary]['fold_change_1'])
        self.assertEqual(payload['protein_data'][primary]['PTMs'],{})

    def test_web_missing_segment_keeps_selected_protein_for_both_backends(self):
        entry={'id':'1','type':'prot_box','name':'P00001 P00002','label':'Family','backup_label':'Family',
               'first_name':'Family','x':100,'y':100,'width':46,'height':17}
        for backend in ('kegg','wikipathways'):
            with self.subTest(backend=backend):
                processor=self.processor([['P00001','Alpha',float('nan'),4,.1,.4],
                                          ['P00002','Beta',3,2,.3,.2]])
                processor.settings['pathway_source']=backend
                processor.pathway_source=backend
                payload=processor.process_pathway([entry],[],[],processor.proteomic_data,[],skip_disk_write=True)
                box=payload['protbox_data'][0]
                self.assertEqual(box['selected_uniprot'],'P00001')
                self.assertEqual(box['candidate_protein_count'],2)
                shown=payload['protein_data'][box['selected_uniprot']]
                self.assertEqual(shown['label'],'Alpha')
                self.assertIsNone(shown['fold_change_1'])
                self.assertEqual(shown['fold_change_2'],4)
                self.assertEqual([shown[f'outline_fold_change_{i}'] for i in (1,2)],[.1,.4])

    def extract_gui_helper(self,name,env):
        """Compile one unmodified nested function body; GUI state/layout are explicit dependencies."""
        source=ROOT/"MapKinase_WebApp/m5_main_ui.py"
        nodes=[n for n in ast.walk(ast.parse(source.read_text(encoding='utf-8-sig'))) if isinstance(n,ast.FunctionDef) and n.name==name]
        self.assertEqual(len(nodes),1)
        namespace={'Any':Any,'Dict':Dict,'List':List,'Optional':Optional,'math':__import__('math'),**env}
        exec(compile(ast.Module(body=nodes,type_ignores=[]),str(source),'exec'),namespace)
        return namespace[name]

    def test_ks_context_aligns_named_values_and_ranks_sites(self):
        headers=['ID','Site','C:B','C:A','PSP: regulatory_site']
        rows=[['P00001','10',1,9,''],['P00001','30',.5,-3,'+'],['P00001','20',8,2,'+']]
        protein={'headers':['ID','Gene','C:A','C:B'],'rows':[['P00001','Alpha',1,4]],'main_columns':['C:A','C:B']}
        ptm={'headers':headers,'rows':rows,'main_columns':['C:B','C:A']}
        box=lambda value:types.SimpleNamespace(get=lambda:value)
        env={'collect_data_override':lambda:{},'reactive':types.SimpleNamespace(isolate=contextlib.nullcontext),'protein_dataset':box(protein),'ptm_dataset':box(ptm),'ks_index':box({'ptms_by_uniprot':{'P00001':[dict(zip(headers,r)) for r in rows]}}),
             '_current_ptm_datasets':lambda:[ptm],'aligned_columns':aligned_columns,'comparison_headers':comparison_headers,'is_regulatory':is_regulatory,'maximum_change':maximum_change,'site_priority':site_priority,'_resolve_outline_columns':cst._resolve_outline_columns,'_clean_protein_label':lambda gene,uid:gene or uid}
        ctx=self.extract_gui_helper('_ks_context',env)()
        self.assertEqual(ctx['ptm_main_columns'],['C:A','C:B'])
        self.assertEqual([r['Site'] for r in ctx['ptms_by_uniprot']['P00001']],['20','30','10'])
        self.assertEqual(ctx['ptms_by_uniprot']['P00001'][0]['C:A'],2)

    def test_ks_hidden_site_retains_numeric_measurements(self):
        from MapKinase_WebApp.m5_main_ui import _outline_stops_from_settings
        from MapKinase_WebApp.mk_ptm_types import normalize_ptm_type
        env={'pd':pd,'copy':copy,'DEFAULT_DATA':DEFAULT_DATA,'DEFAULT_SETTINGS':{'ptm_circle_spacing':4,'negative_color':[0,0,200],'positive_color':[200,0,0],'max_negative':-10,'max_positive':10},'PTM_LABEL_DEFAULTS':{},'_compute_ptm_position':lambda *args:(10,10),'_normalize_gradient_stops_with_fallback':lambda x:[], '_gradient_color_from_fold':lambda *args,**kw:[0,0,0],'classify_phosphosite_function':classify_phosphosite_function}
        env['_outline_stops_from_settings'] = _outline_stops_from_settings
        env['normalize_ptm_type'] = normalize_ptm_type
        helper=self.extract_gui_helper('_make_ptm_entry',env)
        ctx={'ptm_headers':['ID','Site'],'ptm_main_columns':['C:A','C:B'],'ptm_outline_columns':['O:A','O:B']}
        row={'ID':'P00001','Site':'10','C:A':9,'C:B':1,'O:A':.1,'O:B':.2}
        result=helper(row,'P00001_10',None,0,0,46,17,ctx,{})
        self.assertIsNone(result['shape_x']);self.assertIsNone(result['ptm_position'])
        self.assertEqual([result[f'fold_change_{i}'] for i in [1,2]],[9,1])
        self.assertEqual([result[f'outline_fold_change_{i}'] for i in [1,2]],[.1,.2])


if __name__=="__main__":unittest.main()
