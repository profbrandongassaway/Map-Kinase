"""Multi-upload mapping, provenance, compatibility consumers and settings rules."""
import ast
from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, List, Optional
import unittest

from MapKinase_WebApp.mk_input_mapping import canonicalize, roles_for, suggest_roles
from MapKinase_WebApp.mk_input_mapping_server import _validate_settings_document, _validate_ptm_options
from MapKinase_WebApp.mk_ptm_annotations import annotate_selected_ptm_dataset
from MapKinase_WebApp.mk_ptm_datasets import combined_ptm_table, normalize_ptm_dataset, prepare_ptm_dataset, ptm_engine_configs
from MapKinase_WebApp.mk_species_filter import filter_dataset_rows


ROOT = Path(__file__).resolve().parents[1]


def source(identity, values=(1, 2), modification='other', shape='Circle'):
    return prepare_ptm_dataset({'dataset_id':identity,'name':identity,'modification_type':modification,'shape':shape,
        'headers':['UniProt ID','Site position','C:A','C:B'],
        'rows':[['P00001','10',*values]]})


def profile(version=2):
    ref = lambda name: {'header':name,'occurrence':0}
    datasets = {'protein':{'columns':{'uniprot':ref('ID'),'gene':ref('Gene'),'comparison':[ref('A')]}}}
    row = {'label':'A','protein':ref('A'),'protein_outline':None,'ptm_fill':None,'ptm_outline':None,'metabolite_fill':None}
    result = {'format':'map-kinase-input-settings','version':version,'datasets':datasets,'comparisons':[row]}
    if version == 2:
        row.update(ptm2_fill=None,ptm2_outline=None)
    return result


class MultiPTMInputRules(unittest.TestCase):
    def test_metabolite_only_settings_require_metabolite_comparisons(self):
        document = _validate_settings_document(profile(1))
        column = lambda header: {"header": header, "occurrence": 0}
        document["datasets"] = {"metabolite": {"columns": {
            "hmdb": column("HMDB ID"), "comparison": [column("Response")],
        }}}
        document["comparisons"][0].update(protein=None, metabolite_fill=column("Response"))
        self.assertEqual(_validate_settings_document(document), document)
        document["comparisons"][0]["metabolite_fill"] = None
        with self.assertRaisesRegex(ValueError, "requires a metabolite measurement"):
            _validate_settings_document(document)

    def test_ptm_only_mapping_requires_a_gene_name_for_each_row(self):
        table = {"headers": ["UniProt", "Residue", "Fold change", "Gene Name"],
                 "rows": [["p00001", "S10", "1.5", " Akt1 "]], "row_numbers": [7]}
        comparisons = [{"id": "a", "label": "A"}]
        roles = suggest_roles(table, "ptm2")
        mapped, _ = canonicalize(table, "ptm2", roles, comparisons, {"a": 2}, {}, ptm_only=True)
        self.assertEqual(mapped["headers"], ["UniProt ID", "Site position", "T:Gene Name", "C:A"])
        self.assertEqual(mapped["rows"][0], ["P00001", "S10", "Akt1", "1.5"])
        table["rows"][0][3] = "NA"
        with self.assertRaisesRegex(ValueError, "Source row 7.*Gene Name is required"):
            canonicalize(table, "ptm2", roles, comparisons, {"a": 2}, {}, ptm_only=True)
        roles[3] = "ignore"
        with self.assertRaisesRegex(ValueError, "Choose exactly one Gene"):
            canonicalize(table, "ptm2", roles, comparisons, {"a": 2}, {}, ptm_only=True)
        mixed, _ = canonicalize(table, "ptm2", roles, comparisons, {"a": 2}, {})
        self.assertEqual(mixed["rows"][0], ["p00001", "S10", "1.5"])

    def test_second_slot_maps_by_role_and_preserves_its_own_column_order(self):
        table={'headers':['C:B','Site position','C:A','UniProt ID'],'rows':[['8','10','-6','P00001']]}
        # Comparison roles are assigned explicitly; C:/O:/T: prefixes are not
        # treated as semantic column metadata by the Input workflow.
        roles=['comparison','site','comparison','uniprot']
        mapped,_=canonicalize(table,'ptm2',roles,[{'id':'a','label':'A'},{'id':'b','label':'B'}],{'a':2,'b':0},{})
        self.assertEqual(mapped['rows'],[['P00001','10','-6','8']])
        self.assertEqual(roles_for('ptm2'),roles_for('ptm'))

    def test_third_slot_maps_independently_and_keeps_its_shape_and_identity(self):
        table={'headers':['Site','C:B','UniProt ID','C:A'],'rows':[['42','8','P00001','-3']]}
        roles=['site','comparison','uniprot','comparison']
        mapped,_=canonicalize(table,'ptm3',roles,[{'id':'a','label':'A'},{'id':'b','label':'B'}],{'a':3,'b':1},{})
        mapped.update(dataset_id='third',name='Third sites',modification_type='other',shape='Square')
        self.assertEqual(mapped['rows'],[['P00001','42','-3','8']])
        self.assertEqual(roles_for('ptm3'),roles_for('ptm'))
        inventory=normalize_ptm_dataset(prepare_ptm_dataset(mapped),['C:A','C:B'])
        self.assertEqual(inventory.observations[0].dataset_id,'third')
        self.assertEqual(inventory.observations[0].shape,'Square')

    def test_processing_annotations_retain_upload_identity_and_display_metadata(self):
        original=source('second',modification='phosphorylation',shape='Diamond')
        before=deepcopy(original)
        annotated=annotate_selected_ptm_dataset(original,'human','phosphorylation',lambda:{},lambda:{})
        for key in ('dataset_id','name','modification_type','shape','source_revision','source_row_ids','source_row_numbers'):
            self.assertEqual(annotated[key],original[key])
        self.assertEqual(original,before)
        self.assertEqual(normalize_ptm_dataset(annotated,['C:A','C:B']).observations[0].observation_id,
                         normalize_ptm_dataset(original,['C:A','C:B']).observations[0].observation_id)

    def test_species_filter_keeps_source_row_identity_aligned(self):
        original=prepare_ptm_dataset({'dataset_id':'second','headers':['ID','Site','C:A'],
                                     'rows':[['OTHER','42','8'],['P00001','10','1']]})
        filtered,warning,counts=filter_dataset_rows(original,{'P00001'},'Second sites')
        self.assertEqual(filtered['source_row_ids'],original['source_row_ids'][1:])
        self.assertEqual(filtered['source_row_numbers'],[3])
        self.assertEqual(counts,{'total':2,'excluded':1})
        before=normalize_ptm_dataset(original,['C:A']).observations[1]
        after=normalize_ptm_dataset(filtered,['C:A']).observations[0]
        self.assertEqual(before.observation_id,after.observation_id)

    def test_ptm_only_species_filter_accepts_known_isoform_bases(self):
        original = prepare_ptm_dataset({"dataset_id": "isoforms", "headers": ["ID", "Site", "C:A"],
                                        "rows": [["P00001-2", "42", "8"], ["P00002-2", "10", "1"]]})
        filtered, _, counts = filter_dataset_rows(
            original, {"P00001"}, "Isoforms", allow_canonical_isoforms=True,
        )
        self.assertEqual(filtered["rows"], [original["rows"][0]])
        self.assertEqual(filtered["source_row_ids"], original["source_row_ids"][:1])
        self.assertEqual(counts, {"total": 2, "excluded": 1})

    def test_engine_configs_keep_per_dataset_values_shapes_and_tooltips_owned(self):
        sources=[source('first'),source('second',(-6,8),shape='Diamond')]
        before=deepcopy(sources)
        configs=ptm_engine_configs(sources,['C:B','C:A'],[],include_psp=True)
        self.assertEqual([config['dataset_id'] for config in configs],['first','second'])
        self.assertEqual([config['shape'] for config in configs],['Circle','Diamond'])
        self.assertEqual(configs[1]['main_columns'],[('C:B','C:B'),('C:A','C:A')])
        configs[0]['data_rows'][0][2]=999
        self.assertEqual(sources,before)
        self.assertEqual(configs[1]['data_rows'][0][2],-6)

    def test_pooled_stats_and_kinase_tables_preserve_observations_and_type_boundaries(self):
        first=source('first',modification='phosphorylation')
        second=source('second',(-6,8),modification='other',shape='Diamond')
        combined=combined_ptm_table([first,second])
        rows=[dict(zip(combined['headers'],row)) for row in combined['rows']]
        self.assertEqual(len(rows),2)
        self.assertEqual([row['C:A'] for row in rows],[1,-6])
        self.assertEqual(len({row['T: PTM Observation ID'] for row in rows}),2)
        kinase=combined_ptm_table([first,second],modification_type='phosphorylation')
        self.assertEqual(len(kinase['rows']),1)
        self.assertEqual(kinase['rows'][0][kinase['headers'].index('T: PTM Dataset ID')],'first')
        self.assertIsNone(combined_ptm_table([second],modification_type='phosphorylation'))

    def test_two_phosphorylation_files_at_same_site_keep_two_kinase_index_entries(self):
        sources=[source('first',modification='phosphorylation'),source('second',(3,4),modification='phosphorylation',shape='Diamond')]
        for dataset in sources:
            dataset['headers'].append('PSP: uniprot_in_vivo_kinases')
            dataset['rows'][0].append('Q00001')
        pooled=combined_ptm_table(sources,modification_type='phosphorylation')
        path=ROOT/'MapKinase_WebApp/m5_main_ui.py'
        tree=ast.parse(path.read_text(encoding='utf-8-sig'))
        helpers=[node for node in ast.walk(tree) if isinstance(node,ast.FunctionDef) and node.name=='_build_ks_index']
        self.assertEqual(len(helpers),1)
        namespace={'Any':Any,'Dict':Dict,'List':List,'Optional':Optional,
                   '_clean_site_label':str,'_split_multi_ids':lambda text:[text] if text else [],
                   '_empty_ks_index':lambda:{}}
        exec(compile(ast.Module(body=helpers,type_ignores=[]),str(path),'exec'),namespace)
        index=namespace['_build_ks_index'](pooled,None)
        self.assertEqual(len(index['substrates']),2)
        self.assertEqual(len(index['kinases']['Q00001']['substrates']),2)
        self.assertEqual(sorted(entry['row']['C:A'] for entry in index['substrates'].values()),[1,3])

    def test_settings_version_one_remains_readable(self):
        original=profile(1)
        clean=_validate_settings_document(original)
        self.assertEqual(clean['version'],4)
        self.assertEqual(clean['comparisons'][0]['ptm2_fill'],None)
        self.assertEqual(original['version'],1)

    def test_version_two_settings_store_second_mapping_and_display_controls(self):
        document=profile()
        ref=lambda name:{'header':name,'occurrence':0}
        document['datasets']['ptm2']={'columns':{'uniprot':ref('ID'),'site':ref('Site'),'comparison':[ref('B')]}}
        document['comparisons'][0]['ptm2_fill']=ref('B')
        document['ptm_settings']={'ptm2':{'name':'Second sites','type':'acetylation','shape':'diamond'}}
        clean=_validate_settings_document(document)
        self.assertEqual(clean['datasets']['ptm2'],document['datasets']['ptm2'])
        self.assertEqual(clean['comparisons'][0]['ptm2_fill'],ref('B'))
        self.assertEqual(clean['ptm_settings'],document['ptm_settings'])
        self.assertEqual(_validate_settings_document(clean),clean)

    def test_version_four_settings_store_and_restore_third_dataset_mappings(self):
        document=profile(4)
        ref=lambda name:{'header':name,'occurrence':0}
        row=document['comparisons'][0]
        row.update(protein_significance=None,ptm_significance=None,ptm2_fill=None,ptm2_outline=None,
                   ptm2_significance=None,ptm3_fill=ref('C'),ptm3_outline=None,ptm3_significance=None,
                   metabolite_outline=None,metabolite_significance=None)
        document['datasets']['ptm3']={'columns':{'uniprot':ref('ID'),'site':ref('Site'),'comparison':[ref('C')]}}
        document['ptm_settings']={'ptm3':{'name':'Third sites','type':'other','shape':'square'}}
        clean=_validate_settings_document(document)
        self.assertEqual(clean['version'],4)
        self.assertEqual(clean['datasets']['ptm3'],document['datasets']['ptm3'])
        self.assertEqual(clean['comparisons'][0]['ptm3_fill'],ref('C'))
        self.assertEqual(clean['ptm_settings']['ptm3'],document['ptm_settings']['ptm3'])
        self.assertEqual(_validate_settings_document(clean),clean)

    def test_ambiguous_or_unsafe_second_dataset_settings_fail(self):
        for change in ({'name':'','type':'other','shape':'circle'}, {'name':'x','type':'unknown','shape':'circle'},
                       {'name':'x','type':'other','shape':'triangle'}, {'name':'x\nscript','type':'other','shape':'circle'}):
            with self.assertRaises(ValueError):
                _validate_ptm_options(change)
        document=profile()
        document['comparisons'][0]['ptm2_fill']={'header':'B','occurrence':0}
        with self.assertRaises(ValueError):
            _validate_settings_document(document)


if __name__=='__main__': unittest.main()
