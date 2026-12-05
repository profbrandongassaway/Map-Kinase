"""Portable PTM arrangements retain rank positions without dataset measurements."""
from copy import deepcopy
import ast
import contextlib
import math
from pathlib import Path
import types
import unittest

from MapKinase_WebApp.mk_custom_ptm_layout import sanitize_ptm_layout, apply_ranked_ptm_layout
from MapKinase_WebApp.m5_main_ui import _build_custom_layout_export, _sanitize_custom_layout, _apply_custom_layout, _custom_layout_protbox_uniprots
from MapKinase_WebApp import m5_main_ui as main_ui


class CustomPTMLayoutRules(unittest.TestCase):
    def test_cst_selected_member_takes_priority_over_original_candidates(self):
        self.assertEqual(_custom_layout_protbox_uniprots({'matched_uniprot':'P28482','proteins':['P27361']}),['P28482','P27361'])

    def box(self):
        return {'protbox_id':'one','proteins':['P28482'],'selected_uniprot':'P28482',
                'x':100,'y':100,'width':100,'height':40,
                'ptm_layout':{'placements':[{'rank':0,'dx':-30,'dy':-30},
                    {'rank':1,'dx':0,'dy':-40},{'rank':2,'dx':30,'dy':-50}]}}

    def apply(self,box,count=4):
        ptms={f'new-dataset-{rank}':{'fold_change_1':rank+1} for rank in range(count)}
        positions={'N1':(120,96),'N2':(150,96),'N3':(180,96),'S1':(120,144)}
        apply_ranked_ptm_layout(box,'P28482',ptms,positions,4,{},snap_radius=5)
        return box['ptm_overrides']['P28482']

    def test_three_moved_positions_apply_to_four_new_ranked_observations(self):
        overrides=self.apply(self.box())
        self.assertEqual([(entry['shape_x'],entry['shape_y']) for entry in list(overrides.values())[:3]],
                         [(120,90),(150,80),(180,70)])
        self.assertEqual(overrides['new-dataset-3']['ptm_position'],'N1')
        self.assertFalse(overrides['new-dataset-3']['hidden'])

    def test_additional_observation_uses_an_unoccupied_saved_slot(self):
        box=self.box()
        box['ptm_layout']['placements']=[{'rank':0,'dx':-30,'dy':-24,'slot':'N1'},
            {'rank':1,'dx':0,'dy':-24,'slot':'N2'},{'rank':2,'dx':30,'dy':-24,'slot':'N3'}]
        overrides=self.apply(box)
        self.assertEqual(overrides['new-dataset-3']['ptm_position'],'S1')
        self.assertEqual(len({entry['ptm_position'] for entry in overrides.values()}),4)

    def test_repeated_protein_nodes_have_independent_relative_positions(self):
        first,second=self.box(),self.box()
        second['x']=400
        a,b=self.apply(first),self.apply(second)
        self.assertEqual(b['new-dataset-0']['shape_x']-a['new-dataset-0']['shape_x'],300)
        self.assertIsNot(a,b)

    def test_hidden_disabled_fewer_and_recovered_observations(self):
        box=self.box()
        box['ptm_layout']['hidden_ranks']=[1]
        overrides=self.apply(box,2)
        self.assertFalse(overrides['new-dataset-0']['hidden'])
        self.assertTrue(overrides['new-dataset-1']['hidden'])
        box['ptm_layout']['enabled']=False
        self.assertTrue(all(entry['hidden'] for entry in self.apply(box).values()))
        box=self.box()
        box['ptm_layout']['placements'].append({'rank':5,'dx':50,'dy':0})
        self.assertFalse(self.apply(box,6)['new-dataset-5']['hidden'])

    def test_export_import_saves_only_portable_layout_and_reads_legacy(self):
        box=self.box()
        box['ptm_overrides']={'old-dataset':{'old-observation':{'shape_x':999}}}
        payload={'protbox_data':[box],'protein_data':{'P28482':{'PTMs':{'old':{'fold_change_1':999}}}}}
        before=deepcopy(payload)
        exported=_build_custom_layout_export(payload)
        self.assertEqual(exported['schema_version'],2)
        self.assertNotIn('protein_data',exported)
        self.assertNotIn('ptm_overrides',exported['protbox_data'][0])
        self.assertNotIn('999',str(exported))
        restored=_sanitize_custom_layout(exported)
        target={'protbox_data':[{'protbox_id':'one','x':0,'y':0}]}
        _apply_custom_layout(target,restored,include_missing=True)
        self.assertEqual(target['protbox_data'][0]['ptm_layout'],restored['protbox_data'][0]['ptm_layout'])
        self.assertEqual(payload,before)
        legacy=_sanitize_custom_layout({'schema_version':1,'protbox_data':[{'protbox_id':'old','x':0,'y':0}]})
        self.assertEqual(legacy['schema_version'],1)

    def test_malformed_positions_are_rejected_without_losing_safe_entries(self):
        layout=sanitize_ptm_layout({'placements':[{'rank':0,'dx':1,'dy':2},
            {'rank':1,'dx':math.nan,'dy':0},{'rank':True,'dx':0,'dy':0},
            {'rank':0,'dx':3,'dy':4}], 'hidden_ranks':[False,-1,2]})
        self.assertEqual(layout['placements'],[{'rank':0,'dx':1.,'dy':2.}])
        self.assertEqual(layout['hidden_ranks'],[2])

    def test_shiny_tuple_arrays_keep_positions_and_protein_identifiers(self):
        box=self.box()
        box['proteins']=('P28482',)
        box['ptm_layout']['placements']=tuple(box['ptm_layout']['placements'])
        exported=_build_custom_layout_export({'protbox_data':(box,)})
        self.assertEqual(exported['protbox_data'][0]['proteins'],['P28482'])
        self.assertEqual(len(exported['protbox_data'][0]['ptm_layout']['placements']),3)

    def test_figure_inventory_includes_nonphosphorylation_without_kinase_annotations(self):
        path=Path(main_ui.__file__)
        tree=ast.parse(path.read_text(encoding='utf-8-sig'))
        nodes=[node for node in ast.walk(tree) if isinstance(node,ast.FunctionDef) and node.name=='_ks_context']
        protein={'headers':['ID','Gene','C:A'],'rows':[['P28482','Alpha',1]],'main_columns':['C:A']}
        datasets = [
            {'dataset_id': name, 'modification_type': 'other', 'headers': ['ID', 'Site', 'C:A'],
             'rows': [['P28482', '10', value]], 'main_columns': ['C:A']}
            for name, value in [('first', 2), ('second', 9)]
        ]
        box=lambda value:types.SimpleNamespace(get=lambda:value)
        namespace={**vars(main_ui),'collect_data_override':lambda:{},
                   'reactive':types.SimpleNamespace(isolate=contextlib.nullcontext),
                   'protein_dataset':box(protein),'ptm_dataset':box(None),'_current_ptm_datasets':lambda:datasets,
                   'ks_index':box({'ptms_by_uniprot':{}}),'_clean_protein_label':lambda gene,uid:gene or uid}
        exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),namespace)
        self.assertEqual(namespace['_ks_context']()['ptms_by_uniprot'],{})
        current=namespace['_ks_context'](include_all_ptms=True)['ptms_by_uniprot']['P28482']
        self.assertEqual([row['T: PTM Dataset ID'] for row in current],['second','first'])
        self.assertEqual(len({row['T: PTM Observation ID'] for row in current}), 2)


if __name__=='__main__':
    unittest.main()
