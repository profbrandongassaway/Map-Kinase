"""Representative scope and final payload regressions in the ordinary suite."""
import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from MapKinase_WebApp.mk_selection_rules import representative_columns, representative_row
from validation import check_multi_ptm_backends as fixtures

COLUMNS = ['C:A', 'C:B', 'C:C']
ROWS = [dict(zip(['ID', *COLUMNS], row)) for row in
        [('P00001', 1.5, .2, -.4), ('P00002', .3, -2, .1), ('P00003', -.8, .5, 2.5)]]

class IsoformSelectionRules(unittest.TestCase):
    def select(self, rows, columns):
        return representative_row(rows, columns, 'ID')

    def test_scopes_and_same_accession_segments(self):
        for columns, expected in [(['C:A'],'P00001'), (['C:B'],'P00002'), (['C:C'],'P00003'),
                                  (['C:A','C:B'],'P00002'), (['C:A','C:C'],'P00003'), (COLUMNS,'P00003')]:
            with self.subTest(columns=columns):
                row = self.select(ROWS, columns)
                self.assertEqual(row['ID'], expected)
                self.assertEqual(self.select(ROWS, list(reversed(columns)))['ID'], expected)
        self.assertEqual([self.select(ROWS, COLUMNS[:2])[c] for c in COLUMNS[:2]], [.3, -2])

    def test_nonfinite_zero_ties_and_missing(self):
        for missing in (None, 'NA', 'NaN', float('inf'), -float('inf'), 'bad'):
            rows = [{'ID':'A', 'C:A':missing}, {'ID':'B','C:A':0}]
            self.assertEqual(self.select(rows, ['C:A'])['ID'], 'B')
            self.assertIsNone(self.select(rows[:1], ['C:A']))
        rows = [{'ID':'B','C:A':2}, {'ID':'A','C:A':-2}]
        self.assertEqual(self.select(rows, ['C:A'])['ID'], 'A')
        self.assertIsNone(self.select([{'ID':'A'}], COLUMNS))
        self.assertEqual(self.select([{'ID':'A','C:A':None,'C:B':3}], COLUMNS)['ID'], 'A')

    def test_explicit_scope(self):
        for index, column in enumerate(COLUMNS, 1):
            self.assertEqual(representative_columns(COLUMNS, {'active_fc_index':index,'temporal_mode':False}), [column])
            self.assertEqual(representative_columns(COLUMNS, {'active_fc_index':index,'temporal_mode':True,'displayed_comparison_columns':[column]}), [column])
        self.assertEqual(representative_columns(COLUMNS, {'active_fc_index':1,'temporal_mode':True,'displayed_comparison_columns':COLUMNS[:2]}), COLUMNS[:2])

    def test_final_payload_all_backends(self):
        def protein(comparisons=COLUMNS):
            return {'headers':['UniProt ID','Gene Symbol','KEGG_Gene_ID',*COLUMNS],
                    'main_columns':COLUMNS,
                    'rows':[[row['ID'],'Alpha','hsa:1',*[row[c] for c in COLUMNS]] for row in ROWS]}
        cases = [(False,1,None,'P00001'),(False,2,None,'P00002'),(False,3,None,'P00003'),
                 (True,1,COLUMNS[:2],'P00002'),(True,1,[COLUMNS[0],COLUMNS[2]],'P00003'),(True,1,COLUMNS,'P00003')]
        # CST nodes match rows only by the accessions mapped to the node, so the
        # CST case uses a copy of the synthetic pathway whose node maps all three.
        temp_root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, temp_root, ignore_errors=True)
        cst_dir = temp_root/'cst'  # The CST loader only reads a folder named cst.
        cst_dir.mkdir()
        for name in ('Synthetic.ai', 'Synthetic.mapkinase.json'):
            shutil.copy(fixtures.FIXTURES/'cst'/name, cst_dir/name)
        state = json.loads((cst_dir/'Synthetic.mapkinase.json').read_text(encoding='utf-8'))
        state['nodes'][0]['suggested_uniprot_ids'] = [row['ID'] for row in ROWS]
        (cst_dir/'Synthetic.mapkinase.json').write_text(json.dumps(state), encoding='utf-8')
        for backend in ('kegg','wikipathways','cst'):
            for multi, index, displayed, expected in cases:
                with self.subTest(backend=backend,multi=multi,index=index,displayed=displayed), contextlib.redirect_stdout(io.StringIO()):
                    scope={'temporal_mode':multi,'active_fc_index':index}
                    if displayed is not None: scope['displayed_comparison_columns']=displayed
                    with patch.object(fixtures,'protein_dataset',protein):
                        if backend=='cst':
                            payload=fixtures.cst.load_cst_pathway_payload('cst_synthetic',base_dir=cst_dir,protein_dataset=protein(),selection_settings=scope,temporal_mode=multi)
                            node=next(n for n in payload['initial_editable_nodes'] if n.get('matchedGene')=='Alpha')
                            accession=node['matchedUniprot']
                            values=[node.get(f'fold_change_{i}') for i in range(1,4)]
                        else:
                            _,payload,_=fixtures.build_web([],backend=backend,comparisons=COLUMNS,display=scope)
                            box=next(n for n in payload['protbox_data'] if n.get('selected_uniprot'))
                            accession=box['selected_uniprot']
                            values=[payload['protein_data'][accession].get(f'fold_change_{i}') for i in range(1,4)]
                    self.assertEqual(accession,expected)
                    row=next(row for row in ROWS if row['ID']==expected)
                    self.assertEqual(values,[row[c] for c in COLUMNS])
