"""Production API and frozen experimental native-NES regression checks."""
import json,unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from copy import deepcopy
from unittest.mock import patch,Mock
import numpy as np
from scipy.sparse import csr_matrix
from MapKinase_WebApp.enrichment import Config,MeasurementInput,enrich,from_table
from MapKinase_WebApp.enrichment.service import _features,rank_results
from MapKinase_WebApp.enrichment.kernel import Context,native_bootstrap,native_formula
from MapKinase_WebApp.enrichment.mapping import Mapper
from MapKinase_WebApp.enrichment.pathways import Pathway,load_pathways
from MapKinase_WebApp.mk_selection_rules import representative_row

ROOT=Path(__file__).resolve().parents[1]
class FixtureMapper:
    organism='mmu'
    def accession_genes(self,a):
        a=a.split('-')[0]
        return {'ENTREZ:'+a[1:]} if a.startswith('P') and a[1:].isdigit() else {'a','b'} if a=='AMB' else set()
    def resolve(self,a,s=''):
        gs=self.accession_genes(a)
        return (next(iter(gs)) if len(gs)==1 else None,'mapped' if len(gs)==1 else 'unmapped',sorted(gs))

def fixture():
    records=tuple(dict(accession='P'+str(i%30),site=str(i),dataset_id='d',values={'A':float(np.sin(i)), 'B':float(np.cos(i))}) for i in range(90))
    paths=[Pathway('p1','one','kegg',{'ENTREZ:'+str(i) for i in range(12)},'mmu'),Pathway('p2','two','wikipathways',{'ENTREZ:'+str(i) for i in range(10,25)},'mmu')]
    return MeasurementInput(records,('A','B'),'mmu'),(FixtureMapper(),paths)

class NumericalTests(unittest.TestCase):
    def test_frozen_experimental_exact_seeded_ES_NES(self):
        fixtures=json.loads((ROOT/'validation/pathway_enrichment_fixtures/native_seeded.json').read_text())
        for f in fixtures:
            c=Context(f['values'],f['gene_indices'],csr_matrix(f['membership']))
            np.testing.assert_allclose(c.raw,f['raw_ES'],rtol=1e-13,atol=1e-12)
            np.testing.assert_allclose(c.raw,[f['R_ES']],rtol=1e-11,atol=1e-10)
            np.testing.assert_allclose(native_formula(c.raw,f['R_bootstrap_ES'])[0],[f['R_NES']],rtol=1e-11,atol=1e-10)
            for run in f['seeded_runs']:
                a,d,_,diag=native_bootstrap(c,1000,run['seed'])
                np.testing.assert_allclose(a,run['NES'],rtol=1e-13,atol=1e-12)
                np.testing.assert_allclose(d,run['denominator'],rtol=1e-13,atol=1e-12)
                self.assertEqual({k:v for k,v in diag.items() if k!='seconds'},run['diagnostics'])

    def test_formula_sign_zero_missing_degenerate(self):
        b=np.array([10.,11.,12.,19.]);a,d=native_formula([8.,-8.,0.],np.stack([b,b,b]))
        np.testing.assert_allclose(a,[8/6,-4,0]);np.testing.assert_allclose(d,[6,2,6])
        self.assertTrue(np.isnan(native_formula([2.],[np.nan,1.,2.])[0][0]))
        self.assertTrue(np.isinf(native_formula([2.],np.ones(10))[0][0]))
        self.assertEqual(native_formula([-2.],np.ones(10))[0][0],-4)

    def test_missing_values_and_unique_gene_threshold(self):
        x=np.r_[np.arange(60.),np.nan];g=np.r_[np.repeat(np.arange(3),20),0]
        c=Context(x,g,csr_matrix([[1,0,0],[1,1,1]]));self.assertEqual(c.n,60)
        self.assertFalse(c.eligible.any());self.assertTrue(np.isnan(native_bootstrap(c)[0]).all())

    def test_retry_support_failure(self):
        d,res=fixture();c=Context([r['values']['A'] for r in d.records],np.arange(90)%30,csr_matrix([np.isin(np.arange(30),range(12))]))
        rng=Mock();rng.integers.side_effect=lambda low,high,size:np.full(size,29)
        with patch('numpy.random.default_rng',return_value=rng):
            n,_,_,diag=native_bootstrap(c,1)
        self.assertTrue(np.isnan(n).all());self.assertEqual(diag['exhausted_replicates'],1);self.assertEqual(rng.integers.call_count,200)

class APITests(unittest.TestCase):
    def test_missing_optional_identity_is_not_a_shared_nan_event(self):
        rows=[dict(accession='P1',site='S1',measurement_id=np.nan,values={'A':1}),dict(accession='P2',site='S2',measurement_id='NA',values={'A':2}),dict(accession='P3',site=None,measurement_id=0,values={'A':3})]
        data=MeasurementInput(tuple(rows),('A',),'mmu')
        features,_=_features(data,'A','ptm',FixtureMapper(),Config())
        self.assertEqual(len(features),3);self.assertEqual(features[2]['measurement_id'],'0')

    def test_normalized_ptm_adapter_and_view_metadata_independence(self):
        from MapKinase_WebApp.mk_ptm_datasets import normalize_ptm_dataset
        from MapKinase_WebApp.enrichment import from_ptm_observations
        source=dict(dataset_id='upload',type='Phosphorylation',shape='Circle',headers=['Acc','Site','C:A'],rows=[['P1','S10',2],['P1-2','S20',-3]])
        observations=normalize_ptm_dataset(source,['C:A'])
        data=from_ptm_observations(observations,organism='mmu',comparison_columns={'A':'C:A'})
        self.assertEqual([r['values']['A'] for r in data.records],[2,-3])
        _,res=fixture();a=enrich(ptm=data,organism='mmu',resources=res)
        source['viewer_mode']='Multi';source['display_comparisons']=['unrelated']
        b=enrich(ptm=from_ptm_observations(normalize_ptm_dataset(source,['C:A']),organism='mmu',comparison_columns={'A':'C:A'}),organism='mmu',resources=res)
        self.assertEqual(a,b)

    def test_comparison_specific_protein_max_signed_ties_and_missing(self):
        rows=[dict(accession='P0-A',values={'A':1.5,'B':.2}),dict(accession='P0-B',values={'A':.3,'B':-2}),dict(accession='P1-Z',values={'A':-3}),dict(accession='P1-A',values={'A':3}),dict(accession='P2',values={'A':np.inf})]
        d=MeasurementInput(tuple(rows),('A','B'),'mmu');mapper=FixtureMapper()
        a,_=_features(d,'A','protein',mapper,Config());b,_=_features(d,'B','protein',mapper,Config())
        self.assertEqual([r['accession'] for r in a],['P0-A','P1-A']);self.assertEqual(b[0]['value'],-2)
        display=[dict(accession=r['accession'],**r['values']) for r in rows[:2]]
        self.assertEqual(representative_row(display,['A','B'],'accession')['accession'],'P0-B')

    def test_ptm_independence_and_session_ownership(self):
        d,res=fixture();before=deepcopy(d)
        a=enrich(ptm=d,comparisons=['A'],organism='mmu',resources=res)
        protein=MeasurementInput((dict(accession='P0-9',values={'A':999}),),('A',),'mmu')
        b=enrich(ptm=d,protein=protein,comparisons=['A'],organism='mmu',resources=res)
        self.assertEqual([r for r in a['rows'] if r['analysis_type']=='ptm'],[r for r in b['rows'] if r['analysis_type']=='ptm'])
        self.assertEqual(d,before)
        b['details'][1]['features'].clear();self.assertTrue(a['details'][1]['features'])

    def test_shared_measurement_dedup_and_conflicts(self):
        rows=[dict(accession='P1-1',site='S1',measurement_id='event',values={'A':1}),dict(accession='P1-2',site='S2',measurement_id='event',values={'A':1})]
        d=MeasurementInput(tuple(rows),('A',),'mmu');f,l=_features(d,'A','ptm',FixtureMapper(),Config())
        self.assertEqual(len(f),1);self.assertEqual(len(f[0]['aliases']),2);self.assertEqual(l[1]['status'],'duplicate_measurement')
        rows[1]['values']['A']=-1;f,l=_features(d,'A','ptm',FixtureMapper(),Config());self.assertFalse(f)

    def test_ambiguous_peptides_and_groups_are_explicit(self):
        rows=[dict(accession='P1',site='S1',modified_peptide='AS#K',values={'A':1}),dict(accession='P1-2',site='S5',modified_peptide='AS#K',values={'A':-1}),dict(accession='AMB',site='T2',values={'A':2}),dict(accession='NO',site='S1',values={'A':1})]
        d=MeasurementInput(tuple(rows),('A',),'mmu');f,l=_features(d,'A','ptm',FixtureMapper(),Config());self.assertFalse(f)
        self.assertEqual([r['status'] for r in l],['ambiguous_ptm_identity']*2+['ambiguous_mapping','unmapped_gene'])
        f,_=_features(d,'A','ptm',FixtureMapper(),Config(ambiguity_policy='retain_reported'));self.assertEqual(len(f),2)

    def test_adapters_reordered_columns_and_absent_input_comparison(self):
        a=from_table(dict(headers=['acc','gene','C:B','C:A'],rows=[['P1','display',-2,1]]),organism='mmu',comparison_columns={'A':'C:A','B':'C:B'})
        self.assertEqual(a.records[0]['values'],{'A':1,'B':-2})
        d,res=fixture();r=enrich(protein=a,ptm=d,comparisons=['A','MISSING'],organism='mmu',resources=res)
        self.assertTrue(all(x['status']=='missing_comparison' for x in r['rows'] if x['comparison']=='MISSING'))
        r=enrich(ptm=d,comparisons=['A'],organism='mmu',resources=res);self.assertTrue(all(x['NES'] is None and x['status']=='no_protein_input' for x in r['rows'] if x['analysis_type']=='protein'))

    def test_cancellation_limits_and_organism_mismatch(self):
        d,res=fixture();copy=deepcopy(d)
        with self.assertRaises(InterruptedError):enrich(ptm=d,organism='mmu',resources=res,cancelled=lambda:True)
        with self.assertRaises(ValueError):enrich(ptm=d,organism='hsa',resources=res)
        with self.assertRaises(ValueError):enrich(ptm=d,organism='mmu',resources=res,config=Config(max_features=1))
        with self.assertRaises(ValueError):enrich(ptm=d,organism='mmu',resources=res,config=Config(correl_type='rank'))
        self.assertEqual(copy,d)

    def test_unknown_zero_empty_and_stable_collection_ranks(self):
        d,res=fixture();r=enrich(ptm=d,comparisons=['A'],organism='mmu',resources=res)
        from MapKinase_WebApp.enrichment.service import rank_results
        k=rank_results(r['rows'],['kegg']);self.assertEqual([x['pathway_id'] for x in k],['p1','p1'])
        self.assertTrue(all(x['absolute_NES_rank']==1 for x in k if x['status']=='scored'))
        empty=MeasurementInput((),('A',),'mmu');r=enrich(ptm=empty,organism='mmu',resources=res);self.assertTrue(all(x['status']=='no_valid_measurements' for x in r['rows'] if x['analysis_type']=='ptm'))

class ResourceTests(unittest.TestCase):
    def test_cst_uses_species_specific_saved_accessions_and_scores(self):
        with TemporaryDirectory() as directory:
            repo = Path(directory)
            root = repo / 'stored_pathways/cst'
            root.mkdir(parents=True)
            (root / 'Test pathway.ai').touch()
            nodes = [{
                'human_uniprot_ids': ['P50'],
                'mouse_orthologs': [{'human_uniprot': 'P50', 'original_uniprot': 'P0',
                                     'added_swiss_prot_ids': ['P1']}],
                'rat_orthologs': [{'human_uniprot': 'P50', 'original_uniprot': 'P60'}],
            }]
            for index in range(2, 12):
                nodes.append({'human_uniprot_ids': ['P50'], 'mouse_orthologs': [
                    {'human_uniprot': 'P50', 'original_uniprot': f'P{index}'}]})
            nodes.extend([
                {'human_uniprot_ids': ['P99'], 'excludedFromProteinMapping': True},
                {'human_uniprot_ids': ['P98'], 'shapeType': 'text'},
                {'label': 'P97'},
            ])
            (root / 'Test pathway.mapkinase.json').write_text(json.dumps({'nodes': nodes}), encoding='utf-8')
            mapper = FixtureMapper()
            mouse, _, _ = load_pathways(repo, mapper, ('cst',), 'mmu')
            human, _, _ = load_pathways(repo, mapper, ('cst',), 'hsa')
            rat, _, _ = load_pathways(repo, mapper, ('cst',), 'rno')
            self.assertEqual(mouse[0].pathway_id, 'cst_test_pathway')
            self.assertEqual(mouse[0].proteins, {f'P{i}' for i in range(12)})
            self.assertEqual(human[0].proteins, {'P50'})
            self.assertEqual(rat[0].proteins, {'P60'})
            self.assertEqual(load_pathways(repo, mapper, ('cst',), 'dme')[0], [])
            data, _ = fixture()
            result = enrich(protein=data, ptm=data, comparisons=['A'], organism='mmu', databases=('cst',), resources=(mapper, mouse))
            self.assertEqual({row['analysis_type'] for row in result['rows']}, {'protein', 'ptm'})
            self.assertTrue(all(row['database'] == 'cst' and row['measured_genes'] == 12 and row['status'] == 'scored' for row in result['rows']))

    def test_primary_mouse_mapping_does_not_expand_paralog_crosslinks(self):
        mapper=Mapper(ROOT,'mmu')
        self.assertEqual(mapper.resolve('P02088','')[0],'ENTREZ:15129')
        self.assertEqual(mapper.resolve('Q9CQC7','')[0],'ENTREZ:68194')

    def test_remaining_local_organisms_and_non_numeric_kegg_ids(self):
        for org in ['rno','dme','sce']:
            mapper=Mapper(ROOT,org);paths,_,_=load_pathways(ROOT,mapper,('kegg','wikipathways'),org)
            self.assertTrue(any(p.genes for p in paths));self.assertTrue(any(mapper.up.values()))
            self.assertTrue(any(set(mapper.up[a])&set().union(*(p.genes for p in paths)) for a in list(mapper.up)[:100]))

    def test_human_mouse_isoform_and_pathway_membership(self):
        for org in ['hsa','mmu']:
            mapper=Mapper(ROOT,org);paths,summary,audit=load_pathways(ROOT,mapper,('kegg','wikipathways'),org)
            self.assertTrue(paths);self.assertEqual({p.organism for p in paths},{org})
            acc=next(a for a,g in mapper.up.items() if len(g)==1)
            self.assertEqual(mapper.accession_genes(acc+'-999'),mapper.accession_genes(acc))
            self.assertEqual(mapper.resolve(acc.lower(),'')[0],mapper.resolve(acc,'')[0])
            self.assertEqual(mapper.resolve('NOT_KNOWN','')[1],'unmapped')
            self.assertTrue(any(p.genes for p in paths));self.assertEqual({p.source for p in paths},{'kegg','wikipathways'})
            with self.assertRaises(ValueError):mapper.kegg_gene(('mmu' if org=='hsa' else 'hsa')+':1')

if __name__=='__main__':unittest.main()
