"""Submission/cache integration tests; production numerics remain in their suite."""
import asyncio,unittest,threading
from copy import deepcopy
from MapKinase_WebApp.enrichment.session import EnrichmentSession,prepare_submission,cache_payload,cached_view,table_view,enrich_independent
from unittest.mock import patch
from MapKinase_WebApp.enrichment import Config,enrich
from MapKinase_WebApp.enrichment.pathways import Pathway
from validation.check_pathway_enrichment import FixtureMapper
from MapKinase_WebApp.mk_input_mapping import canonicalize


def tables():
    protein=dict(headers=['Acc','Gene','C:A','C:B'],rows=[['P'+str(i),'g',i/30-1,1-i/30] for i in range(30)])
    ptm=dict(dataset_id='sites',headers=['Acc','Site','C:B','C:A'],rows=[['P'+str(i%30),str(i),i/60-1,1-i/60] for i in range(90)])
    return protein,ptm


def scores():
    rows=[]
    for kind,values in [('protein',[2.,-3.,None]),('ptm',[-1.,.8,4.])]:
        for comparison,value in zip(['C:A','C:B','C:C'],values):
            rows.append(dict(database='kegg',pathway_id='p1',pathway_name='path',analysis_type=kind,comparison=comparison,NES=value,status='scored' if value is not None else 'insufficient_measured_genes'))
    return {'rows':rows,'details':[{'audit':'preserved'}]}


class Views(unittest.TestCase):
    def test_comparison_union_preserves_unicode_and_scale_distinctions(self):
        from MapKinase_WebApp.mk_input_mapping import comparison_identity
        self.assertEqual(comparison_identity('DrugA_log2FC'),comparison_identity('DrugA-log2FC'))
        self.assertNotEqual(comparison_identity('DrugA_log2FC'),comparison_identity('DrugA_FC'))
        self.assertNotEqual(comparison_identity('\u80be1'),comparison_identity('\u809d1'))

    def test_ptm_only_mapping_profile_round_trip_and_invalid_auxiliary_fields(self):
        from validation.check_multi_ptm_input import profile
        from MapKinase_WebApp.mk_input_mapping_server import _validate_settings_document
        doc=_validate_settings_document(profile(1));ref=lambda name:dict(header=name,occurrence=0)
        doc['datasets']={'ptm':{'columns':{'uniprot':ref('Acc'),'site':ref('Site'),'comparison':[ref('A')]}}}
        doc['comparisons'][0]['protein']=None;doc['comparisons'][0]['ptm_fill']=ref('A')
        clean=_validate_settings_document(doc);self.assertEqual(_validate_settings_document(clean),clean)
        clean['datasets']['ptm']['columns']['gene']=ref('Gene Name')
        self.assertEqual(_validate_settings_document(clean),clean)
        clean['comparisons'][0]['protein_outline']=ref('bad')
        with self.assertRaises(ValueError):_validate_settings_document(clean)

    def test_multi_sign_independent_winners_and_selected_set(self):
        r=scores();before=deepcopy(r)
        maps,_=table_view(r,['C:A','C:B','C:C'],['C:B','C:A'],True);p=maps['kegg']['p1']
        self.assertEqual((p['prot_nes'],p['prot_comparison']),(-3.,'C:B'))
        self.assertEqual((p['phos_nes'],p['phos_comparison']),(-1.,'C:A'))
        maps,_=table_view(r,['C:A','C:B','C:C'],['C:A','C:B','C:C'],True)
        self.assertEqual(maps['kegg']['p1']['phos_nes'],4.)
        self.assertEqual(r,before)

    def test_ties_follow_original_order_missing_and_zero(self):
        r=scores();r['rows'][1]['NES']=-2.
        maps,_=table_view(r,['C:A','C:B','C:C'],['C:B','C:A'],True)
        self.assertEqual(maps['kegg']['p1']['prot_comparison'],'C:A')
        maps,_=table_view(r,['C:A','C:B','C:C'],['C:C'])
        self.assertIsNone(maps['kegg']['p1']['prot_nes'])
        self.assertIsNone(maps['kegg']['p1']['prot_comparison'])
        r['rows'][0]['NES']=0.
        maps,_=table_view(r,['C:A'],['C:A'],True)
        self.assertEqual(maps['kegg']['p1']['prot_nes'],0.)

    def test_absent_comparison_has_no_first_available_fallback(self):
        maps,rows=table_view(scores(),['C:A','C:B'],['not-uploaded'])
        self.assertFalse(rows);self.assertFalse(maps['kegg'])

    def test_reordered_and_intentionally_missing_upload_coverage(self):
        p,t=tables();p['measured_comparison_indices']=[1]
        payload,_=prepare_submission(p,[t],'mmu')
        self.assertEqual(payload['protein'].comparisons,('C:A',))
        self.assertEqual(payload['ptm_datasets'][0]['input'].records[0]['values'],{'C:B':-1.,'C:A':1.})
        self.assertEqual(payload['comparisons'],['C:A','C:B'])
        payload,_=prepare_submission(None,[t],'mmu');self.assertIsNone(payload['protein'])
        payload,_=prepare_submission(p,[],'mmu');self.assertFalse(payload['ptm_datasets'])

    def test_separate_upload_ids_and_comparison_coverage(self):
        p,a=tables();b=deepcopy(a);a['dataset_id']='phos-1';b['dataset_id']='phos-2'
        b['headers']=['Acc','Site','C:A'];b['rows']=[[row[0],row[1],row[3]] for row in b['rows']]
        payload,_=prepare_submission(p,[a,b],'mmu')
        self.assertEqual([d['id'] for d in payload['ptm_datasets']],['phos-1','phos-2'])
        self.assertEqual([d['input'].comparisons for d in payload['ptm_datasets']],[('C:B','C:A'),('C:A',)])
        with self.assertRaises(ValueError):prepare_submission(p,[a,a],'mmu')

    def test_explicit_missing_protein_comparison_keeps_numeric_validation(self):
        source=dict(headers=['Acc','Gene','A'],rows=[['P1','g','1.2']],row_numbers=[2])
        data,_=canonicalize(source,'protein',['uniprot','gene','comparison'],[dict(id='a',label='A'),dict(id='b',label='B')],{'a':2,'b':None},{})
        self.assertEqual(data['measured_comparison_indices'],[1]);self.assertEqual(data['rows'][0][-1],'NA')


class Jobs(unittest.IsolatedAsyncioTestCase):
    async def test_input_submit_once_and_cheap_table_navigation(self):
        calls=[]
        def runner(**kw):calls.append(kw);return scores()
        state=EnrichmentSession(runner);p,t=tables();ticket=state.begin(p,[t],'mmu')
        self.assertTrue(state.commit(ticket,await state.compute(ticket)))
        cache=cache_payload(ticket,state.result)
        for _ in range(5):
            cached_view(cache,'C:A');cached_view(cache,'C:B');cached_view(cache,'C:A',True,['C:A','C:B'])
        self.assertEqual(len(calls),1);self.assertIsNone(state.begin(p,[t],'mmu'))
        self.assertTrue(state.result['details'])
        state.close()

    async def test_replacement_reset_failure_and_no_cross_session_result(self):
        p,t=tables();a=EnrichmentSession(lambda **kw:scores());b=EnrichmentSession(lambda **kw:scores())
        old=a.begin(p,[t],'mmu');newp=deepcopy(p);newp['rows'][0][2]=999
        new=a.begin(newp,[t],'mmu');self.assertTrue(old.cancelled.is_set());self.assertFalse(a.commit(old,scores()))
        self.assertTrue(a.commit(new,await a.compute(new)));self.assertIsNone(b.result)
        a.invalidate();self.assertIsNone(a.result)
        bad=EnrichmentSession(lambda **kw:(_ for _ in ()).throw(ValueError('failed')))
        ticket=bad.begin(p,[],'mmu')
        with self.assertRaises(ValueError):await bad.compute(ticket)
        self.assertIsNone(bad.result)
        bad.close();a.close();b.close()

    async def test_native_backend_submission_integration_and_no_viewer_state(self):
        p,t=tables();calls=[]
        paths=[Pathway('p1','one','kegg',{'ENTREZ:'+str(i) for i in range(12)},'mmu')]
        def runner(**kw):calls.append(1);return enrich_independent(**kw)
        state=EnrichmentSession(runner);ticket=state.begin(p,[t],'mmu')
        with patch('MapKinase_WebApp.enrichment.session.enrich',side_effect=lambda **kw:enrich(**kw,resources=(FixtureMapper(),paths))):
            result=await state.compute(ticket)
        state.commit(ticket,result);cache=cache_payload(ticket,result)
        self.assertEqual(set(cache['results_by_fc']),{'C:A','C:B'})
        self.assertEqual(len(result['rows']),4)
        before=deepcopy(result['rows']);cached_view(cache,'C:B');cached_view(cache,'C:A',True,['C:A','C:B'])
        self.assertEqual(result['rows'],before);self.assertEqual(calls,[1]);state.close()

    async def test_independent_ptm_background_and_cached_switch(self):
        p,a=tables();b=deepcopy(a);a['dataset_id']='phos-1';b['dataset_id']='phos-2'
        b['name']='Second phosphorylation';b['rows']=[[row[0],row[1],-row[2],-row[3]] for row in b['rows']]
        paths=[Pathway('p1','one','kegg',{'ENTREZ:'+str(i) for i in range(12)},'mmu')]
        calls=[]
        def scoped(**kw):calls.append(kw['ptm'].records[0]['dataset_id'] if kw['ptm'] else 'protein');return enrich(**kw,resources=(FixtureMapper(),paths))
        with patch('MapKinase_WebApp.enrichment.session.enrich',side_effect=scoped):
            state=EnrichmentSession();ticket=state.begin(p,[a,b],'mmu');result=await state.compute(ticket)
            state.commit(ticket,result);cache=cache_payload(ticket,result)
            first,_=cached_view(cache,'C:A',dataset_id='phos-1')
            second,_=cached_view(cache,'C:A',dataset_id='phos-2')
            self.assertNotEqual(first['kegg']['p1']['phos_nes'],second['kegg']['p1']['phos_nes'])
            self.assertEqual(first['kegg']['p1']['prot_nes'],second['kegg']['p1']['prot_nes'])
            cached_view(cache,'C:A',True,['C:A','C:B'],'phos-2')
            self.assertEqual(calls,['protein','phos-1','phos-2'])
            solo=EnrichmentSession();solo_ticket=solo.begin(p,[a],'mmu');solo_result=await solo.compute(solo_ticket)
            solo_cache=cache_payload(solo_ticket,solo_result)
            self.assertEqual(first['kegg']['p1']['phos_nes'],cached_view(solo_cache,'C:A')[0]['kegg']['p1']['phos_nes'])
            state.close();solo.close()

    async def test_dataset_removal_and_replacement_invalidate_old_generation(self):
        p,a=tables();b=deepcopy(a);a['dataset_id']='one';b['dataset_id']='two'
        state=EnrichmentSession(lambda **kw:scores())
        old=state.begin(p,[a,b],'mmu')
        removed=state.begin(p,[a],'mmu')
        self.assertTrue(old.cancelled.is_set())
        self.assertFalse(state.commit(old,scores()))
        self.assertEqual([d['id'] for d in removed.payload['ptm_datasets']],['one'])
        replacement=deepcopy(a);replacement['rows'][0][2]=42
        fresh=state.begin(p,[replacement],'mmu')
        self.assertTrue(removed.cancelled.is_set())
        self.assertNotEqual(fresh.signature,removed.signature)
        state.close()

    async def test_worker_admission_stays_bounded_during_cancellation(self):
        started=threading.Event();release=threading.Event();second_started=threading.Event()
        def stubborn(**kw):started.set();release.wait(3);return scores()
        first=EnrichmentSession(stubborn);second=EnrichmentSession(lambda **kw:(second_started.set(),scores())[1]);p,t=tables()
        task=asyncio.create_task(first.compute(first.begin(p,[t],'mmu')))
        while not started.is_set():await asyncio.sleep(.01)
        first.invalidate();task.cancel()
        try:await task
        except asyncio.CancelledError:pass
        other=asyncio.create_task(second.compute(second.begin(p,[t],'mmu')))
        await asyncio.sleep(.1);self.assertFalse(second_started.is_set())
        release.set();await other;self.assertTrue(second_started.is_set());first.close();second.close()

if __name__=='__main__':unittest.main()
