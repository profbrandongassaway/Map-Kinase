"""Session-owned submitted-data jobs and cheap views over individual NES results."""
import asyncio
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from dataclasses import asdict,dataclass
import hashlib,json,math,threading
from .service import Config,MeasurementInput,from_table,enrich,shared_resources
from MapKinase_WebApp.mk_selection_rules import comparison_headers

# One running native analysis per process; waiting sessions do not occupy workers
# or an executor queue. Cancellation releases admission only after the worker ends.
_WORKERS=ThreadPoolExecutor(max_workers=1,thread_name_prefix='pathway-enrichment')
_ADMISSION=threading.BoundedSemaphore(1)


def _adapt(dataset,organism,ptm=False,index=0):
    if not dataset or not dataset.get('headers'):return None
    dataset=deepcopy(dataset)
    columns=[h for h in comparison_headers(dataset['headers']) if h.startswith('C:')]
    measured=dataset.get('measured_comparison_indices')
    if measured is not None:columns=[h for i,h in enumerate(columns,1) if i in measured]
    if not columns:return None
    if ptm:dataset.setdefault('dataset_id',f'ptm-{index}')
    return from_table(dataset,organism=organism,comparison_columns={h:h for h in columns},
        accession_column=dataset['headers'][0],site_column=dataset['headers'][1] if ptm else None,
        modification=dataset.get('modification_type','phosphorylation'))


def prepare_submission(protein,ptms,organism,config=None):
    config=config or Config();config.validate()
    p=_adapt(protein,organism)
    adapted=[(i,source,a) for i,source in enumerate(ptms or ()) if (a:=_adapt(source,organism,True,i)) is not None]
    ids=[data.records[0]['dataset_id'] if data.records else (source.get('dataset_id') or f'ptm-{i}') for i,source,data in adapted]
    if len(ids)!=len(set(ids)):raise ValueError('Independent PTM uploads require distinct dataset IDs')
    datasets=[dict(id=identifier,name=(source.get('name') or source.get('source_label') or identifier),input=data)
              for identifier,(_,source,data) in zip(ids,adapted)]
    workload=sum(len(data.records)*len(data.comparisons) for data in [p,*(d['input'] for d in datasets)] if data)
    if workload>config.max_feature_comparisons:raise ValueError('Combined feature/comparison limit exceeded')
    # Canonical uploads may include intentionally missing columns. Preserve their
    # declared original order while calculating only each input's actual coverage.
    names=list(dict.fromkeys(h for d in [protein,*(ptms or ())] if d for h in comparison_headers(d.get('headers',[])) if h.startswith('C:')))
    payload=dict(protein=p,ptm_datasets=datasets,comparisons=names,organism=organism,config=config)
    signature=hashlib.sha256(json.dumps(dict(protein=asdict(p) if p else None,ptm_datasets=[dict(id=d['id'],name=d['name'],input=asdict(d['input'])) for d in datasets],comparisons=names,organism=organism,config=asdict(config)),sort_keys=True,default=str).encode()).hexdigest()
    return payload,signature


def enrich_independent(*,protein=None,ptm_datasets=(),comparisons=None,organism='hsa',config=None,cancelled=None):
    """Sequential, independently bootstrapped analyses using the validated backend."""
    result={'rows':[],'details':[],'provenance':{'datasets':{}}}
    jobs=[('protein',None,protein)] if protein is not None else []
    jobs.extend(('ptm',d,d['input']) for d in ptm_datasets)
    # Every dataset in this run shares one mapper and pathway load, freed when the run ends.
    with shared_resources():
        for kind,dataset,data in jobs:
            if cancelled and cancelled():raise InterruptedError('Enrichment cancelled')
            part=enrich(protein=data if kind=='protein' else None,ptm=data if kind=='ptm' else None,
                        comparisons=data.comparisons,organism=organism,databases=('kegg','wikipathways','cst'),
                        config=config,cancelled=cancelled)
            for row in part['rows']:
                if row['analysis_type']==kind:
                    row['dataset_id']=dataset['id'] if dataset else None
                    result['rows'].append(row)
            for detail in part['details']:
                if detail['analysis_type']==kind:
                    detail['dataset_id']=dataset['id'] if dataset else None
                    result['details'].append(detail)
            result['provenance']['datasets'][dataset['id'] if dataset else 'protein']=part['provenance']
    return result


@dataclass(frozen=True)
class Ticket:
    generation:int
    payload:dict
    signature:str
    cancelled:threading.Event


class EnrichmentSession:
    def __init__(self,runner=None):
        self.runner=runner or enrich_independent;self.generation=0;self.signature=None;self.result=None;self.ticket=None;self.closed=False

    def invalidate(self):
        if self.ticket:self.ticket.cancelled.set()
        self.generation+=1;self.signature=None;self.result=None;self.ticket=None

    def close(self):
        self.invalidate();self.closed=True

    def begin(self,protein,ptms,organism,config=None):
        if self.closed:raise RuntimeError('Session closed')
        payload,signature=prepare_submission(protein,ptms,organism,config)
        if signature==self.signature and (self.result is not None or self.ticket is not None):return None
        self.invalidate();self.signature=signature
        ticket=Ticket(self.generation,payload,signature,threading.Event());self.ticket=ticket
        return ticket

    async def compute(self,ticket):
        try:
            while not _ADMISSION.acquire(blocking=False):
                if ticket.cancelled.is_set():raise InterruptedError('Enrichment cancelled')
                await asyncio.sleep(.05)
            if ticket.cancelled.is_set():
                _ADMISSION.release();raise InterruptedError('Enrichment cancelled')
            try:future=_WORKERS.submit(self.runner,**ticket.payload,cancelled=ticket.cancelled.is_set)
            except BaseException:
                _ADMISSION.release();raise
            future.add_done_callback(lambda _: _ADMISSION.release())
            return await asyncio.wrap_future(future)
        except asyncio.CancelledError:
            ticket.cancelled.set();raise

    def commit(self,ticket,result):
        if self.closed or ticket.generation!=self.generation or ticket.cancelled.is_set():return False
        self.result=result;self.ticket=None;return True


def table_view(result,original_order,selected_comparisons,multi=False,dataset_id=None):
    """Maximum-|individual NES| summaries; no new normalization/randomization.

    Equal magnitudes keep original comparison order, independently per analysis.
    Unavailable rows never fall back to another comparison in single mode.
    """
    selected=set(selected_comparisons)
    order=[c for c in original_order if c in selected]
    position={c:i for i,c in enumerate(order)};groups={}
    for row in (result or {}).get('rows',[]):
        if row['comparison'] in position and (row['analysis_type']=='protein' or row.get('dataset_id')==dataset_id):
            groups.setdefault((row['database'],row['pathway_id'],row['analysis_type']),[]).append(row)
    rows=[]
    for _,candidates in groups.items():
        candidates.sort(key=lambda r:position[r['comparison']])
        finite=[r for r in candidates if r.get('status')=='scored' and isinstance(r.get('NES'),(int,float)) and math.isfinite(r['NES'])]
        chosen=max(finite,key=lambda r:abs(r['NES'])) if finite and multi else (candidates[0] if candidates else None)
        if chosen is None:continue
        row=deepcopy(chosen)
        if multi and not finite:row['NES']=None
        row.update(summary_kind='maximum_absolute_individual_NES' if multi else 'individual_NES',
                   source_comparison=chosen['comparison'] if finite else None,selected_comparisons=order)
        rows.append(row)
    maps={'kegg':{},'wikipathways':{},'cst':{}}
    for row in rows:
        source=row['database'];pid=row['pathway_id'];label='prot' if row['analysis_type']=='protein' else 'phos'
        entry=maps.setdefault(source,{}).setdefault(pid.lower(),dict(pathway_source=source,pathway_id=pid,name=row['pathway_name']))
        entry[label+'_nes']=row.get('NES');entry[label+'_comparison']=row.get('source_comparison')
        entry[label+'_result']=row
    return maps,[deepcopy(r) for m in maps.values() for r in m.values()]


def cache_payload(ticket,result):
    names=ticket.payload['comparisons'];by_fc={};downloads={}
    datasets=[dict(id=d['id'],name=d['name']) for d in ticket.payload['ptm_datasets']]
    default=datasets[0]['id'] if datasets else None
    for c in names:by_fc[c],downloads[c]=table_view(result,names,[c],dataset_id=default)
    return dict(status='ssGSEA3.0 enrichment complete.',state='complete',species_code=ticket.payload['organism'],
                fc_columns=names,results_by_fc=by_fc,download_rows_by_fc=downloads,backend_result=result,
                ptm_datasets=datasets,default_ptm_dataset=default,signature=ticket.signature,generation=ticket.generation)


def cached_view(cache,selected_fc,multi=False,displayed=None,dataset_id=None):
    names=cache.get('fc_columns',[])
    dataset_id=dataset_id if dataset_id is not None else cache.get('default_ptm_dataset')
    if multi:return table_view(cache.get('backend_result'),names,names if displayed is None else displayed,True,dataset_id)
    if dataset_id!=cache.get('default_ptm_dataset'):
        return table_view(cache.get('backend_result'),names,[selected_fc],dataset_id=dataset_id)
    return cache.get('results_by_fc',{}).get(selected_fc,{}),cache.get('download_rows_by_fc',{}).get(selected_fc,[])
