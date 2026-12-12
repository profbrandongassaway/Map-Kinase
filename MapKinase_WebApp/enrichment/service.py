"""Session-owned protein GC-max and PTM GCR analyses, independent of viewer state.

Inputs are validated signed fold changes, never intensities or UI node lists.
No global caches, workers, statistical significance or imputation. The only
file writes are pathways.py saving parsed index memberships for reuse.
"""
from contextlib import contextmanager
from dataclasses import dataclass,asdict
from pathlib import Path
from copy import deepcopy
from collections import Counter
import hashlib,json,math,threading
import numpy as np
from scipy.sparse import csr_matrix
from MapKinase_WebApp.mk_selection_rules import comparison_headers,aligned_columns,finite_value
from .mapping import Mapper,tokens
from .pathways import load_pathways
from .kernel import Context,native_bootstrap
from ._human_mapping import sha256


@dataclass(frozen=True)
class Config:
    seed:int=1
    bootstrap_iterations:int=1000
    batch_size:int=32
    minimum_genes:int=10
    weight:float=.75
    correl_type:str='z.score'
    statistic:str='area.under.RES'
    ambiguity_policy:str='exclude'
    max_features:int=100000
    max_pathways:int=5000
    max_comparisons:int=32
    max_feature_comparisons:int=200000
    max_result_rows:int=40000

    def validate(self):
        if (self.weight,self.correl_type,self.statistic,self.minimum_genes)!=(.75,'z.score','area.under.RES',10):
            raise ValueError('Only validated weight .75, z.score, area.under.RES, minimum 10 genes are supported')
        for n in [self.seed,self.bootstrap_iterations,self.batch_size,self.max_features,self.max_pathways,self.max_comparisons,self.max_feature_comparisons,self.max_result_rows]:
            if type(n) is not int or n<0:raise ValueError('Integer nonnegative configuration required')
        if not 1<=self.bootstrap_iterations<=10000 or not 1<=self.batch_size<=32:raise ValueError('Invalid bootstrap/batch budget')
        if self.max_features>100000 or self.max_pathways>5000 or self.max_comparisons>32:raise ValueError('Resource ceiling exceeded')
        if self.max_feature_comparisons>200000 or self.max_result_rows>40000:raise ValueError('Combined workload ceiling exceeded')
        if self.ambiguity_policy not in {'exclude','retain_reported'}:raise ValueError('Unknown ambiguity policy')


@dataclass(frozen=True)
class MeasurementInput:
    records:tuple
    comparisons:tuple
    organism:str


def from_table(dataset, *, organism, comparison_columns, accession_column=None,
               site_column=None, modification='phosphorylation',measurement_id_column=None,modified_peptide_column=None):
    """Adapt the complete validated app table using explicit canonical->source names.

    For PTMs supply site_column. Optional measurement_id, modified_peptide and
    source_row_ids provide event evidence; display labels are never gene mappings.
    """
    headers=comparison_headers(dataset.get('headers',dataset.get('data_headers',[])))
    if len(set(headers))!=len(headers):raise ValueError('Duplicate table headers')
    aligned_columns(list(comparison_columns.values()),headers)
    accession_column=accession_column or headers[0]
    if accession_column not in headers or (site_column is not None and site_column not in headers):raise ValueError('Missing identifier/site header')
    if any(c is not None and c not in headers for c in [measurement_id_column,modified_peptide_column]):raise ValueError('Missing declared identity evidence column')
    source=dataset.get('rows',dataset.get('data_rows',[]));ids=dataset.get('source_row_ids')
    if ids is not None and len(ids)!=len(source):raise ValueError('Source row ID length mismatch')
    records=[]
    for i,row in enumerate(source):
        if len(row)!=len(headers):raise ValueError('Invalid row width')
        f=dict(zip(headers,row))
        records.append(dict(accession=f[accession_column],site=f.get(site_column),modification=modification,
            dataset_id=dataset.get('dataset_id','input'),source_row_id=ids[i] if ids is not None else str(i),
            measurement_id=f.get(measurement_id_column or 'measurement_id'),modified_peptide=f.get(modified_peptide_column or 'modified_peptide'),
            values={name:f[column] for name,column in comparison_columns.items()}))
    return MeasurementInput(tuple(records),tuple(comparison_columns),organism)


def from_ptm_observations(dataset, *, organism, comparison_columns):
    """Accept all observations from normalized PTMDataset, never a display subset."""
    records=[]
    for o in dataset.observations:
        aligned_columns(list(comparison_columns.values()),list(o.measurements))
        records.append(dict(accession=o.source_accession,site=o.site_label,modification=o.modification_type,
            dataset_id=o.dataset_id,source_row_id=o.source_row_id,observation_id=o.observation_id,
            values={name:o.measurements[col] for name,col in comparison_columns.items()}))
    return MeasurementInput(tuple(records),tuple(comparison_columns),organism)


def _identity_text(value):
    if value is None:return None
    if isinstance(value,(float,np.floating)) and not np.isfinite(value):return None
    text=str(value).strip()
    return None if text.upper() in {'','NA','NAN','NONE','<NA>'} else text


def _features(data,comparison,kind,mapper,config):
    ledger=[];candidates=[]
    for i,original in enumerate(data.records):
        f=dict(original);f['input_index']=i  # shallow: nested input values are only read, never changed
        for field in ['measurement_id','modified_peptide','site']:f[field]=_identity_text(f.get(field))
        acc=sorted({a.upper() for a in tokens(f.get('accession',''))});f['accession_tokens']=acc;mapped=[mapper.resolve(a,'') for a in acc]
        genes=set().union(*(set(r[2]) for r in mapped)) if mapped else set()
        gene=next(iter(genes)) if len(genes)==1 and all(r[0] for r in mapped) else None
        f['mapping_candidates']=sorted(genes);f['gene']=gene
        f['mapping_status']=('shared_accessions_one_gene' if len(acc)>1 else mapped[0][1]) if gene else ('ambiguous_mapping' if genes else 'unmapped_gene')
        supplied=f.get('values',{}).get(comparison)
        value=None if isinstance(supplied,(bool,np.bool_)) else finite_value(supplied);f['value']=value
        f['status']='candidate';f['identity_status']='not_applicable' if kind=='protein' else 'reported_identity_sequence_unverified'
        if not gene:f['status']=f['mapping_status']
        elif value is None:f['status']='invalid_quantitative_measurement'
        elif kind=='ptm' and not str(f.get('measurement_id') or f.get('site') or '').strip():f['status']='missing_ptm_identity'
        if f['status']=='candidate':candidates.append(f)
        ledger.append(f)
    if kind=='protein':
        winners={}
        for f in candidates:
            key=(-abs(f['value']),str(f.get('accession','')),f['input_index'])
            old=winners.get(f['gene'])
            if old is None or key<old[0]:winners[f['gene']]=(key,f)
        chosen={v[1]['input_index'] for v in winners.values()}
        for f in candidates:f['status']='included' if f['input_index'] in chosen else 'nonrepresentative_protein'
    else:
        groups={};peptides={}
        for f in candidates:
            if f.get('measurement_id'):
                key=('explicit_event',str(f['measurement_id']))
            else:
                key=('reported',str(f.get('dataset_id','input')),tuple(f['accession_tokens']),str(f.get('modification','')),str(f.get('site')),str(f.get('modified_peptide') or ''))
            groups.setdefault(key,[]).append(f)
            if f.get('modified_peptide'):peptides.setdefault((f.get('modification'),f['modified_peptide']),[]).append(f)
        ambiguous=set()
        for group in peptides.values():
            identities={(f.get('accession'),str(f.get('site'))) for f in group}
            events={f.get('measurement_id') for f in group}
            if len(identities)>1 and (None in events or len(events)>1):ambiguous.update(f['input_index'] for f in group)
        for group in groups.values():
            conflict=len({(f['gene'],f['value']) for f in group})>1
            if conflict:
                for f in group:f['status']='conflicting_measurement_identity'
                continue
            primary=group[0];primary['aliases']=[dict(accession=f.get('accession'),site=f.get('site'),source_row_id=f.get('source_row_id'),input_index=f['input_index']) for f in group]
            unresolved=any(f['input_index'] in ambiguous for f in group)
            primary['identity_status']='unresolved_shared_peptide' if unresolved else ('explicit_measurement_identity' if primary.get('measurement_id') else primary['identity_status'])
            primary['status']='ambiguous_ptm_identity' if unresolved and config.ambiguity_policy=='exclude' else 'included'
            for f in group[1:]:f['status']='duplicate_measurement';f['duplicate_of']=primary['input_index']
    return [f for f in candidates if f['status']=='included'],ledger


def rank_results(rows, databases=None):
    """Filter/re-rank owned score rows without rerunning randomization."""
    result=deepcopy([r for r in rows if databases is None or r['database'] in databases])
    groups={}
    for row in result:
        row['absolute_NES_rank']=None;row['rank_percentile']=None
        groups.setdefault((row['analysis_type'],row['comparison']),[]).append(row)
    for group in groups.values():
        good=[r for r in group if r['status']=='scored']
        good.sort(key=lambda r:-abs(r['NES']))
        for rank,r in enumerate(good,1):r.update(absolute_NES_rank=rank,rank_percentile=(rank-1)/max(1,len(good)-1))
    return result


_RUN_RESOURCES=threading.local()


@contextmanager
def shared_resources():
    """Inside this block, enrich() calls on this thread that load their own resources
    share one mapper and pathway load, freed when the block ends."""
    previous=getattr(_RUN_RESOURCES,'loaded',None);_RUN_RESOURCES.loaded={}
    try:yield
    finally:
        _RUN_RESOURCES.loaded=previous
        # Hand the run's freed memory back to the system now (Linux only).
        from MapKinase_WebApp.memory_release import release;release(collect=True)


def _load_resources(repo,organism,databases):
    loaded=getattr(_RUN_RESOURCES,'loaded',None);key=(str(repo),organism,databases)
    if loaded is not None and key in loaded:return loaded[key]
    mapper=Mapper(repo,organism);paths,resource_provenance,node_audit=load_pathways(repo,mapper,databases,organism)
    if loaded is not None:loaded[key]=(mapper,paths,resource_provenance,node_audit)
    return mapper,paths,resource_provenance,node_audit


def enrich(*, protein=None,ptm=None,comparisons=None,organism='hsa',databases=('kegg','wikipathways'),
           config=None,repo=None,cancelled=None,resources=None):
    """Return rows, per-analysis details and input/mapping provenance.

    resources=(mapper,pathways) optionally supplies immutable, organism-checked
    resources owned by the caller. No application/session/viewer object is used.
    Cancellation raises InterruptedError; caller can discard the owned run.
    """
    config=config or Config();config.validate();databases=tuple(databases)
    if not databases or any(x not in {'kegg','wikipathways','cst'} for x in databases):raise ValueError('Invalid databases')
    inputs={'protein':protein,'ptm':ptm}
    for data in inputs.values():
        if data is not None:
            if data.organism!=organism:raise ValueError('Input organism mismatch')
            if len(data.records)>config.max_features:raise ValueError('Feature limit exceeded')
            if len(set(data.comparisons))!=len(data.comparisons):raise ValueError('Duplicate comparison identifiers')
    names=list(comparisons) if comparisons is not None else list(dict.fromkeys(c for d in inputs.values() if d is not None for c in d.comparisons))
    if not names and all(d is None for d in inputs.values()):
        return dict(rows=[],details=[dict(analysis_type=k,comparison=None,status='no_'+k+'_input') for k in inputs],provenance=dict(parameters=asdict(config),significance='exploratory ranking only'))
    if not names or len(names)!=len(set(names)) or any(not isinstance(c,str) or not c for c in names):raise ValueError('Nonempty unique comparison identifiers required')
    if len(names)>config.max_comparisons:raise ValueError('Comparison limit exceeded')
    if sum(len(d.records)*sum(n in d.comparisons for n in names) for d in inputs.values() if d is not None)>config.max_feature_comparisons:raise ValueError('Combined feature/comparison limit exceeded')
    if resources is None:
        repo=Path(repo) if repo is not None else Path(__file__).resolve().parents[2]
        mapper,paths,resource_provenance,node_audit=_load_resources(repo,organism,databases)
    else:
        mapper,paths=resources;resource_provenance=[];node_audit=[]
        if mapper.organism!=organism:raise ValueError('Mapping organism mismatch')
        paths=[p for p in paths if p.source in databases]
    if any(p.organism!=organism for p in paths):raise ValueError('Pathway organism mismatch')
    if len(paths)>config.max_pathways:raise ValueError('Pathway limit exceeded')
    if len(paths)*len(names)*2>config.max_result_rows:raise ValueError('Result row limit exceeded')
    if len({(p.source,p.pathway_id) for p in paths})!=len(paths):raise ValueError('Duplicate pathway identifiers')
    genes=sorted(set().union(*(p.genes for p in paths))) if paths else []
    # Include measured genes outside every pathway in the score background.
    for data in inputs.values():
        if data:
            for f in data.records:
                for acc in tokens(f.get('accession','')):genes.extend(mapper.accession_genes(acc))
    genes=sorted(set(genes));lookup={g:i for i,g in enumerate(genes)}
    rr=[];cc=[]
    for i,p in enumerate(paths):
        for g in sorted(p.genes):rr.append(i);cc.append(lookup[g])
    matrix=csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(paths),len(genes)))
    rows=[];details=[]
    for kind,data in inputs.items():
      for comparison in names:
        if cancelled and cancelled():raise InterruptedError('Enrichment cancelled')
        availability='no_'+kind+'_input' if data is None else 'missing_comparison' if comparison not in data.comparisons else None
        features=[];ledger=[];context=None;diag={}
        if availability is None:
            features,ledger=_features(data,comparison,kind,mapper,config)
            if not features:availability='no_valid_measurements'
        if availability is None:
            values=np.array([f['value'] for f in features]);gids=np.array([lookup[f['gene']] for f in features],int)
            context=Context(values,gids,matrix,'z.score')
            nes,denom,reference,diag=native_bootstrap(context,config.bootstrap_iterations,config.seed,config.batch_size,cancelled)
            active=np.flatnonzero(context.eligible);finite=np.zeros(len(paths),int)
            finite[active]=np.isfinite(reference).sum(axis=1)
        # The feature records are not changed after this point, so the detail fields share
        # them instead of deep-copying them two or three times (a large copy for big datasets).
        details.append(dict(analysis_type=kind,comparison=comparison,status=availability or 'complete',features=features,feature_audit=ledger,
            excluded_or_collapsed=len(ledger)-len(features),status_counts=dict(Counter(f['status'] for f in ledger)),
            selected_representative_proteins=features if kind=='protein' else None,
            contributing_ptm_identities=[{k:f.get(k) for k in ['input_index','measurement_id','dataset_id','source_row_id','accession','site','modification','modified_peptide','gene','aliases','identity_status']} for f in features] if kind=='ptm' else None,
            bootstrap=diag,background_features=len(features),background_genes=len({f['gene'] for f in features})))
        for i,p in enumerate(paths):
            raw=None;score=None;direction=None;status=availability
            if context is not None:
                raw=float(context.raw[i]) if np.isfinite(context.raw[i]) else None
                if context.genes[i]<10:status='insufficient_measured_genes'
                elif not np.isfinite(context.raw[i]):status='undefined_raw_ES'
                elif finite[i]<config.bootstrap_iterations:status='insufficient_bootstrap_support'
                elif not np.isfinite(denom[i]) or denom[i]<=0:status='undefined_normalization_denominator'
                elif not np.isfinite(nes[i]):status='undefined_NES'
                else:score=float(nes[i]);direction='positive' if score>0 else 'negative' if score<0 else 'zero';status='scored'
            rows.append(dict(pathway_id=p.pathway_id,pathway_name=p.name,database=p.source,organism=organism,comparison=comparison,analysis_type=kind,
                raw_ES=raw,NES=score,direction=direction,annotated_genes=len(p.genes),measured_genes=int(context.genes[i]) if context else 0,
                measured_PTMs=int(context.ptms[i]) if context and kind=='ptm' else None,background_features=len(features),background_genes=len({f['gene'] for f in features}),
                parameters=asdict(config),seed=config.seed,bootstrap_iterations=config.bootstrap_iterations,status=status,reason=None if status=='scored' else status))
    rows=rank_results(rows)
    for source in databases:
        scoped=rank_results(rows,[source]);bykey={(r['analysis_type'],r['comparison'],r['pathway_id']):r for r in scoped}
        for r in rows:
            if r['database']==source:r['database_rank']=bykey[(r['analysis_type'],r['comparison'],r['pathway_id'])]['absolute_NES_rank']
    return dict(rows=rows,details=details,provenance=dict(resources=resource_provenance,pathway_mapping_audit=node_audit,
        mapping_files={str(p):sha256(p) for p in getattr(mapper,'files',[])},
        membership_sha256=hashlib.sha256(json.dumps([(p.source,p.pathway_id,p.organism,sorted(p.genes)) for p in paths],separators=(',',':')).encode()).hexdigest(),
        parameters=asdict(config),algorithm='ssGSEA3.0 native NES; corrected weighted area',significance='exploratory ranking only',
        input_sha256=hashlib.sha256(json.dumps({k:asdict(v) if v else None for k,v in inputs.items()},sort_keys=True,default=str).encode()).hexdigest()))
