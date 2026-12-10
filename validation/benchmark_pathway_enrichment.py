"""Opt-in real-data parity and isolated subprocess runtime/memory measurements."""
import argparse,json,sys,time,tracemalloc,subprocess,hashlib,platform,os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from MapKinase_WebApp.enrichment import Config,MeasurementInput,enrich
from MapKinase_WebApp.enrichment.kernel import Context,native_bootstrap
from MapKinase_WebApp.enrichment.mapping import Mapper
from MapKinase_WebApp.enrichment.pathways import load_pathways,Pathway
from validation.check_pathway_enrichment import FixtureMapper

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'validation_artifacts/pathway_enrichment';OUT.mkdir(parents=True,exist_ok=True)

def awasthi():
    # These processed inputs and frozen reference outputs are validation-owned;
    # the isolated research experiment is not needed to run this benchmark.
    data=ROOT/'validation/pathway_enrichment_benchmark/awasthi'
    metadata={}
    for version in ['protein_normalized','no_protein_normalization']:
        audit=pd.read_csv(data/'inputs'/f'{version}_identifier_audit.csv').fillna('')
        metadata[version]=audit[audit.excluded_reason.eq('')].set_index('feature',drop=False)
    mapper=Mapper(ROOT,'mmu');paths,provenance,_=load_pathways(ROOT,mapper,organism='mmu')
    summaries=[];refs=[]
    for version in ['protein_normalized','no_protein_normalization']:
      for tissue in ['heart','kidney','liver','lung']:
       for contrast in ['EGF_vs_vehicle','EGF_MEKi_vs_EGF']:
        key=f'awasthi_{version}_{tissue}_{contrast}'
        oldroot=data/'reference'
        old=pd.read_csv(oldroot/f'{key}_pathways.csv.gz');old=old[old.method=='native_NES'].reset_index(drop=True)
        cfg=json.loads((oldroot/f'{key}_complete.json').read_text());seed=cfg['native']['seed']
        effects=pd.read_csv(data/'inputs'/f'{version}_{tissue}_{contrast}_site_effects.csv',index_col=0)
        meta=metadata[version].join(effects);meta=meta[np.isfinite(meta.log2FC)]
        records=tuple(dict(accession=r.accession,site=r.feature.split('|')[-1],measurement_id=r.feature,values={contrast:r.log2FC}) for _,r in meta.iterrows())
        result=enrich(ptm=MeasurementInput(records,(contrast,),'mmu'),comparisons=[contrast],organism='mmu',resources=(mapper,paths),config=Config(seed=seed))
        scored=pd.DataFrame([r for r in result['rows'] if r['analysis_type']=='ptm'])
        assert scored.pathway_id.tolist()==old.pathway_id.tolist()
        np.testing.assert_allclose(scored.raw_ES.to_numpy(float),old.raw_es,rtol=2e-12,atol=2e-9,equal_nan=True)
        np.testing.assert_allclose(scored.NES.to_numpy(float),old.score,rtol=2e-12,atol=2e-9,equal_nan=True)
        np.testing.assert_array_equal(scored.measured_genes>=10,old.eligible_min10)
        np.testing.assert_allclose(scored.absolute_NES_rank.to_numpy(float),old.rank_min10,equal_nan=True,rtol=0,atol=0)
        summaries.append(dict(dataset=version,tissue=tissue,comparison=contrast,seed=seed,features=len(records),maximum_ES_error=float(np.nanmax(abs(scored.raw_ES.to_numpy(float)-old.raw_es))),maximum_NES_error=float(np.nanmax(abs(scored.NES.to_numpy(float)-old.score))),eligibility_equal=True,ranks_equal=True))
        scored[scored.pathway_id.isin(['mmu04010','mmu04012','mmu04014','mmu04151'])].assign(dataset=version,tissue=tissue).to_csv(OUT/f'{key}_reference_pathways.csv',index=False)
        print('Parity',version,tissue,contrast,flush=True)
    pd.DataFrame(summaries).to_csv(OUT/'awasthi_parity.csv',index=False)
    (OUT/'awasthi_resources.json').write_text(json.dumps(provenance,indent=2))

def workload(kind,sites,comparisons):
    rng=np.random.default_rng(91);genes=3000 if sites==15000 else 7000
    names=tuple('C'+str(i) for i in range(comparisons))
    paths=[Pathway(f'p{i}',f'fixture{i}','kegg' if i%2==0 else 'wikipathways',{'ENTREZ:'+str(g) for g in rng.choice(genes,50,replace=False)},'mmu') for i in range(300 if sites==15000 else 1100)]
    ptm=MeasurementInput(tuple(dict(accession='P'+str(i%genes),site=str(i),values={n:float(rng.normal()) for n in names}) for i in range(sites)),names,'mmu')
    protein=MeasurementInput(tuple(dict(accession='P'+str(i),values={n:float(rng.normal()) for n in names}) for i in range(genes)),names,'mmu')
    tracemalloc.start();start=time.perf_counter()
    result=enrich(protein=protein if kind in ['protein','combined'] else None,ptm=ptm if kind in ['ptm','combined'] else None,
        comparisons=names,organism='mmu',resources=(FixtureMapper(),paths))
    elapsed=time.perf_counter()-start;_,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    # OS peak working set includes NumPy/SciPy allocations and interpreter.
    if os.name=='nt':
        import ctypes
        from ctypes import wintypes
        class PMC(ctypes.Structure):
            _fields_=[('cb',wintypes.DWORD),('PageFaultCount',wintypes.DWORD)]+[(n,ctypes.c_size_t) for n in ['PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage']]
        pmc=PMC();pmc.cb=ctypes.sizeof(pmc)
        ctypes.windll.kernel32.GetCurrentProcess.restype=wintypes.HANDLE
        ctypes.windll.psapi.GetProcessMemoryInfo.argtypes=[wintypes.HANDLE,ctypes.POINTER(PMC),wintypes.DWORD]
        if not ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.windll.kernel32.GetCurrentProcess(),ctypes.byref(pmc),pmc.cb):raise RuntimeError('Cannot read peak memory')
        rss=pmc.PeakWorkingSetSize/2**20
    else:
        import resource
        rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(2**20 if sys.platform=='darwin' else 1024)
    row=dict(kind=kind,PTMs=sites if kind!='protein' else 0,genes=genes,pathways=len(paths),comparisons=comparisons,bootstrap_iterations=1000,seconds=elapsed,traced_peak_MiB=peak/2**20,process_peak_MiB=rss)
    (OUT/f'runtime_{kind}_{sites}_{comparisons}.json').write_text(json.dumps(row,indent=2));print(json.dumps(row),flush=True)

def bench():
    for size in [15000,40000]:
      for kind in ['protein','ptm','combined']:
        # Every measurement is in its own process; two comparisons exercise
        # independent backgrounds without concurrent workers.
        subprocess.run([sys.executable,'-B','-m','validation.benchmark_pathway_enrichment','--kind',kind,'--sites',str(size),'--comparisons','2'],cwd=ROOT,check=True)
    data=[json.loads(p.read_text()) for p in OUT.glob('runtime_*.json')]
    pd.DataFrame(data).to_csv(OUT/'runtime_memory.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--awasthi',action='store_true');p.add_argument('--bench',action='store_true');p.add_argument('--kind');p.add_argument('--sites',type=int,default=15000);p.add_argument('--comparisons',type=int,default=2);a=p.parse_args()
    if a.awasthi:awasthi()
    elif a.bench:bench()
    elif a.kind:workload(a.kind,a.sites,a.comparisons)
