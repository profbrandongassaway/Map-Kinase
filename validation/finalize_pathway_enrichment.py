"""Publish compact, reviewable validation evidence without copying raw uploads."""
from pathlib import Path
import json,hashlib,sys,platform,shutil,importlib.metadata
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'validation_artifacts/pathway_enrichment'
DEST=ROOT/'validation/pathway_enrichment_fixtures'

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    a=pd.read_csv(OUT/'awasthi_parity.csv');runtime=pd.read_csv(OUT/'runtime_memory.csv')
    assert len(a)==16 and a.eligibility_equal.all() and a.ranks_equal.all()
    assert a.maximum_ES_error.max()<2e-9 and a.maximum_NES_error.max()<2e-9
    assert len(runtime)==6 and (runtime.bootstrap_iterations==1000).all()
    assert len(list(OUT.glob('awasthi_*_reference_pathways.csv')))==16
    for f in ['final_backend_tests.log','backend_regression_tests.log','browser_regression_tests.log']:
        raw=(OUT/f).read_bytes()
        text=raw.decode('utf-16' if raw[:2] in [b'\xff\xfe',b'\xfe\xff'] else 'utf-8',errors='replace')
        assert '\nOK' in text and 'FAILED (' not in text,f
    for name in ['awasthi_parity.csv','runtime_memory.csv']:
        shutil.copyfile(OUT/name,DEST/name)
    refs=pd.concat([pd.read_csv(p) for p in sorted(OUT.glob('awasthi_*_reference_pathways.csv'))],ignore_index=True)
    refs.to_csv(DEST/'awasthi_reference_pathways.csv',index=False)
    manifest=dict(status='passed',python=sys.version,platform=platform.platform(),packages={p:importlib.metadata.version(p) for p in ['numpy','pandas','scipy']},
        production_sources={str(p.relative_to(ROOT)):digest(p) for p in (ROOT/'MapKinase_WebApp/enrichment').glob('*') if p.is_file()},
        requirements_sha256=digest(ROOT/'requirements.txt'),validation_sources={str(p.relative_to(ROOT)):digest(p) for p in [ROOT/'validation/check_pathway_enrichment.py',ROOT/'validation/benchmark_pathway_enrichment.py']},
        awasthi_comparisons=16,maximum_ES_error=float(a.maximum_ES_error.max()),maximum_NES_error=float(a.maximum_NES_error.max()),
        ranks_and_eligibility='exact',tests=dict(new_backend=16,existing_inventory_and_backend=30,existing_browser=5,total=51),
        import_isolation='No experiments, shiny, viewer or environment mutation on production import',
        real_protein_limitation='Protein export scale/provenance unverified; deterministic signed protein fixtures used instead.',
        timing_scope='API with prebuilt synthetic membership/resources, two comparisons; tracemalloc enabled. Independent process peak working set includes interpreter and fixture construction. Excludes local annotation-loading time.',
        logs={f:digest(OUT/f) for f in ['final_backend_tests.log','backend_regression_tests.log','browser_regression_tests.log']})
    (DEST/'backend_validation_summary.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps({k:v for k,v in manifest.items() if k in ['status','awasthi_comparisons','maximum_ES_error','maximum_NES_error','tests']},indent=2))

if __name__=='__main__':main()
