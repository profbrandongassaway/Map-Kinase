"""Exercise real member-selection and hidden-site recovery context-menu actions."""
import copy
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from validation.runner import run,write_json


def main(output=None):
    output=Path(output if output is not None else sys.argv[1]).resolve()
    output.mkdir(parents=True,exist_ok=True)
    results=[]
    for backend,file in [('CST','example_cst.json'),('KEGG','example_kegg.json'),('WikiPathways','example_wikipathways.json')]:
        base=json.loads((ROOT/'validation'/file).read_text(encoding='utf-8'))
        base['_config_dir']=str(ROOT/'validation')
        for action in ['select-beta','recover-site10']:
            cfg=copy.deepcopy(base)
            cfg['browser']['validation_action']=action
            if action=='select-beta':cfg['inputs']['protein']='fixtures/family.csv'
            else:
                cfg['inputs']['ptm']='fixtures/sites.csv'
                cfg['regulatory_annotations']='fixtures/regulatory.json'
            directory=output/backend/action
            result=run(cfg,directory)
            checks=[];assertions=[]
            def check(name,actual,expected):
                assertions.append({'assertion':name,'actual':actual,'expected':expected,'passed':actual==expected})
            if result['status']=='COMPLETE':
                actual=json.loads((directory/'after_action.json').read_text())
                node=actual['nodes'][0]
                if action=='select-beta':
                    check('Selected accession after menu choice',node['matchedUniprot'],'P00002')
                    check('Displayed label after menu choice',node['displayLabel'],'Beta')
                    check('Fill values belong to Beta',[node[f'fold_change_{i}'] for i in [1,2]],[3,2])
                    check('Outline values belong to Beta',[node[f'outline_fold_change_{i}'] for i in [1,2]],[.3,.2])
                    check('No other member sites retained',[p['siteLabel'] for p in actual['placements']],[])
                    check('No other member PTM glyph remains',actual['visible_ptm_glyph_ids'],[])
                    selected=actual['export']['protbox_data'][0].get('selected_uniprot')
                    check('Native export selected identity',selected,'P00002')
                else:
                    sites=[p for p in actual['placements'] if p['siteLabel']=='10']
                    check('Recovered site remains after rebuilding',bool(sites),True)
                    check('Recovered site comparison values',[sites[0][f'fold_change_{i}'] for i in [1,2]] if sites else None,[9,1])
                    check('Complete visible site inventory after explicit recovery',sorted(p['siteLabel'] for p in actual['placements']),['10','20','30','40','50'])
                checks=[a['passed'] for a in assertions]
                status='PASS' if all(checks) else 'FAIL'
            else:status=result['status']
            results.append({'test_id':f'ID-002.{backend}.manual' if action=='select-beta' else f'SITE-003.{backend}.recovery','status':status,'checks':checks,'assertions':assertions,'reviewer_references':['R2.M3'] if action=='select-beta' else ['R2.M5'],'evidence':str(directory),'errors':result['errors']})
            print(backend,action,status,flush=True)
    write_json(output/'summary.json',{'tests':results})
    return 0 if all(r['status']=='PASS' for r in results) else 1


if __name__=='__main__':sys.exit(main())
