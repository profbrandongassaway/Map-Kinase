"""Test the current working tree and generate its PDF in one invocation."""
from pathlib import Path
import argparse
import io
import json
import sys
import traceback
import unittest
import uuid

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from validation.runner import checksum, write_json
from validation.suite import run_suite
from validation.generate_report import generate


def unit_checks(test_class, output, name):
    stream = io.StringIO()
    result = unittest.TextTestRunner(stream=stream, verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(test_class))
    (output / (name + '.txt')).write_text(stream.getvalue(), encoding='utf-8')
    statuses = {}
    for entries, state in [(result.skipped, 'blocked'), (result.failures + result.expectedFailures, 'failed'), (result.errors, 'errors')]:
        for test, _ in entries:
            statuses[getattr(test, 'test_case', test).id()] = state
    for test in result.unexpectedSuccesses:
        statuses[test.id()] = 'failed'
    counts = {state: list(statuses.values()).count(state) for state in ('failed', 'errors', 'blocked')}
    counts.update(total=max(result.testsRun, len(statuses)), passed=max(0, result.testsRun-len(statuses)))
    status = 'ERROR' if counts['errors'] or not counts['total'] else 'FAIL' if counts['failed'] else 'BLOCKED' if counts['blocked'] else 'PASS'
    return {'name':name, 'status':status, 'counts':counts, 'log':name+'.txt',
            'failures':[{'test':t.id(),'traceback':detail} for t,detail in result.failures+result.errors],
            'test_ids':unittest.defaultTestLoader.getTestCaseNames(test_class)}


def additional_checks(output):
    groups=[]
    for module_name, class_name, name in [('validation.check_isoform_selection','IsoformSelectionRules','isoform-selection'),('validation.check_repair_rules','ApprovedRules','approved-rules'),('validation.check_input_rules','InputValidationRules','input-validation'),('validation.check_ptm_modifications','PTMModificationRules','ptm-modification'),('validation.check_multi_ptm_datasets','MultiPTMDatasetRules','multi-ptm-datasets'),('validation.check_multi_ptm_backends','MultiPTMBackendRules','multi-ptm-backends'),('validation.check_ranking_rules','RankingRules','ranking-rules'),('validation.check_appearance_editor','AppearanceEditorRules','appearance-editor'),('validation.check_harness','RunnerChecks','runner-harness')]:
        try:
            import importlib
            cls=getattr(importlib.import_module(module_name),class_name)
            groups.append(unit_checks(cls,output,name))
        except Exception as exc:
            groups.append({'name':name,'status':'BLOCKED' if isinstance(exc,ModuleNotFoundError) else 'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    from validation.check_pathway_enrichment import APITests, NumericalTests
    from validation.check_enrichment_ui import Views, Jobs
    for name, cls in [('enrichment-numerical', NumericalTests), ('enrichment-api', APITests),
                      ('enrichment-views', Views), ('enrichment-jobs', Jobs)]:
        groups.append(unit_checks(cls, output, name))
    try:
        from validation.check_browser_repairs import main as browser_checks
        code=browser_checks(output/'browser-interactions')
        records=json.loads((output/'browser-interactions/summary.json').read_text(encoding='utf-8'))['tests']
        states=[r['status'] for r in records]
        status='ERROR' if 'ERROR' in states or not records else 'FAIL' if 'FAIL' in states else 'BLOCKED' if 'BLOCKED' in states else 'PASS' if code==0 else 'ERROR'
        groups.append({'name':'browser-interactions','status':status,'counts':{'total':len(records),'passed':states.count('PASS'),'failed':states.count('FAIL'),'errors':states.count('ERROR'),'blocked':states.count('BLOCKED')},'tests':records,'log':'browser-interactions/summary.json'})
    except Exception as exc:
        groups.append({'name':'browser-interactions','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    try:
        from validation.check_appearance_editor_ui import run as run_appearance_ui
        record = run_appearance_ui(output/'appearance-editor-ui')
        groups.append({'name':'appearance-editor-ui','status':record['status'],
                       'counts':{'total':1,'passed':int(record['status']=='PASS'),'failed':int(record['status']=='FAIL'),'errors':int(record['status']=='ERROR'),'blocked':int(record['status']=='BLOCKED')},
                       'tests':[record],'log':'appearance-editor-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'appearance-editor-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    try:
        from validation.check_input_species_ui import run as run_species_ui
        record = run_species_ui(output/'input-species-ui')
        groups.append({'name':'input-species-ui','status':record['status'],'counts':{'total':1,'passed':int(record['status']=='PASS'),'failed':int(record['status']=='FAIL'),'errors':int(record['status']=='ERROR'),'blocked':int(record['status']=='BLOCKED')},'tests':[record],'log':'input-species-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'input-species-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    try:
        from validation.check_ks_viewer_ui import run as run_ks_ui
        record = run_ks_ui(output/'kinase-substrate-ui')
        groups.append({'name':'kinase-substrate-ui','status':record['status'],'counts':{'total':1,'passed':int(record['status']=='PASS'),'failed':int(record['status']=='FAIL'),'errors':int(record['status']=='ERROR'),'blocked':int(record['status']=='BLOCKED')},'tests':[record],'log':'kinase-substrate-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'kinase-substrate-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    try:
        from validation.check_web_tab_ui import run as run_web_tab_ui
        records = run_web_tab_ui(output/'web-tab-ui')
        states = [record['status'] for record in records]
        status = 'ERROR' if 'ERROR' in states or not records else 'FAIL' if 'FAIL' in states else 'BLOCKED' if 'BLOCKED' in states else 'PASS'
        groups.append({'name':'web-tab-ui','status':status,'counts':{'total':len(records),'passed':states.count('PASS'),'failed':states.count('FAIL'),'errors':states.count('ERROR'),'blocked':states.count('BLOCKED')},'tests':records,'log':'web-tab-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'web-tab-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    try:
        from validation.check_multi_ptm_ui import run as run_multi_ptm_ui
        code = run_multi_ptm_ui(output / 'multi-ptm-ui')
        records = json.loads((output / 'multi-ptm-ui/summary.json').read_text(encoding='utf-8'))['tests']
        states = [record['status'] for record in records]
        status = 'ERROR' if 'ERROR' in states or not records else 'FAIL' if 'FAIL' in states else 'BLOCKED' if 'BLOCKED' in states else 'PASS' if code == 0 else 'ERROR'
        groups.append({'name':'multi-ptm-ui','status':status,
                       'counts':{'total':len(records),'passed':states.count('PASS'),'failed':states.count('FAIL'),'errors':states.count('ERROR'),'blocked':states.count('BLOCKED')},
                       'tests':records,'log':'multi-ptm-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'multi-ptm-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    from validation.check_multi_ptm_input import MultiPTMInputRules
    groups.append(unit_checks(MultiPTMInputRules, output, 'multi-ptm-input'))
    from validation.check_custom_ptm_layout import CustomPTMLayoutRules
    groups.append(unit_checks(CustomPTMLayoutRules, output, 'custom-ptm-layout'))
    try:
        from validation.check_multi_ptm_input_ui import run as run_multi_ptm_input
        record = run_multi_ptm_input(output / 'multi-ptm-input-ui')
        groups.append({'name':'multi-ptm-input-ui','status':record['status'],
                       'counts':{'total':1,'passed':int(record['status']=='PASS'),'failed':int(record['status']=='FAIL'),'errors':int(record['status']=='ERROR'),'blocked':int(record['status']=='BLOCKED')},
                       'tests':[record],'log':'multi-ptm-input-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'multi-ptm-input-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    try:
        from validation.check_custom_ptm_layout_ui import run as run_custom_ptm_layout
        record = run_custom_ptm_layout(output / 'custom-ptm-layout-ui')
        groups.append({'name':'custom-ptm-layout-ui','status':record['status'],
                       'counts':{'total':1,'passed':int(record['status']=='PASS'),'failed':int(record['status']=='FAIL'),'errors':int(record['status']=='ERROR'),'blocked':int(record['status']=='BLOCKED')},
                       'tests':[record],'log':'custom-ptm-layout-ui/summary.json'})
    except Exception as exc:
        groups.append({'name':'custom-ptm-layout-ui','status':'ERROR','reason':str(exc),'traceback':traceback.format_exc()})
    return groups


def run_current(output):
    output=Path(output).resolve()
    if output.exists() and any(output.iterdir()):
        raise ValueError(f'Choose a new output directory; refusing to mix runs: {output}')
    output.mkdir(parents=True,exist_ok=True)
    workflow={'mode':'current-working-tree','historical_run_used':False,'status':'RUNNING','pdf':None}
    write_json(output/'workflow.json',workflow)
    try:
        code=run_suite(output)
        # Preserve the test exit status, but still produce a report of failures/blocks.
        (output/'exit_code.txt').write_text(str(code)+'\n',encoding='utf-8')
        summary=json.loads((output/'summary.json').read_text(encoding='utf-8'))
        summary['additional_checks']=additional_checks(output)
        protected=json.loads((output/'protected_files.json').read_text(encoding='utf-8'))
        changed=[r['path'] for r in protected['before'] if checksum(r['path']) != r]
        protected['changed']=sorted(set(protected['changed']+changed))
        write_json(output/'protected_files.json',protected)
        extra_states=[r['status'] for r in summary['additional_checks']]
        errors=summary['counts']['ERROR']>0 or 'ERROR' in extra_states or bool(changed)
        failed=summary['counts']['FAIL']>0 or 'FAIL' in extra_states
        blocked=summary['counts']['BLOCKED']>0 or 'BLOCKED' in extra_states
        code=2 if errors or blocked else 1 if failed else 0
        summary['current_workflow']={'mode':'current-working-tree','historical_run_used':False,'status':'ERROR' if errors else 'FAIL' if failed else 'INCOMPLETE' if blocked else 'PASS','exit_code':code,'protected_files_changed':changed}
        write_json(output/'summary.json',summary)
        (output/'exit_code.txt').write_text(str(code)+'\n',encoding='utf-8')
        pdf=output/'MapKinase_Validation_Report.pdf'
        generate(output,pdf,'chrome',report_mode='current')
        workflow.update(status=summary['current_workflow']['status'],pdf=str(pdf),exit_code=code,report_status='COMPLETE')
        print(f'Current-version PDF: {pdf}',flush=True)
    except Exception as exc:
        code=2
        workflow.update(status='ERROR',report_status='ERROR',exit_code=code,error=str(exc),traceback=traceback.format_exc())
        print(f'Validation/report error: {exc}',file=sys.stderr)
    write_json(output/'workflow.json',workflow)
    return code


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='New output directory; default creates a unique current-version run')
    args=parser.parse_args()
    try:
        return run_current(args.output or ROOT/'validation_artifacts'/('current-'+uuid.uuid4().hex[:10]))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        return 2


if __name__=='__main__':sys.exit(main())
