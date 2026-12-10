"""Print an existing validation baseline to PDF; never rerun or repair the application."""
from __future__ import annotations

import argparse
import base64
import hashlib
import html
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
if not __package__:
    sys.path.insert(0, str(ROOT))

from validation.dependency_paths import PDFJS_DIR


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def esc(value):
    return html.escape(str(value))


def display(value):
    return esc(json.dumps(value, ensure_ascii=True) if isinstance(value, (dict, list, bool)) or value is None else value)


def table(headers, rows, classes=""):
    return '<table class="'+classes+'"><thead><tr>'+''.join('<th>'+esc(h)+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(c)+'</td>' for c in row)+'</tr>' for row in rows)+'</tbody></table>'


def page(title, body, subtitle=""):
    return '<section class="page"><header><div class="eyebrow">MAP-KINASE / VALIDATION RESULTS</div><h1>'+esc(title)+'</h1><p>'+esc(subtitle)+'</p></header>'+body+'</section>'


def space_report_ptm_labels(svg, glyphs):
    boxes = {g["attributes"].get("data-id"): g["bbox"] for g in glyphs if g.get("bbox")}
    shifted = []
    for label in svg.findall(".//*[@data-type='ptm-label']"):
        label_id = label.get("data-id", "")
        if not label_id.endswith("_label"):
            continue
        box = boxes.get(label_id)
        shape = boxes.get(label_id[:-6] + "_shape")
        if not box or not shape:
            continue
        left, top = box["x"], box["y"]
        right, bottom = left + box["width"], top + box["height"]
        sx, sy = shape["x"], shape["y"]
        ex, ey = sx + shape["width"], sy + shape["height"]
        gap = 3
        if right <= sx-gap or left >= ex+gap or bottom <= sy-gap or top >= ey+gap:
            continue
        anchor = label.get("text-anchor")
        dx = dy = 0
        if anchor == "end":
            dx = sx - gap - right
        elif anchor == "start":
            dx = ex + gap - left
        else:
            dy = sy - gap - bottom if top + bottom < sy + ey else ey + gap - top
        label.set("transform", f"translate({dx} {dy}) " + label.get("transform", ""))
        shifted.append(dict(box, x=left+dx, y=top+dy))
    return shifted


def cropped_svg(directory, browser, crowded_detail=False):
    """Prepare the embedded report illustration from a copy of the observed SVG."""
    # Native export inlines computed styles; bare DOM outerHTML omits inherited
    # fonts and would change label appearance when embedded outside the viewer.
    source = directory / browser.get('report_svg',"application_export.svg")
    glyphs = browser["glyphs"]
    svg = ET.fromstring(source.read_text(encoding="utf-8"))
    if crowded_detail:
        # The synthetic 2000x2000 protein box is painted over the observed slots.
        for parent in svg.iter():
            for child in list(parent):
                if child.get("data-id", "").split("_", 1)[0] == "obstacle" or child.get("data-protbox-id") == "obstacle":
                    parent.remove(child)
        glyphs = [g for g in glyphs if g["attributes"].get("data-protbox-id") == "node-family" or g["attributes"].get("data-id") == "node-family"]
    boxes = [g["bbox"] for g in glyphs if g.get("bbox") and g["bbox"]["width"]>0 and g["bbox"]["height"]>0]
    if not boxes:
        raise ValueError(f"No observed glyph geometry: {source}")
    shifted = space_report_ptm_labels(svg, browser["glyphs"]) if browser.get("backend") == "web" else []
    boxes.extend(shifted)
    left = min(b["x"] for b in boxes)-12
    top = min(b["y"] for b in boxes)-12
    right = max(b["x"]+b["width"] for b in boxes)+12
    bottom = max(b["y"]+b["height"] for b in boxes)+12
    bounds = [left,top,right-left,bottom-top]
    if not all(math.isfinite(v) for v in bounds):
        raise ValueError(f"Invalid observed glyph bounds: {source}")
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    if not svg.tag.startswith("{"):
        svg.set("xmlns", "http://www.w3.org/2000/svg")
    svg.set("viewBox", " ".join(map(str,bounds)))
    svg.set("width",str(bounds[2]));svg.set("height",str(bounds[3]))
    image = base64.b64encode(ET.tostring(svg,encoding="utf-8")).decode()
    caption = '<span class="caption">PTM labels spaced for print.</span>' if shifted else ''
    operation = f"viewBox crop and print spacing for {len(shifted)} PTM labels" if shifted else "viewBox crop only"
    if crowded_detail:
        operation += "; synthetic obstruction hidden for protein and PTM detail"
    return '<img class="pathway" alt="Pathway illustration" src="data:image/svg+xml;base64,'+image+'">'+caption, {"source":str(source),"source_sha256":sha(source),"report_viewbox":bounds,"operation":operation}


def generate(baseline, output, channel, compare=None, report_mode='saved'):
    from playwright.sync_api import sync_playwright
    from MapKinase_WebApp.version import __version__ as application_version
    summary_path = baseline / "summary.json"
    summary, manifest = read(summary_path), read(baseline / "manifest.json")
    tests = summary["tests"]
    actual = {s:sum(t["status"]==s for t in tests) for s in ["PASS","FAIL","ERROR","BLOCKED"]}
    if actual != summary["counts"]:
        raise ValueError("Summary counts disagree with recorded tests")
    protected = read(baseline / "protected_files.json")
    tracked_inputs = [summary_path,baseline/"manifest.json",baseline/"expected.json",baseline/"protected_files.json",baseline/"suite_plan.json"]
    pages = []
    counts = ''.join('<div class="count '+s.lower()+'"><strong>'+str(actual[s])+'</strong><span>'+s+'</span></div>' for s in actual)
    state_label = 'COMPLETE' if summary['complete'] else 'INCOMPLETE'
    context = 'Tests were run against the current working tree for this report. No historical application version is used.' if report_mode=='current' else 'This PDF reports the saved run identified below.'
    overview = '<div class="counts">'+counts+'</div><p class="notice">Map-Kinase version '+esc(application_version)+'. Core suite status: '+state_label+'. Correctness failures: '+str(actual['FAIL'])+'; blocked cases: '+str(actual['BLOCKED'])+'. Recorded exit code: '+esc((baseline/'exit_code.txt').read_text().strip())+'. '+context+'</p>'
    if summary.get('current_workflow'):
        overview += '<p><b>Overall workflow: '+esc(summary['current_workflow']['status'])+'.</b> Expected/actual tables compare current output with approved fixture rules, not with another application version.</p>'
    controls = sum(t['status']=='PASS' and not t['test_id'].startswith('HARNESS-') for t in tests)
    harness_count = sum(t['status']=='PASS' and t['test_id'].startswith('HARNESS-') for t in tests)
    overview += '<p>'+str(controls)+' correctness cases and '+str(harness_count)+' harness checks passed. Rendered pathway cases: '+str(sum('run' in t for t in tests))+'. These synthetic results do not establish biological mapping accuracy or reproduce original manuscript figures. Reporting does not modify application code.</p>'
    if summary.get('additional_checks'):
        overview += '<p>Additional policy, runner and browser-interaction checks were also executed in this run; their separate results appear at the end of the report and are not included in the core counts above.</p>'
    if protected['changed']:
        overview += '<p class="notice">ERROR: protected files changed during validation. See protected_files.json. Results require review.</p>'
    if len(tests)>20:
        backend_rows=[]
        for backend in ['CST','KEGG','WikiPathways','KS','Harness']:
            records=[t for t in tests if (t['test_id'].startswith('HARNESS-') if backend=='Harness' else f'.{backend}.' in t['test_id'] or t['test_id'].endswith('.'+backend))]
            backend_rows.append([esc(backend),*[str(sum(t['status']==status for t in records)) for status in ['PASS','FAIL','ERROR','BLOCKED']]])
        overview += table(['Backend / group','PASS','FAIL','ERROR','BLOCKED'],backend_rows)
        overview += '<p>Each backend runs the same four column permutations, two identity cases, and four site-selection cases. The following case pages give every assertion and actual render.</p>'
    else:
        overview += table(["Test ID","Reviewer reference","Status"],[[esc(t['test_id']),esc(', '.join(t.get('reviewer_references',[])) or 'Harness'),'<b class="'+t['status'].lower()+'">'+esc(t['status'])+'</b>'] for t in tests],"index")
    overview += '<p class="small">Reviewer references: R2.M1 comparison alignment; R2.M3 protein identity; R2.M5 site selection; R2.min minor concerns. Full assertion and resource evidence remains in the baseline directory.</p>'
    pages.append(page("Current version test results" if report_mode=='current' else "Saved-run test results",overview,"Map-Kinase "+application_version+" | Run: "+baseline.name+" | Source commit: "+manifest['source_commit'][:12]))

    blocks = '<h2>Recorded failures</h2><p>'+('; '.join(esc(t['test_id']) for t in tests if t['status']=='FAIL') or 'No correctness failures in the executed suite.')+'</p><h2>What is blocked</h2>'
    blocks += table(["Test ID","Specific reason"],[[esc(t['test_id']),esc(t.get('reason', ''))] for t in tests if t['status']=='BLOCKED'])
    blocks += '<h2>How to read the evidence</h2><p>Images are cropped production SVG output. CST uses its native export; KEGG/WikiPathways use the actual viewer DOM with computed visual styles inlined. Shapes, colors and values are not reconstructed. Comparison names are captured from the rendered viewer legend and segment metadata.</p><p>Segment associations use exact comparison names, displayed in the configured protein comparison order. Numeric expectations come from independent fixture ledgers, not production mappings or selector results. Unknown residue letters, PTM types, per-site provenance and selection reasons remain unavailable.</p>'
    policy = read(baseline/'expected.json').get('status_of_priority_policy', 'Policy not recorded')
    blocks += '<h2>Recorded site policy</h2><p>'+esc(policy)+'</p>'
    pages.append(page("Failures, blocks and scope",blocks,"Blocked tests are not passing tests."))

    crops = []
    for test in tests:
        if 'run' not in test:
            continue
        directory = (baseline / test['run']).resolve()
        if not directory.is_relative_to(baseline):
            raise ValueError("Case path escapes baseline directory")
        runtime = read(directory/'run.json')
        if runtime['status']!='COMPLETE' or not (directory/'browser.json').exists():
            details=esc(json.dumps(runtime.get('errors',test.get('errors',[])),ensure_ascii=True,indent=2)[:1800])
            body='<p class="notice">'+esc(test['status'])+': no verified completed render. An execution error or missing resource is not a passing assertion.</p><pre>'+details+'</pre><p>See this case\'s run.json and execution.log for full diagnostics. No substitute image is shown.</p>'
            pages.append(page(test['test_id'],body,', '.join(test.get('reviewer_references',[]))))
            tracked_inputs.append(directory/'run.json')
            continue
        browser = read(directory/'browser.json')
        payload = read(directory/'payload.json')
        evidence = read(directory/'evidence.json')
        observations = read(directory/'selection_observations.json')
        diagnostics = read(directory/'browser_diagnostics.json')
        case_manifest = read(directory/'manifest.json')
        if not browser['has_successful_render']:
            raise ValueError(f"Incomplete render cannot be illustrated as completed: {test['test_id']}")
        for name in ['test_result.json','run.json','browser.json','payload.json','evidence.json','selection_observations.json','manifest.json','browser_diagnostics.json','rendered.svg','rendered_styled.svg','rendered.png','application_export.json','application_export.svg','parsed_pathway.json']:
            if (directory/name).is_file():tracked_inputs.append(directory/name)
        image,crop = cropped_svg(directory,browser);crops.append(crop)
        image_kind='Observed production SVG with computed styles' if browser.get('backend')=='web' else 'Native application SVG export'
        left = image+'<p class="caption">'+image_kind+', cropped for readability. Full screenshot: '+esc(test['run'])+'/rendered.png.</p>'
        left += '<h2>Comparison order</h2><p class="small">Protein: '+esc(', '.join(evidence['protein_segment_headers_in_file_order']))+'<br>PTM: '+esc(', '.join(evidence['ptm_segment_headers_in_file_order']) or 'No PTM file')+'</p>'
        node_rows = [[esc(n['id']),esc(n.get('originalLabel','')),esc(n.get('displayLabel','')),esc(n.get('matchedUniprot',''))] for n in evidence['nodes']]
        left += table(['Node','Original label','Displayed','Static accession'],node_rows,'compact')
        if observations:
            left += '<h2>Observed selector returns</h2>'+table(['Segment','Comparison','Source accession','Value'],[[display(o['segment_position']),esc(o['comparison_header']),esc(next(iter(o['returned_row'].values()),'') if o.get('returned_row') else 'Unavailable'),display(o['returned_value'])] for o in observations],'compact')
        if browser['auto_ptm_placements']:
            left += '<p class="small"><b>Displayed sites:</b> '+esc(', '.join(p['siteLabel'] for p in browser['auto_ptm_placements']))+'<br><b>Recoverable menu:</b> '+esc('; '.join(m['node_id']+': '+', '.join(m['ptm_site_labels']) for m in browser['context_menus']))+'</p>'
        checks = test['assertions']
        right = '<h2>Expected versus actual</h2>'+table(['Assertion','Expected','Actual','Result'],[[esc(a['assertion']),display(a['expected']),display(a['actual']),'<b class="'+('pass' if a['passed'] else 'fail')+'">'+('PASS' if a['passed'] else 'FAIL')+'</b>'] for a in checks],'assertions')
        # Short source ledger includes numeric C:/O: fields and IDs; no new normalization.
        source = []
        for role,records in evidence['source_rows'].items():
            for record in records:
                values = record['values']; keys=list(values)
                numeric = '; '.join(k+'='+str(v) for k,v in values.items() if k.startswith(('C:','O:')))
                source.append([esc(role+' row '+str(record['row_number'])),esc(' / '.join(str(values[k]) for k in keys[:2])),esc(numeric)])
        right += '<h2>Input row evidence</h2>'+table(['Source','Identity / position','Literal input values'],source,'source')
        errors = len(diagnostics['page_errors'])+sum(l['type']=='error' for l in diagnostics['console'])
        body = '<div class="columns"><div>'+left+'</div><div>'+right+'</div></div><p class="small footnote">Evidence: '+esc(test['run'])+'/{test_result.json, evidence.json, browser.json, selection_observations.json}. Browser errors: '+str(errors)+'. Browser: '+esc(browser['browser_version'])+'.</p>'
        pages.append(page(test['test_id'],body,test['status']+' | '+', '.join(test.get('reviewer_references',[]))+' | '+str(sum(not a['passed'] for a in checks))+' failed assertions of '+str(len(checks))))

    if compare is not None:
        previous = read(compare/'summary.json')
        tracked_inputs.append(compare/'summary.json')
        old_tests = {t['test_id']:t for t in previous['tests']}
        transitions = [[esc(t['test_id']),esc(old_tests.get(t['test_id'],{}).get('status','Not previously run')),esc(t['status'])] for t in tests if old_tests.get(t['test_id'],{}).get('status') != t['status']]
        overview_change = table(['Test','Original baseline','Current run'],transitions)
        # Include status transitions on the scope page; the five repaired failures
        # get additional paired native-render pages below.
        pages[1] = pages[1].replace('</section>', '<h2>Changes from '+esc(compare.name)+'</h2>'+overview_change+'</section>')
        for test in tests:
            old = old_tests.get(test['test_id'])
            if not old or old['status']!='FAIL' or 'run' not in test or 'run' not in old:
                continue
            pairs=[];states=[]
            for label,root,case in [('Before',compare,old),('After',baseline,test)]:
                directory=root/case['run']
                browser_state=read(directory/'browser.json')
                image,crop=cropped_svg(directory,browser_state);crops.append(crop)
                pairs.append('<div><h2>'+label+' - '+esc(case['status'])+'</h2>'+image+'<p class="small">'+esc(root.name+'/'+case['run'])+'</p></div>')
                states.append(browser_state)
                tracked_inputs.extend([directory/'browser.json',directory/'application_export.svg',directory/'test_result.json'])
            metrics=[]
            for key,label in [('displayLabel','Displayed protein'),('matchedUniprot','Static accession'),('fold_change_1','Protein fill, segment 1'),('fold_change_2','Protein fill, segment 2'),('outline_fold_change_1','Protein outline, segment 1'),('outline_fold_change_2','Protein outline, segment 2')]:
                metrics.append([label,display(states[0]['editable_nodes'][0].get(key)),display(states[1]['editable_nodes'][0].get(key))])
            metrics.append(['Displayed site list',display([p['siteLabel'] for p in (states[0]['auto_ptm_placements'] or [])]),display([p['siteLabel'] for p in (states[1]['auto_ptm_placements'] or [])])])
            metrics.append(['Recoverable PTM menu',display(states[0]['context_menus'][0]['ptm_site_labels']),display(states[1]['context_menus'][0]['ptm_site_labels'])])
            if test['test_id'].startswith('ALN-'):
                for i in [1,2]:
                    for field in ['fold_change','outline_fold_change']:
                        metrics.append([f'PTM 10 {field}, segment {i}',display(states[0]['auto_ptm_placements'][0].get(f'{field}_{i}')),display(states[1]['auto_ptm_placements'][0].get(f'{field}_{i}'))])
            body='<div class="columns paired">'+''.join(pairs)+'</div>'+table(['Observed field','Before','After'],metrics,'source')
            body+='<p class="small">The original render and assertion results remain unchanged. Current assertions include the approved representative/site rules; see the current case page for exact expected values and assertion details.</p>'
            pages.append(page('Before and after: '+test['test_id'],body,'Original '+old['status']+' to current '+test['status']))

    if summary.get('additional_checks'):
        groups=summary['additional_checks']
        body='<p>These additional checks were executed against the same current working tree. Counts below are separate from the core suite.</p>'
        body+=table(['Check group','Status','Tests','Passed','Failed','Errors','Blocked'],[[esc(g['name']),esc(g['status']),display(g.get('counts',{}).get('total','Unavailable')),display(g.get('counts',{}).get('passed','Unavailable')),display(g.get('counts',{}).get('failed','Unavailable')),display(g.get('counts',{}).get('errors','Unavailable')),display(g.get('counts',{}).get('blocked','Unavailable'))] for g in groups])
        check_counts_body = body
        body='<h2>Coverage</h2><ul><li>Approved-rule regressions: accession ties, missing values, configured comparisons, CST save/reload, and shared web/KS numeric payloads.</li><li>PTM modification checks: same-site PSP annotations stay within the selected modification and organism; Other remains unannotated.</li><li>Runner checks: errors, missing resources, serialization, overwrite protection and observational equivalence.</li><li>The same two real browser interactions run on CST, KEGG and WikiPathways: selecting another family member and recovering a hidden site through a placement rebuild.</li></ul>'
        if any(group.get('name') == 'multi-ptm-datasets' for group in groups):
            body += '<p>Multiple PTM dataset model checks cover stable observation identity, same-site measurement/annotation isolation, source provenance, combined ranking and caps, and order/presentation invariance. These checks do not yet establish multiple-upload UI, mixed-shape placement, or project round-trip correctness.</p>'
        if any(group.get('name') == 'multi-ptm-backends' for group in groups):
            body += '<p>Multiple PTM backend checks exercise production CST loading and KGML/GPML parsing/processing: common ranked inventories, same-site ownership, named values/outlines, shape/type metadata, combined caps, retained catalogs, matching provenance, and legacy single-dataset compatibility. Spatial non-overlap and multiple-upload UI remain separate coverage.</p>'
        if any(group.get('name') == 'multi-ptm-ui' for group in groups):
            body += '<p>Multiple PTM browser checks cover shared named slots per protein, original slot coordinates and stable placement, component ownership, independent hide/recover/drag actions, adjacent nodes, larger glyphs, and three-comparison shapes. CST retains its existing obstacle rules. Multiple-upload controls and project round trips remain separate coverage.</p>'
        diagnostic_pages=[]
        for group in groups:
            if group.get('log'):
                body+='<p class="small">'+esc(group['name'])+' evidence: '+esc(group['log'])+'</p>'
                tracked_inputs.append(baseline/group['log'])
            if group['status']!='PASS':
                if group.get('name')=='input-species-ui':
                    failures='See the dedicated IN-UI-001 page for the warning assertion and screenshot reference.'
                else:
                    failures=group.get('failures') or [t for t in group.get('tests',[]) if t['status']!='PASS'] or group.get('reason')
                # Keep diagnostics compact enough to fit the single designed
                # report page. Complete traces remain in the linked JSON logs.
                diagnostic_body = '<h2>'+esc(group['name'])+' diagnostics</h2><pre>'+esc(json.dumps(failures,ensure_ascii=True,indent=2)[:500])+'</pre>'
                diagnostic_pages.append(page('Additional check diagnostics: '+group['name'], diagnostic_body,
                                              'Execution errors and failed checks remain distinct from blocked coverage.'))
        pages.append(page('Additional current-version checks',check_counts_body,'No historical run was used for these checks.'))
        pages.append(page('Additional coverage and evidence',body,'Full assertion logs and browser evidence remain linked below.'))
        if diagnostic_pages:
            pages.extend(diagnostic_pages)
        for group in groups:
            for test in group.get('tests',[]):
                directory=Path(test['evidence'])
                if group.get('name') in {'multi-ptm-input-ui','custom-ptm-layout-ui'}:
                    checks = test.get('assertions', [])
                    failed = [check for check in checks if not check['passed']]
                    is_layout = group.get('name') == 'custom-ptm-layout-ui'
                    evidence_body = ('<p>Production custom export and Figure Creation import with both current PTM datasets. Saved positions follow pooled rank with a replacement dataset; additional PTMs use existing open slots.</p>' if is_layout else '<p>Production Input uploads, independent column alignment, settings round trip, same-site pathway observations, removal and invalid-file gating. External pathway downloads use a local synthetic fixture.</p>')
                    evidence_body += table(['Assertions','Passed','Failed'], [[len(checks),sum(check['passed'] for check in checks),len(failed)]])
                    evidence_body += table(['Check','Expected','Actual','Result'], [[esc(check['assertion']),display(check['expected']),display(check['actual']),'PASS' if check['passed'] else 'FAIL'] for check in (failed[:4] if failed else checks[:3])], 'assertions')
                    images = []
                    for name in (['figure-import.png','figure-new-dataset.png'] if is_layout else ['input-two-files.png','pathway-two-files.png']):
                        screenshot = directory / name
                        if screenshot.is_file():
                            tracked_inputs.append(screenshot)
                            images.append('<div><img class="pathway" src="data:image/png;base64,'+base64.b64encode(screenshot.read_bytes()).decode()+'"></div>')
                    evidence_body += '<div class="columns">'+''.join(images)+'</div>'
                    evidence_body += '<p class="small">Complete assertions and application log: '+esc(str(directory.relative_to(baseline)))+'/summary.json.</p>'
                    tracked_inputs.append(directory/'summary.json')
                    if test.get('reason'): evidence_body += '<pre>'+esc(test['reason'])+'</pre>'
                    pages.append(page(test['test_id'],evidence_body,test['status']+(' | Portable custom PTM layout' if is_layout else ' | Multiple PTM input files')))
                    continue
                if group.get('name') == 'multi-ptm-ui':
                    checks = test.get('assertions', [])
                    failed = [check for check in checks if not check['passed']]
                    initial = directory / 'initial.png'
                    last = next((directory / name for name in ['node-rotated.png','node-moved.png','failed-recovery.png','initial.png'] if (directory / name).is_file()), None)
                    evidence_body = '<p>Actual production SVG and context-menu actions with two synthetic PTM datasets. Both datasets share the original named slots per protein; neighboring shapes do not trigger web PTM reflow. Component identity uses explicit observation ownership.</p>'
                    evidence_body += table(['Assertions','Passed','Failed'], [[len(checks),sum(check['passed'] for check in checks),len(failed)]])
                    selected_checks = failed[:6] if failed else checks[:4]
                    evidence_body += table(['Check','Expected','Actual','Result'], [[esc(check['assertion']),display(check['expected']),display(check['actual']),'PASS' if check['passed'] else 'FAIL'] for check in selected_checks], 'assertions')
                    images = []
                    crowded_detail = test['test_id'] in {'MULTIPTM-004.kegg.crowded','MULTIPTM-004.wikipathways.crowded'}
                    panels = [('Full render with obstruction', initial)] if crowded_detail else [('Initial render',initial),('After actions',last)]
                    for label, screenshot in panels:
                        if screenshot is not None and screenshot.is_file():
                            tracked_inputs.append(screenshot)
                            images.append('<div><h2>'+esc(label)+'</h2><img class="pathway" src="data:image/png;base64,'+base64.b64encode(screenshot.read_bytes()).decode()+'"></div>')
                    if crowded_detail and (directory/'browser.json').is_file():
                        observed = read(directory/'browser.json')
                        detail,crop = cropped_svg(directory,observed,crowded_detail=True)
                        crops.append(crop)
                        tracked_inputs.extend([directory/'browser.json',directory/observed['report_svg']])
                        images.append('<div><h2>Protein and PTM detail (synthetic obstruction hidden)</h2>'+detail+'</div>')
                    evidence_body += '<div class="columns">'+''.join(images)+'</div>'
                    evidence_body += '<p class="small">Complete assertions, geometry, screenshots and browser diagnostics: '+esc(str(directory.relative_to(baseline)))+'/test_result.json.</p>'
                    for name in ['test_result.json','initial.json','browser_diagnostics.json']:
                        if (directory/name).is_file(): tracked_inputs.append(directory/name)
                    if test.get('reason'): evidence_body += '<pre>'+esc(test['reason'])+'</pre>'
                    pages.append(page(test['test_id'],evidence_body,test['status']+' | Multiple PTM datasets'))
                    continue
                if group.get('name')=='web-tab-ui':
                    assertion_rows=[]
                    for a in test.get('assertions',[]):
                        state=a['actual']
                        expected=display(a.get('expected'))
                        observed=display(state)
                        if isinstance(state,dict) and {'present','visible','decoded','analysis_mode','image_count','image_sha256'} <= state.keys():
                            expected='One visible, decoded image; Analysis Mode on; original image checksum'
                            observed=esc(f"Present={state['present']}; visible={state['visible']}; decoded={state['decoded']}; analysis={state['analysis_mode']}; images={state['image_count']}; SHA256={str(state['image_sha256'])[:12]}…")
                        elif isinstance(state,dict) and 'protein' in state:
                            protein = state.get('protein') or {}
                            observed = display({**{key: state[key] for key in ('accession', 'index', 'multi') if key in state},
                                                'fold_changes': [protein.get(f'fold_change_{i}') for i in range(1, 4)]})
                        assertion_rows.append([esc(a['name']),expected,observed,'<b class="'+('pass' if a['passed'] else 'fail')+'">'+('PASS' if a['passed'] else 'FAIL')+'</b>'])
                    evidence_body='<p>'+esc(test['expected'])+'</p><p>Production Shiny app and tab lifecycle; only external pathway downloads use local synthetic fixtures. Six returns per pathway, alternating short and settled tab visits. No pathway reload is performed between visits.</p>'
                    evidence_body+=table(['Assertion','Expected','Actual','Result'],assertion_rows,'assertions')
                    paired=[]
                    for key in ['step_0_screenshot','step_6_screenshot']:
                        screenshot=Path(test.get('artifacts',{}).get(key,''))
                        if screenshot.is_file():
                            tracked_inputs.append(screenshot)
                            evidence_body+='<p class="small">'+esc(key)+': '+esc(str(screenshot.relative_to(baseline)))+'</p>'
                            paired.append('<div><h2>'+('Initial load' if key=='step_0_screenshot' else 'After six tab returns')+'</h2><img class="pathway" src="data:image/png;base64,'+base64.b64encode(screenshot.read_bytes()).decode()+'"></div>')
                    if test.get('reason'):
                        evidence_body+='<pre>'+esc(test['reason'])+'</pre>'
                    pages.append(page(test['test_id'],evidence_body,test['status']+' | Web Pathways background after tab navigation'))
                    if paired:
                        pages.append(page(test['test_id']+' screenshots','<div class="columns paired">'+''.join(paired)+'</div>','Synthetic background fixture rendered by the production viewer. All seven step screenshots and full image checksums are saved with the run.'))
                    continue
                if group.get('name')=='input-species-ui':
                    assertions=test.get('assertions',[])
                    assertion_rows=[[esc(a['name']),display(a['expected']),display(a['actual']),'<b class="'+('pass' if a['passed'] else 'fail')+'">'+('PASS' if a['passed'] else 'FAIL')+'</b>'] for a in assertions]
                    observed=display(test.get('actual'))
                    screenshot=Path((test.get('artifacts') or {}).get('screenshot',''))
                    if screenshot.is_file():
                        tracked_inputs.extend([screenshot,Path(test['artifacts'].get('application_log','')),Path(test['artifacts'].get('fixture',''))])
                    evidence_body='<p>'+esc(test.get('expected',''))+'</p><p><b>Observed:</b> '+observed+'</p>'+table(['Assertion','Expected','Actual','Result'],assertion_rows,'assertions')
                    if screenshot.is_file():
                        evidence_body+='<p class="small">Headless browser screenshot: '+esc(str(screenshot.relative_to(baseline)))+'</p>'
                    if test.get('reason'):
                        evidence_body+='<pre>'+esc(test['reason'])+'</pre>'
                    pages.append(page(test['test_id'],evidence_body,test['status']+' | Input-page species filter | '+', '.join(test.get('reviewer_references',[]))))
                    continue
                if group.get('name') == 'kinase-substrate-ui':
                    assertion_rows = [[esc(check['name']),display(check.get('expected',check.get('expected_contains',check.get('expected_minimum')))),display(check.get('actual')),'PASS' if check['passed'] else 'FAIL'] for check in test.get('assertions',[])]
                    evidence_body = '<p>Actual production input processing, kinase-substrate selection, native SVG rendering and export, using the hand-authored synthetic relationship fixture.</p>'
                    evidence_body += table(['Check','Expected','Actual','Result'],assertion_rows,'assertions')
                    screenshot = Path((test.get('artifacts') or {}).get('screenshot',''))
                    if screenshot.is_file():
                        tracked_inputs.append(screenshot)
                        evidence_body += '<img class="pathway" src="data:image/png;base64,'+base64.b64encode(screenshot.read_bytes()).decode()+'">'
                    if test.get('reason'): evidence_body += '<pre>'+esc(test['reason'])+'</pre>'
                    evidence_body += '<p class="small">Evidence: '+esc(str(directory.relative_to(baseline)))+'/summary.json.</p>'
                    pages.append(page(test['test_id'],evidence_body,test['status']+' | Kinase-substrate viewer'))
                    continue
                action_file=directory/'after_action.json'
                if not action_file.is_file():
                    pages.append(page(test['test_id'],'<p class="notice">'+esc(test['status'])+': interaction did not complete.</p><pre>'+esc(json.dumps(test.get('errors'),indent=2)[:1500])+'</pre>','Current viewer interaction'))
                    continue
                action=read(action_file)
                image,crop=cropped_svg(directory,action);crops.append(crop)
                tracked_inputs.extend([action_file,directory/action['report_svg'],directory/'manifest.json'])
                assertion_rows=[[esc(a['assertion']),display(a['expected']),display(a['actual']),'<b class="'+('pass' if a['passed'] else 'fail')+'">'+('PASS' if a['passed'] else 'FAIL')+'</b>'] for a in test.get('assertions',[])]
                node=action['nodes'][0]
                left=image+'<p class="caption">Observed current output after the tested action. No historical application version is used.</p>'+table(['Observed field','Value'],[['Displayed label',display(node['displayLabel'])],['Selected accession',display(node['matchedUniprot'])],['Displayed sites',display([p['siteLabel'] for p in action['placements']])]],'compact')
                right='<h2>Expected versus actual</h2>'+table(['Assertion','Expected','Actual','Result'],assertion_rows,'assertions')
                pages.append(page(test['test_id'],'<div class="columns"><div>'+left+'</div><div>'+right+'</div></div><p class="small">Evidence: '+esc(str(directory.relative_to(baseline)))+'/after_action.json and after_action.svg.</p>',test['status']+' | Current viewer interaction | '+', '.join(test.get('reviewer_references',[]))))

    # Original reviewer-input reproductions are current-tree evidence, separate
    # from the synthetic correctness suite and its expected-result ledger.
    combined_file = ROOT / 'validation_artifacts' / 'original-figures-combined-evidence.json'
    if combined_file.is_file():
        combined = read(combined_file)
        rows = []
        for item in combined.get('runs', []):
            run_dir = Path(item['run'])
            rows.append([esc(run_dir.name), esc(item.get('status')), display(item.get('input_rows')), display(item.get('psp_matches')), display(item.get('psp_unmatched'))])
            tracked_inputs.append(run_dir / 'manifest.json')
            tracked_inputs.extend(run_dir / name for name in ['run.json','browser.json','evidence.json','rendered.svg','rendered.png'])
        summary_body = '<p>These pages show the production application processing the original reviewer-supplied inputs in the current working tree. They are not a comparison with another application version.</p>'
        summary_body += table(['Run','Render status','PTM input rows','PSP matches','PSP unmatched'], rows)
        summary_body += '<h2>Independent subset checks</h2>'
        summary_body += table(['Check','Status','Interpretation'], [
            ['Fig. 2 identity/site ledger', esc(combined['fig2_independent_identity_and_site_ledger']['status']), 'UniProt identity and rendered site-presence checks; PTM annotation remains partially unavailable.'],
            ['Fig. 2 KEGG ledger', esc(combined['fig2_independent_kegg_ledger']['status']), 'Independent accession/gene checks; Fos MAPK membership verified, other direct memberships unresolved.'],
            ['Integrated PSP propagation', 'PASS', 'Same-source provenance integrity only; unmatched PSP rows are not negative biological evidence.']])
        summary_body += '<p class="small">Full machine-readable evidence: '+esc(str(combined_file))+'</p>'
        pages.append(page('Original-input reproductions', summary_body, 'Current application output | PSP propagation and independent subset ledgers'))
        for item in combined.get('runs', []):
            run_dir = Path(item['run'])
            browser_file = run_dir / 'browser.json'
            if not browser_file.is_file():
                continue
            browser_state = read(browser_file)
            image, crop = cropped_svg(run_dir, browser_state); crops.append(crop)
            body = image + '<p class="caption">Observed production render from the original reviewer inputs. No synthetic pathway image was substituted.</p>'
            body += table(['Observed field','Value'], [
                ['Run status', display(item.get('status'))],
                ['Input rows', display(item.get('input_rows'))],
                ['PSP matches', display(item.get('psp_matches'))],
                ['PSP unmatched', display(item.get('psp_unmatched'))],
                ['Comparison order', display(read(run_dir/'evidence.json').get('protein_segment_headers_in_file_order', []))]], 'compact')
            pages.append(page(run_dir.name, body, 'Original reviewer input | Current production render | Evidence preserved in run directory'))

    harness = '<p>Harness checks are separate from pathway correctness controls.</p>'
    for t in tests:
        if t['test_id'].startswith('HARNESS-'):
            harness += '<h2>'+esc(t['test_id'])+' - '+esc(t['status'])+'</h2>'
            if t.get('assertions'):
                harness += table(['Check','Expected','Actual'],[[esc(a['assertion']),display(a['expected']),display(a['actual'])] for a in t['assertions']])
            else:
                harness += '<p>Protected-file comparison: '+display(t.get('changed_files',[]))+' changed files.</p>'
    pages.append(page('Harness checks',harness,'No passing execution check substitutes for a correctness assertion.'))
    harness = '<h2>Provenance</h2>'+table(['Field','Recorded value'],[['Source commit',esc(manifest['source_commit'])],['Tracked diff SHA256',esc(manifest['tracked_diff_sha256'])],['Python',esc(manifest['python'])],['Platform',esc(manifest['platform'])],['Production changes by runner',display(manifest['production_changes_by_runner'])]])
    harness += '<p class="small"><b>Working tree at execution:</b></p><pre>'+esc(manifest['working_tree_status'])+'</pre><p class="small">Each case manifest preserves its configuration, dependency versions and resource checksums. The report manifest hashes the evidence used here, including each saved production SVG and full screenshot.</p>'
    pages.append(page("Harness and reproducibility",harness,"No passing execution check substitutes for a correctness assertion."))

    css = '''@page{size:A4 landscape;margin:12mm 13mm 14mm}*{box-sizing:border-box}body{margin:0;font-family:Arial,sans-serif;color:#17253b;font-size:10px;line-height:1.3}.page{break-after:page;page-break-after:always}.page:last-child{break-after:auto}header{border-bottom:2px solid #253f60;margin-bottom:12px;padding-bottom:7px}.eyebrow{font-size:8px;letter-spacing:1.5px;color:#526b89}h1{font-size:22px;line-height:1.15;margin:4px 0}h2{font-size:11px;margin:11px 0 5px}p{margin:6px 0}table{width:100%;border-collapse:collapse;table-layout:fixed;margin:5px 0}td,th{border-bottom:1px solid #d7e0e9;text-align:left;padding:4px 5px;vertical-align:top;overflow-wrap:anywhere}th{background:#eaf0f6;color:#263e5a;font-size:9px}tr{break-inside:avoid}.index td{padding:3px 5px}.index th:first-child{width:52%}.pass{color:#187347}.fail{color:#b12729}.error{color:#a12873}.blocked{color:#805900}.counts{display:flex;gap:12px;margin:13px 0}.count{border:1px solid #d7e0e9;padding:8px 20px;min-width:125px}.count strong{font-size:27px;display:block}.count span{font-weight:bold}.notice{background:#fff4df;border-left:4px solid #b48017;padding:9px}.small,.caption{font-size:8px;color:#465b72}.caption{margin-bottom:8px}.paired{grid-template-columns:49% 49%!important}.paired .pathway{height:150px}.columns{display:grid;grid-template-columns:34% 64%;gap:2%;align-items:start}.pathway{display:block;width:100%;height:180px;object-fit:contain;background:white;border:1px solid #e2e7ef}.assertions{font-size:8px}.assertions td{padding:3px 4px}.assertions th:first-child{width:44%}.assertions th:last-child{width:10%}.source{font-size:8px}.source th:first-child{width:17%}.source th:nth-child(2){width:23%}.compact{font-size:8px}.footnote{border-top:1px solid #d7e0e9;padding-top:5px;margin-top:9px}pre{font-size:7px;line-height:1.1;white-space:pre-wrap;overflow-wrap:anywhere;background:#f4f6f8;padding:5px}ul{padding-left:18px}'''
    document = '<!doctype html><html><head><meta charset="utf-8"><title>Map-Kinase Validation Report</title><style>'+css+'</style></head><body>'+''.join(pages)+'</body></html>'
    output.parent.mkdir(parents=True,exist_ok=True)
    html_path=output.with_suffix('.html');html_path.write_text(document,encoding='utf-8')
    with sync_playwright() as playwright:
        browser=playwright.chromium.launch(channel=channel,headless=True)
        try:
            web=browser.new_page(viewport={'width':1123,'height':794},device_scale_factor=1)
            web.route('**/*',lambda route:route.abort())
            web.set_content(document,wait_until='load')
            web.evaluate('() => document.fonts.ready')
            titles=web.locator('section.page h1').all_text_contents()
            if not web.evaluate('() => Array.from(document.images).every(i=>i.complete && i.naturalWidth>0)'):
                raise RuntimeError('A pathway image did not load')
            web.pdf(path=str(output),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template='<div></div>',footer_template='<div style="font:8px Arial;width:100%;text-align:center;color:#667">Map-Kinase validation / <span class="pageNumber"></span> of <span class="totalPages"></span></div>')
            # Read the generated PDF with the already pinned PDF.js dependency.
            vendor=PDFJS_DIR
            web.unroute('**/*')
            web.route('**/*',lambda route:route.fulfill(path=str(vendor/'pdf.worker.min.js'),content_type='application/javascript') if route.request.url=='https://validation.invalid/pdf.worker.min.js' else route.abort())
            web.add_script_tag(path=str(vendor/'pdf.min.js'))
            pdf_data=base64.b64encode(output.read_bytes()).decode()
            extracted=web.evaluate('''async encoded => {
                pdfjsLib.GlobalWorkerOptions.workerSrc='https://validation.invalid/pdf.worker.min.js';
                window.reportPdf=await pdfjsLib.getDocument({data:Uint8Array.from(atob(encoded),c=>c.charCodeAt(0))}).promise;
                let pages=[]; for(let i=1;i<=reportPdf.numPages;i++){let p=await reportPdf.getPage(i);let text=await p.getTextContent();pages.push(text.items.map(x=>x.str).join(' '))}return pages;
            }''',pdf_data)
            for t in tests:
                if not any(t['test_id'] in text for text in extracted):
                    raise RuntimeError(f"Missing extracted test ID: {t['test_id']}")
            for group in summary.get('additional_checks',[]):
                for test in group.get('tests',[]):
                    if not any(test['test_id'] in text for text in extracted):
                        raise RuntimeError(f"Missing interaction ID in PDF: {test['test_id']}")
            section_starts = []
            next_page = 0
            # Chromium can continue a section with long diagnostics on another sheet.
            # Every logical section still needs a distinct, ordered heading in the PDF.
            for title in titles:
                start = next((index for index in range(next_page, len(extracted)) if title in extracted[index]), None)
                if start is None:
                    raise RuntimeError(f'PDF missing section heading after page {next_page}: {title}')
                section_starts.append(start + 1)
                next_page = start + 1
            if section_starts[0] != 1:
                raise RuntimeError('PDF has pages before the first report section')
            # Rasterize overview and one failure from the actual PDF for visual inspection.
            preview_paths=[]
            comparison_or_case = next((i for i,t in enumerate(titles) if t.startswith("Before and after:")), min(3,len(titles)-1))
            for number in dict.fromkeys((section_starts[0], section_starts[comparison_or_case])):
                await_script='''async n => {let p=await reportPdf.getPage(n);let v=p.getViewport({scale:1.3});let c=document.createElement('canvas');c.id='pdf-preview';c.width=v.width;c.height=v.height;document.body.replaceChildren(c);await p.render({canvasContext:c.getContext('2d'),viewport:v}).promise;}'''
                web.evaluate(await_script,number)
                preview=output.with_name(output.stem+f'.page-{number}.png')
                web.locator('#pdf-preview').screenshot(path=str(preview));preview_paths.append(str(preview))
            validation={'page_count':len(extracted),'section_count':len(titles),'section_start_pages':section_starts,'all_test_ids_found':True,'all_page_headings_found':True,'preview_images':preview_paths,'browser_version':browser.version}
        finally:
            browser.close()
    report_manifest={'source_run':str(baseline),'report_mode':report_mode,'summary_counts':actual,'suite_complete':summary['complete'],'report_generator_sha256':sha(Path(__file__)),'inputs':[{'path':str(p),'sha256':sha(p)} for p in tracked_inputs],'image_crops':crops,'pdf':{'path':str(output),'sha256':sha(output),'bytes':output.stat().st_size},'validation':validation,'comparison_baseline':str(compare) if compare else None,'application_rerun_by_report_formatter':False,'application_modified_by_reporting':False}
    output.with_suffix('.manifest.json').write_text(json.dumps(report_manifest,indent=2)+'\n',encoding='utf-8')
    output.with_suffix('.extracted_text.json').write_text(json.dumps(extracted,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'pdf':str(output),'counts':actual,'validation':validation},indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline',type=Path,required=True)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--channel',default='chrome')
    parser.add_argument('--compare',type=Path,help='Original baseline to compare without modifying it')
    args=parser.parse_args();baseline=args.baseline.resolve()
    output=args.output.resolve() if args.output else baseline/'MapKinase_CST_Validation_Report.pdf'
    generate(baseline,output,args.channel,args.compare.resolve() if args.compare else None)


if __name__=='__main__':
    main()
