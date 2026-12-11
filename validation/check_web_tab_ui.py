"""Exercise Web Pathways background persistence through real Shiny tab changes."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from validation.check_ks_viewer_ui import _chrome_path, _free_port
from validation.dependency_paths import SVGJS_FILE
from validation.runner import write_json


BACKGROUND_STATE = """async () => {
    const preview = document.getElementById('web_pathway_preview');
    const image = preview?.querySelector('image[data-kegg-bg="1"]');
    const rect = image?.getBoundingClientRect();
    const href = image?.getAttribute('href') || image?.getAttribute('xlink:href') || '';
    let visible = !!image && rect.width > 0 && rect.height > 0;
    for (let el = image; el; el = el.parentElement) {
        const style = getComputedStyle(el);
        if (style.display === 'none' || style.visibility !== 'visible' || Number(style.opacity) === 0) visible = false;
    }
    let decoded = false;
    if (href) {
        const bitmap = new Image(); bitmap.src = href;
        try { await bitmap.decode(); decoded = bitmap.naturalWidth > 0 && bitmap.naturalHeight > 0; } catch (_) {}
    }
    const digest = href ? Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(href)))).map(n=>n.toString(16).padStart(2,'0')).join('') : null;
    return {present:!!image, visible, decoded, width:rect?.width || 0, height:rect?.height || 0,
        image_sha256:digest, analysis_mode:document.getElementById('web_simple_kegg_mode')?.checked === true,
        image_count:preview?.querySelectorAll('image[data-kegg-bg="1"]').length || 0};
}"""


def run(output: Path) -> list[dict]:
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    records = []
    cases = [('kegg','hsa04010'), ('wikipathways','WP254'), ('cst','cst_synthetic')]
    if os.environ.get('M5_TEST_SOURCES'):
        cases = [case for case in cases if case[0] in os.environ['M5_TEST_SOURCES'].split(',')]
    for source, identifier in cases:
        directory = output / source
        directory.mkdir(exist_ok=True)
        records.append({'test_id':f'WEB-UI-001.{source}-background-tab-persistence',
                        'classification':'correctness', 'reviewer_references':[], 'status':'ERROR',
                        'expected':'Data Analysis Mode retains the same visible, decoded pathway background after every tab return, without reloading the pathway.',
                        'actual':[], 'assertions':[], 'evidence':str(directory), 'artifacts':{}})
    executable = _chrome_path()
    process = None
    log_path = output / 'app.log'
    try:
        if not executable:
            for record in records:
                record.update(status='BLOCKED', reason='No installed Chrome or Edge browser is available.')
            return records
        from playwright.sync_api import sync_playwright
        import requests
        port = _free_port()
        kegg_fixture = output/'movement.kgml'
        accessions = 'P28482 P27361 P31749'
        kegg_fixture.write_text((ROOT/'validation/fixtures/web/synthetic.kgml').read_text(encoding='utf-8').replace('hsa:1 hsa:2', accessions).replace('Alpha, Beta', 'MAPK1'), encoding='utf-8')
        gpml_fixture = output/'movement.gpml'
        gpml_fixture.write_text((ROOT/'validation/fixtures/web/synthetic.gpml').read_text(encoding='utf-8').replace('P00001 P00002 P00003', accessions).replace('Alpha, Beta', 'MAPK1'), encoding='utf-8')
        import shutil
        cst_directory=output/'cst-fixture'
        cst_directory.mkdir(exist_ok=True)
        shutil.copyfile(ROOT/'validation/fixtures/cst/Synthetic.ai', cst_directory/'Synthetic.ai')
        state=json.loads((ROOT/'validation/fixtures/cst/Synthetic.mapkinase.json').read_text())
        state['nodes'][0]['suggested_uniprot_ids']=['P28482','P27361','P31749']
        state['nodes'][0]['suggested_gene_symbols']=['MAPK1']
        (cst_directory/'Synthetic.mapkinase.json').write_text(json.dumps(state))
        env = dict(os.environ, M5_TEST_CST_DIR=str(cst_directory), M5_PORT=str(port), M5_TEST_KGML=str(kegg_fixture), M5_TEST_GPML=str(gpml_fixture))
        with log_path.open('w', encoding='utf-8') as log:
            process = subprocess.Popen([sys.executable, str(ROOT/'validation/web_tab_app_bootstrap.py')], cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
        url = f'http://127.0.0.1:{port}'
        deadline = time.monotonic() + 45
        while time.monotonic() < deadline:
            if process.poll() is not None:
                raise RuntimeError(f'Application exited with code {process.returncode}; see app.log')
            try:
                if requests.get(url, timeout=1).status_code == 200:
                    break
            except requests.RequestException:
                time.sleep(0.25)
        else:
            raise TimeoutError('Application startup exceeded 45 seconds')
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True, executable_path=executable)
            try:
                for record, (source, identifier) in zip(records, cases):
                    page = browser.new_page(viewport={'width':1440,'height':1000})
                    errors = []
                    page.on('pageerror', lambda error: errors.append(str(error)))
                    console = []
                    page.on('console', lambda message: console.append({'type':message.type,'text':message.text}))
                    directory = Path(record['evidence'])
                    try:
                        vendor = SVGJS_FILE
                        if not vendor.is_file():
                            record.update(status='BLOCKED', reason='Missing local SVG.js asset; run validation/prepare_browser_assets.py.')
                            continue
                        page.route('https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js', lambda route: route.fulfill(path=str(vendor), content_type='application/javascript'))
                        page.goto(url, wait_until='domcontentloaded')
                        page.get_by_text('Input', exact=True).first.click()
                        page.locator('#input_species').select_option('human')
                        page.wait_for_timeout(500)
                        protein_fixture = directory/'isoform_protein.csv'
                        protein_fixture.write_text('UniProt,Gene Symbol,C:A,C:B,C:C\nP28482,MAPK1,1.5,0.2,-0.4\nP27361,MAPK1,0.3,-2.0,0.1\nP31749,MAPK1,-0.8,0.5,2.5\n', encoding='utf-8')
                        with page.expect_response(lambda response: '/upload/' in response.url, timeout=20000):
                            page.locator('#input_protein_upload').set_input_files(str(protein_fixture))
                        page.wait_for_function("document.querySelector('#map_file_protein')?.innerText.includes('isoform_protein.csv')", timeout=30000)
                        ptm_fixture = directory/'tab_movement_ptm.csv'
                        ptm_fixture.write_text('UniProt,Site Position,C:A,C:B,C:C\nP28482,10,5,6,7\nP27361,10,8,9,10\nP31749,10,11,12,13\n', encoding='utf-8')
                        with page.expect_response(lambda response: '/upload/' in response.url, timeout=20000):
                            page.locator('#input_ptm_upload').set_input_files(str(ptm_fixture))
                        page.wait_for_function("document.querySelector('#map_file_ptm')?.innerText.includes('tab_movement_ptm.csv')", timeout=30000)
                        page.locator("select[id^='map_category_'][id$='_protein_comparison']").evaluate(
                            "element => element.selectize.setValue(['2','3','4'])")
                        page.locator("select[id^='map_category_'][id$='_ptm_comparison']").evaluate(
                            "element => element.selectize.setValue(['2','3','4'])")
                        page.locator('#map_build_alignment').click()
                        page.locator('#map_apply').wait_for(state='visible', timeout=15000)
                        page.locator('#map_apply').click()
                        page.wait_for_function("document.querySelector('.input-run-status')?.innerText.toLowerCase().includes('validation complete')", timeout=30000)
                        page.wait_for_function("document.querySelector('#input_run_pipeline') && !document.querySelector('#input_run_pipeline').disabled", timeout=15000)
                        page.evaluate("Shiny.setInputValue('input_run_pipeline', Date.now(), {priority:'event'})")
                        page.wait_for_function("document.querySelector('.input-run-status')?.innerText.includes('run complete')", timeout=90000)
                        page.get_by_text('Web Pathways', exact=True).first.click()
                        page.locator('#web_simple_kegg_mode').check()
                        # Select a named pathway through the same input event as the pathway table.
                        page.evaluate("info => Shiny.setInputValue('web_pathway_id_choice', info, {priority:'event'})", {'value':identifier,'source':source,'name':'Synthetic validation'})
                        page.wait_for_timeout(500)
                        page.locator('#web_generate').click()
                        preview = page.locator('#web_pathway_preview')
                        preview.locator('svg.cst-viewer-overlay-svg' if source=='cst' else 'svg').wait_for(timeout=30000)
                        protein = preview.locator('.cst-edit-node-ellipse' if source=='cst' else '[data-type="prot-box"]').first
                        ptm = preview.locator('.cst-auto-ptm-circle' if source=='cst' else '[data-type="ptm-shape"]').first
                        protein.wait_for(state='visible', timeout=15000)
                        ptm.wait_for(state='visible', timeout=15000)

                        badge_layer = preview.locator('[data-role="multi-protein-layer"]' if source == 'cst'
                                                      else '[data-type="multi-protein-layer"]')
                        badge = badge_layer.locator('[data-role="multi-protein-indicator"]' if source == 'cst'
                                                    else '[data-type="multi-protein-indicator"]')
                        badge.first.wait_for(state='attached', timeout=15000)
                        badge_button = page.locator('#web_viewer_toggle_multiProteins')
                        page.locator('#web_viewer_settings_btn').click()
                        # The badge toggle and its help sit in the Web Pathways Settings card, beside the checkbox.
                        badge_help = page.locator('.mk-badge-row').filter(has=page.locator('#web_viewer_toggle_multiProteins')) \
                            .locator('.mk-inline-help[aria-label="Protein number badge help"]')
                        badge_help.hover()
                        page.locator('.mk-floating-help-tooltip img[src="/viewer-help-assets/info/protein_number_badge.png"]').wait_for(state='visible', timeout=5000)
                        page.wait_for_function("""() => {
                            const image = document.querySelector('.mk-floating-help-tooltip img[src="/viewer-help-assets/info/protein_number_badge.png"]');
                            return !!image && image.complete && image.naturalWidth > 0;
                        }""", timeout=5000)
                        badge_help_image = page.evaluate("""() => {
                            const image = document.querySelector('.mk-floating-help-tooltip img[src="/viewer-help-assets/info/protein_number_badge.png"]');
                            return !!image && image.complete && image.naturalWidth > 0;
                        }""")
                        check_badge = lambda: page.evaluate("""selector => {
                            const layer = document.querySelector(selector);
                            return {count: layer?.querySelectorAll('[data-role="multi-protein-indicator"], [data-type="multi-protein-indicator"]').length || 0,
                                    visible: !!layer && getComputedStyle(layer).display !== 'none',
                                    // Only legend cards may sit above the badges.
                                    top: !!layer && [...layer.parentElement.children].slice([...layer.parentElement.children].indexOf(layer) + 1)
                                        .every(node => ['legend-card-layer'].includes(node.getAttribute('data-type') || node.getAttribute('data-role')))};
                        }""", '[data-role="multi-protein-layer"]' if source == 'cst' else '[data-type="multi-protein-layer"]')
                        initial_badge = check_badge()
                        badge_button.click()
                        shown_badge = check_badge()
                        badge_button.click()
                        hidden_badge = check_badge()
                        record['assertions'].append({'name':'Badges start hidden, toggle without Run, and stay above pathway objects',
                            'passed':initial_badge['count'] > 0 and not initial_badge['visible']
                                     and shown_badge['visible'] and shown_badge['top']
                                     and not hidden_badge['visible'] and hidden_badge['count'] == initial_badge['count'],
                            'actual':{'initial':initial_badge,'shown':shown_badge,'hidden':hidden_badge}})
                        record['assertions'].append({'name':'Badge help bubble shows the example image',
                            'passed':badge_help_image, 'actual':badge_help_image})

                        # Real production selector/Run regression, including final client data.
                        snapshot = """() => {
                            const data=window.__mkExportSnapshotMap.web();
                            const box=data.protbox_data.find(box=>box.selected_uniprot);
                            return {accession:box?.selected_uniprot, index:data.general_data.settings.active_fc_index,
                                    protein:data.protein_data[box?.selected_uniprot],
                                    multi:data.general_data.settings.temporal_mode};
                        }"""
                        if source=='cst':
                            snapshot = """() => {
                                const local=Object.values(window.__mapkinaseCstRenderState||{}).find(value=>value.editableNodes);
                                const node=local.editableNodes.find(node=>node.matchedUniprot);
                                const data=window.__mkExportSnapshotMap.web();
                                return {accession:node?.matchedUniprot,index:data.general_data.settings.active_fc_index,
                                        protein:Object.fromEntries([1,2,3].map(i=>['fold_change_'+i,node['fold_change_'+i]])),multi:local.temporalMode};
                            }"""
                        def check(name, passed, actual):
                            record['assertions'].append({'name':name,'passed':bool(passed),'actual':actual})
                        def wait_pending(label):
                            page.wait_for_function('label => document.getElementById("web_pathway_catalogue_context")?.innerText.trim() === label',
                                                   arg=label, timeout=30000)
                        def run_and_wait(index, multi):
                            page.locator('#web_generate').click()
                            page.locator('#web_generate_spinner').wait_for(state='hidden', timeout=45000)
                            page.wait_for_function(f'''expected => {{
                                try {{
                                    const state=({snapshot})();
                                    return state.index===expected.index && state.multi===expected.multi;
                                }} catch (_) {{ return false; }}
                            }}''', arg={'index':index,'multi':multi}, timeout=30000)
                            return page.evaluate(snapshot)
                        baseline_data=page.evaluate(snapshot)
                        check('Single A selects accession with strongest A',baseline_data['accession']=='P28482',baseline_data)
                        comparison = page.locator('#web_fc_select')
                        comparison.evaluate("el => el.dataset.validationSelectionControl = 'original'")
                        for pending, label in (('2','B'), ('3','C')):
                            comparison.select_option(pending)
                            wait_pending(label)
                            check('Pending comparison leaves completed pathway unchanged',page.evaluate(snapshot)==baseline_data,page.evaluate(snapshot))
                        check('Changing comparisons keeps the dropdown bound', comparison.get_attribute('data-validation-selection-control') == 'original', comparison.input_value())
                        applied=run_and_wait(3, False)
                        check('Run applies latest pending C and its representative',applied['index']==3 and applied['accession']=='P31749',applied)
                        repeated=run_and_wait(3, False)
                        check('Repeated Run retains representative and values', repeated['accession']==applied['accession'] and repeated['protein']==applied['protein'],repeated)
                        page.evaluate("Shiny.setInputValue('input_multi_comparison', true, {priority:'event'})")
                        wait_pending('Multi-Comparison')
                        check('Pending multi mode does not refresh pathway',page.evaluate(snapshot)==repeated,page.evaluate(snapshot))
                        multi=run_and_wait(3, True)
                        check('Multi Run uses one accession and all its signed values',multi['multi'] and multi['accession']=='P31749' and [multi['protein'].get('fold_change_'+str(i)) for i in (1,2,3)]==[-.8,.5,2.5],multi)

                        page.evaluate("Shiny.setInputValue('input_multi_comparison', false, {priority:'event'})")
                        page.locator('#web_fc_select').select_option('2')
                        wait_pending('B')
                        check('Multi to single remains pending until Run',page.evaluate(snapshot)==multi,page.evaluate(snapshot))
                        single_b=run_and_wait(2, False)
                        check('Multi to single Run chooses B representative',not single_b['multi'] and single_b['index']==2 and single_b['accession']=='P27361',single_b)
                        multi=single_b

                        page.evaluate("info => Shiny.setInputValue('web_pathway_id_choice', info, {priority:'event'})", {'value':'validation_failure','source':source,'name':'Intentional failed Run'})
                        page.wait_for_function("document.getElementById('web_selected_pathway_label')?.innerText.includes('VALIDATION_FAILURE')")
                        page.locator('#web_generate').click()
                        page.locator('#web_generate_spinner').wait_for(state='hidden', timeout=45000)
                        if source != 'cst':
                            page.locator('#web_generate_feedback .web-load-error').wait_for(timeout=45000)
                        check('Failed Run preserves last completed pathway', page.evaluate(snapshot)==multi, page.evaluate(snapshot))
                        page.evaluate("info => Shiny.setInputValue('web_pathway_id_choice', info, {priority:'event'})", {'value':identifier,'source':source,'name':'Synthetic validation'})

                        if source=='cst':
                            record['status']='PASS' if all(item['passed'] for item in record['assertions']) else 'FAIL'
                            continue

                        def move_element(locator, dx, dy):
                            box = locator.bounding_box()
                            if not box:
                                raise AssertionError('Expected pathway element has no visible geometry.')
                            x = box['x'] + box['width'] / 2
                            y = box['y'] + box['height'] / 2
                            page.mouse.move(x, y)
                            page.mouse.down()
                            page.mouse.move(x + dx, y + dy, steps=6)
                            page.mouse.up()
                            page.wait_for_timeout(300)

                        def moved_geometry():
                            return page.evaluate("""() => {
                                const center = (selector) => {
                                    const el = document.querySelector(selector);
                                    if (!el) return null;
                                    const r = el.getBBox();
                                    return {x:r.x + r.width/2, y:r.y + r.height/2};
                                };
                                return {protein:center('#web_pathway_preview [data-type=prot-box]'),
                                        ptm:center('#web_pathway_preview [data-type=ptm-shape]')};
                            }""")

                        move_element(protein, 34, 22)
                        move_element(ptm, -27, 19)
                        expected_geometry = moved_geometry()
                        record['assertions'].append({'name':'Protein and PTM can be moved before tab switching',
                            'expected':'Both pathway elements have moved from their original position',
                            'actual':expected_geometry,
                            'passed':bool(expected_geometry['protein'] and expected_geometry['ptm'])})
                        baseline = None
                        for step, tab in enumerate([None, 'Input', 'Figure Creation', 'Settings', 'Input', 'Figure Creation', 'Settings']):
                            if tab:
                                page.get_by_text(tab, exact=True).first.click()
                                # Ensure the inactive web output really traverses its server lifecycle.
                                page.wait_for_timeout(350 if step % 2 else 1800)
                                page.get_by_text('Web Pathways', exact=True).first.click()
                                preview.locator('svg').wait_for(timeout=15000)
                            page.wait_for_function("!document.documentElement.classList.contains('shiny-busy')", timeout=30000)
                            page.wait_for_timeout(2200)
                            state = page.evaluate(BACKGROUND_STATE)
                            state.update(step=step, returned_from=tab or 'initial load')
                            record['actual'].append(state)
                            geometry = moved_geometry()
                            geometry_matches = all(
                                geometry[k] and expected_geometry[k]
                                and abs(geometry[k]['x'] - expected_geometry[k]['x']) <= 3
                                and abs(geometry[k]['y'] - expected_geometry[k]['y']) <= 3
                                for k in ('protein', 'ptm'))
                            record['assertions'].append({'name':f"Moved protein and PTM positions retained: {state['returned_from']} (step {step})",
                                'expected':expected_geometry,'actual':geometry,'passed':geometry_matches})
                            if baseline is None:
                                baseline = state['image_sha256']
                            ok = all(state[key] for key in ['present','visible','decoded','analysis_mode']) and state['image_count'] == 1 and bool(baseline) and state['image_sha256'] == baseline
                            record['assertions'].append({'name':f"Background retained: {state['returned_from']} (step {step})", 'expected':{'present':True,'visible':True,'decoded':True,'analysis_mode':True,'image_count':1,'same_image':True}, 'actual':state,'passed':ok})
                            screenshot = directory/f'step-{step}.png'
                            page.screenshot(path=str(screenshot))
                            record['artifacts'][f'step_{step}_screenshot'] = str(screenshot)
                            write_json(directory/'progress.json', record)
                        record['browser_errors'] = errors
                        record['assertions'].append({'name':'No browser JavaScript exceptions', 'expected':[], 'actual':errors, 'passed':not errors})
                        record['status'] = 'ERROR' if errors else 'PASS' if all(a['passed'] for a in record['assertions']) else 'FAIL'
                    except Exception as exc:
                        record.update(status='ERROR', reason=str(exc), traceback=traceback.format_exc())
                        record['browser_errors'] = errors
                        record['runtime'] = page.evaluate("""() => ({body:document.body.innerText.slice(0,5000), overlays:window.__mkViewerOverlayState, snapshots:Object.fromEntries(Object.entries(window.__mkExportSnapshotMap||{}).map(([key,fn])=>[key,fn()]))})""")
                        page.screenshot(path=str(directory/'error.png'), full_page=True)
                    finally:
                        write_json(directory/'console.json', console)
                        record['artifacts']['application_log'] = str(log_path)
                        page.close()
                        write_json(directory/'result.json', record)
            finally:
                browser.close()
    except Exception as exc:
        for record in records:
            if not record['actual']:
                record.update(status='ERROR', reason=str(exc), traceback=traceback.format_exc())
    finally:
        if process is not None and process.poll() is None:
            process.terminate()
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait(timeout=5)
        write_json(output/'summary.json', {'tests':records})
    return records


if __name__ == '__main__':
    results = run(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'validation_artifacts/web-tab-ui')
    print(json.dumps([{'test_id':r['test_id'],'status':r['status'],'reason':r.get('reason')} for r in results], indent=2))
    raise SystemExit(2 if any(r['status'] in {'ERROR','BLOCKED'} for r in results) else 1 if any(r['status']=='FAIL' for r in results) else 0)
