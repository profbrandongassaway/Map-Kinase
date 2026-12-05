"""Production Input bookmark: three real uploads, independent mappings and pathway PTMs."""
import contextlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from validation.check_input_species_ui import _chrome_path, _free_port
from validation.dependency_paths import SVGJS_FILE
from validation.runner import write_json


def run(output, after_pathway=None):
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    result = {'test_id':'MULTIPTM-006.input-upload-to-pathway','status':'ERROR','assertions':[],
              'evidence':str(output),'artifacts':{}}
    process = None
    browser = None
    try:
        browser_path = _chrome_path()
        if not browser_path:
            result.update(status='BLOCKED',reason='Chrome/Edge is required for the production Input UI check.')
            return result
        from playwright.sync_api import sync_playwright, expect
        import requests
        files = {
            'protein':'UniProt ID,Gene,C:A,C:B\nP28482,Alpha,1,3\n',
            'ptm':'UniProt ID,Site position,C:A,C:B\nP28482,10,1,2\nP28482,20,.5,.2\n',
            'ptm2':'C:B,Site position,C:A,UniProt ID\n8,10,-6,P28482\n',
            'ptm3':'Site,UniProt ID,C:A,C:B\n10,P28482,4,-2\n',
        }
        for role, text in files.items():
            (output / f'{role}.csv').write_text(text,encoding='utf-8')
        gpml = output / 'pathway.gpml'
        fixture = (ROOT / 'validation/fixtures/web/synthetic.gpml').read_text(encoding='utf-8')
        gpml.write_text(fixture.replace('P00001 P00002 P00003', 'P28482'), encoding='utf-8')
        port = _free_port()
        with (output/'app.log').open('w',encoding='utf-8') as log:
            process = subprocess.Popen([sys.executable,str(ROOT/'validation/web_tab_app_bootstrap.py')],cwd=ROOT,
                env=dict(os.environ,M5_PORT=str(port),M5_TEST_GPML=str(gpml)),stdout=log,stderr=subprocess.STDOUT)
        url = f'http://127.0.0.1:{port}'
        deadline = time.monotonic()+60
        while time.monotonic()<deadline:
            if process.poll() is not None:
                raise RuntimeError('Production application exited; see app.log')
            try:
                if requests.get(url,timeout=1).status_code==200:
                    break
            except requests.RequestException:
                time.sleep(.25)
        else:
            raise RuntimeError('Production application startup timed out')
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True,executable_path=browser_path)
            page = browser.new_page(viewport={'width':1440,'height':1100})
            errors = []
            page.on('pageerror',lambda error:errors.append(str(error)))
            page.route('https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js',lambda route:route.fulfill(path=str(SVGJS_FILE),content_type='application/javascript'))
            page.goto(url,wait_until='domcontentloaded')
            page.get_by_text('Input',exact=True).first.click()
            page.locator('#input_ptm2_upload').wait_for(state='attached',timeout=20000)
            page.locator('#input_ptm3_upload').wait_for(state='attached',timeout=20000)
            page.locator('#input_add_ptm_dataset').click()
            expect(page.locator('.mk-ptm-upload[data-ptm-slot="ptm2"]')).to_be_visible(timeout=15000)
            page.locator('#input_add_ptm_dataset').click()
            expect(page.locator('.mk-ptm-upload[data-ptm-slot="ptm3"]')).to_be_visible(timeout=15000)
            page.locator('#input_species').select_option('human')
            page.locator('#input_ptm_type').select_option('other')
            page.locator('#input_ptm2_type').select_option('other')
            page.locator('#input_ptm3_type').select_option('other')
            def check(name,actual,expected):
                result['assertions'].append({'assertion':name,'actual':actual,'expected':expected,'passed':actual==expected})

            check('Add control reveals the second then third PTM card',page.locator('#input_add_ptm_dataset').is_disabled(),True)

            def upload(role, filename=None):
                path = output/(filename or f'{role}.csv')
                with page.expect_response(lambda response:'/upload/' in response.url,timeout=20000):
                    page.locator(f'#input_{role}_upload').set_input_files(str(path))
                expect(page.locator(f'#map_file_{role}')).to_contain_text(path.name,timeout=30000)

            def apply():
                page.locator('#map_build_alignment').click()
                page.locator('#map_apply').wait_for(state='visible',timeout=15000)
                page.locator('#map_apply').click()

            def assign_comparisons(role, indexes):
                selector = f"select[id^='map_category_'][id$='_{role}_comparison']"
                page.locator(selector).evaluate("(element, values) => element.selectize.setValue(values)", indexes)

            # Upload in the opposite order to the UI cards.
            for role in ('ptm3','ptm2','protein','ptm'):
                upload(role)
            # Prefixes such as C: are not inferred as semantic roles. Assign the
            # comparison columns explicitly just as a user does in the UI.
            for role, indexes in (('protein',['2','3']),('ptm',['2','3']),
                                  ('ptm2',['0','2']),('ptm3',['2','3'])):
                assign_comparisons(role,indexes)
            apply()
            expect(page.locator('#input_run_pipeline')).to_be_enabled(timeout=30000)
            check('PTM 2 has a distinct default shape',page.locator('#input_ptm2_shape').input_value(),'diamond')
            check('PTM 1 has its own shape',page.locator('#input_ptm_shape').input_value(),'circle')
            check('PTM 3 has a third distinct default shape',page.locator('#input_ptm3_shape').input_value(),'square')
            check('PTM 2 has independent comparison alignment',page.locator("select[id^='map_fill_'][id*='_ptm2_']").count(),2)
            check('PTM 3 has independent comparison alignment',page.locator("select[id^='map_fill_'][id*='_ptm3_']").count(),2)
            page.screenshot(path=str(output/'input-three-files.png'),full_page=True)
            with page.expect_download() as download_event:
                page.locator('#download_input_mapping_settings').click()
            profile_path=output/'input-settings.json'
            download_event.value.save_as(str(profile_path))
            profile=json.loads(profile_path.read_text())
            check('Saved input settings include all three PTM mappings',set(profile['datasets']),{'protein','ptm','ptm2','ptm3'})
            check('PTM 2 modification/shape settings are independent',profile['ptm_settings']['ptm2'],{'name':'PTM 2','type':'other','shape':'diamond'})
            check('PTM 3 modification/shape settings are independent',profile['ptm_settings']['ptm3'],{'name':'PTM 3','type':'other','shape':'square'})

            page.evaluate("Shiny.setInputValue('input_run_pipeline',Date.now(),{priority:'event'})")
            page.wait_for_function("document.querySelector('.input-run-status')?.innerText.includes('run complete')",timeout=120000)
            page.get_by_text('Web Pathways',exact=True).first.click()
            headers=page.locator('#web_pathway_table_element thead th')
            expect(headers).to_have_count(6,timeout=120000)
            check('Catalogue exposes one NES column per PTM upload',
                  [text.replace('▲','').replace('▼','').strip() for text in headers.all_text_contents()],
                  ['Source','Pathway','Protein NES','PTM 1 NES','PTM 2 NES','PTM 3 NES'])
            page.locator('#web_simple_kegg_mode').check()
            page.evaluate("Shiny.setInputValue('web_pathway_id_choice',{value:'WP254',source:'wikipathways',name:'Synthetic validation'},{priority:'event'})")
            page.locator('#web_generate').click()
            page.wait_for_function("document.querySelectorAll('#web_pathway_preview [data-type=ptm-shape]').length===4",timeout=60000)
            snapshot=page.evaluate("() => window.__mkExportSnapshotMap.web()")
            sites=list(snapshot['protein_data']['P28482']['PTMs'].values())
            same_site=sorted([(site['dataset_name'],site['shape'],site['fold_change_1'],site['fold_change_2']) for site in sites if site['label']=='10'])
            check('All three uploaded same-site observations reach the pathway independently',same_site,
                  [('PTM 1','Circle',1,2),('PTM 2','Diamond',-6,8),('PTM 3','Square',4,-2)])
            check('Pathway inventory has four distinct observations',len({site['observation_id'] for site in sites}),4)
            check('All three source dataset identities reach the production pathway inventory',len({site['dataset_id'] for site in sites}),3)
            write_json(output/'pathway-export.json',snapshot)
            page.screenshot(path=str(output/'pathway-three-files.png'),full_page=True)
            if after_pathway is not None:
                after_pathway(page, output, check)

            # The standalone Input check covers file removal and invalid uploads.
            # Keep the custom-layout callback's session on its imported Figure
            # Creation state instead of mutating it with the same checks again.
            if after_pathway is None:
                page.get_by_text('Input',exact=True).first.click()
                page.locator('#input_ptm2_shape').select_option('circle')
                expect(page.locator('#input_run_pipeline')).to_be_disabled(timeout=15000)
                apply()
                expect(page.locator('#map_review_panel')).to_contain_text('different shape',timeout=15000)
                check('Conflicting shapes block Run',page.locator('#input_run_pipeline').is_disabled(),True)
                # Restore all three datasets' settings without mixing their mappings.
                page.locator('#input_mapping_settings_upload').set_input_files(str(profile_path))
                expect(page.locator('#input_mapping_settings_status')).to_contain_text('Saved settings loaded',timeout=15000)
                expect(page.locator('#input_ptm2_shape')).to_have_value('diamond',timeout=15000)
                expect(page.locator('#input_ptm3_shape')).to_have_value('square',timeout=15000)
                page.locator('#map_apply').click()
                expect(page.locator('#input_run_pipeline')).to_be_enabled(timeout=15000)
                check('All three mappings restore successfully',page.locator('#input_run_pipeline').is_enabled(),True)

                page.locator('#map_remove_ptm').click()
                expect(page.locator('#map_file_ptm')).to_contain_text('No file loaded',timeout=15000)
                expect(page.locator('#input_run_pipeline')).to_be_disabled(timeout=15000)
                expect(page.locator('#map_file_ptm2')).to_contain_text('ptm2.csv')
                apply()
                expect(page.locator('#input_run_pipeline')).to_be_enabled(timeout=15000)
                page.locator('#input_run_pipeline').click()
                page.wait_for_function("document.querySelector('.input-run-status')?.innerText.includes('run complete')",timeout=120000)
                page.get_by_text('Web Pathways',exact=True).first.click()
                expect(page.locator('#web_pathway_table_element thead th')).to_have_count(5,timeout=120000)
                check('Removed PTM upload disappears from catalogue columns',
                      [text.replace('▲','').replace('▼','').strip() for text in page.locator('#web_pathway_table_element thead th').all_text_contents()],
                      ['Source','Pathway','Protein NES','PTM 2 NES','PTM 3 NES'])
                page.locator('#web_generate').click()
                page.wait_for_function("document.querySelectorAll('#web_pathway_preview [data-type=ptm-shape]').length===2",timeout=60000)
                remaining=page.evaluate("() => Object.values(window.__mkExportSnapshotMap.web().protein_data.P28482.PTMs).map(p=>p.dataset_name).sort()")
                check('Removing PTM 1 preserves PTM 2 and PTM 3',remaining,['PTM 2','PTM 3'])
                page.get_by_text('Input',exact=True).first.click()
                (output/'invalid-third.csv').write_text('UniProt ID,Site position,C:A,C:B\nP28482,10,invalid,8\n',encoding='utf-8')
                upload('ptm3','invalid-third.csv')
                assign_comparisons('ptm3',['2','3'])
                apply()
                expect(page.locator('#map_review_panel')).to_contain_text('finite number',timeout=15000)
                check('An invalid third dataset blocks Run',page.locator('#input_run_pipeline').is_disabled(),True)
            check('Browser has no JavaScript errors',errors,[])
            result['status']='PASS' if all(item['passed'] for item in result['assertions']) else 'FAIL'
            result['artifacts']={'screenshot':str(output/'input-three-files.png'),'pathway_screenshot':str(output/'pathway-three-files.png'),'application_log':str(output/'app.log')}
    except Exception as exc:
        result.update(status='ERROR',reason=str(exc),traceback=traceback.format_exc())
        try:
            page.screenshot(path=str(output/'error.png'),full_page=True)
        except Exception:
            pass
    finally:
        if browser:
            with contextlib.suppress(Exception): browser.close()
        if process and process.poll() is None:
            process.terminate()
            try: process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait(timeout=5)
        # Sets are only assertion conveniences; retain strict, portable JSON.
        for assertion in result['assertions']:
            for key in ('actual','expected'):
                if isinstance(assertion[key],set): assertion[key]=sorted(assertion[key])
        write_json(output/'summary.json',{'tests':[result]})
    return result


if __name__=='__main__':
    result=run(Path(sys.argv[1]))
    print(result['status'],result.get('reason',''))
    sys.exit(0 if result['status']=='PASS' else 1)
