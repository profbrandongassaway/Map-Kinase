"""Real app + real backend browser integration, instrumented by a test entrypoint."""
import csv,json,math,os,re,subprocess,sys,time
from pathlib import Path
import requests
from validation.check_input_species_ui import _chrome_path,_free_port
from validation.dependency_paths import VALIDATION_PYTHON
from MapKinase_WebApp.enrichment.mapping import Mapper
from MapKinase_WebApp.enrichment.pathways import load_pathways

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'validation_artifacts/enrichment_ui/browser'


def main():
    from playwright.sync_api import sync_playwright,expect
    OUT.mkdir(parents=True,exist_ok=True);events=OUT/'calls.jsonl';events.write_text('')
    mapper=Mapper(ROOT,'mmu');paths,_,_=load_pathways(ROOT,mapper,organism='mmu')
    target=next(p for p in paths if p.pathway_id=='mmu04010')
    chosen={}
    for acc,genes in sorted(mapper.up.items()):
        if len(genes)==1 and '-' not in acc:chosen.setdefault(next(iter(genes)),acc)
    inside=[g for g in sorted(target.genes) if g in chosen][:16]
    outside=[g for g in sorted(chosen) if g not in target.genes][:16]
    accessions=[chosen[g] for g in inside+outside]
    for role in ['protein','ptm']:
        with (OUT/f'{role}.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.writer(f)
            if role=='protein':
                w.writerow(['UniProtID','Gene Symbol','C:A','C:B'])
                for i,acc in enumerate(accessions):w.writerow([acc,'gene'+str(i),math.sin(i)*1.5,math.cos(i)*1.7])
            else:
                w.writerow(['UniProtID','Site Position','C:B','C:A','C:C','Gene Name'])
                for i in range(64):
                    name = f"{'Z' if i < 32 else 'A'}label{i % 32}"
                    w.writerow([accessions[i%32],100+i,math.sin(i)*1.4,math.cos(i)*1.8,math.cos(i+.5),name])
    def log():
        return [json.loads(l) for l in events.read_text(encoding='utf-8').splitlines() if l]
    def count():return sum(r['event']=='started' for r in log())
    def wait_completed(page,number):
        deadline=time.monotonic()+120
        while sum(e['event']=='completed' for e in log())<number:
            if time.monotonic()>deadline:raise AssertionError('Backend completion timed out: '+str([(e['event'],e.get('reason')) for e in log()]))
            page.wait_for_timeout(100)
    server_python=VALIDATION_PYTHON
    if not server_python.exists():server_python=Path(sys.executable)
    port=_free_port();env=dict(os.environ,M5_PORT=str(port),ENRICHMENT_TEST_LOG=str(events))
    with (OUT/'app.log').open('w',encoding='utf-8') as handle:
        process=subprocess.Popen([str(server_python),'-B','-m','validation.enrichment_ui_test_app'],cwd=ROOT,env=env,stdout=handle,stderr=subprocess.STDOUT)
    checks=[];errors=[]
    try:
        for _ in range(150):
            if process.poll() is not None:raise RuntimeError((OUT/'app.log').read_text(encoding='utf-8')[-5000:])
            try:
                if requests.get(f'http://127.0.0.1:{port}',timeout=.5).status_code==200:break
            except requests.RequestException:pass
            time.sleep(.2)
        with sync_playwright() as pw:
            browser=pw.chromium.launch(headless=True,executable_path=_chrome_path())
            page=browser.new_page(viewport={'width':1440,'height':1100});page.on('pageerror',lambda e:errors.append(str(e)))
            page.goto(f'http://127.0.0.1:{port}',wait_until='domcontentloaded')
            page.get_by_text('Input',exact=True).first.click();page.locator('#input_species').select_option('mouse')
            for role in ['protein','ptm']:
                page.locator(f'#input_{role}_upload').set_input_files(str(OUT/f'{role}.csv'))
                expect(page.locator(f'#map_file_{role}')).to_contain_text('File read',timeout=30000)
            for role,columns in [('protein',['2','3']),('ptm',['2','3','4'])]:
                control=page.locator(f"select[id^='map_category_'][id$='_{role}_comparison']")
                control.evaluate('(el, columns) => {el.selectize.clear(); columns.forEach(c=>el.selectize.addItem(c));}',columns)
                expect(control).to_have_values(columns)
            page.locator('#map_build_alignment').click();page.wait_for_timeout(800)
            (OUT/'page.txt').write_text(page.locator('body').inner_text(),encoding='utf-8')
            expect(page.locator('#map_apply')).to_be_visible(timeout=15000)
            page.locator('#map_apply').click()
            expect(page.locator('#map_review_panel')).to_contain_text('3 comparisons ready',timeout=30000)
            page.locator('#input_run_pipeline').click()
            expect(page.locator('.input-run-status')).to_contain_text('run complete',timeout=120000)
            page.get_by_text('Web Pathways',exact=True).first.click()
            wait_completed(page,2)
            headers=page.locator('#web_pathway_table_element thead th')
            expect(headers).to_have_count(4,timeout=30000)
            mixed_geometry = headers.evaluate_all("""columns => {
                const left = columns[0].getBoundingClientRect().left;
                return {start: columns[2].getBoundingClientRect().left - left,
                        width: columns[3].getBoundingClientRect().right - left,
                        proteinWidth: columns[2].getBoundingClientRect().width};
            }""")
            assert count()==2,log();checks.append('Input submits separate protein and PTM analyses to the real backend')
            result=[row for event in log() if event['event']=='completed' for row in event['rows'] if row['status'] not in {'no_protein_input','no_ptm_input'}]
            assert {r['comparison'] for r in result}=={'C:A','C:B','C:C'}
            assert not any(r['analysis_type']=='protein' and r['comparison']=='C:C' and r['NES'] is not None for r in result)
            checks.append('PTM-only comparison is retained; protein missing comparison stays unavailable')
            page.locator('#web_pathway_id').fill('mmu04010')
            expect(page.locator('#web_pathway_table_element tbody tr')).to_have_count(1,timeout=15000)
            def expected(kind,comp):return next((r['NES'] for r in result if r['pathway_id']=='mmu04010' and r['analysis_type']==kind and r['comparison']==comp),None)
            for n,comp in [(1,'C:A'),(2,'C:B'),(3,'C:C')]:
                page.locator('#web_fc_select').select_option(str(n))
                row=page.locator('#web_pathway_table_element tbody tr')
                for kind,cell in [('protein',2),('ptm',3)]:
                    value=expected(kind,comp);expect(row.locator('td').nth(cell)).to_have_text('' if value is None else f'{value:.5g}')
            assert count()==2;checks.append('Named comparison switches display exact cached scores without recomputation')
            # Shiny update through the actual existing settings control.
            page.evaluate("Shiny.setInputValue('input_multi_comparison',true,{priority:'event'})")
            row=page.locator('#web_pathway_table_element tbody tr')
            for kind,cell in [('protein',2),('ptm',3)]:
                values=[(c,expected(kind,c)) for c in ['C:A','C:B','C:C']];values=[v for v in values if v[1] is not None]
                winner=max(values,key=lambda v:abs(v[1]));expect(row.locator('td').nth(cell)).to_have_text(f'{winner[1]:.5g}')
                assert winner[0] in row.locator('td').nth(cell).get_attribute('title')
            assert count()==2;checks.append('Real table multi summary keeps signed independent NES winners and provenance')
            page.locator('#web_pathway_id').fill('^WP');page.wait_for_timeout(400)
            first=page.locator('#web_pathway_table_element tbody tr').first
            expect(first).to_have_attribute('data-source','WikiPathways');first.click()
            expect(page.locator('#web_selected_pathway_label')).to_contain_text('WikiPathways',ignore_case=True)
            expect(first).to_have_attribute('aria-selected','true')
            expect(first.locator('td').first).to_have_css('background-color','rgb(219, 234, 254)')
            page.locator('#web_pathway_id').fill('mmu04010')
            first=page.locator('#web_pathway_table_element tbody tr').first
            expect(first).to_have_attribute('data-value','mmu04010');first.click()
            expect(page.locator('#web_selected_pathway_label')).to_contain_text('KEGG',ignore_case=True)
            headers.nth(1).click()
            expect(headers.nth(2)).to_have_attribute('aria-sort','none')
            expect(first).to_have_attribute('aria-selected','true')
            expect(first.locator('td').first).to_have_css('background-color','rgb(219, 234, 254)')
            assert count()==2;checks.append('KEGG/WikiPathways navigation preserves pathway choices and does not compute enrichment')
            page.screenshot(path=str(OUT/'table.png'),full_page=True)
            page.get_by_text('Input',exact=True).first.click();page.locator('#map_remove_protein').click()
            expect(page.locator('#input_run_pipeline')).to_be_disabled()
            gene = page.locator("select[id^='map_category_'][id$='_ptm_gene']")
            gene.evaluate("el => el.selectize.clear()")
            page.locator('#map_build_alignment').click()
            expect(page.locator('#map_review_panel')).to_contain_text('choose exactly one Gene Name column')
            gene.evaluate("el => el.selectize.setValue('5')")
            page.locator('#map_build_alignment').click();page.locator('#map_apply').click()
            expect(page.locator('#map_review_panel')).to_contain_text('3 comparisons ready',timeout=30000)
            page.locator('#input_run_pipeline').click()
            expect(page.locator('.input-run-status')).to_contain_text('run complete',timeout=120000)
            page.get_by_text('Web Pathways',exact=True).first.click()
            wait_completed(page,3)
            expect(headers).to_have_count(3,timeout=30000)
            expect(headers.nth(2)).to_contain_text('NES')
            expect(headers.nth(2)).not_to_contain_text('Protein')
            compact_geometry = headers.evaluate_all("""columns => {
                const left = columns[0].getBoundingClientRect().left;
                return {start: columns[2].getBoundingClientRect().left - left,
                        width: columns[2].getBoundingClientRect().right - left};
            }""")
            assert math.isclose(compact_geometry['start'], mixed_geometry['start'], abs_tol=1), compact_geometry
            assert math.isclose(compact_geometry['width'], mixed_geometry['width'] - mixed_geometry['proteinWidth'], abs_tol=1), compact_geometry
            checks.append('The first PTM NES column takes the Protein NES position and the catalogue shrinks by one column')
            assert count()==3,log();last=[e for e in log() if e['event']=='completed'][-1]['rows']
            assert all(r['status']=='no_protein_input' for r in last if r['analysis_type']=='protein')
            ptm_result = next(r for r in last if r['analysis_type']=='ptm' and r['pathway_id']=='mmu04010' and r['comparison']=='C:A')
            assert ptm_result['status']=='scored' and math.isfinite(ptm_result['NES']), ptm_result
            page.locator('#web_pathway_id').fill('mmu04010')
            score_cell = page.locator('#web_pathway_table_element tbody tr[data-value="mmu04010"] td').nth(2)
            expect(score_cell).not_to_have_text('', timeout=20000)
            comparison = page.locator('#web_fc_select option').filter(has_text=re.compile(r'^C:A$'))
            expect(comparison).to_have_count(1)
            page.evaluate("""index => {
                Shiny.setInputValue('input_multi_comparison', false, {priority:'event'});
                Shiny.setInputValue('web_fc_select', index, {priority:'event'});
            }""", comparison.get_attribute('value'))
            expect(score_cell).to_have_text(f"{ptm_result['NES']:.5g}", timeout=15000)
            checks.append('Removing protein requires a PTM gene column and displays a finite PTM-only NES')
            page.get_by_text('Input',exact=True).first.click()
            # Hold the second submission until removing its input invalidates it.
            changed=OUT/'ptm_changed.csv'
            changed.write_text((OUT/'ptm.csv').read_text(encoding='utf-8').replace('100,0.0,','100,0.42,',1),encoding='utf-8')
            page.locator('#input_ptm_upload').set_input_files(str(changed))
            expect(page.locator('#map_file_ptm')).to_contain_text('ptm_changed.csv',timeout=30000)
            control=page.locator("select[id^='map_category_'][id$='_ptm_comparison']")
            control.evaluate("el=>{el.selectize.clear();['2','3','4'].forEach(c=>el.selectize.addItem(c));}")
            page.locator('#map_build_alignment').click();page.locator('#map_apply').click()
            expect(page.locator('#map_review_panel')).to_contain_text('3 comparisons ready',timeout=30000)
            page.wait_for_timeout(5100)  # respect the existing submission throttle
            (OUT/'hold_job').write_text('test')
            page.locator('#input_run_pipeline').click()
            deadline=time.monotonic()+30
            while count()<4 and time.monotonic()<deadline:
                page.wait_for_timeout(100)
            assert count()==4,log()
            page.locator('#map_remove_ptm').click()
            expect(page.locator('#input_run_pipeline')).to_be_disabled()
            deadline=time.monotonic()+30
            while time.monotonic()<deadline and not any(e['event']=='error' for e in log()):
                page.wait_for_timeout(100)
            assert any(e['event']=='error' and e['reason']=='Enrichment cancelled' for e in log()),log()
            (OUT/'hold_job').unlink(missing_ok=True)
            expect(page.get_by_role('tab',name='Web Pathways')).to_have_css('pointer-events','none')
            assert count()==4
            checks.append('Clearing inputs cancels computation and locks the pathway view without a new job')
            protein_page = browser.new_page(viewport={'width':1440,'height':1100})
            protein_page.goto(f'http://127.0.0.1:{port}', wait_until='domcontentloaded')
            protein_page.get_by_role('tab', name='Input', exact=True).click()
            protein_page.locator('#input_species').select_option('mouse')
            protein_page.locator('#input_protein_upload').set_input_files(str(OUT/'protein.csv'))
            expect(protein_page.locator('#map_file_protein')).to_contain_text('File read', timeout=30000)
            protein_page.locator("select[id^='map_category_'][id$='_protein_comparison']").evaluate(
                "el => el.selectize.setValue(['2','3'])")
            protein_page.locator('#map_build_alignment').click()
            protein_page.locator('#map_apply').click()
            expect(protein_page.locator('#map_review_panel')).to_contain_text('2 comparisons ready', timeout=30000)
            protein_page.locator('#input_run_pipeline').click()
            expect(protein_page.locator('.input-run-status')).to_contain_text('run complete', timeout=120000)
            protein_page.get_by_role('tab', name='Web Pathways', exact=True).click()
            protein_headers = protein_page.locator('#web_pathway_table_element thead th')
            expect(protein_headers).to_have_count(3)
            expect(protein_headers.nth(2)).to_contain_text('Protein NES')
            wait_completed(protein_page, 4)
            checks.append('A separate protein-only session shows Protein NES as its sole score column')
            assert not errors,errors;browser.close()
        (OUT/'summary.json').write_text(json.dumps(dict(status='passed',checks=checks,backend_calls=count(),server_python=str(server_python)),indent=2))
        print(json.dumps(dict(status='passed',checks=checks),indent=2))
    except Exception:
        if 'page' in locals():
            try:page.screenshot(path=str(OUT/'error.png'),full_page=True);(OUT/'page.txt').write_text(page.locator('body').inner_text(),encoding='utf-8')
            except Exception:pass
        raise
    finally:
        (OUT/'hold_job').unlink(missing_ok=True)
        process.terminate()
        try:process.wait(10)
        except subprocess.TimeoutExpired:process.kill();process.wait(5)

if __name__=='__main__':main()
