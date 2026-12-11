"""Production custom export -> Figure Creation with current multi-PTM data."""
import json
import contextlib
import io
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from validation.check_multi_ptm_input_ui import run as input_run
from validation.check_multi_ptm_ui import drag, settled
from validation.runner import write_json
from MapKinase_WebApp.mk_custom_ptm_layout import sanitize_ptm_layout


def prepare_cst_export(output):
    from validation.check_multi_ptm_backends import build_cst,datasets,FIXTURES
    from validation.runner import browser_capture
    from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
    from MapKinase_WebApp.m5_main_ui import _build_custom_layout_export
    directory=Path(output)/'cst-source'
    directory.mkdir(parents=True)
    with contextlib.redirect_stdout(io.StringIO()):
        payload=build_cst(datasets())
    # The synthetic CST node is explicitly assigned to the real upload fixture's protein.
    payload['initial_editable_nodes'][0].update(matchedUniprot='P28482',candidateUniprotIds=['P28482'])
    node = payload['initial_editable_nodes'][0]
    for key in node:
        if key.startswith('matched_uniprot_'):
            node[key] = 'P28482'
    for option in node.get('proteinOptions', []):
        option['uniprot'] = 'P28482'
    items=payload['auto_ptm_payload']['items_by_uniprot'].pop('P00001')
    payload['auto_ptm_payload']['items_by_uniprot']['P28482']=items
    payload['temporal_mode']=True
    (directory/'pathway.pdf').write_bytes((FIXTURES/'cst/Synthetic.ai').read_bytes())
    def export(page,state):
        bodies=page.locator('[data-role="ptm-body"]')
        for rank,(dx,dy) in enumerate(((12,-10),(-10,12),(12,15))):
            drag(page,bodies.nth(rank),dx,dy)
        snapshot=page.evaluate('window.__mkExportSnapshotMap.validation()')
        layout=snapshot['protbox_data'][0]['ptm_layout']
        assert len(layout['placements'])==4, layout
        assert {item['rank'] for item in layout['placements']}=={0,1,2,3}
        write_json(Path(output)/'cst-custom.json',_build_custom_layout_export(snapshot))
    browser_capture(str(create_cst_pathway_viewer(payload,export_key='validation')),
        {'_config_dir':str(ROOT/'validation'),'pathway':{'backend':'cst'},'browser':{'channel':'chrome'}},
        directory,[],interaction=export)


def read_positions(page,key):
    return page.evaluate('''key => {
        const snapshot=window.__mkExportSnapshotMap[key]();
        const box=snapshot.protbox_data.find(pb=>pb.selected_uniprot==='P28482');
        return {layout:box.ptm_layout, observations:Object.keys(snapshot.protein_data.P28482.PTMs)};
    }''',key)


def workflow(page,output,check):
    from playwright.sync_api import expect
    bodies=page.locator('#web_pathway_preview [data-type="ptm-shape"]')
    for rank,(dx,dy) in enumerate(((12,-18),(-15,-25),(20,18))):
        drag(page,bodies.nth(rank),dx,dy)
    before=read_positions(page,'web')
    # Users export through the Download Diagram window, which clicks the hidden export button.
    page.locator('[data-mk-download-diagram="web"]:visible').first.click()
    with page.expect_download() as event:
        page.locator('.mk-es-custom:visible').click()
    path=output/'custom-export.json'
    event.value.save_as(str(path))
    # The window stays open after an export; close it before moving on.
    page.locator('.mk-es-close').click()
    page.locator('.mk-es-overlay').wait_for(state='detached',timeout=10000)
    exported=json.loads(path.read_text())
    saved=exported['protbox_data'][0]['ptm_layout']
    check('Custom export retains all visible PTM rank positions',saved['placements'],sanitize_ptm_layout(before['layout'])['placements'])
    check('Custom export omits measurement payloads','protein_data' in exported,False)
    check('Custom export omits old dataset observation keys','ptm_overrides' in exported['protbox_data'][0],False)
    page.get_by_text('Figure Creation',exact=True).first.click()
    page.locator('#figure_upload_custom_pathway').set_input_files(str(path))
    page.wait_for_function("document.querySelectorAll('#figure_pathway_preview [data-type=ptm-shape]').length===4",timeout=60000)
    settled(page)
    restored=read_positions(page,'figure')
    def coordinates(layout):
        return [(item['rank'],round(item['dx'],3),round(item['dy'],3)) for item in layout['placements']]
    check('Figure Creation restores each relative PTM body position',coordinates(restored['layout']),coordinates(saved))
    def label_coordinates(layout):
        return [(item['rank'],round(item.get('label_dx',0),3),round(item.get('label_dy',0),3)) for item in layout['placements']]
    check('Figure Creation restores PTM label positions',label_coordinates(restored['layout']),label_coordinates(saved))
    check('Figure Creation loads all three current PTM datasets',len(restored['observations']),4)
    node=page.locator('#figure_pathway_preview [data-type="prot-box"]').first
    node.dispatch_event('contextmenu',{'button':2,'clientX':350,'clientY':250})
    parent=page.locator('.context-menu > ul > li').filter(has_text='PTMs').first
    parent.dispatch_event('mouseenter')
    page.wait_for_function("document.querySelector('.context-menu ul ul[data-loaded=\"1\"]')")
    check('Imported protein has its full current PTM menu',parent.locator('[data-observation-id]').count(),4)
    page.mouse.click(2,2)
    page.screenshot(path=str(output/'figure-import.png'),full_page=True)

    cst_path=output/'cst-custom.json'
    cst_layout=json.loads(cst_path.read_text())['protbox_data'][0]['ptm_layout']
    page.locator('#figure_upload_custom_pathway').set_input_files(str(cst_path))
    page.wait_for_function("document.querySelectorAll('#figure_pathway_preview [data-type=ptm-shape]').length===4",timeout=60000)
    # Wait for the newly imported geometry rather than the preceding four-body render.
    expect(page.locator('#figure_pathway_preview [data-type="prot-box"]').first).to_have_attribute('data-id','node-family')
    page.wait_for_function('''expected => {
        const layout=window.__mkExportSnapshotMap.figure().protbox_data[0].ptm_layout;
        return layout.placements.length===4 && Math.abs(layout.placements[0].dx-expected)<.01;
    }''',arg=cst_layout['placements'][0]['dx'],timeout=60000)
    cst_restored=read_positions(page,'figure')
    check('CST custom export restores ranked PTM positions in Figure Creation',coordinates(cst_restored['layout']),coordinates(cst_layout))
    check('CST custom export restores PTM label anchors',label_coordinates(cst_restored['layout']),label_coordinates(cst_layout))
    page.screenshot(path=str(output/'figure-cst-import.png'),full_page=True)

    # Use new observation identities and a larger inventory with only three saved positions.
    three=json.loads(path.read_text())
    three['protbox_data'][0]['ptm_layout']['placements']=saved['placements'][:3]
    three_path=output/'three-position-layout.json'
    write_json(three_path,three)
    page.get_by_text('Input',exact=True).first.click()
    replacement=output/'new-first.csv'
    replacement.write_text('UniProt ID,Site position,C:A,C:B\nP28482,50,10,2\nP28482,60,9,3\nP28482,70,8,4\n',encoding='utf-8')
    page.locator('#input_ptm_upload').set_input_files(str(replacement))
    expect(page.locator('#map_file_ptm')).to_contain_text('new-first.csv',timeout=30000)
    page.locator("select[id^='map_category_'][id$='_ptm_comparison']").evaluate(
        "element => element.selectize.setValue(['2','3'])")
    page.locator('#map_build_alignment').click()
    page.locator('#map_apply').click()
    expect(page.locator('#input_run_pipeline')).to_be_enabled(timeout=15000)
    page.evaluate("Shiny.setInputValue('input_run_pipeline',Date.now(),{priority:'event'})")
    page.wait_for_function("document.querySelector('.input-run-status')?.innerText.includes('run complete')",timeout=120000)
    page.get_by_text('Figure Creation',exact=True).first.click()
    page.locator('#figure_upload_custom_pathway').set_input_files(str(three_path))
    page.wait_for_function('''() => {
        try {
            const snapshot=window.__mkExportSnapshotMap.figure();
            return Object.keys(snapshot.protein_data.P28482.PTMs).length===5
                && document.querySelectorAll('#figure_pathway_preview [data-type=ptm-shape]').length===4;
        } catch (_) { return false; }
    }''',timeout=60000)
    new=read_positions(page,'figure')
    check('New dataset uses the saved first three relative positions',coordinates({'placements':new['layout']['placements'][:3]}),coordinates({'placements':saved['placements'][:3]}))
    check('New dataset retains all five PTMs in inventory',len(new['observations']),5)
    check('New dataset spawns an additional fourth PTM',len(new['layout']['placements']),4)
    check('New upload creates new observation identities',new['observations']!=before['observations'],True)
    write_json(output/'figure-restored.json',new)
    page.screenshot(path=str(output/'figure-new-dataset.png'),full_page=True)
    page.locator('#figure_pathway_preview [data-type="prot-box"]').first.dispatch_event('contextmenu',{'button':2,'clientX':350,'clientY':250})
    parent=page.locator('.context-menu > ul > li').filter(has_text='PTMs').first
    parent.dispatch_event('mouseenter')
    page.wait_for_function("document.querySelector('.context-menu ul ul[data-loaded=\"1\"]')")
    parent.locator('[data-observation-id="'+new['observations'][4]+'"]').dispatch_event('click')
    page.wait_for_function("document.querySelectorAll('#figure_pathway_preview [data-type=ptm-shape]').length===5",timeout=15000)
    check('Retained PTMs without saved coordinates can be recovered from the menu',len(read_positions(page,'figure')['layout']['placements']),5)


def run(output):
    prepare_cst_export(output)
    record=input_run(output,after_pathway=workflow)
    record['test_id']='MULTIPTM-007.custom-layout-figure-roundtrip'
    write_json(Path(output)/'summary.json',{'tests':[record]})
    return record


if __name__=='__main__':
    record=run(Path(sys.argv[1]))
    print(record['status'],record.get('reason',''))
    sys.exit(0 if record['status']=='PASS' else 1)
