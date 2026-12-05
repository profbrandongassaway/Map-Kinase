"""Adapters to the real KGML/GPML parsers, m4 processor and m3 JavaScript viewer."""
import copy
import contextlib
import json
from pathlib import Path
import re
from unittest.mock import patch

from validation.dependency_paths import SVGJS_FILE
from validation.runner import Blocked, checksum, read_dataset, resolve, source_rows, unavailable, write_json

SVGJS_SHA256 = "0490b8cf4b27f75ceddf1ae462d1142eb3b86f9600e7251175b905c6d1c9057c"


def build_web(config, resources):
    import pandas as pd
    from MapKinase_WebApp.a1_factory import get_pathway_api
    from MapKinase_WebApp.m4_json import PathwayProcessor, DEFAULT_DATA
    from MapKinase_WebApp import m4_json
    from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
    from MapKinase_WebApp.d1_transfer_kegg_annotations import annotate_protein_with_kegg
    from MapKinase_WebApp.d2_psp_regulatorysites import annotate_ptm_dataset
    backend=config['pathway']['backend']
    protein=read_dataset(resolve(config,config['inputs']['protein']),'protein',[],config.get('comparisons',[]))
    ptm=read_dataset(resolve(config,config['inputs']['ptm']),'ptm',protein['main_columns'],config.get('comparisons',[])) if config['inputs'].get('ptm') else None
    raw_protein=copy.deepcopy(protein)
    if config['inputs'].get('metabolite'):
        raise Blocked('Metabolite file validation remains coupled to m5; this adapter does not bypass upload validation')
    pathway_file=resolve(config,config['pathway']['file'])
    if not pathway_file.is_file():raise Blocked(f'Missing pathway source: {pathway_file}')
    resources.append(pathway_file)
    api=get_pathway_api(backend)
    entries,groups,arrows=api.parse_pathway(str(pathway_file))
    if not entries:raise RuntimeError('Production pathway parser returned no entries')
    mapping_mode=config.get('protein_match_mode','uniprot_id')
    if config.get('kegg_mapping'):
        mapping_file=resolve(config,config['kegg_mapping']);resources.append(mapping_file)
        protein.update(annotate_protein_with_kegg(protein,config['species'],json.loads(mapping_file.read_text(encoding='utf-8'))))
    ptm_configs=[]
    if ptm:
        annotations={}
        if config.get('regulatory_annotations'):
            path=resolve(config,config['regulatory_annotations']);resources.append(path)
            annotations={(r['accession'],str(r['position']),r['species'],'phosphorylation'):r['fields'] for r in json.loads(path.read_text(encoding='utf-8'))}
        ptm.update(annotate_ptm_dataset(ptm,config['species'],annotations))
        ptm_config=copy.deepcopy(DEFAULT_DATA['ptm'][0])
        ptm_config.update(dataframe=pd.DataFrame(ptm['rows'],columns=ptm['headers']),file_path=ptm['input_path'],
            uniprot_column=ptm['headers'][0],site_column=ptm['headers'][1],main_columns=[(h,h) for h in ptm['main_columns']],
            modulation_column='PSP: regulatory_site',tooltip_columns=['PSP: ON_FUNCTION'])
        for item in ptm_config['ptm_symbol_list']:
            for key,value in item.items():
                if isinstance(value,dict):value['header_to_search']='PSP: regulatory_site' if key=='symbol_label_4_dict' else 'PSP: ON_FUNCTION'
        ptm_configs=[ptm_config]
    settings={**config.get('display',{})}
    settings.update(settings.pop('ptm',{}))
    settings.update(pathway_source=backend,pathway_id=config['pathway']['identifier'],protein_match_mode=mapping_mode,
        main_columns=protein['main_columns'],prot_uniprot_column=protein['headers'][0],gene_name_column=protein['headers'][1],
        hsa_id_column='KEGG_Gene_ID' if config.get('kegg_mapping') else protein['headers'][0],
        protein_tooltip_columns=protein['headers'][:2]+protein['tooltip_columns'],show_background_image=False)
    frame=pd.DataFrame(protein['rows'],columns=protein['headers'])
    events=[]
    original=PathwayProcessor.choose_protein
    def observed(processor,*args,**kwargs):
        result=original(processor,*args,**kwargs)
        if result is not None:
            row=result['row'].to_dict()
            for position,header in enumerate(protein['main_columns'],1):
                events.append({'observation':'production choose_protein return; columns expanded using configured order, not renderer inference',
                    'selected_accession':result['uniprot_id'],'segment_position':position,'comparison_header':header,'returned_value':row.get(header),
                    'returned_row':row,'source_rows_matching_return':[r for r in source_rows(raw_protein) if all(row.get(k)==v for k,v in r['values'].items())]})
        return result
    reference_context=contextlib.nullcontext()
    if config.get('metabolite_reference'):
        reference=resolve(config,config['metabolite_reference'])
        if not reference.exists():raise Blocked(f'Missing metabolite reference fixture: {reference}')
        resources.append(reference)
        reference_context=patch.object(m4_json,'HMDB_METABOLITES_PARSED_FILE',reference)
        m4_json._build_cached_reference_metabolite_index.cache_clear()
    try:
        with patch.object(PathwayProcessor,'choose_protein',observed),reference_context:
            processor=PathwayProcessor(entries,frame,ptm_configs,settings)
            payload=processor.process_pathway(entries,groups,arrows,frame,ptm_configs,skip_disk_write=True)
    finally:
        if config.get('metabolite_reference'):m4_json._build_cached_reference_metabolite_index.cache_clear()
    if not isinstance(payload,dict):raise RuntimeError('Production pathway processor returned no payload')
    payload.setdefault('general_data', {}).setdefault('settings', {})['main_columns'] = list(protein['main_columns'])
    payload['_bookmark_key']='web'
    if config.get('display',{}).get('active_comparison'):
        payload['_active_fc_index']=protein['main_columns'].index(config['display']['active_comparison'])+1
    return payload,str(create_pathway_svg(payload,show_kegg_bg=False)),{'protein':raw_protein,'ptm':ptm},events,{'entries':entries,'groups':groups,'arrows':arrows}


def normalized_state(raw):
    """Record renderer-selected identity and DOM labels without recomputing selection."""
    export=raw['export'];nodes=[];placements=[]
    for pb in export['protbox_data']:
        selected=pb.get('selected_uniprot')
        if selected is None:raise RuntimeError('Viewer native export omitted selected_uniprot; do not infer renderer selection')
        protein=export['protein_data'].get(selected,{})
        labels=[g['text'] for g in raw['glyphs'] if g['attributes'].get('data-type')=='prot-label' and g['attributes'].get('data-id')==str(pb['protbox_id'])+'_label']
        node={**protein,'id':str(pb['protbox_id']),'originalLabel':pb.get('backup_label'),
              'displayLabel':labels[0] if len(labels)==1 else '(unavailable)',
              'matchedUniprot':selected,'candidateUniprotIds':pb.get('proteins',[])}
        nodes.append(node)
        for key,site in protein.get('PTMs',{}).items():
            shape_id=f"{pb['protbox_id']}__{selected}_{key}_shape"
            shapes=[g for g in raw['glyphs'] if g['attributes'].get('data-id')==shape_id and g['attributes'].get('data-type')=='ptm-shape']
            if shapes:
                label_id=shape_id[:-5]+'label'
                label_glyphs=[g for g in raw['glyphs'] if (g['attributes'].get('data-id')==label_id and g['attributes'].get('data-type')=='ptm-label') or (g['attributes'].get('data-ptm-shape-id')==shape_id and g['attributes'].get('data-type')=='ptm-internal-label')]
                labels=list(dict.fromkeys(g['text'] for g in label_glyphs))
                placements.append({**site,'id':shape_id,'nodeId':str(pb['protbox_id']),'siteLabel':labels[0] if len(labels)==1 else '(unavailable)',
                    'label_glyph_ids':[g['attributes'].get('data-id') for g in label_glyphs], 'ptm_key':key,'dom_index':shapes[0]['dom_index']})
    placements.sort(key=lambda p:p['dom_index'])
    known={p['id'] for p in placements}
    orphaned=[g['attributes'] for g in raw['glyphs'] if g['attributes'].get('data-type')=='ptm-shape' and g['attributes'].get('data-id') not in known]
    return {**raw,'editable_nodes':nodes,'auto_ptm_placements':placements,'orphaned_ptm_glyphs':orphaned,
            'visible_ptm_glyph_ids':[g['attributes']['data-id'] for g in raw['glyphs'] if g['attributes'].get('data-type')=='ptm-shape'],
            'backend':'web','has_successful_render':bool(nodes)}


def capture_web(markup, config, out, resources, interaction=None):
    from playwright.sync_api import sync_playwright
    vendor=SVGJS_FILE
    if not vendor.exists():raise Blocked('Missing SVG.js 3.2.0; run validation/prepare_browser_assets.py')
    resources.append(vendor)
    if checksum(vendor)['sha256']!=SVGJS_SHA256:raise Blocked('SVG.js checksum mismatch')
    # Shiny transport is observed, not an alternate pathway/selection engine.
    bridge="<script>window.__validationTransport=[];window.Shiny={setInputValue:(name,value)=>window.__validationTransport.push({name,value}),addCustomMessageHandler:()=>{}};</script>"
    document='<!doctype html><html><head><meta charset="utf-8"></head><body>'+bridge+markup+'</body></html>'
    (out/'viewer.html').write_text(document,encoding='utf-8')
    logs=[];errors=[];blocked=[]
    with sync_playwright() as playwright:
        try:
            browser=playwright.chromium.launch(channel=config.get('browser',{}).get('channel','chrome'),headless=True)
        except Exception as exc:
            raise Blocked(f'Headless browser unavailable: {exc}') from exc
        try:
            page=browser.new_page(viewport={'width':1200,'height':900},device_scale_factor=1)
            page.on('console',lambda m:logs.append({'type':m.type,'text':m.text}))
            page.on('pageerror',lambda e:errors.append(str(e)))
            def route(request):
                url=request.request.url
                if url=='http://validation.invalid/viewer.html':request.fulfill(body=document,content_type='text/html')
                elif url=='https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js':request.fulfill(path=str(vendor),content_type='application/javascript')
                else:blocked.append(url);request.abort()
            page.route('**/*',route)
            page.goto('http://validation.invalid/viewer.html')
            page.wait_for_function("() => document.querySelector('[data-type=prot-box]') && window.__mkExportSnapshotMap?.web",timeout=15000)
            page.evaluate('() => document.fonts.ready')
            page.evaluate('() => new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)))')

            def observe():
                return page.evaluate('''() => {
                    const svg=document.querySelector('#svgCanvas svg');
                    return {export:window.__mkExportSnapshotMap.web(),
                        glyphs:Array.from(svg.querySelectorAll('path,ellipse,circle,rect,text,line,image,polygon,polyline')).map((e,i)=>({dom_index:i,tag:e.tagName,text:e.tagName==='text'?e.textContent:null,
                            attributes:Object.fromEntries(Array.from(e.attributes).map(a=>[a.name,a.value])),parent_attributes:Object.fromEntries(Array.from(e.parentElement.attributes).map(a=>[a.name,a.value])),screen_bbox:(()=>{let b=e.getBoundingClientRect();return {x:b.x,y:b.y,width:b.width,height:b.height}})(),bbox:(()=>{let b=e.getBBox();return {x:b.x,y:b.y,width:b.width,height:b.height}})()})),
                        visible_text:Array.from(svg.querySelectorAll('text')).map(e=>e.textContent),transport:window.__validationTransport};
                }''')
            state=normalized_state(observe())
            page.screenshot(path=str(out/'rendered.png'),full_page=True)
            (out/'rendered.html').write_text(page.content(),encoding='utf-8')
            (out/'rendered.svg').write_text(page.locator('#svgCanvas svg').evaluate('(s)=>s.outerHTML'),encoding='utf-8')
            if config.get('browser',{}).get('capture_site_annotation_tooltips'):
                target_placement=next((item for item in state.get('auto_ptm_placements',[]) if item.get('siteLabel')=='125;127'),None)
                if target_placement is None:
                    state['site_annotation_tooltip']={'error':'No explicit 125;127 PTM placement was rendered'}
                else:
                    target=page.locator(f'[data-id={json.dumps(str(target_placement.get("id") or ""))}]').first
                    if target.count():
                        target.hover(force=True);page.wait_for_timeout(1150)
                        state['site_annotation_tooltip']=page.evaluate('''() => {
                            const tip=Array.from(document.querySelectorAll('.mk-viewer-tooltip,.cst-viewer-tooltip')).find(el=>getComputedStyle(el).display!=='none'&&el.innerHTML.trim());
                            if(!tip)return {error:'Hover tooltip did not appear'};
                            const rect=el=>{const r=el.getBoundingClientRect();return {x:r.x,y:r.y,width:r.width,height:r.height}};
                            return {text:tip.innerText,html:tip.innerHTML,bbox:rect(tip),cards:Array.from(tip.querySelectorAll('.ptm-site-annotation-card')).map(el=>({text:el.innerText,bbox:rect(el)}))};
                        }''')
                        page.screenshot(path=str(out/'site_annotation_tooltip.png'),full_page=True)
                        state['site_annotation_tooltip_screenshot']='site_annotation_tooltip.png'
                        page.mouse.move(2,2)
                    else:
                        state['site_annotation_tooltip']={'error':f'PTM DOM target not found: {target_placement.get("id")}'}
            def styled_svg():return page.locator('#svgCanvas svg').evaluate('''svg => {
                const clone=svg.cloneNode(true),source=[svg,...svg.querySelectorAll('*')],target=[clone,...clone.querySelectorAll('*')];
                const keys=['display','visibility','opacity','fill','fill-opacity','fill-rule','stroke','stroke-width','stroke-opacity','stroke-dasharray','stroke-linecap','stroke-linejoin','font-family','font-size','font-weight','font-style','text-anchor','dominant-baseline'];
                source.forEach((e,i)=>{let s=getComputedStyle(e);keys.forEach(k=>target[i].style.setProperty(k,s.getPropertyValue(k)))});
                clone.setAttribute('xmlns','http://www.w3.org/2000/svg');return clone.outerHTML;
            }''')
            (out/'rendered_styled.svg').write_text(styled_svg(),encoding='utf-8')
            write_json(out/'application_export.json',state['export'])
            menus=[]
            for node in state['editable_nodes']:
                page.locator(f'[data-type="prot-box"][data-id={json.dumps(node["id"])}]').dispatch_event('contextmenu',{'button':2,'clientX':350,'clientY':250})
                parent=page.locator('.context-menu > ul > li').filter(has_text=re.compile('^PTMs'))
                parent.dispatch_event('mouseenter')
                page.wait_for_function("() => document.querySelector('.context-menu ul ul[data-loaded=\"1\"]')")
                menu=page.locator('.context-menu')
                menus.append({'node_id':node['id'],'text':menu.all_text_contents(),
                    'ptm_site_labels':parent.locator('li[data-observation-id] > span:last-child').all_text_contents()})
                page.mouse.click(2,2)
            state['context_menus']=menus
            action=config.get('browser',{}).get('validation_action')
            if action:
                def select(item,label):
                    page.locator('[data-type="prot-box"][data-id="node-family"]').dispatch_event('contextmenu',{'button':2,'clientX':350,'clientY':250})
                    parent=page.locator('.context-menu > ul > li').filter(has_text=re.compile('^'+item))
                    parent.dispatch_event('mouseenter')
                    if item=='PTMs':page.wait_for_function("() => document.querySelector('.context-menu ul ul[data-loaded=\"1\"]')")
                    clicked=parent.evaluate('''(p,label)=>{const s=p.querySelector('ul');const e=Array.from(s.children).find(x=>x.lastElementChild?.textContent===label);if(!e)return false;e.click();return true}''',label)
                    if not clicked:raise RuntimeError(f'Real menu item missing: {item}/{label}')
                if action=='select-beta':select('Protein','Beta')
                else:select('PTMs','10');select('Protein','Alpha')
                after=normalized_state(observe())
                state['validation_action']={'nodes':after['editable_nodes'],'placements':after['auto_ptm_placements'],'export':after['export'],'glyphs':after['glyphs'],'report_svg':'after_action.svg',
                    'visible_ptm_glyph_ids':[g['attributes']['data-id'] for g in after['glyphs'] if g['attributes'].get('data-type')=='ptm-shape'], 'orphaned_ptm_glyphs':after['orphaned_ptm_glyphs']}
                write_json(out/'after_action.json',state['validation_action'])
                (out/'after_action.svg').write_text(styled_svg(),encoding='utf-8')
                page.screenshot(path=str(out/'after_action.png'),full_page=True)
            state.update(browser_version=browser.version,report_svg='rendered_styled.svg',pathway_backend=config['pathway']['backend'],
            comparison_name_legend=page.locator('[data-comparison-legend] [data-comparison-name]').all_text_contents(),
                export_formats={'native_json':'application_export.json','native_svg':unavailable('No native SVG hook exposed by m3'), 'observed_svg':'rendered_styled.svg','screenshot':'rendered.png'},
                svg_provenance='Actual DOM clone with computed visual styles inlined; no glyph reconstruction')
            if interaction is not None:
                state['interaction'] = interaction(page, state)
            write_json(out/'browser.json',state)
            if errors or any(m['type']=='error' for m in logs):raise RuntimeError('Production web viewer emitted browser errors; see browser_diagnostics.json')
            return state
        finally:
            write_json(out/'browser_diagnostics.json',{'console':logs,'page_errors':errors,'blocked_requests':blocked})
            browser.close()


def web_evidence(payload,datasets,events,rendered,backend):
    return {'schema_version':1,'backend':backend,'source_rows':{k:source_rows(v) for k,v in datasets.items()},
            'protein_segment_headers_in_file_order':datasets['protein']['main_columns'],
            'ptm_segment_headers_in_file_order':datasets['ptm']['main_columns'] if datasets['ptm'] else [],
            'nodes':rendered['editable_nodes'] if rendered else [],'selection_return_observations':events,
            'unavailable':{'residue_letter':unavailable('Not present in input'),'selection_reasons':unavailable('Selector returns chosen payload without a reason')},
            'note':'Normalized identity comes from native renderer export; labels and visible sites come from actual DOM. Raw export/glyphs retained.'}
