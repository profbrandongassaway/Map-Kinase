"""Actual-browser shared PTM slots and observation-specific interactions."""
import argparse
import contextlib
from copy import deepcopy
import io
import json
from pathlib import Path
import re
import sys
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
from validation.check_multi_ptm_backends import datasets, build_web, build_cst, FIXTURES
from validation.geometry import ptm_inventory_assertion
from validation.runner import Blocked, browser_capture, manifest, write_json
from validation.web_backend import capture_web


EXPECTED = [("experiment-a", "30", "circle"), ("experiment-b", "20", "diamond"),
            ("experiment-a", "10", "circle"), ("experiment-b", "10", "diamond")]
SCENARIOS = ("mixed", "large-single", "three-comparisons", "adjacent", "crowded")


def settled(page):
    page.evaluate("() => new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)))")


def snapshot(page, backend):
    return page.evaluate("""backend => {
        const cst=backend==='cst';
        const root=cst ? document.querySelector('svg[id^="cst-overlay-"]') : document.querySelector('#svgCanvas svg');
        const bodySelector=cst ? '[data-role="ptm-body"]' : '[data-type="ptm-shape"]';
        const bounds=element=>{const box=element.getBoundingClientRect();return {x:box.x,y:box.y,width:box.width,height:box.height};};
        const nodes=Array.from(root.querySelectorAll(cst ? '[data-role="body"]' : '[data-type="prot-box"]')).map(element=>({
            id:element.dataset.nodeId || element.dataset.id,bounds:bounds(element)}));
        const bodies=Array.from(root.querySelectorAll(bodySelector)).filter(element=>element.tagName!=='image').map(element=>{
            const id=element.dataset.ptmId || element.dataset.id, base=id.replace(/_shape$/,'');
            const owner=element.dataset.nodeId || element.dataset.protboxId;
            const owned=(role,type)=>Array.from(root.querySelectorAll(cst ? `[data-ptm-id="${id}"][data-role="${role}"]` : `[data-type="${type}"]`))
                .filter(part=>cst || part.dataset.ptmShapeId===id || part.dataset.id===base+'_'+role.replace('ptm-',''))
                .map(part=>({tag:part.tagName,role,text:part.textContent,bounds:bounds(part),attributes:Object.fromEntries(Array.from(part.attributes).map(attr=>[attr.name,attr.value]))}));
            const matrix=element.getScreenCTM();
            return {id,node_id:owner,observation_id:element.dataset.observationId,dataset_id:element.dataset.datasetId,
                site:element.dataset.siteLabel,shape:element.dataset.ptmShape,slot:element.dataset.posKey || null,tag:element.tagName,bounds:bounds(element),
                scale:Math.max(Math.hypot(matrix.a,matrix.b),Math.hypot(matrix.c,matrix.d)),stroke_width:Number(element.dataset.ptmOutlineWidth),
                parts:{labels:owned('ptm-label','ptm-label'),symbols:owned('ptm-symbol','ptm-symbol'),fills:owned('ptm-fill','ptm-shape-segment'),outlines:owned('ptm-outline','ptm-shape-outline')}};
        });
        const local=cst ? Object.values(window.__mapkinaseCstRenderState || {})[0] : null;
        const exported=cst ? window.__mkExportSnapshotMap.validation() : window.__mkExportSnapshotMap.web();
        const bodyIds=new Set(bodies.map(body=>body.id));
        const orphaned=Array.from(root.querySelectorAll(cst ? '[data-role="ptm-fill"],[data-role="ptm-outline"]' : '[data-ptm-shape-id]'))
            .filter(part=>!bodyIds.has(cst ? part.dataset.ptmId : part.dataset.ptmShapeId)).map(part=>part.outerHTML);
        return {bodies,nodes,orphaned,placement_status:local ? local.ptmPlacementStatus : exported.protbox_data.map(pb=>pb.ptm_placement_status),
            choices:local ? local.editableNodes.map(node=>({id:node.id,forced:node.forcedAutoPtmKeysByUniprot,hidden:node.hiddenAutoPtmKeysByUniprot})) : exported.protbox_data.map(pb=>({id:pb.protbox_id,overrides:pb.ptm_overrides}))};
    }""", backend)


def body_locator(page, backend, identity):
    role = '[data-role="ptm-body"]' if backend == "cst" else '[data-type="ptm-shape"]'
    return page.locator(role + f'[data-observation-id={json.dumps(identity)}]').first


def node_locator(page, backend, node_id="node-family"):
    return page.locator(f'[data-role="body"][data-node-id={json.dumps(node_id)}]' if backend == "cst"
                        else f'[data-type="prot-box"][data-id={json.dumps(node_id)}]').first


def open_ptm_menu(page, backend):
    node_locator(page, backend).dispatch_event("contextmenu", {"button": 2, "clientX": 350, "clientY": 250})
    selector = '.cst-node-context-menu > div' if backend == 'cst' else '.context-menu > ul > li'
    parent = page.locator(selector).filter(has_text=re.compile('^PTMs')).first
    parent.dispatch_event('mouseenter')
    if backend != 'cst':
        page.wait_for_function("() => document.querySelector('.context-menu ul ul[data-loaded=\"1\"]')")
    return parent.locator('[data-observation-id]')


def drag(page, locator, dx, dy):
    box = locator.bounding_box()
    if not box:
        raise AssertionError('Expected a visible production drag target')
    # Find exposed body geometry so an overlapping draggable label does not
    # turn the intended body drag into an unrelated label edit.
    point = locator.evaluate("""element=>{
        const box=element.getBoundingClientRect();
        for (const [fx,fy] of [[.25,.5],[.75,.5],[.5,.25],[.5,.75],[.5,.5],[.1,.5]]) {
            const x=box.x+box.width*fx,y=box.y+box.height*fy;
            if (document.elementFromPoint(x,y)===element) return {x,y};
        }
        return {x:box.x+box.width/2,y:box.y+box.height/2};
    }""")
    x, y = point['x'], point['y']
    page.mouse.move(x, y)
    page.mouse.down()
    page.mouse.move(x + dx, y + dy, steps=5)
    page.mouse.up()
    settled(page)


def interactions(page, backend, scenario, directory, assertions, segment_count):
    states = {}

    def check(name, actual, expected):
        assertions.append({'assertion': name, 'actual': actual, 'expected': expected, 'passed': actual == expected})

    def observe(name, expected_inventory=None):
        settled(page)
        state = snapshot(page, backend)
        states[name] = state
        check(name + ': no orphaned fill/outline/label components remain', state['orphaned'], [])
        if expected_inventory is not None:
            inventory_check = ptm_inventory_assertion(state['bodies'], expected_inventory)
            inventory_check['assertion'] = name + ': ' + inventory_check['assertion']
            assertions.append(inventory_check)
        validate_parts(state, name)
        page.screenshot(path=str(directory / (name + '.png')), full_page=True)
        write_json(directory / (name + '.json'), state)
        return state

    def validate_parts(state, name):
        for body in state['bodies']:
            label = name + ': ' + body['id']
            check('Actual SVG shape belongs to its dataset: ' + label, body['tag'], 'circle' if body['shape'] == 'circle' else 'polygon')
            parts = body['parts']
            check('One label belongs to observation: ' + label, len(parts['labels']), 1)
            check('Label carries the correct site: ' + label, [part['text'] for part in parts['labels']], [body['site']])
            b = body['bounds']
            size = max(b['width'], b['height'])
            for part in parts['labels']:
                other = part['bounds']
                dx = max(b['x']-other['x']-other['width'], other['x']-b['x']-b['width'], 0)
                dy = max(b['y']-other['y']-other['height'], other['y']-b['y']-b['height'], 0)
                check('Label remains adjacent to its own body: ' + label, (dx*dx+dy*dy)**.5 <= size*.75, True)
            required_symbol = (body['dataset_id'], body['site']) in {('experiment-a','30'),('experiment-b','20'),('experiment-a','5')}
            check('Annotation symbol belongs to the correct observation: ' + label, len(parts['symbols']), int(required_symbol))
            for part in parts['symbols']:
                other = part['bounds']
                dx = other['x']+other['width']/2 - b['x']-b['width']/2
                dy = other['y']+other['height']/2 - b['y']-b['height']/2
                check('Annotation symbol stays centered: ' + label, (dx*dx+dy*dy)**.5 <= size*.15, True)
            if segment_count > 1:
                check('Fill segments belong to observation: ' + label, len(parts['fills']), segment_count)
                check('Outline segments belong to observation: ' + label, len(parts['outlines']), segment_count)
                for kind in ('fills', 'outlines'):
                    boxes = [part['bounds'] for part in parts[kind]]
                    if boxes:
                        union = {'x': min(box['x'] for box in boxes), 'y': min(box['y'] for box in boxes)}
                        union.update(width=max(box['x'] + box['width'] for box in boxes) - union['x'],
                                     height=max(box['y'] + box['height'] for box in boxes) - union['y'])
                        check(kind + ' cover their own body: ' + label,
                              all(abs(union[key] - b[key]) <= size*.06 for key in union), True)

    expected = [] if scenario == 'crowded' and backend == 'cst' else EXPECTED + ([('experiment-a', '5', 'circle')] if scenario == 'adjacent' else [])
    initial = observe('initial', expected)
    check('Each body has a unique rendered identity', len({body['id'] for body in initial['bodies']}), len(initial['bodies']))
    if backend != 'cst':
        slots = [(body['node_id'],body['slot']) for body in initial['bodies']]
        check('Every automatic PTM uses a named slot', all(slot for _,slot in slots), True)
        check('Both datasets share one set of slots per protein', len(set(slots)), len(slots))
        family = [body for body in initial['bodies'] if body['node_id'] == 'node-family']
        expected_slots = ['N1','N2','N3','S1'] if scenario == 'large-single' else ['N1','N3','S1','S3']
        check('Pooled rank uses the original slot order', [body['slot'] for body in family], expected_slots)
        owner = next(node['bounds'] for node in initial['nodes'] if node['id'] == 'node-family')
        for body in family:
            slot, bounds = body['slot'], body['bounds']
            x = owner['x'] + owner['width'] * {'1':.2,'2':.5,'3':.8}[slot[1]]
            y = owner['y'] - 4*body['scale'] if slot[0] == 'N' else owner['y'] + owner['height'] + 4*body['scale']
            error = abs(bounds['x']+bounds['width']/2-x) + abs(bounds['y']+bounds['height']/2-y)
            check('Body stays at its original named slot: '+body['id'], error <= 1, True)
        # Body size and neighboring proteins must not invoke a second layout pass.
        page.wait_for_timeout(150)
        stable = snapshot(page, backend)
        check('Automatic PTM positions stay stable after rendering',
              [(body['id'],body['bounds']) for body in stable['bodies']],
              [(body['id'],body['bounds']) for body in initial['bodies']])

    menu = open_ptm_menu(page, backend)
    menu_ids = menu.evaluate_all('(elements)=>elements.map(element=>element.dataset.observationId)')
    check('Complete PTM menu inventory is retained', len(menu_ids), 7)
    check('Same-site observations have separate menu identities', len(set(menu_ids)), 7)
    if scenario == 'crowded':
        if backend != 'cst':
            check('Neighboring shapes do not move or hide assigned PTM slots', len(initial['bodies']), len(EXPECTED))
            page.mouse.click(2, 2)
            return states
        before = deepcopy(initial['choices'])
        menu.first.dispatch_event('click')
        settled(page)
        after = observe('failed-recovery', [])
        menu_text = page.locator('.cst-node-context-menu').inner_text() if page.locator('.cst-node-context-menu').count() else ''
        has_unavailable_feedback = 'No safe space available' in menu_text or 'no-safe-space' in json.dumps(after['placement_status'])
        check('Failed recovery explains unavailable space', has_unavailable_feedback, True)
        check('Failed recovery does not change hidden/forced choices', after['choices'], before)
        check('Placement failure is present in runtime evidence', 'no-safe-space' in json.dumps(after['placement_status']), True)
        return states
    page.mouse.click(2, 2)
    if scenario != 'mixed':
        return states

    targets = {(body['dataset_id'], body['site']): body for body in initial['bodies']}
    if ('experiment-a', '10') not in targets or ('experiment-b', '10') not in targets:
        return states
    target, other = targets[('experiment-a', '10')], targets[('experiment-b', '10')]
    identity, other_identity = target['observation_id'], other['observation_id']
    body_locator(page, backend, identity).dispatch_event('contextmenu', {'button': 2, 'clientX': 350, 'clientY': 250})
    page.locator('.cst-node-context-menu' if backend == 'cst' else '.context-menu').get_by_text('Remove', exact=True).dispatch_event('click')
    hidden_expected = [item for item in EXPECTED if item[:2] != ('experiment-a', '10')]
    hidden = observe('hidden', hidden_expected)
    remaining_other = next((body for body in hidden['bodies'] if body['observation_id'] == other_identity), None)
    check('Hiding one same-site observation preserves the other body and position', remaining_other['bounds'] if remaining_other else None, other['bounds'])

    open_ptm_menu(page, backend)
    page.locator(f'[data-observation-id={json.dumps(identity)}]').filter(has=page.locator('span')).first.dispatch_event('click')
    recovered = observe('recovered', EXPECTED)
    check('Recovery restores the same rendered observation identity',
          [body['id'] for body in recovered['bodies'] if body['observation_id'] == identity], [target['id']])
    remaining_other = next((body for body in recovered['bodies'] if body['observation_id'] == other_identity), None)
    check('Recovery leaves the other same-site observation in place', remaining_other['bounds'] if remaining_other else None, other['bounds'])

    # The pathway cap applies to automatic loading only. Select rank five,
    # then verify that removing and re-adding that same observation also works.
    overflow_identity = menu_ids[4]
    overflow_row = lambda: page.locator(f'[data-observation-id={json.dumps(overflow_identity)}]').filter(has=page.locator('span')).first
    open_ptm_menu(page, backend)
    overflow_row().dispatch_event('click')
    overflow_added = observe('manual-over-cap', None)
    check('Manually selected PTM beyond automatic cap is added',
          sum(body['observation_id'] == overflow_identity for body in overflow_added['bodies']), 1)
    check('Manual addition can exceed automatic display cap', len(overflow_added['bodies']), len(EXPECTED) + 1)
    body_locator(page, backend, overflow_identity).dispatch_event('contextmenu', {'button': 2, 'clientX': 350, 'clientY': 250})
    page.locator('.cst-node-context-menu' if backend == 'cst' else '.context-menu').get_by_text('Remove', exact=True).dispatch_event('click')
    observe('manual-over-cap-removed', None)
    open_ptm_menu(page, backend)
    overflow_row().dispatch_event('click')
    overflow_readded = observe('manual-over-cap-readded', None)
    check('Removed over-cap PTM can be manually re-added',
          sum(body['observation_id'] == overflow_identity for body in overflow_readded['bodies']), 1)
    body_locator(page, backend, overflow_identity).dispatch_event('contextmenu', {'button': 2, 'clientX': 350, 'clientY': 250})
    page.locator('.cst-node-context-menu' if backend == 'cst' else '.context-menu').get_by_text('Remove', exact=True).dispatch_event('click')
    observe('manual-over-cap-cleanup', EXPECTED)

    own = next((body for body in recovered['bodies'] if body['observation_id'] == identity), None)
    if own and remaining_other:
        drag(page, body_locator(page, backend, identity), remaining_other['bounds']['x'] - own['bounds']['x'], remaining_other['bounds']['y'] - own['bounds']['y'])
        moved = observe('occupied-drop', EXPECTED)
        unchanged = next(body for body in moved['bodies'] if body['observation_id'] == other_identity)
        check('Dragging onto another PTM does not move that observation', unchanged['bounds'], remaining_other['bounds'])
    drag(page, node_locator(page, backend), 35, 25)
    observe('node-moved', EXPECTED)
    if backend == 'cst':
        node_locator(page, backend).click(force=True)
        handle = page.locator('[data-node-id="node-family"][data-handle="x"]')
        if not handle.count():
            handle = page.locator('[data-node-id="node-family"][data-handle="right"]')
        drag(page, handle.first, 22, 0)
        observe('node-resized', EXPECTED)
        drag(page, page.locator('[data-node-id="node-family"][data-handle="rotate"]').first, 25, 5)
        observe('node-rotated', EXPECTED)
    return states


def build_markup(backend, scenario):
    sources = datasets()
    comparisons = ['C:A', 'C:B']
    if scenario == 'three-comparisons':
        comparisons.append('C:C')
        for source in sources:
            source['headers'].extend(['C:C', 'O:C'])
            for row in source['rows']:
                row.extend(['1', '.25'])
    temporal = scenario != 'large-single'
    radius = 18 if scenario == 'large-single' else (14 if scenario == 'three-comparisons' else 10)
    display = {'ptm_circle_radius': radius, 'ptm_outline_width': 2}
    if backend == 'cst':
        payload = build_cst(sources, comparisons=comparisons, display=display)
        payload['temporal_mode'] = temporal
        if scenario == 'adjacent':
            node = deepcopy(payload['initial_editable_nodes'][0])
            node.update(id='node-neighbor', cx=node['cx'] + node['rx'] * 2 + 15,
                        matchedUniprot='P00002', selectedUniprot='P00002', displayLabel='Beta', label='Beta', candidateUniprotIds=['P00002'])
            payload['initial_editable_nodes'].append(node)
        elif scenario == 'crowded':
            payload['initial_editable_nodes'].append({'id': 'obstacle', 'cx': payload['page_width'] / 2,
                'cy': payload['page_height'] / 2, 'rx': payload['page_width'], 'ry': payload['page_height'],
                'shapeType': 'rect', 'isDrawingShape': True, 'label': 'Synthetic obstruction', 'fillColor': '#eee'})
        return payload, str(create_cst_pathway_viewer(payload, export_key='validation')), len(comparisons) if temporal else 1
    processor, payload, _ = build_web(sources, backend, comparisons=comparisons, display=display)
    payload['general_data']['settings']['temporal_mode'] = temporal
    payload['_bookmark_key'] = 'web'
    if scenario == 'adjacent':
        node = deepcopy(payload['protbox_data'][0])
        node.update(protbox_id='node-neighbor', x=node['x'] + node['width'] + 15, proteins=['P00002'], selected_uniprot='P00002')
        payload['protbox_data'].append(node)
        protein = deepcopy(payload['protein_data']['P00001'])
        protein.update(label='Beta', gene_symbol='Beta', PTMs=processor._build_ptm_summary('P00002'))
        payload['protein_data']['P00002'] = protein
    elif scenario == 'crowded':
        payload['protbox_data'].append({'protbox_id': 'obstacle', 'x': 0, 'y': 0, 'width': 2000, 'height': 2000, 'proteins': ['unknown-obstacle']})
        payload['protein_data']['unknown-obstacle'] = {'label': 'Synthetic obstruction', 'PTMs': {}}
    return payload, str(create_pathway_svg(payload)), len(comparisons) if temporal else 1


def run(output, backends=('cst', 'kegg', 'wikipathways'), scenarios=SCENARIOS):
    output = Path(output).resolve()
    if output.exists() and any(output.iterdir()):
        raise ValueError('Choose a fresh multi-PTM browser evidence directory')
    output.mkdir(parents=True, exist_ok=True)
    results = []
    for backend in backends:
        for scenario in scenarios:
            directory = output / backend / scenario
            directory.mkdir(parents=True)
            record = {'test_id': f'MULTIPTM-004.{backend}.{scenario}', 'status': 'RUNNING', 'assertions': [], 'evidence': str(directory)}
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    payload, markup, segments = build_markup(backend, scenario)
                write_json(directory / 'payload.json', payload)
                if backend == 'cst':
                    (directory / 'pathway.pdf').write_bytes((FIXTURES / 'cst/Synthetic.ai').read_bytes())
                config = {'_config_dir': str(ROOT / 'validation'), 'pathway': {'backend': backend}, 'browser': {'channel': 'chrome'}}
                capture = browser_capture if backend == 'cst' else capture_web
                capture(markup, config, directory, [], interaction=lambda page, state: interactions(page, backend, scenario, directory, record['assertions'], segments))
                record['status'] = 'PASS' if record['assertions'] and all(check['passed'] for check in record['assertions']) else 'FAIL'
            except Blocked as exc:
                record.update(status='BLOCKED', reason=str(exc))
            except AssertionError as exc:
                record.update(status='FAIL', reason=str(exc), traceback=traceback.format_exc())
            except Exception as exc:
                record.update(status='ERROR', reason=str(exc), traceback=traceback.format_exc())
            write_json(directory / 'test_result.json', record)
            results.append(record)
            print(backend, scenario, record['status'], record.get('reason', ''), flush=True)
    write_json(output / 'summary.json', {'tests': results})
    write_json(output / 'manifest.json', manifest({'suite': 'multi-ptm-layout', 'backends': list(backends), 'scenarios': list(scenarios)},
        [ROOT / 'MapKinase_WebApp' / name for name in ('mk_ptm_layout.py', 'm3_svg_viewer.py', 'm7_cst_viewer.py')]))
    return 0 if all(record['status'] == 'PASS' for record in results) else 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('cst', 'kegg', 'wikipathways'))
    parser.add_argument('--scenario', choices=SCENARIOS)
    args = parser.parse_args()
    sys.exit(run(args.output, (args.backend,) if args.backend else ('cst', 'kegg', 'wikipathways'), (args.scenario,) if args.scenario else SCENARIOS))
