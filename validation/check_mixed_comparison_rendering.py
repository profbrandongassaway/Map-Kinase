"""Browser regression: comparisons absent from a node's dataset do not create gray slices."""

import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from playwright.sync_api import expect

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
from MapKinase_WebApp.m5_main_ui import _appearance_preview_document
from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
from MapKinase_WebApp.mk_comparison_dividers import comparison_divider_settings
from MapKinase_WebApp.mk_input_mapping import canonicalize
from validation.check_multi_ptm_ui import build_markup
from validation.check_multi_ptm_backends import FIXTURES, build_cst, build_web, datasets
from validation.runner import browser_capture
from validation.web_backend import capture_web


ROOT = Path(__file__).resolve().parents[1]


class MixedComparisonRendering(unittest.TestCase):
    def test_wikipathways_metabolite_resize_updates_visible_comparison_slices(self):
        with TemporaryDirectory() as temporary:
            out = Path(temporary)
            with contextlib.redirect_stdout(io.StringIO()):
                payload, _, _ = build_markup('wikipathways', 'mixed')
            payload['compound_data'].extend([
                {'compound_id': 'wp3925-oxaloacetate', 'label': 'Oxaloacetate',
                 'x': 390, 'y': 250, 'width': 20, 'height': 20,
                 'fold_change_1': 1.0, 'fold_change_2': -1.0,
                 'measured_comparison_indices': [1, 2]},
                {'compound_id': 'wp3925-met-trna', 'label': 'Met-tRNA',
                 'x': 430, 'y': 250, 'width': 20, 'height': 20},
            ])
            markup = str(create_pathway_svg(payload))

            def inspect(page, _state):
                observed = page.evaluate('''() => {
                    const groups = Array.from(document.querySelectorAll('[data-type="compound"]'));
                    const find = label => groups.find(group => group.querySelector('[data-type="compound-label"]')?.textContent === label);
                    const snapshot = group => ({
                        base: Number(group.querySelector('[data-role="compound-shape"]')?.getAttribute('r')),
                        segments: Array.from(group.querySelectorAll('[data-role="compound-segment"]')).map(node => Number(node.getAttribute('r'))),
                        clips: Array.from(group.querySelectorAll('clipPath > rect')).map(node => Number(node.getAttribute('width'))),
                        labelY: Number(group.querySelector('[data-type="compound-label"]')?.getAttribute('y')),
                    });
                    const oxaloacetate = find('Oxaloacetate'), metTrna = find('Met-tRNA');
                    const api = window.__mkViewerControls.web;
                    const before = [snapshot(oxaloacetate), snapshot(metTrna)];
                    api.applyAppearance({metabolite_scale:50});
                    const small = [snapshot(oxaloacetate), snapshot(metTrna)];
                    api.applyAppearance({metabolite_scale:150});
                    const large = [snapshot(oxaloacetate), snapshot(metTrna)];
                    return {before, small, large};
                }''')
                segmentedBefore, plainBefore = observed['before']
                segmentedSmall, plainSmall = observed['small']
                segmentedLarge, plainLarge = observed['large']
                self.assertEqual(len(segmentedBefore['segments']), 2)
                self.assertEqual(plainBefore['segments'], [])
                self.assertEqual(segmentedSmall['segments'], [segmentedSmall['base']] * 2)
                self.assertEqual(segmentedLarge['segments'], [segmentedLarge['base']] * 2)
                self.assertEqual(segmentedLarge['base'], segmentedBefore['base'] * 1.5)
                self.assertEqual(plainLarge['base'], plainBefore['base'] * 1.5)
                self.assertGreater(segmentedLarge['clips'][0], segmentedSmall['clips'][0])
                self.assertEqual(segmentedLarge['labelY'] - segmentedBefore['labelY'], segmentedLarge['base'] - segmentedBefore['base'])
                self.assertEqual(plainLarge['labelY'] - plainBefore['labelY'], plainLarge['base'] - plainBefore['base'])

            capture_web(markup, {'pathway': {'backend': 'wikipathways'}, 'browser': {'channel': 'chrome'}},
                        out, [], interaction=inspect)

    def test_assigned_comparisons_reach_web_and_cst_ptms(self):
        sources = datasets()
        sources[0]['measured_comparison_indices'] = [1]
        sources[1]['measured_comparison_indices'] = [1, 2]
        with contextlib.redirect_stdout(io.StringIO()):
            _, web_payload, _ = build_web(sources)
            cst_payload = build_cst(sources)
        web_ptms = web_payload['protein_data']['P00001']['PTMs'].values()
        cst_ptms = cst_payload['auto_ptm_payload']['items_by_uniprot']['P00001']
        for entries in (web_ptms, cst_ptms):
            by_dataset = {entry['dataset_id']: entry['measured_comparison_indices'] for entry in entries}
            self.assertEqual(by_dataset['experiment-a'], [1])
            self.assertEqual(by_dataset['experiment-b'], [1, 2])

    def test_column_assignments_distinguish_missing_value_from_not_measured(self):
        source = {'headers': ['UniProt', 'Site', 'A value', 'C value'],
                  'rows': [['P00001', 'S12', 'NaN', '1.2']], 'row_numbers': [2]}
        comparisons = [{'id': key, 'label': key} for key in ('A', 'B', 'C')]
        payload, _ = canonicalize(source, 'ptm', ['uniprot', 'site', 'comparison', 'comparison'],
                                  comparisons, {'A': 2, 'B': None, 'C': 3}, {})
        self.assertEqual(payload['measured_comparison_indices'], [1, 3])
        self.assertEqual(payload['rows'][0][2:5], ['NaN', 'NA', '1.2'])

    def test_assigned_column_stays_visible_when_every_value_is_missing(self):
        for backend in ('kegg', 'wikipathways', 'cst'):
            with self.subTest(backend=backend), TemporaryDirectory() as temporary:
                out = Path(temporary)
                with contextlib.redirect_stdout(io.StringIO()):
                    payload, _, _ = build_markup(backend, 'three-comparisons')
                if backend == 'cst':
                    ptms = [ptm for items in payload['auto_ptm_payload']['items_by_uniprot'].values() for ptm in items]
                    payload['auto_ptm_payload']['datasets'] = payload['auto_ptm_payload']['datasets'][:1]
                    metabolite = dict(payload['initial_editable_nodes'][0])
                    metabolite.update(id='three-comparison-metabolite', cx=390, cy=250,
                                      rx=10, ry=10, label='ATP', displayLabel='ATP',
                                      isCompoundNode=True, isDrawingShape=True)
                    payload['initial_editable_nodes'].append(metabolite)
                else:
                    ptms = list(payload['protein_data']['P00001']['PTMs'].values())
                    data = payload['general_data'].get('data', {})
                    if 'ptm' in data:
                        data['ptm'] = data['ptm'][:1]
                    metabolite = {'id': 'three-comparison-metabolite', 'x': 390, 'y': 250,
                                  'width': 20, 'height': 20, 'label': 'ATP'}
                    payload['compound_data'].append(metabolite)
                for index, ptm in enumerate(ptms):
                    ptm['dataset_id'] = 'experiment-a'
                    ptm['shape'] = ('circle', 'square', 'diamond')[index % 3]
                    ptm['measured_comparison_indices'] = [1, 2, 3]
                    ptm['fold_change_2'] = None
                    ptm['fc_color_2'] = [128, 128, 128]
                metabolite.update(measured_comparison_indices=[1, 2, 3],
                                  fold_change_1=1.0, fc_color_1=[11, 22, 33],
                                  fold_change_2=None, fc_color_2=[128, 128, 128],
                                  fold_change_3=-1.0, fc_color_3=[44, 55, 66])
                viewer = create_cst_pathway_viewer(payload, export_key='validation') if backend == 'cst' else create_pathway_svg(payload)
                preview_document = _appearance_preview_document(multi_comparison=True)
                preview_settings = str(comparison_divider_settings(preview_document)).replace('loading="lazy"', 'loading="eager"', 1)
                markup = f'<div id="divider-test-settings" hidden>{preview_settings}</div><div id="divider-test-view">{viewer}</div>'
                if backend == 'cst':
                    (out / 'pathway.pdf').write_bytes((FIXTURES / 'cst/Synthetic.ai').read_bytes())

                def inspect(page, _state):
                    page.wait_for_selector('[data-role="ptm-body"]' if backend == 'cst' else '[data-type="ptm-shape"]')
                    observed = page.evaluate('''backend => {
                        const cst = backend === 'cst';
                        const root = cst ? document.querySelector('svg[id^="cst-overlay-"]') : document.querySelector('#svgCanvas svg');
                        const bodies = Array.from(root.querySelectorAll(cst ? '[data-role="ptm-body"]' : '[data-type="ptm-shape"]'));
                        return {
                            ptmSegments: root.querySelectorAll(cst ? '[data-role="ptm-fill"]' : '[data-type="ptm-shape-segment"]').length,
                            ptmBodies: bodies.length,
                            metaboliteSegments: root.querySelectorAll(cst ? '[data-node-id="three-comparison-metabolite"][data-role="node-temporal-segment"]' : '[data-role="compound-segment"]').length,
                        };
                    }''', backend)
                    self.assertGreater(observed['ptmBodies'], 0, observed)
                    self.assertEqual(observed['ptmSegments'], observed['ptmBodies'] * 3, observed)
                    self.assertEqual(observed['metaboliteSegments'], 3, observed)
                    self.check_wide_ptm_shapes(page, '[data-role="ptm-body"]' if backend == 'cst' else '[data-type="ptm-shape"]')
                    self.check_dividers(page, backend)

                config = {'_config_dir': str(ROOT / 'validation'), 'pathway': {'backend': backend}, 'browser': {'channel': 'chrome'}}
                capture = browser_capture if backend == 'cst' else capture_web
                capture(markup, config, out, [], interaction=inspect)

    def check_wide_ptm_shapes(self, scope, selector):
        bodies = scope.locator(selector).evaluate_all('''nodes => nodes.map(body => {
            const {width, height} = body.getBBox();
            return {shape: body.dataset.ptmShape, tag: body.localName, rounded: body.hasAttribute('rx'),
                    vertices: body.points?.numberOfItems, wide: width > 1.5 * height};
        })''')
        self.assertEqual({body['shape'] for body in bodies}, {'circle', 'square', 'diamond'})
        for body in bodies:
            expected = {'circle': ('rect', True, None), 'square': ('rect', False, None),
                        'diamond': ('polygon', False, 6)}[body['shape']]
            self.assertEqual((body['tag'], body['rounded'], body.get('vertices')), expected)
            self.assertTrue(body['wide'])

    def check_dividers(self, page, backend):
        # Open a preview whose SVG initialized while its settings tab was hidden.
        page.wait_for_function("document.querySelector('[data-divider-preview]').contentWindow.__mkAppearancePreviewReady")
        page.locator('#divider-test-settings').evaluate('el => { el.hidden = false; }')
        card = page.locator('#mk-comparison-divider-settings')
        viewer = page.locator('svg[data-comparison-viewer]')
        divisions = viewer.locator('[data-role="comparison-dividers"]')
        enabled = card.locator('[data-divider-field="enabled"]')
        expect(enabled).to_be_checked()
        count = viewer.locator('[data-comparison-segments]').count()
        self.assertGreaterEqual(count, 3)
        expect(divisions).to_have_count(count)
        preview = card.frame_locator('[data-divider-preview]')
        expect(preview.locator('[data-role="comparison-dividers"] path')).to_have_count(5)
        self.assertEqual(preview.locator('[data-type="prot-label"]').text_content(), 'MAPK')
        self.assertEqual(preview.locator('[data-type="ptm-internal-label"]').all_text_contents(), ['185', '187', '189'])
        self.check_wide_ptm_shapes(preview, '[data-type="ptm-shape"]')
        aligned = preview.locator('polygon[data-type="ptm-shape"]').evaluate('''body => {
            const bounds = body.getBBox();
            const pieces = [...document.querySelectorAll(`[data-ptm-shape-id="${body.dataset.id}"]`)];
            return pieces.length === 5 && pieces.every(piece => {
                const box = piece.getBBox();
                const x = box.x + box.width / 2, y = box.y + box.height / 2;
                return x > bounds.x && x < bounds.x + bounds.width && y > bounds.y && y < bounds.y + bounds.height;
            });
        }''')
        self.assertTrue(aligned)
        self.assertEqual(preview.locator('[data-type="compound-label"]').text_content(), 'ATP')
        colors = ['rgb(60, 141, 190)', 'rgb(248, 249, 250)', 'rgb(227, 153, 72)']
        for selector, glyph_count in (('[data-type="prot-box-segment"]', 1), ('[data-type="ptm-shape-segment"]', 3),
                                      ('[data-role="compound-segment"]', 1)):
            fills = preview.locator(selector).evaluate_all("nodes => nodes.map(node => getComputedStyle(node).fill)")
            self.assertEqual(fills, colors * glyph_count)
        enabled.uncheck()
        expect(preview.locator('[data-role="comparison-dividers"]')).to_have_count(0)
        expect(divisions).to_have_count(count)
        enabled.check()
        page.locator('#divider-test-view').evaluate('el => { el.hidden = true; }')
        card.locator('[data-divider-apply]').click()
        page.locator('#divider-test-view').evaluate('el => { el.hidden = false; }')
        page.wait_for_function('''() => {
            const path = document.querySelector('svg[data-comparison-viewer] [data-role="comparison-dividers"] path');
            return path && path.getTotalLength() > 0;
        }''')
        count = viewer.locator('[data-comparison-segments]').count()
        self.assertGreaterEqual(count, 3)
        self.assertEqual(divisions.count(), count)

        def positions():
            return viewer.evaluate('''root => Array.from(root.querySelectorAll('[data-comparison-segments]'), body => {
                const group = body.previousElementSibling;
                const path = group?.querySelector('path');
                const box = body.getBBox();
                const expected = Array.from({length: Number(body.dataset.comparisonSegments) - 1},
                    (_, index) => box.x + box.width * (index + 1) / Number(body.dataset.comparisonSegments));
                return {path: path?.getAttribute('d'), expected,
                        clipped: !!group?.querySelector('clipPath > *') && !!path?.getAttribute('clip-path'),
                        color: path?.getAttribute('stroke'), width: path?.getAttribute('stroke-width'),
                        opacity: path?.getAttribute('stroke-opacity')};
            })''')

        before = positions()
        page.evaluate('''backend => {
            const controls = backend === 'cst' ? Object.values(window.__mkCstViewerControls)[0] : window.__mkViewerControls.web;
            controls.applyAppearance({protein_scale:150, ptm_scale:150, metabolite_scale:150});
        }''', backend)
        after = positions()
        self.assertNotEqual([item['path'] for item in before], [item['path'] for item in after])
        for item in before + after:
            boundaries = [float(line.split()[0]) for line in item['path'].split('M')[1:]]
            self.assertEqual(boundaries, item['expected'])
            self.assertTrue(item['clipped'])
        card.locator('[data-divider-upload]').set_input_files({
            'name': 'dividers.json', 'mimeType': 'application/json',
            'buffer': b'{"format":"map-kinase-comparison-dividers","version":1,"settings":{"enabled":true,"width":2.5,"color":"#b52f20","opacity":40}}',
        })
        card.get_by_text('Settings restored to preview.', exact=False).wait_for()
        card.locator('[data-divider-apply]').click()
        self.assertTrue(all((item['color'], item['width'], item['opacity']) == ('#b52f20', '2.5', '0.4') for item in positions()))
        if backend == 'cst':
            exported = page.evaluate('() => window.__mkExportSvgMap.validation().text')
            self.assertIn('data-role="comparison-dividers"', exported)
            self.assertIn('clip-path="url(#mk-comparison-divider-', exported)
        card.locator('[data-divider-field="enabled"]').uncheck()
        card.locator('[data-divider-apply]').click()
        self.assertEqual(divisions.count(), 0)

    def test_proteins_split_but_single_comparison_ptms_do_not(self):
        for backend in ('kegg', 'wikipathways', 'cst'):
            for missing_comparison in (1, 2):
                with self.subTest(backend=backend, missing_comparison=missing_comparison), TemporaryDirectory() as temporary:
                    out = Path(temporary)
                    with contextlib.redirect_stdout(io.StringIO()):
                        payload, _, _ = build_markup(backend, 'mixed')
                        if backend == 'cst':
                            ptms = [ptm for items in payload['auto_ptm_payload']['items_by_uniprot'].values() for ptm in items]
                            metabolite = dict(payload['initial_editable_nodes'][0])
                            metabolite.update(id='mixed-comparison-metabolite', cx=390, cy=250,
                                              rx=10, ry=10, label='ATP', displayLabel='ATP',
                                              isCompoundNode=True, isDrawingShape=True,
                                              fold_change_1=1.0, fc_color_1=[11, 22, 33],
                                              fold_change_2=-1.0, fc_color_2=[44, 55, 66])
                            payload['initial_editable_nodes'].append(metabolite)
                        else:
                            ptms = list(payload['protein_data']['P00001']['PTMs'].values())
                            payload['compound_data'].append({
                                'id': 'mixed-comparison-metabolite', 'x': 390, 'y': 250,
                                'width': 20, 'height': 20, 'label': 'ATP',
                                'fold_change_1': 1.0, 'fc_color_1': [11, 22, 33],
                                'fold_change_2': -1.0, 'fc_color_2': [44, 55, 66],
                            })
                    # A single mapped comparison can occupy either alignment slot.
                    # The other slot remains as a gray placeholder in the payload.
                    for ptm in ptms:
                        ptm['measured_comparison_indices'] = [3 - missing_comparison]
                        ptm[f'fold_change_{missing_comparison}'] = None
                        ptm[f'fc_color_{missing_comparison}'] = [128, 128, 128]
                        ptm[f'outline_fold_change_{missing_comparison}'] = None
                    metabolite = payload['initial_editable_nodes'][-1] if backend == 'cst' else payload['compound_data'][-1]
                    metabolite['measured_comparison_indices'] = [3 - missing_comparison]
                    metabolite[f'fold_change_{missing_comparison}'] = None
                    metabolite[f'fc_color_{missing_comparison}'] = [128, 128, 128]
                    markup = str(create_cst_pathway_viewer(payload, export_key='validation')) if backend == 'cst' else str(create_pathway_svg(payload))
                    if backend == 'cst':
                        (out / 'pathway.pdf').write_bytes((FIXTURES / 'cst/Synthetic.ai').read_bytes())

                    def inspect(page, _state):
                        page.wait_for_selector('[data-role="ptm-body"]' if backend == 'cst' else '[data-type="ptm-shape"]')
                        observed = page.evaluate('''backend => {
                            const cst = backend === 'cst';
                            const root = cst ? document.querySelector('svg[id^="cst-overlay-"]') : document.querySelector('#svgCanvas svg');
                            return {
                                proteinSegments: root.querySelectorAll(cst ? '[data-role="node-temporal-segment"]' : '[data-type="prot-box-segment"]').length,
                                ptmSegments: root.querySelectorAll(cst ? '[data-role="ptm-fill"]' : '[data-type="ptm-shape-segment"]').length,
                                ptmBodies: root.querySelectorAll(cst ? '[data-role="ptm-body"]' : '[data-type="ptm-shape"]').length,
                                ptmFills: Array.from(root.querySelectorAll(cst ? '[data-role="ptm-body"]' : '[data-type="ptm-shape"]')).map(node => node.getAttribute('fill')),
                                metaboliteSegments: root.querySelectorAll(cst ? '[data-node-id="mixed-comparison-metabolite"][data-role="node-temporal-segment"]' : '[data-role="compound-segment"]').length,
                                metaboliteFill: root.querySelector(cst ? '[data-node-id="mixed-comparison-metabolite"][data-role="body"]' : '[data-role="compound-shape"]')?.getAttribute('fill'),
                            };
                        }''', backend)
                        self.assertGreater(observed['proteinSegments'], 0, observed)
                        self.assertGreater(observed['ptmBodies'], 0, observed)
                        self.assertEqual(observed['ptmSegments'], 0, observed)
                        self.assertTrue(all(color and color.lower() not in ('#808080', 'rgb(128, 128, 128)', 'transparent', 'none')
                                            for color in observed['ptmFills']), observed)
                        self.assertEqual(observed['metaboliteSegments'], 0, observed)
                        self.assertIsNotNone(observed['metaboliteFill'], observed)
                        self.assertNotIn(observed['metaboliteFill'].lower(), ('#808080', 'rgb(128, 128, 128)', 'transparent'), observed)

                    config = {'_config_dir': str(ROOT / 'validation'), 'pathway': {'backend': backend}, 'browser': {'channel': 'chrome'}}
                    capture = browser_capture if backend == 'cst' else capture_web
                    capture(markup, config, out, [], interaction=inspect)


if __name__ == '__main__':
    unittest.main()
