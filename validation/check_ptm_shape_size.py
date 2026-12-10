"""Browser check that More changes every PTM shape's visible size."""

import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
from validation.check_multi_ptm_ui import build_markup, drag
from validation.check_multi_ptm_backends import FIXTURES
from validation.runner import browser_capture
from validation.web_backend import capture_web


class PtmShapeSize(TestCase):
    def test_three_comparison_pills_resize_with_rounded_ends(self):
        with TemporaryDirectory() as temporary:
            with contextlib.redirect_stdout(io.StringIO()):
                payload, _, _ = build_markup('kegg', 'three-comparisons')
            payload['general_data']['data']['ptm'] = payload['general_data']['data']['ptm'][:1]
            for protein in payload['protein_data'].values():
                protein['PTMs'] = {key: ptm for key, ptm in protein.get('PTMs', {}).items()
                                   if ptm.get('dataset_id') == 'experiment-a'}
            markup = str(create_pathway_svg(payload))

            def inspect(page, _state):
                result = page.evaluate('''() => {
                    const pill=document.querySelector('[data-type="ptm-shape"][rx]');
                    const api=window.__mkViewerControls.web;
                    const measure=()=>({width:Number(pill.getAttribute('width')),
                                       height:Number(pill.getAttribute('height')),
                                       rx:Number(pill.getAttribute('rx')),
                                       ry:Number(pill.getAttribute('ry'))});
                    const before=measure();
                    api.applyAppearance({ptm_scale:150});
                    return {before,after:measure()};
                }''')
                for key in ('width', 'height', 'rx', 'ry'):
                    self.assertGreater(result['before'][key], 0)
                    self.assertAlmostEqual(result['after'][key] / result['before'][key], 1.5, delta=0.02)

            capture_web(markup, {'pathway': {'backend': 'kegg'}, 'browser': {'channel': 'chrome'}},
                        Path(temporary), [], interaction=inspect)

    def test_cst_circle_diamond_and_square_resize(self):
        with TemporaryDirectory() as temporary:
            with contextlib.redirect_stdout(io.StringIO()):
                payload, _, _ = build_markup('cst', 'mixed')
            square = next(ptm for ptm in payload['auto_ptm_payload']['items_by_uniprot']['P00001']
                          if str(ptm.get('shape')).lower() == 'diamond')
            square['shape'] = 'Square'
            markup = str(create_cst_pathway_viewer(payload, export_key='validation'))
            out = Path(temporary)
            (out / 'pathway.pdf').write_bytes((FIXTURES / 'cst/Synthetic.ai').read_bytes())

            def inspect(page, _state):
                result = page.evaluate('''() => {
                    const root=document.querySelector('svg[id^="cst-overlay-"]');
                    const api=Object.values(window.__mkCstViewerControls || {}).find(value => value?.applyAppearance);
                    const snapshot=()=>{
                        const out={};
                        for(const shape of root.querySelectorAll('[data-role="ptm-body"]')){
                            const kind=shape.getAttribute('data-ptm-shape');
                            if(out[kind]) continue;
                            const box=shape.getBoundingClientRect();
                            out[kind]={width:box.width,height:box.height};
                        }
                        return out;
                    };
                    const before=snapshot();
                    api.applyAppearance({ptm_scale:150});
                    return {before,after:snapshot()};
                }''')
                for kind in ('circle', 'diamond', 'square'):
                    self.assertIn(kind, result['before'])
                    self.assertAlmostEqual(result['after'][kind]['width'] / result['before'][kind]['width'], 1.5, delta=0.06)

            browser_capture(markup, {'browser': {'channel': 'chrome'}}, out, [], interaction=inspect)

    def test_circle_diamond_and_square_resize_without_moving_centers(self):
        for backend in ('kegg', 'wikipathways'):
            with self.subTest(backend=backend), TemporaryDirectory() as temporary:
                with contextlib.redirect_stdout(io.StringIO()):
                    payload, _, _ = build_markup(backend, 'mixed')
                square = next(ptm for ptm in payload['protein_data']['P00001']['PTMs'].values()
                              if str(ptm.get('shape')).lower() == 'diamond')
                square['shape'] = 'Square'
                markup = str(create_pathway_svg(payload))

                def inspect(page, _state):
                    result = page.evaluate('''() => {
                        const canvas=document.querySelector('#svgCanvas');
                        const api=window.__mkViewerControls.web;
                        const snapshot=()=>{
                            const out={};
                            for(const shape of canvas.querySelectorAll('[data-type="ptm-shape"]')){
                                const kind=shape.getAttribute('data-ptm-shape');
                                if(out[kind]) continue;
                                const box=shape.getBoundingClientRect();
                                out[kind]={width:box.width,height:box.height,
                                           cx:box.x+box.width/2,cy:box.y+box.height/2};
                            }
                            return out;
                        };
                        const before=snapshot();
                        api.applyAppearance({ptm_scale:150});
                        const large=snapshot();
                        api.applyAppearance({ptm_scale:80});
                        const small=snapshot();
                        return {before,large,small};
                    }''')
                    for kind in ('circle', 'diamond', 'square'):
                        self.assertIn(kind, result['before'])
                        before, large, small = (result[state][kind] for state in ('before', 'large', 'small'))
                        self.assertAlmostEqual(large['width'] / before['width'], 1.5, delta=0.05)
                        self.assertAlmostEqual(large['height'] / before['height'], 1.5, delta=0.05)
                        self.assertAlmostEqual(small['width'] / before['width'], 0.8, delta=0.05)
                        self.assertAlmostEqual(large['cx'], before['cx'], delta=0.5)
                        self.assertAlmostEqual(large['cy'], before['cy'], delta=0.5)
                    page.evaluate('window.__mkViewerControls.web.applyAppearance({ptm_scale:150})')
                    def positions():
                        return page.evaluate('''() => {
                            const canvas=document.querySelector('#svgCanvas');
                            const protein=canvas.querySelector('[data-type="prot-box"]');
                            const center=el=>{const box=el.getBoundingClientRect();return {x:box.x+box.width/2,y:box.y+box.height/2};};
                            const ptms={};
                            for(const shape of canvas.querySelectorAll('[data-type="ptm-shape"]')){
                                const kind=shape.getAttribute('data-ptm-shape');
                                if(ptms[kind]) continue;
                                const box=shape.getBoundingClientRect();
                                const shapeId=shape.getAttribute('data-id');
                                const pieces=Array.from(canvas.querySelectorAll('[data-type="ptm-shape-segment"]')).filter(node=>node.getAttribute('data-ptm-shape-id')===shapeId);
                                const pieceBoxes=pieces.map(node=>node.getBoundingClientRect());
                                const minX=Math.min(...pieceBoxes.map(item=>item.x));
                                const maxX=Math.max(...pieceBoxes.map(item=>item.right));
                                ptms[kind]={...center(shape),width:box.width,height:box.height,
                                            fillX:(minX+maxX)/2,fillWidth:maxX-minX,
                                            fillTransforms:pieces.map(node=>node.getAttribute('transform'))};
                            }
                            return {protein:center(protein),ptms};
                        }''')
                    before_move = positions()
                    drag(page, page.locator('[data-type="prot-box"]').first, 27, 17)
                    after_move = positions()
                    dx = after_move['protein']['x'] - before_move['protein']['x']
                    dy = after_move['protein']['y'] - before_move['protein']['y']
                    self.assertGreater(abs(dx) + abs(dy), 5)
                    for kind in ('circle', 'diamond', 'square'):
                        self.assertAlmostEqual(after_move['ptms'][kind]['x'] - before_move['ptms'][kind]['x'], dx, delta=2, msg=kind)
                        self.assertAlmostEqual(after_move['ptms'][kind]['y'] - before_move['ptms'][kind]['y'], dy, delta=2, msg=kind)
                        self.assertAlmostEqual(after_move['ptms'][kind]['width'], before_move['ptms'][kind]['width'], delta=0.5, msg=kind)
                        self.assertAlmostEqual(after_move['ptms'][kind]['fillX'], after_move['ptms'][kind]['x'], delta=2, msg=kind)
                        self.assertAlmostEqual(after_move['ptms'][kind]['fillWidth'], after_move['ptms'][kind]['width'], delta=2, msg=str((kind,before_move['ptms'][kind],after_move['ptms'][kind])))

                capture_web(markup, {'pathway': {'backend': backend}, 'browser': {'channel': 'chrome'}},
                            Path(temporary), [], interaction=inspect)


if __name__ == '__main__':
    main()
