"""Regression checks for cached vector WikiPathways backgrounds and PNG rollback."""

import contextlib
import io
import os
import base64
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch

from PIL import Image
import numpy as np

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
from MapKinase_WebApp.m5_main_ui import SVG_DOWNLOAD_SCRIPT, _attach_pathway_background_image, _wiki_svg_background
from MapKinase_WebApp.a2_wikipathways_api import WikiPathwaysAPI
from validation.check_multi_ptm_backends import FIXTURES, build_web, datasets
from validation.web_backend import capture_web


ROOT = Path(__file__).resolve().parents[1]
WP3925 = ROOT / 'stored_pathways' / 'wikipathways' / 'homo_sapiens'


class WikiPathwaysSvgBackground(TestCase):
    def pathway_data(self):
        return {'general_data': {'settings': {'pathway_source': 'wikipathways',
                                             'pathway_id': 'WP3925', 'species': 'Homo sapiens'}}}

    def test_cached_svg_coordinates_and_png_rollback(self):
        with contextlib.redirect_stdout(io.StringIO()):
            vector, attached = _attach_pathway_background_image(self.pathway_data(), force=True)
        self.assertTrue(attached)
        self.assertTrue(vector['kegg_bg_image'].startswith('data:image/svg+xml;base64,'))
        self.assertAlmostEqual(vector['kegg_bg_size']['width'], 1498.9811912225707)
        self.assertAlmostEqual(vector['kegg_bg_size']['height'], 1149.2821316614425)
        with patch.dict(os.environ, {'MAPKINASE_WIKIPATHWAYS_SVG_BACKGROUND': '0'}), contextlib.redirect_stdout(io.StringIO()):
            raster, attached = _attach_pathway_background_image(self.pathway_data(), force=True)
        self.assertTrue(attached)
        self.assertTrue(raster['kegg_bg_image'].startswith('data:image/png;base64,'))

    def test_reject_active_svg_content(self):
        gpml = WP3925 / 'WP3925.gpml'
        with TemporaryDirectory() as temporary:
            svg = Path(temporary) / 'unsafe.svg'
            svg.write_text('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1498.9811912225707 1149.2821316614425"><script>alert(1)</script></svg>', encoding='utf-8')
            self.assertIsNone(_wiki_svg_background(svg, str(gpml)))

    def test_original_metabolites_use_gpml_geometry_and_replace_svg_artwork(self):
        examples = [('WP12', 'b2d25', 'ellipse', 27, 26), ('WP1422', 'a7b6b', 'rect', 80, 20),
                    ('WP3925', 'a7127', 'rect', 80, 20)]
        api = WikiPathwaysAPI()
        api.species_code = 'hsa'
        with contextlib.redirect_stdout(io.StringIO()):
            entries, groups, arrows = api.parse_pathway(str(FIXTURES / 'web/synthetic.gpml'))
            for pathway_id, node_id, *_ in examples:
                original, _, _ = api.parse_pathway(str(WP3925 / (pathway_id + '.gpml')))
                entries.append(next(node for node in original if node['id'] == node_id))
                svg, _, _ = _wiki_svg_background(WP3925 / (pathway_id + '.svg'),
                                                str(WP3925 / (pathway_id + '.gpml')), [node_id])
                ids = {node.get('id') for node in ET.fromstring(svg).iter()}
                self.assertNotIn(node_id + '-icon', ids)
                self.assertNotIn(node_id + '-text', ids)
            with patch.object(WikiPathwaysAPI, 'parse_pathway', return_value=(entries, groups, arrows)):
                _, legacy, _ = build_web(datasets(), backend='wikipathways',
                                         display={'use_original_wiki_metabolite_shapes': False})
                _, payload, _ = build_web(datasets(), backend='wikipathways',
                                          display={'temporal_mode': True})
        for node in legacy['compound_data']:
            self.assertEqual((node['width'], node['height']), (8, 8))
            self.assertNotIn('original_wiki_shape', node)
        for node in payload['compound_data']:
            if node['compound_id'] == 'a7b6b':
                node.update(measured_comparison_indices=[1, 2], fold_change_1=1, fold_change_2=-1)
        payload['_bookmark_key'] = 'web'

        def inspect(page, _state):
            for _, node_id, tag, width, height in examples:
                node = next(n for n in payload['compound_data'] if n['compound_id'] == node_id)
                self.assertEqual(node['label_size'], 10)
                g = page.locator(f'[data-id="compound_{node_id}"]')
                body = g.locator('[data-role="compound-shape"]')
                bounds = body.evaluate('el => {const b=el.getBBox(); return [el.localName,b.x+b.width/2,b.y+b.height/2,b.width,b.height];}')
                self.assertEqual(bounds[0], tag)
                np.testing.assert_allclose(bounds[1:], [node['x'], node['y'], width, height], rtol=1e-6)
                label = g.locator('[data-type="compound-label"]')
                self.assertEqual(label.text_content(), node['label'])
                self.assertEqual(label.get_attribute('fill'), '#000000')
                self.assertEqual(float(label.get_attribute('y')), node['y'])
                if node_id == 'a7b6b':
                    self.assertEqual(body.get_attribute('rx'), '10')
                    self.assertEqual(g.locator('[data-role="compound-segment"]').count(), 2)
                    self.assertTrue(all(float(clip.get_attribute('width')) > 40
                                        for clip in g.locator('[data-role="compound-comparison-clip"]').all()))
            page.evaluate('window.__mkViewerControls.web.applyAppearance({metabolite_scale:150})')
            oval = page.locator('[data-id="compound_b2d25"] [data-role="compound-shape"]')
            self.assertEqual(float(oval.get_attribute('rx')), 20.25)
            pill = page.locator('[data-id="compound_a7b6b"] [data-role="compound-comparison-clip"]').first
            self.assertEqual(float(pill.get_attribute('width')), 60.2)

        with TemporaryDirectory() as temporary:
            capture_web(str(create_pathway_svg(payload)), {'pathway': {'backend': 'wikipathways'}},
                        Path(temporary), [], interaction=inspect)

    def test_browser_uses_board_size_instead_of_svg_thumbnail_size(self):
        with contextlib.redirect_stdout(io.StringIO()):
            _, payload, _ = build_web(datasets(), backend='wikipathways')
            background, attached = _attach_pathway_background_image(self.pathway_data(), force=True)
        self.assertTrue(attached)
        payload.update({key: background[key] for key in ('kegg_bg_image', 'kegg_bg_size')})
        payload['_kegg_preview'] = {'show': True, 'scale': 1.0, 'opacity': 1.0}
        payload['_bookmark_key'] = 'web'
        markup = ('<div class="pathway-viewer-card">' + str(create_pathway_svg(payload))
                  + '<button data-mk-download="svg" data-mk-name="wp3925-test">Download SVG</button>'
                  + '<button data-mk-download="png" data-mk-name="wp3925-test">Download PNG</button>'
                  + '<button data-mk-download="jpeg" data-mk-name="wp3925-test">Download JPEG</button>'
                  + '<button data-mk-download="pdf" data-mk-name="wp3925-test">Download PDF</button>'
                  + SVG_DOWNLOAD_SCRIPT.get_html_string() + '</div>')
        with TemporaryDirectory() as temporary:
            def inspect(page, _state):
                page.wait_for_selector('image[data-kegg-bg="1"]')
                page.wait_for_function('''() => {
                    const image=document.querySelector('image[data-kegg-bg="1"]');
                    return image && Number(image.getAttribute('width')) > 1000;
                }''')
                result = page.evaluate('''() => {
                    const image=document.querySelector('image[data-kegg-bg="1"]');
                    return {href:image.getAttribute('href') || image.getAttribute('xlink:href'),
                            width:Number(image.getAttribute('width')),
                            height:Number(image.getAttribute('height')),
                            naturalWidth:Number(image.getAttribute('data-natural-width')),
                            naturalHeight:Number(image.getAttribute('data-natural-height'))};
                }''')
                self.assertTrue(result['href'].startswith('data:image/svg+xml;base64,'))
                self.assertAlmostEqual(result['width'], 1498.9811912225707)
                self.assertAlmostEqual(result['height'], 1149.2821316614425)
                self.assertAlmostEqual(result['naturalWidth'], result['width'])
                self.assertAlmostEqual(result['naturalHeight'], result['height'])
                colored_pixels = page.evaluate('''async () => {
                    const svgImage=document.querySelector('image[data-kegg-bg="1"]');
                    const image=new Image();
                    image.src=svgImage.getAttribute('href') || svgImage.getAttribute('xlink:href');
                    await image.decode();
                    const canvas=document.createElement('canvas');
                    canvas.width=300; canvas.height=230;
                    const context=canvas.getContext('2d');
                    context.drawImage(image,0,0,canvas.width,canvas.height);
                    const pixels=context.getImageData(0,0,canvas.width,canvas.height).data;
                    let colored=0;
                    for(let i=0;i<pixels.length;i+=4){
                        if(pixels[i+3]>0 && (pixels[i]<245 || pixels[i+1]<245 || pixels[i+2]<245)) colored++;
                    }
                    return colored;
                }''')
                self.assertGreater(colored_pixels, 1000)
                reference_uri = page.evaluate('''async () => {
                    const svgImage=document.querySelector('image[data-kegg-bg="1"]');
                    const image=new Image();
                    image.src=svgImage.getAttribute('href') || svgImage.getAttribute('xlink:href');
                    await image.decode();
                    const canvas=document.createElement('canvas');
                    canvas.width=600; canvas.height=460;
                    const context=canvas.getContext('2d');
                    context.fillStyle='white'; context.fillRect(0,0,600,460);
                    context.drawImage(image,0,0,600,460);
                    return canvas.toDataURL('image/png');
                }''')
                with page.expect_download(timeout=20000) as pending:
                    page.locator('[data-mk-download="svg"]').click()
                exported = Path(pending.value.path()).read_text(encoding='utf-8')
                self.assertIn('data-kegg-bg="1"', exported)
                self.assertFalse('data:image/svg+xml;base64,' in exported)
                self.assertIn('viewBox', exported)
                with page.expect_download(timeout=30000) as pending_png:
                    page.locator('[data-mk-download="png"]').dispatch_event('click')
                png_path = Path(pending_png.value.path())
                with Image.open(png_path) as png:
                    self.assertEqual(png.format, 'PNG')
                    self.assertGreater(png.width, 1000)
                    self.assertGreater(png.height, 1000)
                    exported_small = np.asarray(png.convert('RGB').resize((600, 460), Image.Resampling.LANCZOS))
                with Image.open(io.BytesIO(base64.b64decode(reference_uri.split(',', 1)[1]))) as reference:
                    reference_pixels = np.asarray(reference.convert('RGB'))
                background_lines = reference_pixels.max(axis=2) < 130
                background_lines[:140, :160] = False  # synthetic foreground in this fixture
                self.assertGreater(int(background_lines.sum()), 1000)
                retained_lines = (exported_small[background_lines].max(axis=1) < 170).mean()
                self.assertGreater(retained_lines, 0.8)
                with page.expect_download(timeout=30000) as pending_jpeg:
                    page.locator('[data-mk-download="jpeg"]').dispatch_event('click')
                with Image.open(pending_jpeg.value.path()) as jpeg:
                    self.assertEqual(jpeg.format, 'JPEG')
                    self.assertGreater(jpeg.width, 1000)
                page.evaluate('''() => {
                    window.__mkPdfRecorded=null;
                    window.jspdf={jsPDF:class {
                        addImage(data){ window.__mkPdfRecorded={prefix:String(data).slice(0,24)}; }
                        save(name){ window.__mkPdfRecorded.name=name; }
                    }};
                }''')
                page.locator('[data-mk-download="pdf"]').dispatch_event('click')
                page.wait_for_function('() => window.__mkPdfRecorded && window.__mkPdfRecorded.name')
                pdf = page.evaluate('window.__mkPdfRecorded')
                self.assertTrue(pdf['prefix'].startswith('data:image/jpeg;base64,'))
                self.assertEqual(pdf['name'], 'wp3925-test.pdf')

            capture_web(markup, {'pathway': {'backend': 'wikipathways'}, 'browser': {'channel': 'chrome'}},
                        Path(temporary), [], interaction=inspect)


if __name__ == '__main__':
    main()
