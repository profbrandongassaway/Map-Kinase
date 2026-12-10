"""Browser smoke check for viewer tooltip pinning and SVG export."""

from __future__ import annotations

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from playwright.sync_api import sync_playwright

from validation.dependency_paths import SVGJS_FILE


class TooltipPinningCheck(unittest.TestCase):
    def test_pin_survives_pointer_exit_and_exports_to_svg(self):
        with contextlib.redirect_stdout(io.StringIO()):
            from MapKinase_WebApp.m3_svg_viewer import _build_blank_canvas, create_pathway_svg
            from MapKinase_WebApp.m5_main_ui import SVG_DOWNLOAD_SCRIPT

            viewer = create_pathway_svg(_build_blank_canvas()).get_html_string()
            downloads = SVG_DOWNLOAD_SCRIPT.get_html_string()
        document = (
            '<!doctype html><html><head><meta charset="utf-8"></head><body>'
            '<script>window.Shiny={setInputValue:()=>{},addCustomMessageHandler:()=>{}};</script>'
            '<div class="pathway-viewer-card">'
            '<span data-mk-tooltip-pin-indicator style="display:none"></span>'
            '<button data-mk-download="svg" data-mk-name="tooltip-check">SVG</button>'
            + viewer + '</div>' + downloads + '</body></html>'
        )
        vendor = SVGJS_FILE
        self.assertTrue(vendor.is_file(), 'Run validation/prepare_browser_assets.py first')
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(channel='chrome', headless=True)
            try:
                page = browser.new_page(viewport={'width': 1200, 'height': 900}, accept_downloads=True)

                def route(request):
                    if request.request.url == 'http://validation.invalid/viewer.html':
                        request.fulfill(body=document, content_type='text/html')
                    elif request.request.url == 'https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js':
                        request.fulfill(path=str(vendor), content_type='application/javascript')
                    else:
                        request.abort()

                page.route('**/*', route)
                page.goto('http://validation.invalid/viewer.html')
                page.locator('.svg-container svg').wait_for()
                page.locator('#svgCanvas').hover()
                page.evaluate('''() => {
                    const tip = document.querySelector('.mk-viewer-tooltip');
                    tip.textContent = 'Pinned PTM annotation 185';
                    tip.style.left = '100px';
                    tip.style.top = '80px';
                    tip.style.display = 'block';
                }''')
                page.keyboard.press('Control+Alt+t')
                self.assertEqual(page.locator('.mk-pinned-tooltip').count(), 1)
                self.assertTrue(page.locator('[data-mk-tooltip-pin-indicator]').is_visible())
                page.mouse.move(1100, 850)
                self.assertEqual(page.locator('.mk-pinned-tooltip').count(), 1)

                with page.expect_download() as info:
                    page.locator('[data-mk-download="svg"]').click()
                with tempfile.TemporaryDirectory() as directory:
                    exported = Path(directory) / 'tooltip.svg'
                    info.value.save_as(exported)
                    svg_text = exported.read_text(encoding='utf-8')
                self.assertIn('Pinned PTM', svg_text)
                self.assertIn('annotation 185', svg_text)
                self.assertIn('data-mk-pinned-tooltip-export="1"', svg_text)

                page.keyboard.press('Control+Alt+t')
                self.assertEqual(page.locator('.mk-pinned-tooltip').count(), 0)
                self.assertFalse(page.locator('[data-mk-tooltip-pin-indicator]').is_visible())
            finally:
                browser.close()

    def test_cst_pin_is_in_custom_svg_export(self):
        with contextlib.redirect_stdout(io.StringIO()):
            from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
            from MapKinase_WebApp.m5_main_ui import SVG_DOWNLOAD_SCRIPT

            viewer = create_cst_pathway_viewer(
                {'id': 'pin_test', 'page_width': 612, 'page_height': 700,
                 'pdf_base64': 'AA==', 'data_uri': 'data:application/pdf;base64,AA=='},
                export_key='cst_pin_test',
            ).get_html_string()
            downloads = SVG_DOWNLOAD_SCRIPT.get_html_string()
        document = (
            '<!doctype html><html><head><meta charset="utf-8"></head><body>'
            '<script>window.Shiny={setInputValue:()=>{},addCustomMessageHandler:()=>{}};</script>'
            '<div class="pathway-viewer-card">'
            '<span data-mk-tooltip-pin-indicator style="display:none"></span>'
            + viewer + '</div>' + downloads + '</body></html>'
        )
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(channel='chrome', headless=True)
            try:
                page = browser.new_page(viewport={'width': 1200, 'height': 900})
                page.route('**/*', lambda request: request.fulfill(
                    body=document, content_type='text/html'
                ) if request.request.url == 'http://validation.invalid/viewer.html' else request.abort())
                page.goto('http://validation.invalid/viewer.html')
                page.wait_for_function('() => !!window.__mkExportSvgMap?.cst_pin_test')
                page.locator('.cst-viewer-stage').hover()
                page.evaluate('''() => {
                    const tip = document.querySelector('.cst-viewer-tooltip');
                    tip.textContent = 'Pinned CST annotation';
                    tip.style.left = '100px';
                    tip.style.top = '80px';
                    tip.style.display = 'block';
                }''')
                page.keyboard.press('Control+Alt+t')
                self.assertEqual(page.locator('.mk-pinned-tooltip').count(), 1)
                exported = page.evaluate('() => window.__mkExportSvgMap.cst_pin_test()')
                self.assertIn('Pinned CST', exported['text'])
                self.assertIn('annotation', exported['text'])
                self.assertIn('data-mk-pinned-tooltip-export="1"', exported['text'])
                page.keyboard.press('Control+Alt+t')
                self.assertEqual(page.locator('.mk-pinned-tooltip').count(), 0)
            finally:
                browser.close()


if __name__ == '__main__':
    unittest.main()
