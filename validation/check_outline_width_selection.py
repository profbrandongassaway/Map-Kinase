"""More outline widths survive selecting and deselecting pathway nodes."""

import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
from validation.check_multi_ptm_ui import build_markup
from validation.web_backend import capture_web


class OutlineWidthSelection(TestCase):
    def test_web_node_outlines_keep_appearance_width(self):
        with TemporaryDirectory() as temporary:
            with contextlib.redirect_stdout(io.StringIO()):
                payload, _, _ = build_markup('kegg', 'mixed')
                markup = str(create_pathway_svg(payload))

            def inspect(page, _state):
                result = page.evaluate('''async () => {
                    const canvas = document.querySelector('#svgCanvas');
                    const api = window.__mkViewerControls.web;
                    api.applyAppearance({protein_outline_width: 4, ptm_outline_width: 3,
                                         metabolite_outline_width: 5});
                    const wait = () => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
                    const selectors = ['[data-type="prot-box"]', '[data-type="ptm-shape"]',
                                       '[data-role="compound-shape"]'];
                    const result = {};
                    for (const selector of selectors) {
                        const node = canvas.querySelector(selector);
                        if (!node) continue;
                        const width = () => Number(node.getAttribute('stroke-width'));
                        const before = width();
                        node.dispatchEvent(new MouseEvent('mousedown', {bubbles: true, button: 0}));
                        document.dispatchEvent(new MouseEvent('mouseup', {bubbles: true, button: 0}));
                        await wait();
                        const selected = width();
                        canvas.querySelector('svg').dispatchEvent(new MouseEvent('click', {bubbles: true}));
                        await wait();
                        result[selector] = {before, selected, after: width()};
                    }
                    return result;
                }''')
                for selector, expected in (('[data-type="prot-box"]', 4),
                                           ('[data-type="ptm-shape"]', 3),
                                           ('[data-role="compound-shape"]', 5)):
                    if selector not in result:
                        continue
                    self.assertEqual(result[selector]['before'], expected, result)
                    self.assertEqual(result[selector]['after'], expected, result)

            capture_web(markup, {'pathway': {'backend': 'kegg'}, 'browser': {'channel': 'chrome'}},
                        Path(temporary), [], interaction=inspect)
