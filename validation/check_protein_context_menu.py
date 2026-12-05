"""Exercise pinned protein submenus in both production viewer implementations."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from validation.check_multi_ptm_backends import build_web, build_cst, datasets
from validation.web_backend import capture_web
from validation.runner import browser_capture


class ProteinContextMenuCheck(unittest.TestCase):
    def check_menu(self, page, backend):
        cst = backend == 'cst'
        node = page.locator('[data-role="body"][data-node-id]' if cst else '[data-type="prot-box"]').first
        node.dispatch_event('contextmenu', {'button': 2, 'clientX': 150, 'clientY': 160})
        root = page.locator('.cst-node-context-menu' if cst else '.context-menu')
        parents = root.locator(':scope > div' if cst else ':scope > ul > li')
        ptms = parents.filter(has_text='PTMs').first
        ptms.dispatch_event('click')
        panel = ptms.locator('.protein-context-panel')
        if not cst:
            page.wait_for_function('() => !!document.querySelector(".protein-context-panel[data-loaded=\'1\']")')
        self.assertTrue(panel.is_visible())
        self.assertEqual(panel.get_attribute('data-pinned'), '1')
        rows = panel.locator('[data-observation-id]')
        self.assertEqual(rows.count(), 7)
        self.assertNotRegex(panel.inner_text(), r'PTM [123]')
        self.assertEqual(panel.evaluate('(el) => getComputedStyle(el).whiteSpace'), 'nowrap')
        # A long site name grows the menu rather than wrapping or truncating.
        width = panel.evaluate('(el) => el.getBoundingClientRect().width')
        rows.first.locator('span').last.evaluate('(el) => el.textContent = "Long PTM site label with several annotations and residue positions 125;127"')
        self.assertGreater(panel.evaluate('(el) => el.getBoundingClientRect().width'), width)
        ptms.dispatch_event('mouseleave')
        page.mouse.move(1100, 850)
        page.locator('.cst-viewer-overlay-svg' if cst else '#svgCanvas svg').dispatch_event('pointerdown', {'button': 0})
        page.locator('body').dispatch_event('click')
        self.assertTrue(panel.is_visible())
        # Adding an unshown site keeps the pinned inventory available.
        available = rows.all()
        item = next(row for row in available if row.evaluate('(el) => getComputedStyle(el).cursor') != 'not-allowed')
        item.dispatch_event('click')
        self.assertTrue(panel.is_visible())
        self.assertEqual(item.evaluate('(el) => getComputedStyle(el).cursor'), 'not-allowed')
        panel.get_by_role('button', name='Close PTMs menu').dispatch_event('click')
        self.assertEqual(root.count(), 0)
        # Protein and Links have the same click-to-pin behavior.
        for title in ('Protein', 'Links'):
            node.dispatch_event('contextmenu', {'button': 2, 'clientX': 150, 'clientY': 160})
            parent = parents.filter(has_text=title).first
            parent.dispatch_event('click')
            sub = parent.locator('.protein-context-panel')
            parent.dispatch_event('mouseleave')
            self.assertTrue(sub.is_visible())
            sub.get_by_role('button', name='Close ' + title + ' menu').dispatch_event('click')
            self.assertEqual(root.count(), 0)

    def test_production_viewer_menus(self):
        from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
        from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
        with tempfile.TemporaryDirectory() as directory, contextlib.redirect_stdout(io.StringIO()):
            for backend in ('kegg', 'wikipathways', 'cst'):
                with self.subTest(backend=backend):
                    output = Path(directory) / backend
                    output.mkdir()
                    if backend == 'cst':
                        markup = str(create_cst_pathway_viewer(build_cst(datasets(), cap=1), export_key='validation'))
                        browser_capture(markup, {'browser': {'channel': 'chrome'}}, output, [],
                                        interaction=lambda page, state: self.check_menu(page, backend))
                    else:
                        _, payload, _ = build_web(datasets(), backend=backend, cap=1)
                        payload['_bookmark_key'] = 'web'
                        capture_web(str(create_pathway_svg(payload)), {'pathway': {'backend': backend}, 'browser': {'channel': 'chrome'}}, output, [],
                                    interaction=lambda page, state: self.check_menu(page, backend))


if __name__ == '__main__':
    unittest.main()
