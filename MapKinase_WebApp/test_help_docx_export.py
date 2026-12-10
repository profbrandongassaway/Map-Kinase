"""The Word copy of the Help tab (mk_help_docx.build_help_docx) must follow the Help page.

The document is built from build_help_page() on every download, so these checks rebuild it and compare
with the current Help content: every topic is a heading, every screenshot is embedded, the package is
valid XML, and a topic added to the Help page shows up without any change to the converter.
"""

import html
import io
import re
import sys
import unittest
import zipfile
from pathlib import Path
from xml.dom import minidom

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from MapKinase_WebApp import mk_help_page  # noqa: E402
from MapKinase_WebApp.mk_help_docx import build_help_docx  # noqa: E402
from MapKinase_WebApp.m5_main_ui import STATIC_ASSET_DIRS  # noqa: E402


def _document_text(data: bytes) -> str:
    with zipfile.ZipFile(io.BytesIO(data)) as package:
        xml = package.read("word/document.xml").decode("utf-8")
    paragraphs = re.findall(r"<w:p[ >].*?</w:p>", xml, re.S)
    return " ".join("".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", p)) for p in paragraphs).replace("&amp;", "&")


def _page_headings() -> list:
    """Group, subsection and topic titles as the Help page shows them."""
    page = str(mk_help_page.build_help_page())
    main = page[page.index("<main"):]
    titles = re.findall(r"<(?:summary|h2)[^>]*>(.*?)</(?:summary|h2)>", main, re.S)
    return [html.unescape(re.sub(r"<[^>]+>", "", title)).strip() for title in titles]


class HelpDocxExport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = {}
        cls.data = build_help_docx(STATIC_ASSET_DIRS, "test", cls.report)

    def test_package_parts_are_valid_xml(self):
        with zipfile.ZipFile(io.BytesIO(self.data)) as package:
            names = package.namelist()
            for name in ("[Content_Types].xml", "word/document.xml", "word/styles.xml", "word/numbering.xml"):
                self.assertIn(name, names)
            for name in names:
                if name.endswith((".xml", ".rels")):
                    minidom.parseString(package.read(name))

    def test_every_help_topic_is_a_heading(self):
        headings = {text for _, text, _ in self.report["headings"]}
        titles = _page_headings()
        self.assertGreater(len(titles), 40)
        for title in titles:
            if title:
                self.assertIn(title, headings, f"Help heading missing from the Word copy: {title}")

    def test_every_screenshot_is_embedded(self):
        self.assertEqual(self.report["missing_images"], [])
        page = str(mk_help_page.build_help_page())
        expected = len(re.findall(r"<img\b", page)) + len(re.findall(r"<svg\b", page))
        self.assertEqual(self.report["images"], expected)

    def test_new_help_content_appears_without_converter_changes(self):
        marker = "Zebra sentinel topic for the Word export"
        original = mk_help_page.HELP_GROUPS
        group = original[0]
        extra = (group[0], group[1], group[2], list(group[3]) + [
            ("zz-sentinel", marker, "<p>Sentinel body with <strong>bold</strong> text.</p>")])
        mk_help_page.HELP_GROUPS = [extra] + list(original[1:])
        try:
            report = {}
            data = build_help_docx(STATIC_ASSET_DIRS, "test", report)
        finally:
            mk_help_page.HELP_GROUPS = original
        self.assertIn(marker, {text for _, text, _ in report["headings"]})
        self.assertIn("Sentinel body with bold text.", _document_text(data))


if __name__ == "__main__":
    unittest.main()
