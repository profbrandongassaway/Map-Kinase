"""Word (.docx) copy of the Help tab, built from the live Help page on every download.

`build_help_docx` renders `build_help_page()` to HTML and converts that HTML, so the document always
matches what the Help tab shows: new topics, edited text, tables and screenshots need no change here.
Only the standard library is used (zipfile + WordprocessingML written by hand).

Mapping:
- Help groups -> Heading 1. Viewer subsections -> Heading 2. Topics (<summary>) -> the next level.
  <h3>/<h4> inside a topic go one and two levels below the topic.
- Paragraphs, lists, tables, bold/italic/code text and external links are kept. Links inside the
  Help page (#help-...) become plain text.
- Screenshots (PNG, GIF, JPEG, SVG) are embedded from the app's static folders. Inline SVG icons
  (edge types) are embedded as SVG pictures. SVG needs Word 2016 or later.
- The search box, the contents sidebar and other page-only controls are left out; the document has
  its own contents list with links to each heading.
"""

from __future__ import annotations

import datetime as _dt
import io
import re
import struct
import zipfile
from html import escape as _escape
from html.parser import HTMLParser
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from urllib.parse import unquote

from MapKinase_WebApp.mk_help_page import build_help_page

EMU_PER_PX = 9525  # 96 px per inch
TEXT_WIDTH_EMU = 6 * 914400 + 457200  # 6.5 in: US Letter with 1 in margins
MAX_IMAGE_HEIGHT_EMU = 8 * 914400
INLINE_IMAGE_MAX_PX = 48  # smaller pictures stay in the line of text

_VOID = {"img", "br", "hr", "input", "meta", "link", "source", "wbr", "col", "area", "base", "embed", "param", "track"}
_SKIP_TAGS = {"script", "style", "input", "label", "button", "aside", "nav", "noscript", "template", "title"}
_SKIP_CLASSES = {"mk-help-search-row", "mk-help-empty", "mk-help-contents", "mk-help-eyebrow", "mk-help-anchor"}
_BLOCK = {"p", "div", "section", "article", "details", "summary", "figure", "figcaption", "main", "header",
          "footer", "blockquote", "pre", "ul", "ol", "li", "table", "h1", "h2", "h3", "h4", "h5", "h6"}
# 1x1 transparent PNG: the required fallback picture for SVG (Word 2016+ shows the SVG itself).
_BLANK_PNG = bytes.fromhex(
    "89504e470d0a1a0a0000000d4948445200000001000000010806000000"
    "1f15c4890000000d49444154789c6360000002000154a24f5d0000000049454e44ae426082"
)


def _x(text: str) -> str:
    """Escape text for XML and drop characters XML 1.0 does not allow."""
    text = re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", "", str(text))
    return _escape(text, quote=True)


# ---------------------------------------------------------------- HTML tree
class _Node:
    __slots__ = ("tag", "attrs", "children")

    def __init__(self, tag: str, attrs: Dict[str, str]):
        self.tag = tag
        self.attrs = attrs
        self.children: List[object] = []

    def classes(self) -> set:
        return set(str(self.attrs.get("class") or "").split())


class _TreeBuilder(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.root = _Node("root", {})
        self.stack = [self.root]

    def handle_starttag(self, tag, attrs):
        node = _Node(tag, {k: (v if v is not None else "") for k, v in attrs})
        self.stack[-1].children.append(node)
        if tag not in _VOID:
            self.stack.append(node)

    def handle_startendtag(self, tag, attrs):
        self.stack[-1].children.append(_Node(tag, {k: (v if v is not None else "") for k, v in attrs}))

    def handle_endtag(self, tag):
        for index in range(len(self.stack) - 1, 0, -1):
            if self.stack[index].tag == tag:
                del self.stack[index:]
                return

    def handle_data(self, data):
        self.stack[-1].children.append(data)


def _extract_inline_svgs(html: str) -> Tuple[str, List[str]]:
    """Swap each inline <svg>...</svg> for an <img> placeholder; returns the markup for each."""
    svgs: List[str] = []

    def swap(match):
        markup = match.group(0)
        if "xmlns=" not in markup[:200]:
            markup = markup.replace("<svg", '<svg xmlns="http://www.w3.org/2000/svg"', 1)
        svgs.append(markup)
        title = re.search(r"<title>(.*?)</title>", markup, re.S)
        label = re.search(r'aria-label="([^"]*)"', markup)
        alt = (title.group(1) if title else (label.group(1) if label else "icon")).strip()
        return f'<img src="mk-inline-svg:{len(svgs) - 1}" alt="{_x(alt)}"/>'

    return re.sub(r"<svg\b.*?</svg>", swap, html, flags=re.S | re.I), svgs


# ---------------------------------------------------------------- images
def _png_size(data: bytes) -> Optional[Tuple[int, int]]:
    if data[:8] == b"\x89PNG\r\n\x1a\n" and len(data) >= 24:
        return struct.unpack(">II", data[16:24])
    return None


def _gif_size(data: bytes) -> Optional[Tuple[int, int]]:
    if data[:6] in (b"GIF87a", b"GIF89a"):
        return struct.unpack("<HH", data[6:10])
    return None


def _jpeg_size(data: bytes) -> Optional[Tuple[int, int]]:
    if data[:2] != b"\xff\xd8":
        return None
    index = 2
    while index + 9 < len(data):
        if data[index] != 0xFF:
            index += 1
            continue
        marker = data[index + 1]
        length = struct.unpack(">H", data[index + 2:index + 4])[0]
        if marker in (0xC0, 0xC1, 0xC2, 0xC3, 0xC5, 0xC6, 0xC7, 0xC9, 0xCA, 0xCB, 0xCD, 0xCE, 0xCF):
            height, width = struct.unpack(">HH", data[index + 5:index + 9])
            return width, height
        index += 2 + length
    return None


def _svg_length(value: str) -> Optional[float]:
    match = re.match(r"\s*([0-9.]+)\s*(px)?\s*$", str(value or ""))
    return float(match.group(1)) if match else None


def _svg_size(data: bytes) -> Optional[Tuple[float, float]]:
    head = data[:4000].decode("utf-8", "ignore")
    tag = re.search(r"<svg\b[^>]*>", head, re.S)
    if not tag:
        return None
    attrs = dict(re.findall(r'([\w:-]+)="([^"]*)"', tag.group(0)))
    width, height = _svg_length(attrs.get("width")), _svg_length(attrs.get("height"))
    box = [float(v) for v in re.split(r"[\s,]+", attrs.get("viewBox", "").strip()) if v] if attrs.get("viewBox") else []
    if (not width or not height) and len(box) == 4 and box[2] > 0 and box[3] > 0:
        if width and not height:
            height = width * box[3] / box[2]
        elif height and not width:
            width = height * box[2] / box[3]
        else:
            width, height = box[2], box[3]
    return (width, height) if width and height else None


# ---------------------------------------------------------------- document writer
class _DocxWriter:
    def __init__(self, static_dirs: Dict[str, Path], inline_svgs: List[str]):
        self.static_dirs = {prefix.rstrip("/"): Path(path) for prefix, path in (static_dirs or {}).items()}
        self.inline_svgs = inline_svgs
        self.relationships: List[Tuple[str, str, str, bool]] = []  # (id, type, target, external)
        self.media: Dict[str, bytes] = {}
        self.media_by_source: Dict[str, Tuple[str, str, bytes]] = {}
        self.link_ids: Dict[str, str] = {}
        self.blank_png_rel: Optional[str] = None
        self.drawing_id = 0
        self.bookmark_id = 0
        self.headings: List[Tuple[int, str, str]] = []  # (level, text, bookmark)
        self.list_instances: List[Tuple[int, bool]] = []  # (num id, ordered)
        self.missing_images: List[str] = []
        self.image_count = 0

    # relationships
    def _rel(self, rel_type: str, target: str, external: bool = False) -> str:
        rel_id = f"rId{len(self.relationships) + 10}"
        self.relationships.append((rel_id, rel_type, target, external))
        return rel_id

    def link_rel(self, url: str) -> str:
        if url not in self.link_ids:
            self.link_ids[url] = self._rel(
                "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", url, True)
        return self.link_ids[url]

    def _image_rel(self, data: bytes, ext: str) -> str:
        name = f"image{len(self.media) + 1}.{ext}"
        self.media[name] = data
        return self._rel("http://schemas.openxmlformats.org/officeDocument/2006/relationships/image", f"media/{name}")

    # images
    def _load_image(self, src: str) -> Optional[Tuple[bytes, str]]:
        if src.startswith("mk-inline-svg:"):
            index = int(src.split(":", 1)[1])
            return self.inline_svgs[index].encode("utf-8"), "svg"
        path = unquote(src.split("?", 1)[0].split("#", 1)[0])
        for prefix, folder in self.static_dirs.items():
            if path.startswith(prefix + "/"):
                candidate = (folder / path[len(prefix) + 1:]).resolve()
                try:
                    candidate.relative_to(folder.resolve())
                except ValueError:
                    return None
                if candidate.is_file():
                    ext = candidate.suffix.lower().lstrip(".")
                    ext = "jpeg" if ext == "jpg" else ext
                    if ext in {"png", "gif", "jpeg", "svg"}:
                        return candidate.read_bytes(), ext
        return None

    def image_run(self, src: str, alt: str, attrs: Dict[str, str], max_width_emu: int) -> Tuple[str, int]:
        """A <w:r> holding the picture, and its width in px (0 when the picture is missing)."""
        cached = self.media_by_source.get(src)
        loaded = None if cached else self._load_image(src)
        if not cached and not loaded:
            self.missing_images.append(src)
            return "", 0
        if cached:
            rel_id, ext, data = cached
        else:
            data, ext = loaded
            rel_id = self._image_rel(data, ext)
            self.media_by_source[src] = (rel_id, ext, data)
        size = {"png": _png_size, "gif": _gif_size, "jpeg": _jpeg_size, "svg": _svg_size}[ext](data) or (300, 200)
        width_px, height_px = float(size[0]), float(size[1])
        attr_w, attr_h = _svg_length(attrs.get("width")), _svg_length(attrs.get("height"))
        if attr_w and attr_h:
            width_px, height_px = attr_w, attr_h
        elif attr_w:
            width_px, height_px = attr_w, height_px * attr_w / width_px
        cx, cy = width_px * EMU_PER_PX, height_px * EMU_PER_PX
        scale = min(1.0, max_width_emu / cx, MAX_IMAGE_HEIGHT_EMU / cy)
        cx, cy = int(cx * scale), int(cy * scale)
        self.drawing_id += 1
        self.image_count += 1
        blip_extra = ""
        blip_embed = rel_id
        if ext == "svg":
            if self.blank_png_rel is None:
                self.blank_png_rel = self._image_rel(_BLANK_PNG, "png")
            blip_embed = self.blank_png_rel
            blip_extra = (
                '<a:extLst><a:ext uri="{96DAC541-7B7A-43D3-8B79-37D633B846F1}">'
                f'<asvg:svgBlip xmlns:asvg="http://schemas.microsoft.com/office/drawing/2016/SVG/main" r:embed="{rel_id}"/>'
                "</a:ext></a:extLst>"
            )
        did = self.drawing_id
        description = _x(alt)
        xml = (
            "<w:r><w:drawing>"
            f'<wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="{cx}" cy="{cy}"/>'
            f'<wp:docPr id="{did}" name="Picture {did}" descr="{description}"/>'
            '<wp:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></wp:cNvGraphicFramePr>'
            '<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:pic>'
            f'<pic:nvPicPr><pic:cNvPr id="{did}" name="Picture {did}" descr="{description}"/><pic:cNvPicPr/></pic:nvPicPr>'
            f'<pic:blipFill><a:blip r:embed="{blip_embed}">{blip_extra}</a:blip><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
            f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
            '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>'
            "</pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r>"
        )
        return xml, int(cx / EMU_PER_PX)

    def new_list(self, ordered: bool) -> int:
        num_id = len(self.list_instances) + 1
        self.list_instances.append((num_id, ordered))
        return num_id

    def new_bookmark(self) -> Tuple[int, str]:
        self.bookmark_id += 1
        return self.bookmark_id, f"_mkHelp{self.bookmark_id}"


class _Converter:
    """Walks the HTML tree and writes WordprocessingML body XML."""

    def __init__(self, writer: _DocxWriter, max_width_emu: int = TEXT_WIDTH_EMU):
        self.w = writer
        self.max_width_emu = max_width_emu
        self.out: List[str] = []
        self.runs: List[str] = []
        self.pending_space = False
        self.para_style: Optional[str] = None
        self.para_extra = ""  # numbering / alignment
        self.list_stack: List[Tuple[int, bool]] = []

    # paragraphs
    def flush(self, force: bool = False):
        if not self.runs and not force:
            self.para_style = None
            self.para_extra = ""
            self.pending_space = False
            return
        props = ""
        if self.para_style:
            props += f'<w:pStyle w:val="{self.para_style}"/>'
        props += self.para_extra
        self.out.append(f"<w:p>{'<w:pPr>' + props + '</w:pPr>' if props else ''}{''.join(self.runs)}</w:p>")
        self.runs = []
        self.pending_space = False
        self.para_style = None
        self.para_extra = ""

    def text(self, value: str, fmt: Dict[str, object]):
        if fmt.get("pre"):
            collapsed = value
        else:
            collapsed = re.sub(r"\s+", " ", value)
        if not collapsed:
            return
        if not fmt.get("pre"):
            if collapsed.startswith(" "):
                if self.runs:
                    self.pending_space = True
                collapsed = collapsed.lstrip(" ")
            trailing = collapsed.endswith(" ")
            collapsed = collapsed.rstrip(" ")
            if not collapsed:
                return
            if self.pending_space:
                collapsed = " " + collapsed
            self.pending_space = trailing
        props = ""
        if fmt.get("bold"):
            props += "<w:b/>"
        if fmt.get("italic"):
            props += "<w:i/>"
        if fmt.get("code"):
            props += '<w:rStyle w:val="MkCode"/>'
        if fmt.get("link"):
            props = '<w:rStyle w:val="Hyperlink"/>' + props.replace('<w:rStyle w:val="MkCode"/>', "")
        run = f'<w:r>{"<w:rPr>" + props + "</w:rPr>" if props else ""}<w:t xml:space="preserve">{_x(collapsed)}</w:t></w:r>'
        link = fmt.get("link")
        if isinstance(link, str) and link.startswith("#"):
            run = f'<w:hyperlink w:anchor="{_x(link[1:])}">{run}</w:hyperlink>'
        elif link:
            run = f'<w:hyperlink r:id="{self.w.link_rel(str(link))}">{run}</w:hyperlink>'
        self.runs.append(run)

    def start_block(self, style: Optional[str] = None, extra: str = ""):
        self.flush()
        self.para_style = style
        self.para_extra = extra

    # walking
    def walk(self, node, fmt: Dict[str, object], level: int):
        if isinstance(node, str):
            self.text(node, fmt)
            return
        tag = node.tag
        if tag in _SKIP_TAGS or node.classes() & _SKIP_CLASSES or "hidden" in node.attrs:
            return
        if tag == "br":
            self.runs.append("<w:r><w:br/></w:r>")
            self.pending_space = False
            return
        if tag == "img":
            self.image(node)
            return
        if tag == "table":
            self.flush()
            self.table(node, fmt, level)
            return
        heading = None
        if tag == "h1":
            heading = "Title"
        elif tag == "h2":
            heading = max(1, level)
        elif tag == "summary":
            heading = level + 1
        elif tag in ("h3", "h4", "h5", "h6"):
            heading = level + int(tag[1]) - 2
        if heading is not None:
            self.heading(node, heading, fmt)
            return
        # level: the heading level of the enclosing section's <h2>. Groups are 1, viewer subsections 2;
        # a topic's <summary> is one below, and <h3>/<h4> in the topic body one and two below that.
        child_level = level
        if tag == "section" and node.classes() & {"mk-help-group", "mk-help-subsection"}:
            child_level = level + 1
        child_fmt = fmt
        if tag in ("strong", "b"):
            child_fmt = dict(fmt, bold=True)
        elif tag in ("em", "i"):
            child_fmt = dict(fmt, italic=True)
        elif tag == "code":
            child_fmt = dict(fmt, code=True)
        elif tag == "pre":
            child_fmt = dict(fmt, code=True, pre=True)
        elif tag == "a":
            href = str(node.attrs.get("href") or "")
            if href.startswith(("https://", "http://", "mailto:")):
                child_fmt = dict(fmt, link=href)
        if tag in ("ul", "ol"):
            self.flush()
            self.list_stack.append((self.w.new_list(tag == "ol"), tag == "ol"))
            for child in node.children:
                if isinstance(child, _Node):
                    self.walk(child, child_fmt, child_level)
            self.flush()
            self.list_stack.pop()
            return
        if tag == "li":
            num_id = self.list_stack[-1][0] if self.list_stack else self.w.new_list(False)
            depth = max(0, min(len(self.list_stack) - 1, 2))
            self.start_block("ListParagraph", f'<w:numPr><w:ilvl w:val="{depth}"/><w:numId w:val="{num_id}"/></w:numPr>')
            for child in node.children:
                self.walk(child, child_fmt, child_level)
            self.flush()
            return
        if tag == "figcaption":
            self.start_block("Caption")
            for child in node.children:
                self.walk(child, child_fmt, child_level)
            self.flush()
            return
        if tag == "details":
            # The topic heading (summary) first, then the body one level further down for h3/h4.
            for child in node.children:
                if isinstance(child, _Node) and child.tag == "summary":
                    self.walk(child, child_fmt, child_level)
            for child in node.children:
                if not (isinstance(child, _Node) and child.tag == "summary"):
                    self.walk(child, child_fmt, child_level + 1)
            self.flush()
            return
        if tag in _BLOCK:
            if not ((self.para_style or self.para_extra) and not self.runs):
                self.flush()  # else: e.g. <li><p>...: the <p> fills the list item's paragraph
            for child in node.children:
                self.walk(child, child_fmt, child_level)
            self.flush()
            return
        for child in node.children:
            self.walk(child, child_fmt, child_level)

    def heading(self, node: _Node, level, fmt):
        style = level if isinstance(level, str) else f"Heading{max(1, min(int(level), 4))}"
        self.start_block(style)
        start = len(self.runs)
        for child in node.children:
            self.walk(child, dict(fmt, link=None), 0)
        text = "".join(re.findall(r"<w:t[^>]*>(.*?)</w:t>", "".join(self.runs[start:]), re.S))
        if style != "Title" and text.strip():
            bid, name = self.w.new_bookmark()
            self.runs.insert(0, f'<w:bookmarkStart w:id="{bid}" w:name="{name}"/>')
            self.runs.append(f'<w:bookmarkEnd w:id="{bid}"/>')
            self.w.headings.append((int(style[-1]), text.strip(), name))
        self.flush()

    def image(self, node: _Node):
        src = str(node.attrs.get("src") or "")
        alt = str(node.attrs.get("alt") or "")
        run, width_px = self.w.image_run(src, alt, node.attrs, self.max_width_emu)
        if not run:
            if alt:
                self.text(f"[{alt}]", {"italic": True})
            return
        if width_px <= INLINE_IMAGE_MAX_PX:
            if self.runs:
                self.runs.append('<w:r><w:t xml:space="preserve"> </w:t></w:r>')
            self.runs.append(run)
            self.pending_space = True
            return
        # Larger pictures get their own centred paragraph, keeping any list/paragraph style around them.
        style, extra = self.para_style, self.para_extra
        self.flush()
        self.out.append(f'<w:p><w:pPr><w:pStyle w:val="MkFigure"/></w:pPr>{run}</w:p>')
        # Text after the picture continues in the same style (a list item continues without a new number).
        self.para_style, self.para_extra = style, re.sub(r"<w:numPr>.*?</w:numPr>", "", extra)

    def table(self, node: _Node, fmt, level):
        rows: List[List[Tuple[_Node, bool]]] = []

        def collect(parent: _Node):
            for child in parent.children:
                if not isinstance(child, _Node):
                    continue
                if child.tag == "tr":
                    rows.append([(cell, cell.tag == "th") for cell in child.children
                                 if isinstance(cell, _Node) and cell.tag in ("td", "th")])
                elif child.tag in ("thead", "tbody", "tfoot"):
                    collect(child)

        collect(node)
        rows = [row for row in rows if row]
        if not rows:
            return
        columns = max(len(row) for row in rows)
        col_width = TEXT_WIDTH_EMU // columns
        col_twips = int(col_width / 635)
        xml = ['<w:tbl><w:tblPr><w:tblStyle w:val="MkTable"/><w:tblW w:w="5000" w:type="pct"/>'
               '<w:tblLook w:val="04A0" w:firstRow="1" w:lastRow="0" w:firstColumn="0" w:lastColumn="0" w:noHBand="0" w:noVBand="1"/>'
               "</w:tblPr><w:tblGrid>" + "".join(f'<w:gridCol w:w="{col_twips}"/>' for _ in range(columns)) + "</w:tblGrid>"]
        for row in rows:
            header = all(is_th for _, is_th in row)
            xml.append("<w:tr>" + ("<w:trPr><w:tblHeader/></w:trPr>" if header else ""))
            for index, (cell, is_th) in enumerate(row):
                span = columns - len(row) + 1 if index == len(row) - 1 and len(row) < columns else 1
                inner = _Converter(self.w, max_width_emu=col_width * span - 2 * 72 * 635)
                cell_fmt = dict(fmt, bold=True) if is_th else fmt
                for child in cell.children:
                    inner.walk(child, cell_fmt, level)
                inner.flush()
                body = "".join(inner.out) or "<w:p/>"
                shade = '<w:shd w:val="clear" w:color="auto" w:fill="EAF1FB"/>' if is_th else ""
                grid = f'<w:gridSpan w:val="{span}"/>' if span > 1 else ""
                xml.append(f'<w:tc><w:tcPr><w:tcW w:w="{col_twips * span}" w:type="dxa"/>{grid}{shade}</w:tcPr>{body}</w:tc>')
            xml.append("</w:tr>")
        xml.append("</w:tbl>")
        self.out.append("".join(xml))
        self.out.append('<w:p><w:pPr><w:spacing w:after="0"/></w:pPr></w:p>')


# ---------------------------------------------------------------- package parts
_NS = (
    'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
    'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
    'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" '
    'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
    'xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"'
)

_STYLES = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:eastAsia="Calibri" w:cs="Calibri"/><w:sz w:val="22"/><w:szCs w:val="22"/><w:lang w:val="en-US"/></w:rPr></w:rPrDefault>
<w:pPrDefault><w:pPr><w:spacing w:after="120" w:line="264" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>
<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/></w:style>
<w:style w:type="paragraph" w:styleId="Title"><w:name w:val="Title"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:spacing w:after="80"/></w:pPr><w:rPr><w:b/><w:color w:val="0F172A"/><w:sz w:val="52"/><w:szCs w:val="52"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Subtitle"><w:name w:val="Subtitle"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:rPr><w:color w:val="475569"/><w:sz w:val="24"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:pageBreakBefore/><w:spacing w:before="0" w:after="160"/><w:outlineLvl w:val="0"/></w:pPr><w:rPr><w:b/><w:color w:val="1D4ED8"/><w:sz w:val="36"/><w:szCs w:val="36"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:spacing w:before="320" w:after="120"/><w:outlineLvl w:val="1"/></w:pPr><w:rPr><w:b/><w:color w:val="0F172A"/><w:sz w:val="28"/><w:szCs w:val="28"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading3"><w:name w:val="heading 3"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:spacing w:before="240" w:after="80"/><w:outlineLvl w:val="2"/></w:pPr><w:rPr><w:b/><w:color w:val="1E3A8A"/><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading4"><w:name w:val="heading 4"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:spacing w:before="200" w:after="60"/><w:outlineLvl w:val="3"/></w:pPr><w:rPr><w:b/><w:i/><w:color w:val="334155"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="ListParagraph"><w:name w:val="List Paragraph"/><w:basedOn w:val="Normal"/><w:qFormat/><w:pPr><w:spacing w:after="60"/><w:ind w:left="720"/></w:pPr></w:style>
<w:style w:type="paragraph" w:styleId="Caption"><w:name w:val="caption"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/><w:pPr><w:jc w:val="center"/><w:spacing w:after="200"/></w:pPr><w:rPr><w:i/><w:color w:val="475569"/><w:sz w:val="18"/><w:szCs w:val="18"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="MkFigure"><w:name w:val="Help Figure"/><w:basedOn w:val="Normal"/><w:pPr><w:keepNext/><w:jc w:val="center"/><w:spacing w:before="80" w:after="60"/></w:pPr></w:style>
<w:style w:type="paragraph" w:styleId="TOC1"><w:name w:val="toc 1"/><w:basedOn w:val="Normal"/><w:pPr><w:spacing w:before="80" w:after="20"/></w:pPr><w:rPr><w:b/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="TOC2"><w:name w:val="toc 2"/><w:basedOn w:val="Normal"/><w:pPr><w:spacing w:after="0"/><w:ind w:left="360"/></w:pPr></w:style>
<w:style w:type="paragraph" w:styleId="Footer"><w:name w:val="footer"/><w:basedOn w:val="Normal"/><w:pPr><w:jc w:val="center"/><w:spacing w:after="0"/></w:pPr><w:rPr><w:color w:val="64748B"/><w:sz w:val="16"/></w:rPr></w:style>
<w:style w:type="character" w:default="1" w:styleId="DefaultParagraphFont"><w:name w:val="Default Paragraph Font"/><w:uiPriority w:val="1"/><w:semiHidden/></w:style>
<w:style w:type="character" w:styleId="Hyperlink"><w:name w:val="Hyperlink"/><w:basedOn w:val="DefaultParagraphFont"/><w:rPr><w:color w:val="1D4ED8"/><w:u w:val="single"/></w:rPr></w:style>
<w:style w:type="character" w:styleId="MkCode"><w:name w:val="Help Code"/><w:basedOn w:val="DefaultParagraphFont"/><w:rPr><w:rFonts w:ascii="Consolas" w:hAnsi="Consolas" w:cs="Consolas"/><w:color w:val="9F1239"/><w:sz w:val="20"/><w:shd w:val="clear" w:color="auto" w:fill="F1F5F9"/></w:rPr></w:style>
<w:style w:type="table" w:default="1" w:styleId="TableNormal"><w:name w:val="Normal Table"/><w:semiHidden/><w:tblPr><w:tblInd w:w="0" w:type="dxa"/><w:tblCellMar><w:top w:w="0" w:type="dxa"/><w:left w:w="108" w:type="dxa"/><w:bottom w:w="0" w:type="dxa"/><w:right w:w="108" w:type="dxa"/></w:tblCellMar></w:tblPr></w:style>
<w:style w:type="table" w:styleId="MkTable"><w:name w:val="Help Table"/><w:basedOn w:val="TableNormal"/><w:pPr><w:spacing w:before="40" w:after="40"/></w:pPr><w:rPr><w:sz w:val="20"/></w:rPr><w:tblPr><w:tblBorders><w:top w:val="single" w:sz="4" w:color="CBD5E1"/><w:left w:val="single" w:sz="4" w:color="CBD5E1"/><w:bottom w:val="single" w:sz="4" w:color="CBD5E1"/><w:right w:val="single" w:sz="4" w:color="CBD5E1"/><w:insideH w:val="single" w:sz="4" w:color="CBD5E1"/><w:insideV w:val="single" w:sz="4" w:color="CBD5E1"/></w:tblBorders><w:tblCellMar><w:top w:w="40" w:type="dxa"/><w:left w:w="72" w:type="dxa"/><w:bottom w:w="40" w:type="dxa"/><w:right w:w="72" w:type="dxa"/></w:tblCellMar></w:tblPr></w:style>
</w:styles>"""


def _numbering(instances: List[Tuple[int, bool]]) -> str:
    def levels(ordered: bool) -> str:
        out = []
        for lvl in range(3):
            indent = 720 + lvl * 360
            if ordered:
                fmt, text = ("decimal", "lowerLetter", "lowerRoman")[lvl], f"%{lvl + 1}."
                font = ""
            else:
                fmt, text = "bullet", ("•", "◦", "▪")[lvl]
                font = '<w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri"/></w:rPr>'
            out.append(f'<w:lvl w:ilvl="{lvl}"><w:start w:val="1"/><w:numFmt w:val="{fmt}"/><w:lvlText w:val="{text}"/>'
                       f'<w:lvlJc w:val="left"/><w:pPr><w:ind w:left="{indent}" w:hanging="360"/></w:pPr>{font}</w:lvl>')
        return "".join(out)

    abstract = (f'<w:abstractNum w:abstractNumId="1"><w:multiLevelType w:val="hybridMultilevel"/>{levels(False)}</w:abstractNum>'
                f'<w:abstractNum w:abstractNumId="2"><w:multiLevelType w:val="hybridMultilevel"/>{levels(True)}</w:abstractNum>')
    nums = "".join(
        f'<w:num w:numId="{num_id}"><w:abstractNumId w:val="{2 if ordered else 1}"/>'
        + ('<w:lvlOverride w:ilvl="0"><w:startOverride w:val="1"/></w:lvlOverride>' if ordered else "")
        + "</w:num>"
        for num_id, ordered in instances
    )
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:numbering xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">{abstract}{nums}</w:numbering>')


def _footer(version: str) -> str:
    label = _x(f"Map-Kinase Help · v{version} · page ") if version else "Map-Kinase Help · page "
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:ftr {_NS}><w:p><w:pPr><w:pStyle w:val="Footer"/></w:pPr>'
            f'<w:r><w:t xml:space="preserve">{label}</w:t></w:r>'
            '<w:r><w:fldChar w:fldCharType="begin"/></w:r><w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
            '<w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>1</w:t></w:r><w:r><w:fldChar w:fldCharType="end"/></w:r>'
            "</w:p></w:ftr>")


def build_help_docx(static_dirs: Optional[Dict[str, Path]] = None, version: str = "",
                    report: Optional[Dict[str, object]] = None) -> bytes:
    """The Help tab as a .docx file (bytes), built from the current Help page.

    static_dirs maps URL prefixes used by Help images (for example "/viewer-help-assets") to the
    folders the app serves them from. report, when given, receives counts and any missing images.
    """
    html, inline_svgs = _extract_inline_svgs(str(build_help_page()))
    builder = _TreeBuilder()
    builder.feed(html)
    builder.close()
    writer = _DocxWriter(static_dirs or {}, inline_svgs)
    converter = _Converter(writer)
    converter.walk(builder.root, {}, 0)
    converter.flush()
    body = converter.out

    # Title block and a contents list (links to each heading) after the page's own title and intro.
    today = _dt.date.today()
    title_index = next((i for i, part in enumerate(body) if 'w:val="Title"' in part), -1)
    intro_end = next((i for i, part in enumerate(body) if 'w:val="Heading1"' in part), len(body))
    meta = f"Map-Kinase v{version} · " if version else "Map-Kinase · "
    subtitle = (f'<w:p><w:pPr><w:pStyle w:val="Subtitle"/></w:pPr><w:r><w:t xml:space="preserve">'
                f'{_x(meta + "Help, downloaded " + today.strftime("%B %d, %Y").replace(" 0", " "))}</w:t></w:r></w:p>')
    contents = ['<w:p><w:pPr><w:pStyle w:val="Heading2"/></w:pPr><w:r><w:t>Contents</w:t></w:r></w:p>']
    for level, text, name in writer.headings:
        if level <= 2:
            contents.append(f'<w:p><w:pPr><w:pStyle w:val="TOC{level}"/></w:pPr><w:hyperlink w:anchor="{name}">'
                            f'<w:r><w:rPr><w:rStyle w:val="Hyperlink"/></w:rPr><w:t xml:space="preserve">{_x(text)}</w:t></w:r></w:hyperlink></w:p>')
    if title_index >= 0:
        body.insert(title_index + 1, subtitle)
        intro_end += 1
    else:
        body.insert(0, subtitle)
        intro_end += 1
    body[intro_end:intro_end] = contents

    footer_rel = writer._rel("http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer", "footer1.xml")
    sect = (f'<w:sectPr><w:footerReference w:type="default" r:id="{footer_rel}"/>'
            '<w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" '
            'w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>')
    document = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                f'<w:document {_NS}><w:body>{"".join(body)}{sect}</w:body></w:document>')

    rels = ['<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>',
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/numbering" Target="numbering.xml"/>',
            '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/settings" Target="settings.xml"/>']
    for rel_id, rel_type, target, external in writer.relationships:
        mode = ' TargetMode="External"' if external else ""
        rels.append(f'<Relationship Id="{rel_id}" Type="{rel_type}" Target="{_x(target)}"{mode}/>')
    document_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                     '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                     + "".join(rels) + "</Relationships>")
    content_types = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                     '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                     '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                     '<Default Extension="xml" ContentType="application/xml"/>'
                     '<Default Extension="png" ContentType="image/png"/>'
                     '<Default Extension="gif" ContentType="image/gif"/>'
                     '<Default Extension="jpeg" ContentType="image/jpeg"/>'
                     '<Default Extension="svg" ContentType="image/svg+xml"/>'
                     '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
                     '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
                     '<Override PartName="/word/numbering.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.numbering+xml"/>'
                     '<Override PartName="/word/settings.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.settings+xml"/>'
                     '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>'
                     '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>'
                     '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>'
                     "</Types>")
    root_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                 '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
                 '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
                 '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>'
                 "</Relationships>")
    now = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    core = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
            'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
            "<dc:title>Map-Kinase Help</dc:title><dc:creator>Map-Kinase</dc:creator>"
            f'<dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created>'
            f'<dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified></cp:coreProperties>')
    app = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
           '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
           "<Application>Map-Kinase</Application></Properties>")
    settings = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<w:settings xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
                '<w:defaultTabStop w:val="720"/><w:compat><w:compatSetting w:name="compatibilityMode" '
                'w:uri="http://schemas.microsoft.com/office/word" w:val="15"/></w:compat></w:settings>')

    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as package:
        package.writestr("[Content_Types].xml", content_types)
        package.writestr("_rels/.rels", root_rels)
        package.writestr("docProps/core.xml", core)
        package.writestr("docProps/app.xml", app)
        package.writestr("word/document.xml", document)
        package.writestr("word/_rels/document.xml.rels", document_rels)
        package.writestr("word/styles.xml", _STYLES)
        package.writestr("word/numbering.xml", _numbering(writer.list_instances))
        package.writestr("word/settings.xml", settings)
        package.writestr("word/footer1.xml", _footer(version))
        for name, data in writer.media.items():
            package.writestr(f"word/media/{name}", data)
    if report is not None:
        report.update({
            "headings": list(writer.headings),
            "images": writer.image_count,
            "missing_images": list(writer.missing_images),
            "tables": sum(part.startswith("<w:tbl>") for part in body),
        })
    return buffer.getvalue()
