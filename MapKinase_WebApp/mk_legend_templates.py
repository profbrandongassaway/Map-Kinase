"""Catalog of the shipped, editable SVG legend stickers.

The SVG files remain the visual source of truth.  Field IDs identify the text
elements that may be changed without replacing their positioning or style.
"""

from pathlib import Path
from xml.etree import ElementTree


TEMPLATE_DIR = Path(__file__).resolve().parent / "icons" / "legend_svg_files"

# (file stem, menu title, editable field name -> SVG text element ID)
TEMPLATES = (
    ("mk_vertical_grad_template", "Vertical gradient", {"caption_1": "text9-1", "caption_2": "text9-0-9", "caption_3": "text7-2-2"}),
    ("mk_horizontal_grad_template", "Horizontal gradient", {"caption_1": "text9-1", "caption_2": "text9-0-9", "caption_3": "text7-2-2"}),
    ("mk_circlePTMshapesticker_template", "Circle PTM", {"label": "text8-2"}),
    ("mk_diamondPTMshapesticker_template", "Diamond PTM", {"label": "text8-2"}),
    ("mk_sqaurePTMshapesticker_template", "Square PTM", {"label": "text8-2"}),
    ("mk_statisticallysigsticker_template", "Statistically significant", {"title": "text580", "criteria": "text580-7"}),
    ("mk_2comparison_sticker_template", "Two comparisons", {"comparison_1": "text667-3", "comparison_2": "text667"}),
    ("mk_3comparison_sticker_template", "Three comparisons", {"comparison_1": "text667-3", "comparison_2": "text667-5", "comparison_3": "text667"}),
    ("mk_4comparison_sticker_template", "Four comparisons", {"comparison_1": "text667-3", "comparison_2": "text667-5", "comparison_3": "text667-5-8", "comparison_4": "text667"}),
    ("mk_CST_protbox_sticker_template", "CST protein", {"label": "text667-3"}),
    ("mk_KEGG&wiki_protbox_sticker_template", "KEGG / WikiPathways protein", {"label": "text667-3"}),
    # Shown instead of the two above when the pathway has a protein with a PTM asterisk.
    ("mk_CST_protbox_sticker_template_withasteriks", "CST protein", {"label": "text667-3-4"}),
    ("mk_KEGG&wiki_protbox_sticker_template_withasteriks", "KEGG / WikiPathways protein", {"label": "text667-3"}),
    ("mk_KEGG_metabolite_sticker", "KEGG metabolite", {"label": "text8-2-1"}),
    ("mk_wikipathway_metabolite_sticker", "WikiPathways metabolite", {"label": "text8-2-1"}),
    # WikiPathways metabolites drawn with their original (non-oval) shape.
    ("mk_wikipathway_metabolite_rectangle_sticker", "WikiPathways metabolite (rectangle)", {"label": "text8-2-1"}),
    ("mk_wikipathway_metabolite_pill_sticker", "WikiPathways metabolite (pill)", {"label": "text8-2-1"}),
    ("mk_wikipathway_metabolite_hexagon_sticker", "WikiPathways metabolite (hexagon)", {"label": "text8-2-1"}),
    ("mk_wikipathway_metabolite_pentagon_sticker", "WikiPathways metabolite (pentagon)", {"label": "text8-2-1"}),
    ("mk_NAvalue_sticker", "Missing value", {"label": "text8-2-2"}),
    # Two-Dimensions data only (fill = inner colour, outline = outer colour); one per pathway source.
    ("mk_KEGG&Wiki_2Dimensions_sticker_template", "Two dimensions", {"inner_node_color": "text667-3", "outer_node_color": "text667"}),
    ("mk_CST_2Dimensions_sticker_template", "Two dimensions", {"inner_node_color": "text667-3", "outer_node_color": "text667"}),
    # No editable fields: its text is fixed. Shown only while protein number badges are on.
    ("Protein_Number_Badge_Sticker", "Protein number badge", {}),
    # Rows (one per edge keyword in the loaded pathway, with its edge drawing) are
    # built by mk_legend_menu.js; their editable labels are made per pathway.
    ("mk_edge_types_sticker", "Pathway edge types", {}),
)


# Protein + PTM stickers (Protein_PTM_specific/): one per pathway style and PTM shape set,
# e.g. "wCDS" = circle, diamond and square PTMs. Each holds two optional parts that are
# drawn only when the pathway shows them: the PTM asterisk note and the protein number badge.
MODULAR_DIR = "Protein_PTM_specific"
MODULAR_PARTS = {"asterisk": "g9", "badge": "g10"}
_SHAPE_CODES = {"C": "circle", "D": "diamond", "S": "square"}
_MODULAR_STYLES = (("mk_CST_protbox", "CST protein + PTMs"), ("mk_KEGG&wiki_protbox", "KEGG / WikiPathways protein + PTMs"))
_MODULAR_SETS = ("wC", "wD", "wS", "wCD", "wCS", "wDS", "wCDS")
_NS = "{http://www.w3.org/2000/svg}"


def _modular_fields(root: ElementTree.Element) -> dict:
    """Protein label plus one label per PTM shape, found by the shape named in its text."""
    fields = {"protein": "text667-3"}
    for element in root.iter(f"{_NS}text"):
        text = "".join(element.itertext()).strip().lower()
        for shape, keys in (("circle", ("circle",)), ("diamond", ("diamond",)), ("square", ("square", "sqaure"))):
            if text.endswith("ptm") and any(key in text for key in keys):
                fields[f"{shape}_PTM"] = element.get("id")
    return fields


def _template_entry(stem: str, title: str, fields: dict, svg: str, **extra) -> dict:
    root = ElementTree.fromstring(svg)
    if root.tag != f"{_NS}svg":
        raise ValueError(f"Not an SVG legend template: {stem}")
    ids = {element.get("id") for element in root.iter()}
    missing = (set(fields.values()) | set(extra.get("parts", {}).values())) - ids
    if missing:
        raise ValueError(f"Missing editable text or parts in {stem}: {sorted(missing)}")
    return {"id": stem, "title": title, "fields": fields, "svg": svg, **extra}


def legend_template_catalog() -> list[dict]:
    """Return the trusted local templates and the IDs of their editable text."""
    result = []
    for stem, title, fields in TEMPLATES:
        svg = (TEMPLATE_DIR / f"{stem}.svg").read_text(encoding="utf-8")
        result.append(_template_entry(stem, title, fields, svg))
    for prefix, title in _MODULAR_STYLES:
        for shape_set in _MODULAR_SETS:
            stem = f"{prefix}_{shape_set}_sticker_template"
            svg = (TEMPLATE_DIR / MODULAR_DIR / f"{stem}.svg").read_text(encoding="utf-8")
            shapes = [_SHAPE_CODES[code] for code in shape_set[1:]]
            fields = _modular_fields(ElementTree.fromstring(svg))
            if set(fields) != {"protein", *(f"{shape}_PTM" for shape in shapes)}:
                raise ValueError(f"PTM labels in {stem} do not match its shapes: {sorted(fields)}")
            # Field order: protein, then the PTM shapes in circle, diamond, square order.
            fields = {key: fields[key] for key in ["protein", *(f"{shape}_PTM" for shape in shapes)]}
            result.append(_template_entry(stem, title, fields, svg, ptmShapes=shapes, parts=dict(MODULAR_PARTS)))
    return result


def ptm_names_by_shape(datasets) -> dict[str, str]:
    """Suggest a type label only when a shape represents one PTM type."""
    grouped: dict[str, set[str]] = {}
    for dataset in datasets or ():
        if not isinstance(dataset, dict):
            continue
        shape = str(dataset.get("shape") or "circle").strip().lower()
        kind = str(dataset.get("modification_type") or dataset.get("type") or "").strip()
        if shape in {"circle", "square", "diamond"} and kind:
            grouped.setdefault(shape, set()).add(kind.title())
    return {shape: next(iter(kinds)) for shape, kinds in grouped.items() if len(kinds) == 1}


def ptm_legend_context(datasets) -> dict:
    """Expose actual PTM shapes and comparison headers to the legend picker."""
    shapes: set[str] = set()
    comparisons = []
    seen_counts: set[int] = set()
    for dataset in datasets or ():
        if not isinstance(dataset, dict):
            continue
        shape = str(dataset.get("shape") or "circle").strip().lower()
        if shape in {"circle", "square", "diamond"}:
            shapes.add(shape)
        raw_headers = dataset.get("main_columns") or [
            header for header in dataset.get("headers") or ()
            if str(header).lower().startswith("c:")
        ]
        headers = [str(value[-1] if isinstance(value, (list, tuple)) else value).strip()
                   for value in raw_headers]
        headers = [header for header in headers if header]
        if len(headers) in {2, 3, 4} and len(headers) not in seen_counts:
            comparisons.append({"headers": headers, "source": "PTM"})
            seen_counts.add(len(headers))
    return {"shapes": sorted(shapes), "comparisons": comparisons}


def significance_legend_text(settings: dict) -> str:
    if settings.get("significance_source", "p_q") != "p_q":
        return "Significance flag is true"
    try:
        threshold = float(settings.get("significance_threshold", 0.05))
    except (TypeError, ValueError):
        threshold = 0.05
    label = f"Adjusted p-value ≤{threshold:g}"
    if settings.get("significance_fold_cutoff_enabled"):
        try:
            cutoff = float(settings.get("significance_fold_cutoff", 1))
        except (TypeError, ValueError):
            cutoff = 1
        label += f" and absolute FC ≥{cutoff:g}"
    return label
