import csv
import io
import threading
from array import array
from bisect import bisect_right
import os
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import requests
from PIL import Image
from MapKinase_WebApp.a1_base_api import BasePathwayAPI
from MapKinase_WebApp.d3_entrez_to_uniprot import entrez_to_uniprot, ensembl_to_uniprot

def _normalize_species_folder(species: str) -> str:
    cleaned = re.sub(r"[^a-z0-9]+", "_", (species or "").strip().lower())
    return cleaned.strip("_") or "unknown"


def _wiki_edge_keyword(arrow_head: str) -> str:
    """Readable name of a GPML ArrowHead for the pathway edge-type legend sticker."""
    head = str(arrow_head or "").strip()
    lowered = head.lower()
    if lowered in {"", "arrow", "line"}:
        return "Interaction"  # plain GPML arrows and interactions without an arrowhead
    if lowered in {"tbar", "mim-inhibition"}:
        return "Inhibition"
    if lowered == "mim-transcription-translation":
        return "Transcription/translation"
    name = re.sub(r"^mim-", "", head, flags=re.IGNORECASE).replace("-", " ").replace("_", " ").strip()
    return name[:1].upper() + name[1:].lower() if name else "Interaction"


def _extract_species_from_gpml(gpml_content: str) -> str:
    try:
        root = ET.fromstring(gpml_content)
        for key in ("Organism", "organism", "Species", "species"):
            value = root.attrib.get(key)
            if value:
                return value.strip()
    except Exception:
        return ""
    return ""

_ID_MAPPING_CACHE: dict[str, dict | None] = {}
_ID_MAPPING_LOCK = threading.Lock()
_PYWIKIPATHWAYS_CLIENT: tuple | None = None


def _resolve_id_mapping_table(species_code: str) -> Path | None:
    if not species_code:
        return None
    targets = {
        f"{species_code.lower()}_id_mapping_table.txt",
        f"{species_code.lower()}_mapping_table.txt",
    }
    base_dir = Path(__file__).resolve().parent
    ann_dirs = [base_dir / "annotation_files"]
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        ann_dirs.extend([
            Path(sys._MEIPASS) / "MapKinase_WebApp" / "annotation_files",
            Path(sys._MEIPASS) / "annotation_files",
        ])
    for ann_dir in ann_dirs:
        if not ann_dir.exists():
            continue
        for path in ann_dir.iterdir():
            if path.is_file() and path.name.lower() in targets:
                return path
    return None


class _MappingColumn:
    """One mapping-table column, stored compactly as a single string.

    Cells are kept in row order (blank for empty or "na" cells), separated by
    newlines, with ``offsets[i]`` marking where row ``i`` starts. Storing 83k
    rows x 34 columns as per-row dicts took ~160 MB; this takes ~1/5 of that.
    """

    _SEPARATOR = "\n"

    def __init__(self) -> None:
        self._parts: list[str] | None = []
        self.text = ""
        self.offsets = array("q")
        self._length = 0

    def append(self, cell: str) -> None:
        self.offsets.append(self._length)
        self._parts.append(cell)
        self._length += len(cell) + 1

    def finish(self) -> None:
        self.offsets.append(self._length)
        self.text = self._SEPARATOR.join(self._parts) + self._SEPARATOR
        self._parts = None

    def cell(self, row: int) -> str:
        return self.text[self.offsets[row]:self.offsets[row + 1] - 1]

    def __len__(self) -> int:
        return len(self.offsets) - 1

    def first_row_matching(self, pattern: "re.Pattern[str]", xid: str) -> int | None:
        """Index of the first row whose cell contains ``pattern``, as a scan of the cells in order would find."""
        if self._SEPARATOR in xid:
            for row in range(len(self)):
                cell = self.cell(row)
                if cell and pattern.search(cell):
                    return row
            return None
        found = pattern.search(self.text)
        return None if found is None else bisect_right(self.offsets, found.start()) - 1


class _LazyColumnIndex:
    """Exact-token lookup per column (token -> UniProt), built the first time a column is used."""

    def __init__(self, mapping: dict) -> None:
        self._mapping = mapping
        self._built: dict[str, dict[str, str]] = {}
        self._lock = threading.Lock()

    def get(self, col_key: str, default=None):
        col_name = self._mapping["columns"].get(col_key)
        if not col_name:
            return default
        with self._lock:
            if col_key not in self._built:
                index: dict[str, str] = {}
                if col_name != self._mapping["uniprot_col"]:
                    column = self._mapping["cells"][col_name]
                    for row, uni in enumerate(self._mapping["unis"]):
                        cell = column.cell(row)
                        if not cell:
                            continue
                        for token in re.split(r"[;,\s]+", cell):
                            tok = token.strip()
                            if tok and tok.lower() != "na":
                                index.setdefault(tok, uni)
                self._built[col_key] = index
            return self._built[col_key]


def _load_id_mapping_table(species_code: str) -> dict | None:
    key = (species_code or "").strip().lower()
    if not key:
        return None
    with _ID_MAPPING_LOCK:
        if key in _ID_MAPPING_CACHE:
            return _ID_MAPPING_CACHE[key]
        _ID_MAPPING_CACHE[key] = mapping = _read_id_mapping_table(key)
        return mapping


def _read_id_mapping_table(key: str) -> dict | None:
    path = _resolve_id_mapping_table(key)
    if path is None:
        return None
    try:
        with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            raw_fieldnames = next(reader, [])
            cleaned_fieldnames = [
                f.lstrip("\ufeff").strip() if isinstance(f, str) else "" for f in raw_fieldnames
            ]
            fieldnames = [f for f in cleaned_fieldnames if f]
            if not fieldnames:
                return None

            def _normalize_col(name: str) -> str:
                lowered = (name or "").strip().lower()
                lowered = re.sub(r"[^a-z0-9]+", " ", lowered).strip()
                return lowered

            uniprot_col = next((col for col in fieldnames if "uniprot" in col.lower()), fieldnames[0])
            columns = {_normalize_col(col): col for col in fieldnames}
            # A repeated column name keeps its last value in the row, as a dict of the row would.
            last_position = {name: idx for idx, name in enumerate(cleaned_fieldnames) if name}
            uniprot_position = last_position[uniprot_col]
            cells = {name: _MappingColumn() for name in set(columns.values())}
            unis: list[str] = []

            for raw_row in reader:
                if not isinstance(raw_row, list):
                    continue
                uni = (raw_row[uniprot_position] if uniprot_position < len(raw_row) else "").strip()
                # Some mapping tables repeat a header-like row at the top; ignore it.
                if not uni or uni.lower() in {"na", "uniprotid", "uniprot_id"}:
                    continue
                unis.append(uni)
                for name, column in cells.items():
                    position = last_position[name]
                    cell = (raw_row[position] if position < len(raw_row) else "").strip()
                    column.append("" if cell.lower() == "na" else cell)
            for column in cells.values():
                column.finish()

            # GPML database aliases (for example "entrez") need no entries: lookups only use
            # keys that are real column names.
            mapping = {
                "path": path,
                "uniprot_col": uniprot_col,
                "columns": columns,
                "unis": unis,
                "cells": cells,
            }
            mapping["index"] = _LazyColumnIndex(mapping)
            print(f"Loaded ID mapping table: {path.name} ({len(unis)} rows)")
            return mapping
    except Exception as exc:
        print(f"Warning: failed to load ID mapping table '{path}': {exc}")
    return None


def _lookup_uniprot_from_table(mapping: dict, db: str, xid: str) -> str | None:
    if not mapping or not db or not xid:
        return None
    db_key = re.sub(r"[^a-z0-9]+", " ", db.strip().lower()).strip()
    xid_clean = xid.strip()
    if "uniprot" in db_key:
        return xid_clean or None
    columns = mapping.get("columns") or {}
    candidate_keys = [db_key]
    if db_key == "ensembl" and xid_clean:
        xid_upper = xid_clean.upper()
        if xid_upper.startswith("ENST"):
            candidate_keys.insert(0, "ensembl transcript")
        elif xid_upper.startswith("ENSP"):
            candidate_keys.insert(0, "ensembl protein")
        elif xid_upper.startswith("ENSG"):
            candidate_keys.insert(0, "ensembl gene")
    for key in candidate_keys:
        col = columns.get(key)
        if not col:
            continue
        index = mapping["index"].get(key, {})
        if xid_clean in index:
            return index[xid_clean]
        try:
            pattern = re.compile(rf"(?<!\w){re.escape(xid_clean)}(?!\w)")
        except re.error:
            return None
        row = mapping["cells"][col].first_row_matching(pattern, xid_clean)
        if row is not None:
            return mapping["unis"][row]
    return None


def _get_pywikipathways_client():
    global _PYWIKIPATHWAYS_CLIENT
    if _PYWIKIPATHWAYS_CLIENT is not None:
        return _PYWIKIPATHWAYS_CLIENT
    from pywikipathways import get_pathway, get_pathway_info
    _PYWIKIPATHWAYS_CLIENT = (get_pathway, get_pathway_info)
    return _PYWIKIPATHWAYS_CLIENT


def _find_cached_wikipathways_file(pathway_id: str, suffix: str, species_hint: str | None = None) -> Path | None:
    base_dir = Path(__file__).resolve().parent.parent / "stored_pathways" / "wikipathways"
    ext = suffix if str(suffix or "").startswith(".") else f".{suffix}"
    if species_hint:
        species_folder = _normalize_species_folder(str(species_hint))
        candidate = base_dir / species_folder / f"{pathway_id}{ext}"
        if candidate.exists():
            return candidate
    if not base_dir.exists():
        return None
    for cached in base_dir.rglob(f"{pathway_id}{ext}"):
        return cached
    return None


class WikiPathwaysAPI(BasePathwayAPI):
    def __init__(self):
        self.species_code: str | None = None

    def download_pathway_data(self, pathway_id, species_hint=None):
        base_dir = Path(__file__).resolve().parent.parent / "stored_pathways" / "wikipathways"
        cached = _find_cached_wikipathways_file(pathway_id, ".gpml", species_hint=species_hint)
        if cached is not None:
            print(f"Using cached file: {cached}")
            return str(cached)
        candidates = [
            os.path.join(os.getcwd(), f"{pathway_id}.gpml"),
            os.path.join(os.path.dirname(os.getcwd()), f"{pathway_id}.gpml"),
        ]
        fallback_local = None
        for local_file in candidates:
            if os.path.exists(local_file):
                print(f"Using local file: {local_file}")
                fallback_local = local_file
                return local_file
        try:
            get_pathway, get_pathway_info = _get_pywikipathways_client()
            print(f"Fetching pathway {pathway_id} using pywikipathways")
            gpml_content = get_pathway(pathway_id)
            species_label = _extract_species_from_gpml(gpml_content)
            if not species_label:
                species_label = str(species_hint or "").strip()
            if not species_label:
                try:
                    info = get_pathway_info(pathway_id)
                    if isinstance(info, dict):
                        species_label = str(info.get("species") or info.get("organism") or "").strip()
                except Exception:
                    species_label = ""
            species_folder = _normalize_species_folder(species_label)
            target_dir = base_dir / species_folder
            target_dir.mkdir(parents=True, exist_ok=True)
            file_path = target_dir / f"{pathway_id}.gpml"
            with file_path.open("w", encoding="utf-8") as f:
                f.write(gpml_content)
            print(f"Successfully downloaded {file_path}")
            return str(file_path)
        except Exception as e:
            print(f"Error downloading {pathway_id} with pywikipathways: {e}")
            try:
                print(f"Fetching pathway info for debugging: {pathway_id}")
                info = get_pathway_info(pathway_id)
                print(f"Pathway info: {info}")
            except Exception as info_e:
                print(f"Failed to get pathway info: {info_e}")
            if fallback_local and os.path.exists(fallback_local):
                print(f"Falling back to local file: {fallback_local}")
                return fallback_local
            raise Exception(f"Failed to download pathway {pathway_id} from WikiPathways")

    def download_pathway_image(self, pathway_id):
        cached = _find_cached_wikipathways_file(pathway_id, ".png")
        if cached is not None:
            try:
                image = Image.open(cached)
                image.load()
                print(f"Using cached image: {cached}")
                return image
            except Exception as exc:
                print(f"Error loading cached image for {pathway_id}: {exc}")
        try:
            url = f"https://www.wikipathways.org/wpi/wpi.php?action=downloadFile&type=png&pwTitle=Pathway:{pathway_id}"
            response = requests.get(url)
            response.raise_for_status()
            return Image.open(io.BytesIO(response.content))
        except requests.exceptions.RequestException as e:
            print(f"Error downloading image for {pathway_id}: {e}")
            return None

    def find_cached_pathway_svg(self, pathway_id):
        """Return a local vector background when the synced asset includes one."""
        return _find_cached_wikipathways_file(pathway_id, ".svg")

    def parse_pathway(self, file_path):
        try:
            tree = ET.parse(file_path)
            root = tree.getroot()
            ns = {'gpml': 'http://pathvisio.org/GPML/2013a'}
            print("Top-level tags in GPML:", [elem.tag for elem in root])

            entries = []
            groups = []
            arrows = []
            entrez_ids: set[str] = set()
            ensembl_ids: set[str] = set()

            def _normalize_color(val: str, default: str = "#000000") -> str:
                if not val:
                    return default
                v = val.strip()
                if not v.startswith("#") and len(v) in {6, 8}:
                    v = f"#{v}"
                return v

            def set_uniprot_identifier(entry, accession):
                entry.setdefault("xref", {})["UniProt"] = accession
                entry["uniprot_id"] = accession
                entry.setdefault("label", entry.get("name", ""))
                entry.setdefault("backup_label", entry.get("name", ""))
                entry["name"] = accession
                entry["first_name"] = entry.get("backup_label") or entry.get("label") or entry.get("first_name") or accession

            # Parse DataNode elements
            datanodes = root.findall(f".//gpml:DataNode", namespaces=ns)
            print(f"Found {len(datanodes)} DataNode elements")
            for datanode in datanodes:
                graph_id = datanode.get("GraphId", "Unknown")
                print(f"Processing DataNode with GraphId: {graph_id}")

                graphics = datanode.find(f"gpml:Graphics", namespaces=ns)
                if graphics is None:
                    print(f"Warning: DataNode {graph_id} is missing Graphics element, skipping")
                    continue

                center_x = graphics.get("CenterX", 0)
                center_y = graphics.get("CenterY", 0)
                width = graphics.get("Width", 0)
                height = graphics.get("Height", 0)

                if not all([center_x, center_y, width, height]):
                    print(f"Warning: DataNode {graph_id} is missing required Graphics attributes, skipping")
                    continue

                node_type = datanode.get("Type", "GeneProduct").lower()
                if node_type in ["geneproduct", "protein", "molecule"]:
                    entry_type = 'prot_box'
                elif node_type == "pathway":
                    entry_type = 'map'  # treat pathway nodes as text boxes with outline
                elif node_type == "metabolite":
                    entry_type = 'compound'
                else:
                    entry_type = node_type

                text_label = datanode.get("TextLabel", "").strip()
                graphics_type = graphics.get("ShapeType") or graphics.get("Shape") or ""
                fg_color_norm = _normalize_color(graphics.get("Color", "#000000"), "#000000")
                entry = {
                    "id": graph_id,
                    "name": text_label,
                    "type": entry_type,
                    "backup_label": text_label,
                    "x": float(center_x) - float(width) / 2,
                    "y": float(center_y) - float(height) / 2,
                    "width": float(width),
                    "height": float(height),
                    "first_name": text_label.split(",")[0].strip() if text_label else "",
                    "fgcolor": fg_color_norm,
                    "bgcolor": _normalize_color(graphics.get("FillColor", "#FFFFFF"), "#FFFFFF"),
                    "group_ref": datanode.get("GroupRef"),
                    "graphics_type": graphics_type,
                    "border_color": fg_color_norm if entry_type == 'map' else None,
                    "border_width": 1 if entry_type == 'map' else None,
                    "xref": {}
                }
                # Apply manual offset for metabolites to better align downstream
                if entry_type == 'compound':
                    entry['compound_graphics'] = {
                        'shape': graphics_type.lower(), 'label': text_label,
                        'label_size': graphics.get('FontSize'), 'label_font': graphics.get('FontName'),
                        'center_x': float(center_x), 'center_y': float(center_y),
                    }
                    entry["x"] -= 15
                    entry["y"] -= 10

                # Add Xref information
                xref = datanode.find(f"gpml:Xref", namespaces=ns)
                if xref is not None:
                    db = xref.get("Database", "")
                    xid = xref.get("ID", "")
                    if db.lower() == "entrez gene" and xid:
                        entrez_ids.add(xid)
                    if db.lower() == "ensembl" and xid:
                        ensembl_ids.add(xid)
                    entry["xref"] = {
                        "Database": db,
                        "ID": xid
                    }
                    if "uniprot" in db.lower() and xid.strip():
                        set_uniprot_identifier(entry, xid.strip())

                entries.append(entry)
                print(f"Parsed DataNode {graph_id}: {entry}")

            # Parse Group elements
            group_elements = root.findall(f".//gpml:Group", namespaces=ns)
            print(f"Found {len(group_elements)} Group elements")
            for group in group_elements:
                group_id = group.get("GraphId", "")
                if not group_id:
                    print("Warning: Group element missing GraphId, skipping")
                    continue

                graphics = group.find(f"gpml:Graphics", namespaces=ns)
                if graphics is None:
                    print(f"Warning: Group {group_id} is missing Graphics element, skipping")
                    continue

                group_data = {
                    "id": group_id,
                    "type": "group",
                    "x": float(graphics.get("CenterX", 0)) - float(graphics.get("Width", 0)) / 2,
                    "y": float(graphics.get("CenterY", 0)) - float(graphics.get("Height", 0)) / 2,
                    "width": float(graphics.get("Width", 0)),
                    "height": float(graphics.get("Height", 0)),
                    "fgcolor": graphics.get("Color", "#000000"),
                    "bgcolor": graphics.get("FillColor", "#FFFFFF"),
                    "components": []
                }
                groups.append(group_data)
                print(f"Added group {group_id}")

            # Link DataNodes to Groups via GroupRef
            for entry in entries:
                group_ref = entry.get("group_ref")
                if group_ref:
                    for group in groups:
                        if group["id"] == group_ref:
                            group["components"].append(entry["id"])
                            print(f"Linked DataNode {entry['id']} to group {group_ref}")

            # Parse Interaction elements for arrows
            interactions = root.findall(f".//gpml:Interaction", namespaces=ns)
            print(f"Found {len(interactions)} Interaction elements")
            # Precompute bounding boxes of existing entries to help with elbow routing
            rects = []
            for e in entries:
                try:
                    rects.append({
                        "x1": float(e.get("x", 0)),
                        "y1": float(e.get("y", 0)),
                        "x2": float(e.get("x", 0)) + float(e.get("width", 0)),
                        "y2": float(e.get("y", 0)) + float(e.get("height", 0)),
                    })
                except Exception:
                    continue

            def _segment_intersects_rect(p1, p2, rect):
                """Simple AABB vs segment intersection check."""
                x1, y1 = p1
                x2, y2 = p2
                rx1, ry1, rx2, ry2 = rect["x1"], rect["y1"], rect["x2"], rect["y2"]
                # quick reject if both points on one side
                if max(x1, x2) < rx1 or min(x1, x2) > rx2 or max(y1, y2) < ry1 or min(y1, y2) > ry2:
                    return False
                # Check if either endpoint inside
                if rx1 <= x1 <= rx2 and ry1 <= y1 <= ry2:
                    return True
                if rx1 <= x2 <= rx2 and ry1 <= y2 <= ry2:
                    return True
                # Check intersection with rect edges
                def _intersects(p1, p2, p3, p4):
                    def ccw(a, b, c):
                        return (c[1]-a[1])*(b[0]-a[0]) > (b[1]-a[1])*(c[0]-a[0])
                    return (ccw(p1, p3, p4) != ccw(p2, p3, p4)) and (ccw(p1, p2, p3) != ccw(p1, p2, p4))
                corners = [(rx1, ry1), (rx2, ry1), (rx2, ry2), (rx1, ry2)]
                edges = [ (corners[i], corners[(i+1)%4]) for i in range(4) ]
                for e1, e2 in edges:
                    if _intersects(p1, p2, e1, e2):
                        return True
                return False

            for interaction in interactions:
                graphics = interaction.find(f"gpml:Graphics", namespaces=ns)
                if graphics is not None:
                    points = graphics.findall(f"gpml:Point", namespaces=ns)
                    if len(points) >= 2:
                        connector_type = (graphics.get("ConnectorType", "") if graphics is not None else "").lower()
                        line_style_attr = (graphics.get("LineStyle", "") if graphics is not None else "").lower()

                        def _build_arrow(p_start, p_end, force_line=None):
                            try:
                                x1 = float(p_start.get("X", "0"))
                                y1 = float(p_start.get("Y", "0"))
                                x2 = float(p_end.get("X", "0"))
                                y2 = float(p_end.get("Y", "0"))
                            except Exception:
                                x1 = y1 = x2 = y2 = None
                            arrow_head = p_end.get("ArrowHead", "") or p_start.get("ArrowHead", "")
                            line_style = force_line or "arrow"
                            if not force_line and arrow_head.lower() in {"tbar", "mim-inhibition"}:
                                line_style = "inhibition"
                            elif not force_line and arrow_head.lower() == "mim-catalysis":
                                # MIM catalysis: a line ending in an open circle.
                                line_style = "circle"
                            elif not force_line and arrow_head.lower() == "mim-binding":
                                line_style = "binding"  # notched arrowhead
                            elif not force_line and arrow_head.lower() == "mim-cleavage":
                                line_style = "cleavage"  # tick-and-slash cut mark
                            arrow = {
                                "entry1": p_start.get("GraphRef"),
                                "entry2": p_end.get("GraphRef"),
                                "type": interaction.get("Type", "interaction"),
                                "line": line_style,
                                "x1": x1,
                                "y1": y1,
                                "x2": x2,
                                "y2": y2,
                                "connector_type": connector_type,
                                "control_points": [],
                                # GPML arrowhead name for the edge-type legend sticker; the plain
                                # line half of an elbow connector is not an interaction of its own.
                                "keyword": "" if force_line else _wiki_edge_keyword(arrow_head),
                            }
                            if line_style_attr == "broken":
                                if arrow["line"] == "arrow":
                                    arrow["line"] = "dashed_arrow"
                                elif arrow["line"] == "inhibition":
                                    arrow["line"] = "dashed_inhibition"
                                elif arrow["line"] in {"circle", "binding", "cleavage"}:
                                    arrow["line"] = "dashed_" + arrow["line"]
                                else:
                                    arrow["line"] = "dashed_line"
                            return arrow

                        if connector_type == "elbow":
                            if len(points) >= 3:
                                # Use provided three points: first->middle, middle->end
                                arrow_on_start = (points[0].get("ArrowHead", "") or "").lower() in {"tbar", "mim-inhibition", "arrow", "mim-catalysis", "mim-binding", "mim-cleavage"}
                                if arrow_on_start:
                                    arrow_seg = _build_arrow(points[0], points[1])
                                    line_seg = _build_arrow(points[1], points[2], force_line="line")
                                else:
                                    line_seg = _build_arrow(points[0], points[1], force_line="line")
                                    arrow_seg = _build_arrow(points[1], points[2])
                                for seg in (line_seg, arrow_seg):
                                    seg["connector_type"] = "elbow"
                                    arrows.append(seg)
                                    print(f"Added arrow (elbow): {seg}")
                            else:
                                # Only two points: fabricate an elbow bend that minimally intersects existing boxes
                                p_start, p_end = points[0], points[1]
                                try:
                                    x1 = float(p_start.get("X", "0")); y1 = float(p_start.get("Y", "0"))
                                    x2 = float(p_end.get("X", "0")); y2 = float(p_end.get("Y", "0"))
                                except Exception:
                                    continue
                                bend_candidates = [ (x2, y1), (x1, y2) ]  # |_ or _|
                                def overlap_score(cp):
                                    score = 0
                                    for rect in rects:
                                        if _segment_intersects_rect((x1,y1), cp, rect):
                                            score += 1
                                        if _segment_intersects_rect(cp, (x2,y2), rect):
                                            score += 1
                                    return score
                                scores = [overlap_score(cp) for cp in bend_candidates]
                                best_cp = bend_candidates[scores.index(min(scores))]
                                # First segment: line; second: arrow
                                mid_point = ET.Element("Point", {"X": str(best_cp[0]), "Y": str(best_cp[1])})
                                line_seg = _build_arrow(p_start, mid_point, force_line="line")
                                arrow_seg = _build_arrow(mid_point, p_end)
                                for seg in (line_seg, arrow_seg):
                                    seg["connector_type"] = "elbow"
                                    arrows.append(seg)
                                    print(f"Added arrow (elbow fabricated): {seg}")
                        else:
                            start_point = points[0]
                            end_point = points[-1]
                            control_points = []
                            # Use middle point as control for curved connectors
                            if connector_type == "curved" and len(points) >= 3:
                                mid = points[1]
                                try:
                                    cx = float(mid.get("X", "0"))
                                    cy = float(mid.get("Y", "0"))
                                    control_points.append({"x": cx, "y": cy})
                                except Exception:
                                    control_points = []
                            arrow = _build_arrow(start_point, end_point)
                            arrow["control_points"] = control_points
                            arrows.append(arrow)
                            print(f"Added arrow: {arrow}")

            def _label_to_entry(label_elem):
                text_label = (label_elem.get("TextLabel") or "").strip()
                graph_id = label_elem.get("GraphId", "") or text_label or ""
                g = label_elem.find(f"gpml:Graphics", namespaces=ns) or label_elem.find(".//{*}Graphics")
                if g is None:
                    return None
                cx = g.get("CenterX", 0)
                cy = g.get("CenterY", 0)
                width = g.get("Width", 0)
                height = g.get("Height", 0)
                if not all([cx, cy, width, height]):
                    return None
                try:
                    font_size_raw = g.get("FontSize")
                    font_size = float(font_size_raw) if font_size_raw is not None else None
                    font_weight = g.get("FontWeight", "").lower()
                    font_style = g.get("FontStyle", "").lower()
                    h_align = (g.get("Align") or "").lower()  # left/center/right
                    v_align = (g.get("Valign") or g.get("VAlign") or "").lower()  # top/middle/bottom
                    text_style = {}
                    if font_size:
                        text_style["fontSize"] = font_size
                    if font_weight == "bold":
                        text_style["bold"] = True
                    if font_style == "italic":
                        text_style["italic"] = True
                    if h_align in {"left", "center", "right"}:
                        text_style["align"] = h_align
                    if v_align in {"top", "middle", "bottom", "center"}:
                        text_style["vertical"] = "center" if v_align == "middle" else v_align

                    return {
                        "id": graph_id,
                        "name": text_label,
                        "first_name": text_label.split(",")[0].strip() if text_label else "",
                        "type": "map",  # handled as text box downstream
                        "graphics_type": g.get("Shape", "label"),
                        "x": float(cx) - float(width) / 2,
                        "y": float(cy) - float(height) / 2,
                        "width": float(width),
                        "height": float(height),
                        "fgcolor": _normalize_color(g.get("Color", "#000000"), "#000000"),
                        "bgcolor": _normalize_color(g.get("FillColor", "#FFFFFF"), "#FFFFFF"),
                        "text_style": text_style,
                    }
                except Exception:
                    return None

            # Parse Label elements into text entries (namespace-aware + namespace-agnostic fallback)
            label_elements = list(root.findall(f".//gpml:Label", namespaces=ns))
            if not label_elements:
                label_elements = list(root.findall(".//{*}Label"))
            print(f"Found {len(label_elements)} Label elements")
            for label in label_elements:
                entry = _label_to_entry(label)
                if entry:
                    entries.append(entry)

            # Parse Shape elements into shape/text-box entries
            shape_elements = list(root.findall(f".//gpml:Shape", namespaces=ns))
            if not shape_elements:
                shape_elements = list(root.findall(".//{*}Shape"))
            print(f"Found {len(shape_elements)} Shape elements")
            for shape in shape_elements:
                graph_id = shape.get("GraphId", "") or ""
                text_label = (shape.get("TextLabel") or "").strip()
                g = shape.find(f"gpml:Graphics", namespaces=ns) or shape.find(".//{*}Graphics")
                if g is None:
                    continue
                cx = g.get("CenterX", 0)
                cy = g.get("CenterY", 0)
                width = g.get("Width", 0)
                height = g.get("Height", 0)
                if not all([cx, cy, width, height]):
                    continue
                shape_type_raw = g.get("ShapeType") or g.get("Shape") or ""
                shape_type = shape_type_raw.lower()
                if shape_type == "roundedrectangle":
                    shape_type = "rounded"
                elif shape_type == "circle":
                    shape_type = "circle"
                elif shape_type == "rectangle":
                    shape_type = "rect"
                fgcolor = _normalize_color(g.get("Color", "#000000"), "#000000")
                bgcolor = _normalize_color(g.get("FillColor", "#FFFFFF"), "#FFFFFF")
                font_size_raw = g.get("FontSize")
                font_size = float(font_size_raw) if font_size_raw is not None else None
                font_weight = (g.get("FontWeight") or "").lower()
                font_style = (g.get("FontStyle") or "").lower()
                h_align = (g.get("Align") or "").lower()  # left/center/right
                v_align = (g.get("Valign") or g.get("VAlign") or "").lower()  # top/middle/bottom
                text_style = {}
                if font_size:
                    text_style["fontSize"] = font_size
                if font_weight == "bold":
                    text_style["bold"] = True
                if font_style == "italic":
                    text_style["italic"] = True
                if h_align in {"left", "center", "right"}:
                    text_style["align"] = h_align
                if v_align in {"top", "middle", "bottom", "center"}:
                    text_style["vertical"] = "center" if v_align == "middle" else v_align
                border_width = None
                try:
                    lw = g.get("LineThickness")
                    if lw is not None:
                        border_width = float(lw)
                except Exception:
                    border_width = None
                entry = {
                    "id": graph_id or text_label or "",
                    "name": text_label,
                    "first_name": text_label.split(",")[0].strip() if text_label else "",
                    "type": "map",  # render as text-box with shape
                    "graphics_type": shape_type_raw,
                    "shape_type": shape_type,
                    "x": float(cx) - float(width) / 2,
                    "y": float(cy) - float(height) / 2,
                    "width": float(width),
                    "height": float(height),
                    "fgcolor": fgcolor,
                    "bgcolor": bgcolor,
                    "border_color": fgcolor,
                    "border_width": border_width if border_width is not None else 1,
                    "text_style": text_style,
                    "link": "",
                }
                entries.append(entry)
                # If shape has ANY Attribute with Value="Double", add a duplicate shape slightly larger (width/height +10)
                attrs = list(shape.findall(f"gpml:Attribute", namespaces=ns)) or list(shape.findall(".//{*}Attribute"))
                is_cell_bg = any((attr.get("Value") or "").lower() == "cell" and "cellularcomponentproperty" in (attr.get("Key") or "").lower() for attr in attrs)
                has_double = any((attr.get("Value") or "").lower() == "double" for attr in attrs)
                if has_double:
                    dup = dict(entry)
                    dup["id"] = f"{entry['id']}_double" if entry.get("id") else f"{graph_id}_double"
                    dup["width"] = entry["width"] + 10
                    dup["height"] = entry["height"] + 10
                    dup["x"] = entry["x"] - 5
                    dup["y"] = entry["y"] - 5
                    dup["is_background"] = is_cell_bg
                    entries.append(dup)
                entry["is_background"] = is_cell_bg

            # Fallback scan if nothing was added (handles unexpected namespaces or casing)
            if not any(e.get("type") == "map" or e.get("graphics_type") in {"label", "roundrectangle"} for e in entries):
                for elem in root.iter():
                    if not (isinstance(elem.tag, str) and elem.tag.lower().endswith("label")):
                        continue
                    entry = _label_to_entry(elem)
                    if entry:
                        entries.append(entry)

            # Map IDs to UniProt using a local mapping table when available, otherwise fall back to UniProt API.
            mapping = None
            species_code = (getattr(self, "species_code", None) or "").strip()
            if species_code:
                mapping = _load_id_mapping_table(species_code)
            if mapping:
                try:
                    for entry in entries:
                        xref = entry.get("xref") or {}
                        db = str(xref.get("Database", "")).strip()
                        xid = str(xref.get("ID", "")).strip()
                        if not db or not xid:
                            continue
                        uni = _lookup_uniprot_from_table(mapping, db, xid)
                        if not uni:
                            continue
                        set_uniprot_identifier(entry, uni)
                except Exception as map_exc:
                    print(f"Warning: failed to map IDs via mapping table: {map_exc}")
            elif entrez_ids or ensembl_ids:
                id_to_uniprot: dict[str, str] = {}
                id_db_map: dict[str, str] = {}  # track which DB each id belongs to
                try:
                    for eid in sorted(entrez_ids):
                        try:
                            uni = entrez_to_uniprot(eid)
                            if uni:
                                id_to_uniprot[eid] = uni
                                id_db_map[eid] = "entrez gene"
                        except Exception as one_exc:
                            print(f"Entrez->UniProt lookup failed for {eid}: {one_exc}")
                    for ens in sorted(ensembl_ids):
                        try:
                            uni = ensembl_to_uniprot(ens)
                            if uni:
                                id_to_uniprot[ens] = uni
                                id_db_map[ens] = "ensembl"
                        except Exception as one_exc:
                            print(f"Ensembl->UniProt lookup failed for {ens}: {one_exc}")
                    if id_to_uniprot:
                        for entry in entries:
                            xref = entry.get("xref") or {}
                            db = str(xref.get("Database", "")).lower()
                            xid = str(xref.get("ID", "")).strip()
                            if xid and xid in id_to_uniprot and ((db == id_db_map.get(xid)) or (db in {"entrez gene", "ensembl"})):
                                uni = id_to_uniprot[xid]
                                set_uniprot_identifier(entry, uni)
                except Exception as map_exc:
                    print(f"Warning: failed to map IDs to UniProt: {map_exc}")

            print(f"Parsed {len(entries)} entries, {len(groups)} groups, and {len(arrows)} arrows")
            return entries, groups, arrows

        except ET.ParseError as e:
            print(f"XML Parse Error for pathway file {file_path}: {e}")
            return [], [], []
        except Exception as e:
            print(f"Error parsing pathway file {file_path}: {e}")
            return [], [], []
