import atexit
import ast
import base64
import copy
import io
import json
import logging
import os
import re
import threading
import tempfile
import time
import sys
import csv
import asyncio
import html
import hashlib
import functools
import math
import xml.etree.ElementTree as ET
from argparse import Namespace
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import pandas as pd
from PIL import Image

CURRENT_DIR = os.path.dirname(os.path.abspath(__file__))
PARENT_DIR = os.path.dirname(CURRENT_DIR)
if PARENT_DIR not in sys.path:
    sys.path.insert(0, PARENT_DIR)

from shiny import App, reactive, render, ui

from MapKinase_WebApp.m4_json import (
    DEFAULT_DATA, DEFAULT_SETTINGS, classify_phosphosite_function,
    get_default_json, _resolve_symbol_icon,
)
from MapKinase_WebApp.a1_factory import get_pathway_api
from MapKinase_WebApp.m2_protein_catalog import build_global_protein_catalog, ensure_global_protein_catalog
from MapKinase_WebApp.wikipathways_catalog import index_rows as wikipathways_index_rows
from MapKinase_WebApp.m1_file_processor import is_finite_measurement_value, validate_session_upload
from MapKinase_WebApp.mk_security_limits import (
    MAX_RUNS_PER_MINUTE,
    MAX_TOTAL_UPLOAD_SIZE_MB,
    MAX_UPLOAD_SIZE_MB,
    MIN_SECONDS_BETWEEN_RUNS,
    evaluate_run_throttle,
    log_run_guard_event,
    validate_total_upload_size_from_sizes,
)
from MapKinase_WebApp.mk_session_workspace import (
    SESSION_TMP_TTL_HOURS,
    cleanup_old_session_workspaces,
    cleanup_session_workspace,
    delete_session_upload,
    get_session_workspace,
    safe_session_path,
)
from MapKinase_WebApp.mk_input_mapping_server import INPUT_EXAMPLES, register_input_mapping
from MapKinase_WebApp.mk_help_page import build_help_page
from MapKinase_WebApp.mk_help_docx import build_help_docx
from MapKinase_WebApp.mk_comparison_dividers import comparison_divider_settings
from MapKinase_WebApp.enrichment.session import EnrichmentSession, cache_payload, cached_view
from MapKinase_WebApp.mk_species_filter import filter_dataset_rows, load_species_accessions
from MapKinase_WebApp.mk_runtime_env import env_truthy, is_production_mode, runtime_environment
from MapKinase_WebApp.d2_psp_regulatorysites import load_regulatory_sites
from MapKinase_WebApp.d2_psp_kinasesubstrates import load_kinase_substrate_map

# The PSP files have ~20 columns per row; the annotators read only these. Keeping just
# them (non-empty, repeated text stored once) cuts the cached tables from ~56 MB.
_PSP_REGULATORY_FIELDS = ("DOMAIN", "ON_FUNCTION", "ON_PROCESS", "ON_PROT_INTERACT", "ON_OTHER_INTERACT", "NOTES", "MOD_RSD")
_PSP_KINASE_FIELDS = ("KINASE", "KIN_ACC_ID", "IN_VIVO_RXN", "IN_VITRO_RXN")


_CATALOG_ROUTE_MAX_ITEMS = 200
_CATALOG_SEARCH_MAX_QUERY = 200
# Search results carry what the result list shows (label and colour), not the
# protein's PTMs or tooltips; the full record is fetched when a protein is added.
_CATALOG_SEARCH_OMIT = {"PTMs", "tooltip_html", "_mk_base_tooltip_html", "annotations"}
_DEFAULT_CATALOG_CACHE: Dict[Tuple[str, int], Dict[str, Any]] = {}


def _default_catalog_from_disk(path: str) -> Dict[str, Any]:
    if not path or not os.path.exists(path):
        return {}
    key = (path, os.stat(path).st_mtime_ns)
    if key not in _DEFAULT_CATALOG_CACHE:
        try:
            with open(path, "r", encoding="utf-8") as fh:
                catalog = json.load(fh).get("protein_catalog")
        except (OSError, ValueError, AttributeError):
            catalog = None
        _DEFAULT_CATALOG_CACHE.clear()
        _DEFAULT_CATALOG_CACHE[key] = catalog if isinstance(catalog, dict) else {}
    return _DEFAULT_CATALOG_CACHE[key]


def _catalog_search(catalog: Dict[str, Any], query: str, limit: int) -> Dict[str, Any]:
    """Match the viewer's search: a case-insensitive regex over 'UNIPROT|GENE'."""
    query = str(query or "").strip()
    if not query:
        return {"results": [], "error": None}
    if len(query) > _CATALOG_SEARCH_MAX_QUERY:
        return {"results": [], "error": "Search is too long."}
    try:
        pattern = re.compile(query, re.IGNORECASE)
    except re.error:
        return {"results": [], "error": "Invalid regex pattern."}
    results = []
    for uniprot, protein in catalog.items():
        protein = protein if isinstance(protein, dict) else {}
        gene = protein.get("gene_symbol") or protein.get("label") or protein.get("backup_label") or uniprot or "Unknown"
        if pattern.search(f"{uniprot}|{gene}"):
            record = {key: value for key, value in protein.items() if key not in _CATALOG_SEARCH_OMIT}
            results.append({"uniprot": uniprot, "geneSymbol": gene, "record": record})
            if len(results) >= limit:
                break
    return {"results": results, "error": None}


def _slim_psp_records(table, fields):
    def slim(record):
        if not isinstance(record, dict):
            return record
        return {field: sys.intern(value) if isinstance(value, str) else value
                for field in fields if (value := record.get(field)) not in (None, "")}
    return {key: [slim(item) for item in value] if isinstance(value, list) else slim(value)
            for key, value in (table or {}).items()}


from MapKinase_WebApp.mk_ptm_annotations import annotate_selected_ptm_dataset
from MapKinase_WebApp.mk_ptm_datasets import PTM_INPUT_SLOTS, combined_ptm_table, merge_protein_tables, ptm_engine_configs, ptm_only_protein_table, ptm_supplement_protein_table, unmeasured_protein_table
from MapKinase_WebApp.mk_custom_ptm_layout import sanitize_ptm_layout, layout_from_snapshot, apply_ranked_ptm_layout
from MapKinase_WebApp.mk_input_layouts import SIGNIFICANCE_HEADER, apply_layout_colors, significance_state
from MapKinase_WebApp.mk_label_color_rules import default_label_color_rules, normalize_label_color_rules
from MapKinase_WebApp.mk_label_color_rules_ui import label_color_rules_section
from MapKinase_WebApp.mk_appearance_settings import sanitize_appearance_settings as _sanitize_appearance_settings
from MapKinase_WebApp.mk_appearance_settings import APPEARANCE_CODE_MAX_CHARS, APPEARANCE_DEFAULTS, APPEARANCE_VIEWER_DEPENDENT
from MapKinase_WebApp.mk_appearance_settings import decode_appearance_code as _decode_appearance_code
from MapKinase_WebApp.mk_appearance_settings import encode_appearance_code as _encode_appearance_code
from MapKinase_WebApp.mk_appearance_settings import validate_appearance_settings_document as _validate_appearance_settings_document
from MapKinase_WebApp.mk_ptm_types import PTM_TYPES, normalize_ptm_type
from MapKinase_WebApp.mk_legend_templates import legend_template_catalog, ptm_names_by_shape, ptm_legend_context, significance_legend_text
from MapKinase_WebApp.d1_transfer_kegg_annotations import load_kegg_map, annotate_protein_with_kegg
from MapKinase_WebApp.m6_rank_pathways import (
    build_gene_to_uniprot_map,
    candidate_uniprots_for_node,
    build_protein_lookup,
    compute_single_protein_scores,
    load_kegg_index,
    normalize_uniprot,
    parse_weights,
    rank_all_pathways,
    resolve_node_scores,
)

from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg, _build_blank_canvas, edge_legend_entries
from MapKinase_WebApp.mk_selection_rules import PTM_ONLY_PROTEIN_COLUMN, PTM_ONLY_PROTEIN_STATUS, aligned_columns, comparison_headers, is_regulatory, maximum_change, parse_site_positions, site_priority, representative_columns
from MapKinase_WebApp.version import __version__ as MAPKINASE_VERSION
from MapKinase_WebApp.m7_cst_viewer import (
    CST_DEFAULT_PTM_ICON_SIZE,
    create_cst_pathway_viewer,
    cst_catalog_entry,
    cst_catalog_search,
    get_cst_pathway_catalog,
    load_cst_pathway_payload,
    load_cst_species_accessions,
    save_cst_overlay_state,
)



def _count_site_observations(site_rows: pd.DataFrame, key: str, mask: Optional[pd.Series] = None) -> int:
    """Count PTM rows as independent site observations, preserving legacy policy."""
    if site_rows is None or site_rows.empty or key not in site_rows.columns:
        return 0
    valid = site_rows[key].astype(str).str.strip() != ""
    if mask is not None:
        valid = valid & mask
    return int(valid.sum())


from MapKinase_WebApp.pathway_banlist import (
    filter_kegg_options_for_species,
    filter_wikipathways_options,
)

try:
    import uvicorn  # type: ignore
except ImportError:  # pragma: no cover - runtime guard
    uvicorn = None

try:
    import webview  # type: ignore
except ImportError:  # pragma: no cover - runtime guard
    webview = None

HOST = os.environ.get("M5_HOST", "127.0.0.1")
PORT = int(os.environ.get("M5_PORT", os.environ.get("PORT", 8004)))
STATUS_READY = "Ready"
DISPLAY_TYPE_CHOICES = sorted({
    "prot_box",
    "gene",
    "geneproduct",
    "compound",
    "group",
    "map",
    *DEFAULT_SETTINGS.get("display_types", [])
})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
INDEX_FILES_DIR = os.path.join(BASE_DIR, "index_files")
ANNOTATION_FILES_DIR = os.path.join(BASE_DIR, "annotation_files")


def _resolve_icons_dir() -> str:
    candidates = [os.path.join(BASE_DIR, "icons")]
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        candidates.extend([
            os.path.join(sys._MEIPASS, "MapKinase_WebApp", "icons"),
            os.path.join(sys._MEIPASS, "icons"),
        ])
    for path in candidates:
        if os.path.isdir(path):
            return path
    print(f"Warning: icons directory not found (searched: {candidates})")
    return candidates[0]


ICONS_DIR = _resolve_icons_dir()
# URL prefix -> folder for the app's static files (also used to embed Help screenshots in the Word copy).
STATIC_ASSET_DIRS = {
    "/layout-images": Path(CURRENT_DIR) / "icons" / "layout" / "layout_pngs",
    "/info-images": Path(CURRENT_DIR) / "icons" / "info",
    "/viewer-help-images": Path(ICONS_DIR) / "mk_viewersettings_screenshots",
    "/viewer-help-assets": Path(ICONS_DIR),
}


def _resolve_outline_font_file(filename: str) -> Optional[Path]:
    candidates: List[Path] = [
        Path(BASE_DIR) / "fonts" / filename,
        Path(BASE_DIR) / "icons" / "fonts" / filename,
    ]
    windir = Path(os.environ.get("WINDIR", r"C:\Windows"))
    candidates.append(windir / "Fonts" / filename)
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        candidates.extend([
            Path(sys._MEIPASS) / "MapKinase_WebApp" / "fonts" / filename,
            Path(sys._MEIPASS) / "fonts" / filename,
            Path(sys._MEIPASS) / "MapKinase_WebApp" / "icons" / "fonts" / filename,
            Path(sys._MEIPASS) / "icons" / "fonts" / filename,
        ])
    for path in candidates:
        try:
            if path.exists() and path.is_file():
                return path
        except Exception:
            continue
    return None


def _load_outline_font_base64(filename: str) -> str:
    font_path = _resolve_outline_font_file(filename)
    if font_path is None:
        print(f"Warning: outline font '{filename}' not found.")
        return ""
    try:
        raw = font_path.read_bytes()
    except Exception as exc:
        print(f"Warning: failed to read outline font '{font_path}': {exc}")
        return ""
    return base64.b64encode(raw).decode("ascii")


OUTLINE_FONT_REGULAR_B64 = _load_outline_font_base64("segoeui.ttf")
OUTLINE_FONT_BOLD_B64 = _load_outline_font_base64("segoeuib.ttf")


def _resolve_kegg_pathways_file() -> str:
    candidates = [os.path.join(BASE_DIR, "kegg_pathways.txt")]
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        candidates.extend([
            os.path.join(sys._MEIPASS, "MapKinase_WebApp", "kegg_pathways.txt"),
            os.path.join(sys._MEIPASS, "kegg_pathways.txt"),
        ])
    for path in candidates:
        if os.path.exists(path):
            return path
    print(f"Warning: kegg_pathways.txt not found (searched: {candidates})")
    return candidates[0]


def _resolve_species_ref_file() -> str:
    candidates = [os.path.join(BASE_DIR, "species_ref_list.csv")]
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        candidates.extend([
            os.path.join(sys._MEIPASS, "MapKinase_WebApp", "species_ref_list.csv"),
            os.path.join(sys._MEIPASS, "species_ref_list.csv"),
        ])
    for path in candidates:
        if os.path.exists(path):
            return path
    print(f"Warning: species_ref_list.csv not found (searched: {candidates})")
    return candidates[0]


def _icon_markup(icon_name: str, class_name: str = "mk-inline-icon") -> Any:
    icon_path = Path(ICONS_DIR) / f"{icon_name}.svg"
    fallback = ui.tags.span(icon_name[:1].upper(), {"aria-hidden": "true"})
    try:
        svg_text = icon_path.read_text(encoding="utf-8")
    except OSError:
        return fallback
    svg_text = re.sub(r"<\?xml[^>]*\?>", "", svg_text, count=1).strip()
    svg_text = svg_text.replace("#000000", "currentColor").replace("#000", "currentColor")
    escaped_class = html.escape(class_name, quote=True)
    if "<svg" in svg_text:
        svg_text = re.sub(
            r"<svg\b",
            f'<svg class="{escaped_class}" aria-hidden="true" focusable="false"',
            svg_text,
            count=1,
        )
    return ui.HTML(svg_text)


def _asset_data_uri(filename: str) -> str:
    asset_path = Path(ICONS_DIR) / filename
    suffix = asset_path.suffix.lower()
    mime_type = {
        ".gif": "image/gif",
        ".png": "image/png",
        ".jpg": "image/jpeg",
        ".jpeg": "image/jpeg",
        ".webp": "image/webp",
        ".svg": "image/svg+xml",
    }.get(suffix, "application/octet-stream")
    try:
        raw = asset_path.read_bytes()
    except OSError:
        return ""
    return f"data:{mime_type};base64,{base64.b64encode(raw).decode('ascii')}"


def _asset_data_uri_from_path(path: Path) -> str:
    suffix = path.suffix.lower()
    mime_type = {
        ".gif": "image/gif",
        ".png": "image/png",
        ".jpg": "image/jpeg",
        ".jpeg": "image/jpeg",
        ".webp": "image/webp",
        ".svg": "image/svg+xml",
    }.get(suffix, "application/octet-stream")
    try:
        raw = path.read_bytes()
    except OSError:
        return ""
    return f"data:{mime_type};base64,{base64.b64encode(raw).decode('ascii')}"


KEGG_PATHWAYS_FILE = _resolve_kegg_pathways_file()
KEGG_PATHWAY_MAX_MATCHES = 12
WIKIPATHWAYS_MAX_MATCHES = 25
WEB_PATHWAY_SOURCES = ["WikiPathways", "KEGG", "CST"]
DEFAULT_BG_OPACITY = 0.9
DEFAULT_BG_SCALE = 1.0
DEFAULT_BG_OFFSET_X = 0.0
DEFAULT_BG_OFFSET_Y = 0.0
DEFAULT_WIKIPATHWAYS_BG_SCALE = 1.0
DEFAULT_WIKIPATHWAYS_BG_OFFSET_X = 0.0
DEFAULT_WIKIPATHWAYS_BG_OFFSET_Y = 0.0
DEFAULT_BOX_Y_STRETCH = 1.0
SESSION_PREVIEW_FILENAME = "latest_preview.json"
RESOURCE_ROOT = getattr(sys, "_MEIPASS", PARENT_DIR)


def _resolve_sample_data_dir() -> str:
    candidates = [
        os.path.join(RESOURCE_ROOT, "Sample_input_files"),
        os.path.join(RESOURCE_ROOT, "sample_input_files"),
    ]
    for path in candidates:
        if os.path.isdir(path):
            return path
    return candidates[0]


SAMPLE_DATA_DIR = _resolve_sample_data_dir()
SAMPLE_PROTEIN_FILE = os.path.join(SAMPLE_DATA_DIR, INPUT_EXAMPLES["aldehoff"][2]["protein"])
SAMPLE_PTM_FILE = os.path.join(SAMPLE_DATA_DIR, INPUT_EXAMPLES["aldehoff"][2]["ptm"])
SAMPLE_METABOLITE_FILE = os.path.join(SAMPLE_DATA_DIR, INPUT_EXAMPLES["aldehoff"][2]["metabolite"])


SPECIES_REF_PATH = _resolve_species_ref_file()
UPLOAD_ACCEPT_TYPES = [
    ".csv",
    ".tsv",
    ".txt",
    "text/plain",
    "text/csv",
]
DATA_USE_WARNING_TEXT = (
    "Map-Kinase is intended for non-sensitive research data only. Do not upload regulated, confidential, "
    "identifiable, clinical, FERPA, HIPAA, export-controlled, or otherwise sensitive data."
)
# Flip to True to mirror terminal stdout/stderr into TERMINAL_LOG_FILE by default.
TERMINAL_LOG_DEFAULT = False
TERMINAL_LOG_DIR_DEFAULT = os.path.join(tempfile.gettempdir(), "mapkinase_logs")
TERMINAL_LOG_FILE = os.environ.get(
    "M5_TERMINAL_LOG_FILE",
    os.path.join(TERMINAL_LOG_DIR_DEFAULT, "m5_terminal_output.txt"),
)
TERMINAL_LOG_MAX_BYTES = max(1, int(os.environ.get("M5_TERMINAL_LOG_MAX_BYTES", str(5 * 1024 * 1024))))
TERMINAL_LOG_BACKUPS = max(1, int(os.environ.get("M5_TERMINAL_LOG_BACKUPS", "5")))
MANUAL_BUILD_ONLY = True
GUI_POPUP = False

def _load_species_choices() -> Dict[str, Dict[str, str]]:
    choices: Dict[str, Dict[str, str]] = {}
    try:
        with open(SPECIES_REF_PATH, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                cleaned = { (k.lstrip("\ufeff") if isinstance(k, str) else k): v for k, v in row.items() }
                common = (cleaned.get("Common Name") or "").strip()
                code = (cleaned.get("Kegg Gene ID") or "").strip()
                species = (cleaned.get("Species") or "").strip()
                if not common or not code:
                    continue
                key = common.strip().lower().replace(" ", "_")
                choices[key] = {"label": common, "code": code, "species": species or common}
    except Exception as exc:
        print(f"Warning: could not load species_ref_list.csv: {exc}")
    if not choices:
        choices["human"] = {"label": "Human", "code": "hsa", "species": "Homo sapiens"}
    return choices

SPECIES_CHOICES: Dict[str, Dict[str, str]] = _load_species_choices()
DEFAULT_SPECIES = "human" if "human" in SPECIES_CHOICES else next(iter(SPECIES_CHOICES.keys()))
SPECIES_OPTIONS = {key: cfg["label"] for key, cfg in SPECIES_CHOICES.items() if cfg.get("label")}


MODE_PRESET_DEFAULTS: Dict[str, Dict[str, bool]] = {
    "analysis": {
        "show_background_image": True,
        "show_groups": True,
        "show_multi_protein_indicator": False,
        "show_arrows": True,
        "show_text_boxes": False,
    },
    "figure": {
        "show_background_image": False,
        "show_groups": False,
        "show_multi_protein_indicator": False,
        "show_arrows": True,
        "show_text_boxes": True,
    },
}

BOOKMARK_CONFIGS: List[Dict[str, Any]] = [
    {
        "key": "simple",
        "label": "Simple (KEGG)",
        "mode": "analysis",
        "show_search": True,
        "start_blank": False,
        "show_downloads": False,
        "show_custom_io": False,
        "show_toggles": False,
    },
    {
        "key": "web",
        "label": "Web Pathways",
        "mode": "figure",
        "show_search": True,
        "start_blank": False,
        "show_downloads": True,
        "show_custom_io": True,
        "show_toggles": True,
    },
    {
        "key": "figure",
        "label": "Figure Creation",
        "mode": "figure",
        "show_search": False,
        "start_blank": True,
        "show_downloads": True,
        "show_custom_io": True,
        "show_toggles": True,
    },
    {
        "key": "ks",
        "label": "Kinase-Substrate",
        "mode": "figure",
        "show_search": False,
        "start_blank": True,
        "show_downloads": False,
        "show_custom_io": False,
        "show_toggles": False,
    },
]


def _prefixed_id(prefix: str, name: str) -> str:
    return f"{prefix}_{name}"


def _bool_default(cfg: Dict[str, Any], key: str) -> bool:
    return MODE_PRESET_DEFAULTS.get(cfg.get("mode"), {}).get(key, DEFAULT_SETTINGS.get(key, False))


def _env_var_truthy(name: str, default: bool = False) -> bool:
    value = os.environ.get(name)
    if value is None:
        return default
    return value.strip().lower() in {"1", "true", "yes", "on"}


RUNTIME_ENVIRONMENT = runtime_environment()
IS_PRODUCTION_MODE = is_production_mode()
DEBUG_UI_ENABLED = env_truthy("MAPKINASE_ENABLE_DEBUG_UI", default=not IS_PRODUCTION_MODE)
DEBUG_EXPORT_ENABLED = env_truthy(
    "MAPKINASE_ENABLE_DEBUG_EXPORT",
    default=(not IS_PRODUCTION_MODE and DEBUG_UI_ENABLED),
)

BUILD_GLOBAL_CATALOG_ON_STARTUP = _env_var_truthy(
    "M5_BUILD_GLOBAL_CATALOG_ON_STARTUP",
    default=False,
)


def _init_global_catalog() -> Dict[str, Any]:
    default_path = os.environ.get(
        "GLOBAL_PROTEIN_CATALOG_PATH",
        os.path.join(BASE_DIR, "cache", "global_protein_catalog.json"),
    )
    if BUILD_GLOBAL_CATALOG_ON_STARTUP:
        return ensure_global_protein_catalog()
    metadata: Dict[str, Any] = {}
    if os.path.exists(default_path):
        try:
            with open(default_path, "r", encoding="utf-8") as fh:
                payload = json.load(fh)
            metadata = payload.get("metadata", {}) if isinstance(payload, dict) else {}
        except (OSError, json.JSONDecodeError):
            metadata = {}
    os.environ.setdefault("GLOBAL_PROTEIN_CATALOG_PATH", default_path)
    return {"path": default_path, "metadata": metadata}


GLOBAL_CATALOG_INFO = _init_global_catalog()


def _load_kegg_pathways(path: str) -> List[Dict[str, str]]:
    options: List[Dict[str, str]] = []
    if not os.path.exists(path):
        return options
    try:
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped or stripped.startswith("Pathway_ID"):
                    continue
                parts = stripped.split("\t")
                if len(parts) < 2:
                    continue
                raw_id, name = parts[0].strip(), parts[1].strip()
                if not raw_id:
                    continue
                digits = raw_id[3:] if raw_id.lower().startswith("map") and len(raw_id) > 3 else raw_id
                options.append(
                    {
                        "raw_id": raw_id,
                        "digits": digits,
                        "name": name,
                    }
                )
    except Exception:
        return []
    return options


RAW_KEGG_PATHWAY_OPTIONS = _load_kegg_pathways(KEGG_PATHWAYS_FILE)
WIKIPATHWAYS_CACHE: Dict[str, List[Dict[str, str]]] = {}
WIKIPATHWAYS_ORG_CACHE: Optional[set] = None


def _get_kegg_pathway_options_for_species(species_code: str) -> List[Dict[str, str]]:
    return filter_kegg_options_for_species(RAW_KEGG_PATHWAY_OPTIONS, species_code)


def _resolve_species_code_for_catalog(organism: str, fallback: Optional[str] = None) -> str:
    names = [str(v).strip().lower() for v in (organism, fallback) if v]
    for key, info in SPECIES_CHOICES.items():
        candidates = {
            key.strip().lower(),
            str(info.get("label") or "").strip().lower(),
            str(info.get("species") or "").strip().lower(),
            str(info.get("code") or "").strip().lower(),
        }
        if any(name in candidates for name in names):
            return str(info.get("code") or "").strip().lower()
    return ""


def _normalize_catalog_species_name(value: Any) -> str:
    return str(value or "").strip().lower().replace("_", " ")


def _load_wikipathways_catalog_from_local_index(organism: str, fallback: Optional[str] = None) -> List[Dict[str, str]]:
    species_code = _resolve_species_code_for_catalog(organism, fallback)
    if not species_code:
        return []
    index_path = Path(INDEX_FILES_DIR) / f"wikipathways_index_{species_code}.json"
    if not index_path.exists():
        return []
    try:
        # Reads saved ID/name rows; parsing the full index here briefly needs ~500 MB.
        catalog = wikipathways_index_rows(index_path)
    except Exception as exc:
        print(f"Warning: failed to read local WikiPathways index '{index_path.name}': {exc}")
        return []
    if not catalog["has_pathways"]:
        return []
    species_name = ""
    if catalog["meta_is_dict"]:
        species_name = str(catalog["meta_species"] or organism or fallback or "").strip()
    options: List[Dict[str, str]] = []
    for path_id, name, row_species in catalog["rows"]:
        if not path_id or not name:
            continue
        org = str(row_species or species_name).strip()
        label = f"{path_id} | {name}"
        if org:
            label = f"{label} ({org})"
        options.append({"id": path_id, "name": name, "species": org, "label": label})
    options = filter_wikipathways_options(options, species_code)
    options.sort(key=lambda opt: opt.get("name", "").lower())
    return options


def _wp_supported_orgs() -> set:
    global WIKIPATHWAYS_ORG_CACHE
    if WIKIPATHWAYS_ORG_CACHE is not None:
        return WIKIPATHWAYS_ORG_CACHE
    try:
        import pywikipathways as pwp  # type: ignore
        orgs = pwp.list_organisms()
        if isinstance(orgs, (list, tuple, set)):
            WIKIPATHWAYS_ORG_CACHE = {str(o).strip().lower() for o in orgs if o}
        else:
            WIKIPATHWAYS_ORG_CACHE = set()
    except Exception:
        WIKIPATHWAYS_ORG_CACHE = set()
    return WIKIPATHWAYS_ORG_CACHE


def _load_wikipathways_catalog(organism: str, fallback: Optional[str] = None) -> List[Dict[str, str]]:
    cache_key = "||".join(
        str(v).strip().lower()
        for v in (organism or "", fallback or "")
    ) or "__all__"
    if cache_key in WIKIPATHWAYS_CACHE:
        return WIKIPATHWAYS_CACHE[cache_key]
    local_options = _load_wikipathways_catalog_from_local_index(organism, fallback=fallback)
    if local_options:
        WIKIPATHWAYS_CACHE[cache_key] = local_options
        return local_options
    options: List[Dict[str, str]] = []

    def _extract_rows(payload: Any) -> List[Dict[str, Any]]:
        if isinstance(payload, list):
            return [row for row in payload if isinstance(row, dict)]
        if not isinstance(payload, dict):
            return []
        candidates = [
            payload.get("pathways"),
            payload.get("result"),
            payload.get("listPathwaysResult"),
            payload.get("pathway"),
        ]
        for candidate in candidates:
            if isinstance(candidate, list):
                return [row for row in candidate if isinstance(row, dict)]
            if isinstance(candidate, dict):
                nested = candidate.get("pathways") or candidate.get("pathway")
                if isinstance(nested, list):
                    return [row for row in nested if isinstance(row, dict)]
                return [candidate]
        return [payload]

    def _fetch_rows(name: str, quiet: bool = False) -> List[Dict[str, Any]]:
        try:
            import requests
            response = requests.get("https://www.wikipathways.org/json/listPathways.json", timeout=8)
            response.raise_for_status()
            payload = response.json()
            organism_norm = _normalize_catalog_species_name(name)
            rows = []
            organisms = payload.get("organisms") if isinstance(payload, dict) else None
            if isinstance(organisms, list):
                for organism_row in organisms:
                    if not isinstance(organism_row, dict):
                        continue
                    candidates = {
                        _normalize_catalog_species_name(organism_row.get("latin")),
                        _normalize_catalog_species_name(organism_row.get("common")),
                    }
                    if organism_norm and organism_norm not in candidates:
                        continue
                    pathways = organism_row.get("pathways")
                    if isinstance(pathways, list):
                        rows = [row for row in pathways if isinstance(row, dict)]
                    break
            if not rows:
                rows = _extract_rows(payload)
            return rows
        except Exception as exc:  # pragma: no cover - network/service issues
            if not quiet:
                print(f"Warning: list_pathways failed for '{name}': {exc}")
            return []

    try:
        names_to_try: List[str] = []
        if organism:
            names_to_try.append(organism)
        if fallback and (not organism or fallback.lower() != organism.lower()):
            names_to_try.append(fallback)

        records: List[Dict[str, Any]] = []
        for idx, nm in enumerate(names_to_try):
            quiet = idx < len(names_to_try) - 1
            records = _fetch_rows(nm, quiet=quiet)
            if records:
                break
        if not records:
            WIKIPATHWAYS_CACHE[cache_key] = []
            return []

        for row in records:
            path_id = str(row.get("id") or row.get("wpid") or "").strip()
            name = str(row.get("name") or "").strip()
            org = str(row.get("species") or organism or fallback or "").strip()
            if not path_id or not name:
                continue
            path_id = path_id.upper()
            label = f"{path_id} | {name}"
            if org:
                label = f"{label} ({org})"
            options.append({"id": path_id, "name": name, "species": org, "label": label})
        species_code = _resolve_species_code_for_catalog(organism, fallback)
        if species_code:
            options = filter_wikipathways_options(options, species_code)
        options.sort(key=lambda opt: opt.get("name", "").lower())
    except Exception as exc:
        print(f"Warning: failed to load WikiPathways catalogue for '{organism or fallback or 'all'}': {exc}")
    WIKIPATHWAYS_CACHE[cache_key] = options
    return options

TERMINAL_LOG_ENABLED = _env_var_truthy("M5_TERMINAL_LOG", TERMINAL_LOG_DEFAULT)
DEBUG_FILE_OUTPUT_ENABLED = _env_var_truthy("MAPKINASE_DEBUG_FILE_OUTPUT", False)
PERSISTENT_CST_SAVE_ENABLED = _env_var_truthy("MAPKINASE_ENABLE_PERSISTENT_CST_SAVE", False)
CUSTOM_LAYOUT_SCHEMA_VERSION = 2

try:
    _removed_workspace_count = cleanup_old_session_workspaces(SESSION_TMP_TTL_HOURS)
    if _removed_workspace_count:
        print(
            f"Removed {_removed_workspace_count} stale session workspace(s) "
            f"(TTL={SESSION_TMP_TTL_HOURS}h)."
        )
except Exception as _workspace_cleanup_exc:
    print(f"Warning: failed to run session workspace TTL cleanup: {_workspace_cleanup_exc}")


def _coerce_float(value: Any) -> Optional[float]:
    if value is None or value is False or value == "":
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric):
        return None
    return numeric


def _background_preview_from_settings(
    settings: Optional[Dict[str, Any]] = None,
    show: bool = False,
) -> Dict[str, float | bool]:
    cfg = dict(settings or {})
    pathway_source = str(cfg.get("pathway_source") or "").strip().lower()
    if pathway_source == "wikipathways":
        scale = float(cfg.get("bg_scale", DEFAULT_WIKIPATHWAYS_BG_SCALE))
        offset_x = float(cfg.get("bg_offset_x", DEFAULT_WIKIPATHWAYS_BG_OFFSET_X))
        offset_y = float(cfg.get("bg_offset_y", DEFAULT_WIKIPATHWAYS_BG_OFFSET_Y))
    else:
        scale = DEFAULT_BG_SCALE
        offset_x = DEFAULT_BG_OFFSET_X
        offset_y = DEFAULT_BG_OFFSET_Y
    return {
        "show": bool(show),
        "opacity": float(cfg.get("bg_opacity", DEFAULT_BG_OPACITY)),
        "offset_x": offset_x,
        "offset_y": offset_y,
        "scale": scale,
    }


_SPREADSHEET_FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")
_HTML_BR_RE = re.compile(r"(?is)<br\s*/?>")
_HTML_TAG_RE = re.compile(r"(?is)<[^>]*>")
_UNIPROT_ACCESSION_RE = re.compile(r"\b(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9])(?:-\d+)?\b", re.IGNORECASE)


def _sanitize_layout_text_plain(value: Any, max_chars: int = 4000) -> str:
    raw = str(value or "")
    raw = raw.replace("\r\n", "\n").replace("\r", "\n").replace("\x00", "")
    if len(raw) > max_chars:
        raw = raw[:max_chars]
    return raw


def _sanitize_layout_text_html(value: Any, max_chars: int = 4000) -> str:
    # Treat imported/exported text-box content as inert text, not executable markup.
    raw = _sanitize_layout_text_plain(value, max_chars=max_chars)
    raw = _HTML_BR_RE.sub("\n", raw)
    raw = _HTML_TAG_RE.sub("", raw)
    raw = html.unescape(raw)
    raw = _sanitize_layout_text_plain(raw, max_chars=max_chars)
    return "<br/>".join(html.escape(line) for line in raw.split("\n"))


def _sanitize_layout_scalar(value: Any, *, max_chars: int = 256) -> Any:
    if isinstance(value, (int, float, bool)) or value is None:
        return value
    return _sanitize_layout_text_plain(value, max_chars=max_chars)


def _sanitize_layout_metadata(value: Any, *, max_chars: int = 800, depth: int = 0) -> Any:
    if isinstance(value, (int, float, bool)) or value is None:
        return value
    if isinstance(value, str):
        return _sanitize_layout_text_plain(value, max_chars=max_chars)
    if depth >= 3:
        return _sanitize_layout_text_plain(value, max_chars=max_chars)
    if isinstance(value, (list, tuple)):
        return [_sanitize_layout_metadata(item, max_chars=max_chars, depth=depth + 1) for item in value[:200]]
    if isinstance(value, dict):
        cleaned: Dict[str, Any] = {}
        for idx, (key, val) in enumerate(value.items()):
            if idx >= 200:
                break
            clean_key = _sanitize_layout_text_plain(key, max_chars=120)
            if clean_key:
                cleaned[clean_key] = _sanitize_layout_metadata(val, max_chars=max_chars, depth=depth + 1)
        return cleaned
    return _sanitize_layout_text_plain(value, max_chars=max_chars)


def _custom_layout_protbox_uniprots(protbox: Dict[str, Any]) -> List[str]:
    if not isinstance(protbox, dict):
        return []
    raw_values = [
        protbox.get("selected_uniprot"),
        protbox.get("matched_uniprot"),
        protbox.get("proteins"),
        protbox.get("uniprot_ids"),
        protbox.get("uniprot"),
        protbox.get("protein_ids"),
    ]
    found: List[str] = []
    seen = set()

    def _add_candidate(value: Any) -> None:
        normalized = normalize_uniprot(value)
        if normalized and normalized not in seen:
            found.append(normalized)
            seen.add(normalized)

    def _ingest(value: Any, depth: int = 0) -> None:
        if value in (None, "") or depth > 4:
            return
        if isinstance(value, (list, tuple, set)):
            for item in value:
                _ingest(item, depth + 1)
            return
        if isinstance(value, dict):
            for item in value.values():
                _ingest(item, depth + 1)
            return
        text = str(value).strip()
        if not text:
            return
        try:
            parsed = ast.literal_eval(text)
        except (ValueError, SyntaxError):
            parsed = None
        if parsed is not None and parsed != text and isinstance(parsed, (list, tuple, set, dict, str)):
            _ingest(parsed, depth + 1)
            return
        regex_matches = _UNIPROT_ACCESSION_RE.findall(text)
        if regex_matches:
            for match in regex_matches:
                _add_candidate(match)
            return
        for part in re.split(r"[;,\s]+", text):
            cleaned = part.strip().strip("()[]{}'\"")
            if cleaned:
                _add_candidate(cleaned)

    for raw_value in raw_values:
        _ingest(raw_value)
    return found


def _neutralize_spreadsheet_formula_cell(value: Any) -> Any:
    if not isinstance(value, str):
        return value
    if not value:
        return value
    check = value.lstrip("\ufeff")
    if not check:
        return value
    if check.startswith("'"):
        return value
    if check[:1] in _SPREADSHEET_FORMULA_PREFIXES:
        return f"'{value}"
    return value


def _build_custom_layout_export(payload: Dict[str, Any]) -> Dict[str, Any]:
    settings = payload.get("general_data", {}).get("settings", {})
    export_data: Dict[str, Any] = {
        "schema_version": CUSTOM_LAYOUT_SCHEMA_VERSION,
        "pathway_id": _sanitize_layout_text_plain(settings.get("pathway_id"), max_chars=128),
        "pathway_source": "custom",
        "protbox_data": [],
        "compound_data": [],
        "text_data": [],
        "arrows": [],
        "groups": [],
        "appearance_schema_version": 1,
        "appearance_settings": _sanitize_appearance_settings(
            (settings.get("appearance_overrides") or {}).get(
                str(payload.get("_bookmark_key") or ""),
                (settings.get("appearance_overrides") or {}).get("cst", {}),
            )
        ),
    }

    def _append_shape_section(items: Sequence[Dict[str, Any]], target: List[Dict[str, Any]], id_key: str, extra_keys: Optional[Sequence[str]] = None) -> None:
        for item in items or []:
            entry_id = str(item.get(id_key) or "").strip()
            if not entry_id:
                continue
            x_val = _coerce_float(item.get("x"))
            y_val = _coerce_float(item.get("y"))
            if x_val is None or y_val is None:
                continue
            entry = {id_key: entry_id, "x": x_val, "y": y_val}
            width = _coerce_float(item.get("width"))
            height = _coerce_float(item.get("height"))
            if width is not None:
                entry["width"] = width
            if height is not None:
                entry["height"] = height
            for extra in extra_keys or []:
                if extra in item and item[extra] not in (None, ""):
                    if id_key == "text_id" and extra == "html":
                        entry[extra] = _sanitize_layout_text_html(item[extra], max_chars=12000)
                    elif extra == "label":
                        entry[extra] = _sanitize_layout_text_plain(item[extra], max_chars=800)
                    elif extra in {"text_style", "bgcolor", "fgcolor", "border_color"}:
                        entry[extra] = _sanitize_layout_scalar(item[extra], max_chars=400)
                    else:
                        entry[extra] = _sanitize_layout_metadata(item[extra], max_chars=800)
            # Preserve simple metadata for export
            for key, val in item.items():
                if key in entry or (extra_keys and key in extra_keys):
                    continue
                if id_key == 'protbox_id' and key in {'ptm_overrides', 'ptm_layout'}:
                    continue
                if isinstance(val, (str, int, float, bool, list, dict)):
                    if isinstance(val, str):
                        entry[key] = _sanitize_layout_text_plain(val, max_chars=1200)
                    else:
                        entry[key] = _sanitize_layout_metadata(val, max_chars=1200)
            if id_key == 'protbox_id':
                uid = item.get('selected_uniprot') or next(iter(_custom_layout_protbox_uniprots(item)), '')
                protein = (payload.get('protein_data') or {}).get(uid, {})
                stretch = (payload.get('_box_preview') or {}).get('y_stretch', 1)
                entry['ptm_layout'] = sanitize_ptm_layout(item.get('ptm_layout')) or layout_from_snapshot(item, protein, stretch)
            target.append(entry)

    _append_shape_section(
        payload.get("protbox_data", []),
        export_data["protbox_data"],
        "protbox_id",
        extra_keys=("proteins", "uniprot_ids", "uniprot", "protein_ids", "label"),
    )
    _append_shape_section(payload.get("compound_data", []), export_data["compound_data"], "compound_id")
    _append_shape_section(
        payload.get("text_data", []),
        export_data["text_data"],
        "text_id",
        extra_keys=("html", "text_style", "bgcolor", "fgcolor", "border_color", "label"),
    )

    for arrow in payload.get("arrows", []) or []:
        first = str(arrow.get("protbox_id_1") or "").strip()
        second = str(arrow.get("protbox_id_2") or "").strip()
        if not first or not second:
            continue
        arrow_entry: Dict[str, Any] = {
            "protbox_id_1": first,
            "protbox_id_2": second,
        }
        for key, val in arrow.items():
            if key in arrow_entry:
                continue
            if val in (None, ""):
                continue
            if isinstance(val, (str, int, float, bool, list, dict)):
                arrow_entry[key] = _sanitize_layout_scalar(val, max_chars=400) if isinstance(val, str) else val
        export_data["arrows"].append(arrow_entry)
    for group in payload.get("groups", []) or []:
        if not isinstance(group, dict):
            continue
        entry: Dict[str, Any] = {}
        for key, val in group.items():
            if val in (None, ""):
                continue
            if isinstance(val, (str, int, float, bool, list, dict)):
                entry[key] = _sanitize_layout_scalar(val, max_chars=1200) if isinstance(val, str) else val
        if entry:
            export_data["groups"].append(entry)
    return export_data


def _sanitize_custom_layout(raw_data: Dict[str, Any]) -> Dict[str, Any]:
    if not isinstance(raw_data, dict):
        raise ValueError("Custom pathway file must be a JSON object.")
    try:
        schema_version = int(raw_data.get("schema_version") or CUSTOM_LAYOUT_SCHEMA_VERSION)
    except (TypeError, ValueError):
        schema_version = CUSTOM_LAYOUT_SCHEMA_VERSION
    sanitized: Dict[str, Any] = {
        "schema_version": schema_version,
        "pathway_id": _sanitize_layout_text_plain(raw_data.get("pathway_id"), max_chars=128),
        "pathway_source": _sanitize_layout_text_plain(raw_data.get("pathway_source"), max_chars=64),
        "protbox_data": [],
        "compound_data": [],
        "text_data": [],
        "arrows": [],
        "groups": [],
        "appearance_schema_version": 1,
        "appearance_settings": _sanitize_appearance_settings(raw_data.get("appearance_settings") or {}),
    }

    def _ingest_shape_section(section_name: str, id_key: str, extra_keys: Optional[Sequence[str]] = None) -> None:
        for item in raw_data.get(section_name, []) or []:
            if not isinstance(item, dict):
                continue
            entry_id = str(item.get(id_key) or item.get("id") or item.get("entry_id") or "").strip()
            if not entry_id:
                continue
            x_val = _coerce_float(item.get("x"))
            y_val = _coerce_float(item.get("y"))
            if x_val is None or y_val is None:
                continue
            entry = {id_key: entry_id, "x": x_val, "y": y_val}
            width = _coerce_float(item.get("width"))
            height = _coerce_float(item.get("height"))
            if width is not None:
                entry["width"] = width
            if height is not None:
                entry["height"] = height
            for extra in extra_keys or []:
                if extra in item and item[extra] not in (None, ""):
                    if section_name == "text_data" and extra == "html":
                        entry[extra] = _sanitize_layout_text_html(item[extra], max_chars=12000)
                    elif extra == "label":
                        entry[extra] = _sanitize_layout_text_plain(item[extra], max_chars=800)
                    elif extra in {"text_style", "bgcolor", "fgcolor", "border_color"}:
                        entry[extra] = _sanitize_layout_scalar(item[extra], max_chars=400)
                    else:
                        entry[extra] = _sanitize_layout_metadata(item[extra], max_chars=800)
            for key, val in item.items():
                if key in entry or key in {id_key, "id", "entry_id", "x", "y", "width", "height"}:
                    continue
                if val in (None, ""):
                    continue
                if not isinstance(val, (str, int, float, bool, list, dict)):
                    continue
                if section_name == 'protbox_data' and key == 'ptm_layout':
                    entry[key] = sanitize_ptm_layout(val)
                elif section_name == 'protbox_data' and key == 'ptm_overrides':
                    continue
                elif section_name == "text_data" and key == "html":
                    entry[key] = _sanitize_layout_text_html(val, max_chars=12000)
                elif key == "label":
                    entry[key] = _sanitize_layout_text_plain(val, max_chars=800)
                elif key in {"text_style", "bgcolor", "fgcolor", "border_color"}:
                    entry[key] = _sanitize_layout_scalar(val, max_chars=400)
                else:
                    entry[key] = _sanitize_layout_metadata(val, max_chars=1200)
            if section_name == "text_data":
                if "html" not in entry:
                    entry["html"] = _sanitize_layout_text_html(item.get("label", ""), max_chars=12000)
                if "label" not in entry:
                    entry["label"] = _sanitize_layout_text_plain(item.get("label", ""), max_chars=800)
            sanitized[section_name].append(entry)

    _ingest_shape_section("protbox_data", "protbox_id", extra_keys=("proteins", "uniprot_ids", "uniprot", "protein_ids", "label"))
    _ingest_shape_section("compound_data", "compound_id")
    _ingest_shape_section("text_data", "text_id", extra_keys=("html", "text_style", "bgcolor", "fgcolor", "border_color", "label"))

    for arrow in raw_data.get("arrows", []) or []:
        if not isinstance(arrow, dict):
            continue
        first = str(arrow.get("protbox_id_1") or arrow.get("entry1") or "").strip()
        second = str(arrow.get("protbox_id_2") or arrow.get("entry2") or "").strip()
        if not first or not second:
            continue
        arrow_entry: Dict[str, Any] = {
            "protbox_id_1": first,
            "protbox_id_2": second,
        }
        for key in ("protbox_id_1_side", "protbox_id_2_side", "line", "type"):
            value = arrow.get(key)
            if value is None:
                continue
            arrow_entry[key] = _sanitize_layout_text_plain(value, max_chars=120)
        sanitized["arrows"].append(arrow_entry)
    for group in raw_data.get("groups", []) or []:
        if not isinstance(group, dict):
            continue
        entry: Dict[str, Any] = {}
        for key, val in group.items():
            if val in (None, ""):
                continue
            if isinstance(val, (str, int, float, bool, list, dict)):
                entry[key] = _sanitize_layout_text_plain(val, max_chars=1200) if isinstance(val, str) else val
        if entry:
            sanitized["groups"].append(entry)
    return sanitized


def _apply_custom_layout(payload: Dict[str, Any], layout: Optional[Dict[str, Any]], *, include_missing: bool = False) -> None:
    if not payload or not layout:
        return
    appearance = _sanitize_appearance_settings(layout.get("appearance_settings"))
    if appearance:
        general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
        overrides = general_settings.setdefault("appearance_overrides", {})
        bookmark_key = str(payload.get("_bookmark_key") or "figure")
        overrides[bookmark_key] = appearance

    def _apply_section(section_name: str, id_key: str, extra_keys: Optional[Sequence[str]] = None) -> None:
        layout_entries = [entry for entry in layout.get(section_name, []) if isinstance(entry, dict) and entry.get(id_key)]
        overrides = {str(entry[id_key]).strip(): entry for entry in layout_entries if str(entry[id_key]).strip()}
        existing_ids = set()
        for item in payload.get(section_name, []) or []:
            entry_id = str(item.get(id_key) or "").strip()
            if not entry_id:
                continue
            existing_ids.add(entry_id)
            if entry_id not in overrides:
                continue
            override = overrides[entry_id]
            for key in ("x", "y", "width", "height"):
                if key in override:
                    item[key] = override[key]
            for extra in extra_keys or []:
                if extra in override:
                    if section_name == 'protbox_data' and extra == 'ptm_layout':
                        item[extra] = sanitize_ptm_layout(override[extra])
                    elif section_name == "text_data" and extra == "html":
                        item[extra] = _sanitize_layout_text_html(override[extra], max_chars=12000)
                    elif extra == "label":
                        item[extra] = _sanitize_layout_text_plain(override[extra], max_chars=800)
                    elif extra in {"text_style", "bgcolor", "fgcolor", "border_color"}:
                        item[extra] = _sanitize_layout_scalar(override[extra], max_chars=400)
                    else:
                        item[extra] = _sanitize_layout_metadata(override[extra], max_chars=800)
        if include_missing:
            target = payload.setdefault(section_name, [])
            for entry in layout_entries:
                entry_id = str(entry.get(id_key) or "").strip()
                if entry_id and entry_id not in existing_ids:
                    target.append(dict(entry))
                    existing_ids.add(entry_id)

    _apply_section("protbox_data", "protbox_id", extra_keys=("proteins", "uniprot_ids", "uniprot", "protein_ids", "selected_uniprot", "matched_uniprot", "label", "ptm_layout"))
    _apply_section("compound_data", "compound_id")
    _apply_section("text_data", "text_id", extra_keys=("html", "text_style", "bgcolor", "fgcolor", "border_color", "label"))

    if layout.get("arrows") is not None:
        payload["arrows"] = [dict(arrow) for arrow in layout["arrows"]]
    if include_missing and layout.get("groups") is not None:
        payload["groups"] = [dict(group) for group in layout["groups"] if isinstance(group, dict)]


def _enable_terminal_logging(path: str) -> None:
    if not path:
        return
    target = Path(str(path)).expanduser()
    forbidden_tokens = {"www", "static", "public", "jsonfiles", "cache", "stored_pathways", "output"}
    if {part.lower() for part in target.parts} & forbidden_tokens:
        print("Warning: refusing to enable terminal file logging inside public/static/cache paths.")
        return
    log_dir = os.path.dirname(str(target))
    if log_dir:
        try:
            os.makedirs(log_dir, exist_ok=True)
        except OSError:
            # Directory might be read-only; skip enabling logging in that case.
            return
    if target.exists():
        try:
            if target.stat().st_size >= TERMINAL_LOG_MAX_BYTES:
                for idx in range(TERMINAL_LOG_BACKUPS, 0, -1):
                    src = target.with_name(f"{target.name}.{idx}")
                    dst = target.with_name(f"{target.name}.{idx + 1}")
                    if idx == TERMINAL_LOG_BACKUPS and src.exists():
                        src.unlink(missing_ok=True)
                    elif src.exists():
                        src.replace(dst)
                target.replace(target.with_name(f"{target.name}.1"))
        except OSError:
            pass
    try:
        log_handle = open(target, "a", encoding="utf-8")
    except OSError:
        return

    class _TeeStream:
        def __init__(self, original, log_stream):
            self._original = original
            self._log_stream = log_stream

        def write(self, data: str):
            self._log_stream.write(data)
            self._log_stream.flush()
            return self._original.write(data)

        def flush(self):
            self._log_stream.flush()
            return self._original.flush()

        def isatty(self):
            # Uvicorn logging checks this flag to decide whether to use colors.
            original_isatty = getattr(self._original, "isatty", None)
            if callable(original_isatty):
                return bool(original_isatty())
            return False

        def __getattr__(self, name):
            return getattr(self._original, name)

    atexit.register(log_handle.close)
    sys.stdout = _TeeStream(sys.stdout, log_handle)
    sys.stderr = _TeeStream(sys.stderr, log_handle)


if TERMINAL_LOG_ENABLED:
    _enable_terminal_logging(TERMINAL_LOG_FILE)


def _wiki_svg_background(svg_path: Path, gpml_path: str, metabolite_ids: Sequence[str] = ()) -> Optional[Tuple[bytes, float, float]]:
    """Accept a static cached SVG only when its coordinates match the GPML board."""
    try:
        if svg_path.stat().st_size > 12_000_000:
            return None
        svg_bytes = svg_path.read_bytes()
        if b"<!DOCTYPE" in svg_bytes.upper() or b"<!ENTITY" in svg_bytes.upper():
            return None
        root = ET.fromstring(svg_bytes)
        if root.tag.rsplit("}", 1)[-1].lower() != "svg":
            return None
        view_box = [float(value) for value in re.split(r"[\s,]+", root.get("viewBox", "").strip())]
        if len(view_box) != 4 or not all(math.isfinite(value) for value in view_box):
            return None
        min_x, min_y, width, height = view_box
        if abs(min_x) > 0.01 or abs(min_y) > 0.01 or width <= 0 or height <= 0:
            return None
        gpml_root = ET.parse(gpml_path).getroot()
        board = next((child for child in gpml_root if child.tag.rsplit("}", 1)[-1] == "Graphics"), None)
        if board is None:
            return None
        board_width = float(board.get("BoardWidth", "0"))
        board_height = float(board.get("BoardHeight", "0"))
        if abs(board_width - width) > 0.5 or abs(board_height - height) > 0.5:
            return None
        forbidden_tags = {"script", "foreignobject", "iframe", "object", "embed", "animate", "animatetransform", "animatemotion", "set"}
        for element in root.iter():
            tag = element.tag.rsplit("}", 1)[-1].lower()
            if tag in forbidden_tags:
                return None
            for attr_name, attr_value in element.attrib.items():
                name = attr_name.rsplit("}", 1)[-1].lower()
                value = str(attr_value).strip().lower()
                if name.startswith("on") or value.startswith(("javascript:", "vbscript:")):
                    return None
                if name == "href" and tag in {"image", "use", "feimage"} and not value.startswith("#"):
                    return None
                if name == "style" and ("@import" in value or re.search(r"url\(\s*['\"]?\s*(?:https?:|//|data:|javascript:)", value)):
                    return None
            if tag == "style" and element.text and ("@import" in element.text.lower() or re.search(r"url\(\s*['\"]?\s*(?:https?:|//|data:|javascript:)", element.text.lower())):
                return None
        if metabolite_ids:
            replaced = {f"{node_id}-{part}" for node_id in metabolite_ids for part in ("icon", "text")}
            for parent in root.iter():
                for element in list(parent):
                    if element.get("id") in replaced:
                        parent.remove(element)
        # WikiPathways assets can declare an 800x600 thumbnail viewport while
        # their viewBox uses GPML board coordinates. Normalize the viewport so
        # the embedded image cannot letterbox away from the interactive nodes.
        root.set("width", str(width))
        root.set("height", str(height))
        root.set("preserveAspectRatio", "none")
        ET.register_namespace("", "http://www.w3.org/2000/svg")
        ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
        return ET.tostring(root, encoding="utf-8", xml_declaration=True), width, height
    except (OSError, ET.ParseError, ValueError, TypeError):
        return None


def _attach_pathway_background_image(data: Any, force: bool = False) -> Tuple[Any, bool]:
    if not isinstance(data, dict):
        return data, False

    if not force and data.get("kegg_bg_image"):
        return data, False

    settings = data.get("general_data", {}).get("settings", {})
    pathway_source = str(settings.get("pathway_source", "")).lower()
    pathway_id = settings.get("pathway_id") or data.get("pathway_id")
    if pathway_source not in {"kegg", "wikipathways"} or not pathway_id:
        return data, False

    try:
        api = get_pathway_api(pathway_source)
        use_wiki_svg = str(os.environ.get("MAPKINASE_WIKIPATHWAYS_SVG_BACKGROUND", "1")).strip().lower() not in {"0", "false", "off", "no"}
        if pathway_source == "wikipathways" and use_wiki_svg:
            try:
                svg_path = api.find_cached_pathway_svg(pathway_id)
                if svg_path is not None:
                    gpml_path = api.download_pathway_data(pathway_id, species_hint=settings.get("species"))
                    if gpml_path:
                        metabolite_ids = [str(node['compound_id']) for node in data.get('compound_data', [])
                                          if node.get('original_wiki_shape') and node.get('compound_id')]
                        svg_background = _wiki_svg_background(Path(svg_path), gpml_path, metabolite_ids)
                        if svg_background is not None:
                            svg_bytes, width, height = svg_background
                            updated = dict(data)
                            updated["kegg_bg_image"] = "data:image/svg+xml;base64," + base64.b64encode(svg_bytes).decode("ascii")
                            updated["kegg_bg_size"] = {"width": width, "height": height}
                            return updated, True
            except Exception:
                logging.getLogger(__name__).exception("WikiPathways SVG background unavailable for %s; using PNG", pathway_id)
        img = api.download_pathway_image(pathway_id)
        if img is None:
            return data, False
        output_width = img.width
        output_height = img.height
        if pathway_source == "wikipathways":
            gpml_path = api.download_pathway_data(pathway_id, species_hint=settings.get("species"))
            if gpml_path and os.path.exists(gpml_path):
                try:
                    tree = ET.parse(gpml_path)
                    root = tree.getroot()
                    board_graphics = root.find("{http://pathvisio.org/GPML/2013a}Graphics")
                    if board_graphics is not None:
                        board_width = float(board_graphics.get("BoardWidth", "0") or 0)
                        board_height = float(board_graphics.get("BoardHeight", "0") or 0)
                        if board_width > 0 and board_height > 0 and img.width > 0 and img.height > 0:
                            render_scale = min(img.width / board_width, img.height / board_height)
                            render_width = board_width * render_scale
                            render_height = board_height * render_scale
                            margin_x = max(0.0, (img.width - render_width) / 2.0)
                            margin_y = max(0.0, (img.height - render_height) / 2.0)
                            left = max(0, int(round(margin_x)))
                            top = max(0, int(round(margin_y)))
                            right = min(img.width, int(round(img.width - margin_x)))
                            bottom = min(img.height, int(round(img.height - margin_y)))
                            if right > left and bottom > top:
                                img = img.crop((left, top, right, bottom))
                            output_width = max(1, int(round(board_width)))
                            output_height = max(1, int(round(board_height)))
                            if img.width != output_width or img.height != output_height:
                                try:
                                    resampling = Image.Resampling.LANCZOS
                                except AttributeError:
                                    resampling = Image.LANCZOS
                                img = img.resize((output_width, output_height), resampling)
                except Exception:
                    output_width = img.width
                    output_height = img.height
        buf = io.BytesIO()
        img.save(buf, format="PNG")
        b64 = base64.b64encode(buf.getvalue()).decode("ascii")
        updated = dict(data)
        updated["kegg_bg_image"] = f"data:image/png;base64,{b64}"
        updated["kegg_bg_size"] = {"width": output_width, "height": output_height}
        return updated, True
    except Exception:
        return data, False


def _rgb_tuple_to_hex(value: Sequence[int]) -> str:
    if isinstance(value, (list, tuple)) and len(value) == 3:
        try:
            r, g, b = (int(max(0, min(255, c))) for c in value)
            return f"#{r:02X}{g:02X}{b:02X}"
        except Exception:
            pass
    return "#000000"


def _rgb_tuple_to_list(value: Sequence[int]) -> List[int]:
    if isinstance(value, (list, tuple)) and len(value) == 3:
        return [int(max(0, min(255, c))) for c in value]
    return [0, 0, 0]


def _coerce_float(value: Any) -> Optional[float]:
    if value is None or value is False or value == "":
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric):
        return None
    return numeric


def _normalize_gradient_stop_entries(
    gradient_stops: Any,
) -> List[Dict[str, Any]]:
    if not isinstance(gradient_stops, (list, tuple)):
        return []
    parsed: List[Tuple[float, List[int]]] = []
    fallback_color = [128, 128, 128]
    for entry in gradient_stops:
        if not isinstance(entry, dict):
            continue
        raw_value = entry.get("value")
        try:
            value = float(raw_value)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(value):
            continue
        raw_color = entry.get("color", entry.get("rgb"))
        color: List[int]
        if isinstance(raw_color, str):
            color = list(_hex_to_rgb(raw_color, tuple(fallback_color)))
        elif isinstance(raw_color, (list, tuple)) and len(raw_color) >= 3:
            color = [int(max(0, min(255, round(float(c))))) for c in list(raw_color)[:3]]
        else:
            continue
        parsed.append((value, color))
    if not parsed:
        return []
    dedup: Dict[float, List[int]] = {}
    for value, color in parsed:
        dedup[float(value)] = list(color)
    ordered = sorted(dedup.items(), key=lambda kv: kv[0])
    return [{"value": float(v), "color": list(c)} for v, c in ordered]


def _default_gradient_stops() -> List[Dict[str, Any]]:
    from_defaults = _normalize_gradient_stop_entries(DEFAULT_SETTINGS.get("gradient_stops"))
    if len(from_defaults) >= 2:
        return from_defaults
    return _normalize_gradient_stop_entries(
        [
            {"value": float(DEFAULT_SETTINGS.get("max_negative", -2)), "color": list(DEFAULT_SETTINGS.get("negative_color", (2, 81, 150)))},
            {"value": 0.0, "color": [255, 255, 255]},
            {"value": float(DEFAULT_SETTINGS.get("max_positive", 2)), "color": list(DEFAULT_SETTINGS.get("positive_color", (253, 179, 56)))},
        ]
    )


def _normalize_gradient_stops_with_fallback(gradient_stops: Any) -> List[Dict[str, Any]]:
    normalized = _normalize_gradient_stop_entries(gradient_stops)
    if len(normalized) >= 2:
        return normalized
    return _default_gradient_stops()


def _outline_stops_from_settings(settings):
    node_stops = _normalize_gradient_stops_with_fallback(settings.get("gradient_stops"))
    if settings.get("outline_use_node_gradient", True):
        return node_stops
    outline_stops = _normalize_gradient_stop_entries(settings.get("outline_gradient_stops"))
    return outline_stops if len(outline_stops) >= 2 else node_stops


def _gradient_color_from_stops(value: float, gradient_stops: List[Dict[str, Any]]) -> List[int]:
    if not gradient_stops:
        return [128, 128, 128]
    if value <= float(gradient_stops[0]["value"]):
        return list(gradient_stops[0]["color"])
    if value >= float(gradient_stops[-1]["value"]):
        return list(gradient_stops[-1]["color"])
    for idx in range(len(gradient_stops) - 1):
        left = gradient_stops[idx]
        right = gradient_stops[idx + 1]
        left_v = float(left["value"])
        right_v = float(right["value"])
        if value < left_v or value > right_v:
            continue
        if right_v == left_v:
            return list(right["color"])
        t = (value - left_v) / (right_v - left_v)
        left_c = list(left["color"])
        right_c = list(right["color"])
        return [
            int(max(0, min(255, round((1 - t) * left_c[c_idx] + t * right_c[c_idx]))))
            for c_idx in range(3)
        ]
    return list(gradient_stops[-1]["color"])


def _compute_gradient_color(
    value: Optional[float],
    neg: Sequence[int],
    pos: Sequence[int],
    max_neg: float,
    max_pos: float,
    gradient_stops: Optional[List[Dict[str, Any]]] = None,
) -> Optional[List[int]]:
    if value is None:
        return [128, 128, 128]
    try:
        value = float(value)
    except (TypeError, ValueError, OverflowError):
        return [128, 128, 128]
    if math.isnan(value):
        return [128, 128, 128]
    stops = _normalize_gradient_stop_entries(gradient_stops or [])
    if len(stops) >= 2:
        return _gradient_color_from_stops(float(value), stops)
    white = (255, 255, 255)
    neg = _rgb_tuple_to_list(neg)
    pos = _rgb_tuple_to_list(pos)
    if value < 0:
        denom = abs(max_neg) if max_neg else 1.0
        t = min(abs(value) / denom, 1.0)
        r = int((1 - t) * white[0] + t * neg[0])
        g = int((1 - t) * white[1] + t * neg[1])
        b = int((1 - t) * white[2] + t * neg[2])
    else:
        denom = max_pos if max_pos else 1.0
        if denom <= 0:
            denom = 1.0
        t = min(value / denom, 1.0)
        r = int((1 - t) * white[0] + t * pos[0])
        g = int((1 - t) * white[1] + t * pos[1])
        b = int((1 - t) * white[2] + t * pos[2])
    return [r, g, b]


def _apply_color_overrides(payload: Dict[str, Any], color_override: Dict[str, Any]) -> None:
    protein_data = payload.get("protein_data") or {}
    neg = color_override.get("negative_color")
    pos = color_override.get("positive_color")
    max_neg = _coerce_float(color_override.get("max_negative")) or DEFAULT_SETTINGS["max_negative"]
    max_pos = _coerce_float(color_override.get("max_positive")) or DEFAULT_SETTINGS["max_positive"]
    gradient_stops = _normalize_gradient_stop_entries(color_override.get("gradient_stops"))
    outline_stops = _outline_stops_from_settings(color_override)
    black_protein_outlines = bool(color_override.get("use_black_protein_outlines", False))
    layout = color_override.get("input_layout", "basic")
    sig_source = color_override.get("significance_source", "p_q")
    sig_threshold = float(color_override.get("significance_threshold", 0.05))
    sig_fold_cutoff = (float(color_override.get("significance_fold_cutoff", 1.0))
                       if color_override.get("significance_fold_cutoff_enabled") and sig_source == "p_q" else None)
    significance_outline_color = color_override.get("significance_outline_color", (179, 40, 48))
    for protein in protein_data.values():
        _recolor_entry(protein, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops,
                       outline_gradient_stops=outline_stops, black_outlines=black_protein_outlines,
                       layout=layout, sig_source=sig_source, sig_threshold=sig_threshold,
                       significance_outline_color=significance_outline_color, sig_fold_cutoff=sig_fold_cutoff)
        ptms = protein.get("PTMs") or {}
        for ptm in ptms.values():
            _recolor_entry(ptm, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops,
                           outline_gradient_stops=outline_stops,
                           layout=layout, sig_source=sig_source, sig_threshold=sig_threshold,
                           significance_outline_color=significance_outline_color, sig_fold_cutoff=sig_fold_cutoff)
    # Kinase-substrate nodes can render role-specific PTM subsets. These are
    # separate entry objects from protein_data's accession-wide catalog, so
    # recolor them explicitly (including significance outlines).
    for protbox in payload.get("protbox_data") or []:
        if not isinstance(protbox, dict):
            continue
        for ptm in (protbox.get("ptm_data") or {}).values():
            _recolor_entry(ptm, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops,
                           outline_gradient_stops=outline_stops,
                           layout=layout, sig_source=sig_source, sig_threshold=sig_threshold,
                           significance_outline_color=significance_outline_color, sig_fold_cutoff=sig_fold_cutoff)
    for compound in payload.get("compound_data") or []:
        _recolor_entry(compound, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops,
                       outline_gradient_stops=outline_stops,
                       layout=layout, sig_source=sig_source, sig_threshold=sig_threshold,
                       significance_outline_color=significance_outline_color, sig_fold_cutoff=sig_fold_cutoff)
    for compound in (payload.get("_global_metabolite_catalog") or {}).values():
        _recolor_entry(compound, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops,
                       outline_gradient_stops=outline_stops,
                       layout=layout, sig_source=sig_source, sig_threshold=sig_threshold,
                       significance_outline_color=significance_outline_color, sig_fold_cutoff=sig_fold_cutoff)

    def recolor_cst(value, black_outlines=False):
        if isinstance(value, list):
            for item in value:
                recolor_cst(item, black_outlines)
        elif isinstance(value, dict):
            _recolor_entry(value, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops,
                           outline_gradient_stops=outline_stops, black_outlines=black_outlines,
                           layout=layout, sig_source=sig_source, sig_threshold=sig_threshold,
                           significance_outline_color=significance_outline_color, sig_fold_cutoff=sig_fold_cutoff)
            for key, child in list(value.items()):
                recolor_cst(child, False if key in {"auto_ptm_payload", "PTMs"} else black_outlines)
            if "fc_color_1" in value:
                rgb = value["fc_color_1"]
                for key in ("fill", "fillColor"):
                    if key in value:
                        value[key] = f"rgb({rgb[0]}, {rgb[1]}, {rgb[2]})"
            if "outline_color_1" in value and "stroke" in value:
                rgb = value["outline_color_1"]
                value["stroke"] = f"rgb({rgb[0]}, {rgb[1]}, {rgb[2]})"

    cst = payload.get("_cst_payload")
    if isinstance(cst, dict):
        recolor_cst(cst, black_protein_outlines)
        cst["use_black_protein_outlines"] = black_protein_outlines
        cst.setdefault("legend_config", {})["stops"] = gradient_stops


def _recolor_entry(
    entry: Dict[str, Any],
    neg: Sequence[int],
    pos: Sequence[int],
    max_neg: float,
    max_pos: float,
    gradient_stops: Optional[List[Dict[str, Any]]] = None,
    outline_gradient_stops: Optional[List[Dict[str, Any]]] = None,
    black_outlines: bool = False,
    layout: str = "basic",
    sig_source: str = "p_q",
    sig_threshold: float = 0.05,
    sig_fold_cutoff: Optional[float] = None,
    significance_outline_color: Sequence[int] = (179, 40, 48),
) -> None:
    if not isinstance(entry, dict) or entry.get("ptm_only_protein"):
        return
    for key, value in list(entry.items()):
        if not key.startswith("fold_change_"):
            continue
        try:
            idx = key.rsplit("_", 1)[1]
        except IndexError:
            continue
        fc_value = _coerce_float(value)
        new_color = _compute_gradient_color(fc_value, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops)
        if new_color is not None:
            entry[f"fc_color_{idx}"] = new_color
    for key, value in list(entry.items()):
        if not key.startswith("outline_fold_change_"):
            continue
        idx = key.rsplit("_", 1)[-1]
        outline_value = _coerce_float(value)
        entry[f"outline_color_{idx}"] = (
            _compute_gradient_color(outline_value, neg, pos, max_neg, max_pos,
                                    gradient_stops=outline_gradient_stops if outline_gradient_stops is not None else gradient_stops)
            if not black_outlines and outline_value is not None and math.isfinite(outline_value)
            else [0, 0, 0]
        )
    zero_color = _compute_gradient_color(0.0, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops) or [255, 255, 255]
    apply_layout_colors(entry, layout, sig_source, sig_threshold, zero_color,
                        _rgb_tuple_to_list(neg), _rgb_tuple_to_list(pos),
                        _rgb_tuple_to_list(significance_outline_color), fold_change_cutoff=sig_fold_cutoff)


def _hex_to_rgb(value: str, fallback: Tuple[int, int, int]) -> Tuple[int, int, int]:
    if not value:
        return fallback
    value = value.strip().lstrip("#")
    if len(value) == 6:
        try:
            r = int(value[0:2], 16)
            g = int(value[2:4], 16)
            b = int(value[4:6], 16)
            return (r, g, b)
        except Exception:
            return fallback
    return fallback


def _color_picker_input(input_id: str, label: str, default_hex: str, picker_width: str = "100%"):
    picker_id = f"{input_id}_picker"
    hidden_input = ui.input_text(input_id, label, value=default_hex, width="100%")
    hidden_wrapper = ui.div({"style": "display:none;"}, hidden_input)
    picker = ui.tags.input(
        {
            "id": picker_id,
            "type": "color",
            "value": default_hex,
            "class": "form-control gradient-color-input",
            "style": f"width:{picker_width};height:32px;padding:0;",
        }
    )
    script = ui.tags.script(
        f"""
        (function(){{
            const picker = document.getElementById('{picker_id}');
            const hidden = document.getElementById('{input_id}');
            if (!picker || !hidden) return;
            const sync = (val) => {{
                hidden.value = val;
                hidden.dispatchEvent(new Event('input', {{ bubbles: true }}));
            }};
            picker.addEventListener('input', () => sync(picker.value || ''));
            const copyHiddenToPicker = () => {{
                if ((hidden.value || '') !== (picker.value || '')) {{
                    picker.value = hidden.value || '{default_hex}';
                }}
            }};
            hidden.addEventListener('input', copyHiddenToPicker);
            hidden.addEventListener('change', copyHiddenToPicker);
            // Fallback poll in case Shiny updates the value without firing input/change
            let lastVal = hidden.value;
            setInterval(() => {{
                if (hidden.value !== lastVal) {{
                    lastVal = hidden.value;
                    copyHiddenToPicker();
                }}
            }}, 300);
            // initialize both directions on load
            const startVal = hidden.value || picker.value || '{default_hex}';
            picker.value = startVal;
            sync(startVal);
        }})();
        """
    )
    return ui.div(
        {"class": "gradient-color-field"},
        ui.tags.label({"for": picker_id}, label),
        picker,
        hidden_wrapper,
        script,
    )


def _to_int(value: Any, fallback: int) -> int:
    try:
        if value in (None, ""):
            return fallback
        return int(value)
    except (TypeError, ValueError):
        return fallback


def _to_float(value: Any, fallback: float) -> float:
    try:
        if value in (None, ""):
            return fallback
        return float(value)
    except (TypeError, ValueError):
        return fallback


def _to_bool(value: Any, fallback: bool) -> bool:
    if value in (None, ""):
        return fallback
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    if isinstance(value, str):
        lowered = value.strip().lower()
        if lowered in {"true", "1", "yes", "on", "t"}:
            return True
        if lowered in {"false", "0", "no", "off", "f"}:
            return False
    return fallback


def _get_input_value(input, name: str):  # type: ignore[override]
    try:
        return getattr(input, name)()
    except Exception:
        return None


def _send_custom_message(session, name: str, payload: Dict[str, Any]) -> None:
    try:
        result = session.send_custom_message(name, payload)
        if asyncio.iscoroutine(result):
            asyncio.create_task(result)
    except Exception:
        return


def _resolve_species(selection: Any) -> Tuple[str, Dict[str, str]]:
    key = str(selection).strip().lower() if selection else DEFAULT_SPECIES
    info = SPECIES_CHOICES.get(key, SPECIES_CHOICES[DEFAULT_SPECIES])
    return key, info


def _normalize_pathway_id(raw_value: str, species_code: str) -> str:
    if not raw_value:
        return ""
    cleaned = raw_value.strip()
    if "|" in cleaned:
        cleaned = cleaned.split("|", 1)[0].strip()
    if " " in cleaned:
        cleaned = cleaned.split(" ", 1)[0].strip()
    digit_match = re.search(r"(\d{5})", cleaned)
    if digit_match:
        return f"{species_code}{digit_match.group(1)}"
    try:
        pattern = re.compile(cleaned, re.IGNORECASE)
    except re.error:
        return cleaned
    for opt in _get_kegg_pathway_options_for_species(species_code):
        species_id = f"{species_code}{opt['digits']}"
        search_target = f"{species_id} | {opt['raw_id']} | {opt['name']}"
        if pattern.search(search_target):
            return species_id
    return cleaned

def collect_settings(input, cfg: Dict[str, Any], *, example_settings: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    prefix = cfg["key"]

    def _get(name: str, fallback: Any) -> Any:
        value = _get_input_value(input, _prefixed_id(prefix, name))
        if value in (None, ""):
            return fallback
        return value

    example_settings = example_settings or {}
    example_layout = example_settings.get("layout_options", {})
    species_key, species_info = _resolve_species(example_settings.get("species", _get_input_value(input, "input_species")))
    species_code = species_info["code"]
    species_label = species_info.get("label") or species_key
    species_full = species_info.get("species") or species_label

    raw_pathway_value = _get_input_value(input, _prefixed_id(prefix, "pathway_id"))
    if raw_pathway_value in (None, "") and prefix != "web":
        raw_pathway_value = DEFAULT_SETTINGS["pathway_id"]
    raw_pathway_input = str(raw_pathway_value or "")
    pathway_source = DEFAULT_SETTINGS["pathway_source"]
    if prefix == "web":
        pathway_source = str(_get_input_value(input, _prefixed_id(prefix, "pathway_source_choice")) or "wikipathways").strip().lower()
        cleaned_input = raw_pathway_input.strip()
        if pathway_source == "kegg":
            normalized = _normalize_pathway_id(cleaned_input, species_code)
            pathway_id = (normalized or cleaned_input or DEFAULT_SETTINGS["pathway_id"]).lower()
        else:
            if cleaned_input.lower().startswith("wp"):
                cleaned_input = f"WP{cleaned_input[2:]}"
            pathway_id = cleaned_input.upper()
    else:
        pathway_source = "kegg"
        pathway_id = _normalize_pathway_id(raw_pathway_input, species_code) or DEFAULT_SETTINGS["pathway_id"]

    overrides: Dict[str, Any] = {}
    overrides["pathway_id"] = pathway_id
    overrides["pathway_source"] = pathway_source
    overrides["protein_match_mode"] = "uniprot_id"
    overrides["protein_selection_option"] = DEFAULT_SETTINGS["protein_selection_option"]
    overrides["ptm_selection_option"] = DEFAULT_SETTINGS["ptm_selection_option"]
    global_ptm_max = _to_int(_get_input_value(input, "settings_ptm_max_display"), DEFAULT_SETTINGS["ptm_max_display"])
    overrides["ptm_max_display"] = global_ptm_max
    overrides["use_original_protbox_size"] = True
    overrides["use_original_wiki_metabolite_shapes"] = _to_bool(
        _get_input_value(input, "settings_original_wiki_metabolite_shapes"),
        DEFAULT_SETTINGS["use_original_wiki_metabolite_shapes"],
    )
    # The example locks the input layout, but viewers still use the session's mode.
    multi_comparison = _get_input_value(input, "settings_temporal_mode" if example_settings else "input_multi_comparison")
    if multi_comparison is None and not example_settings:
        multi_comparison = _get_input_value(input, "settings_temporal_mode")
    default_multi_comparison = example_layout.get("multi_comparison", DEFAULT_SETTINGS.get("temporal_mode", False))
    overrides["temporal_mode"] = _to_bool(multi_comparison, default_multi_comparison)
    # Multi-Comparison PTM label and icon outside the PTM (docs/multi_comparison_ptm_labels_outside_plan.md).
    overrides["mc_ptm_text_outside"] = overrides["temporal_mode"] and _to_bool(
        _get_input_value(input, "settings_mc_ptm_text_outside"), False)
    layout = str(example_layout.get("layout", _get_input_value(input, "input_layout")) or "basic")
    overrides["input_layout"] = layout if layout in {"basic", "two_dimensions", "outline_significance", "static_significance"} else "basic"
    overrides["significance_source"] = str(example_layout.get("significance_source", _get_input_value(input, "input_significance_source")) or "p_q")
    overrides["significance_threshold"] = _coerce_float(example_layout.get("threshold", _get_input_value(input, "input_significance_threshold")))
    if overrides["significance_threshold"] is None:
        overrides["significance_threshold"] = 0.05
    overrides["significance_fold_cutoff_enabled"] = _to_bool(
        example_layout.get("fold_cutoff_enabled", _get_input_value(input, "input_significance_fold_cutoff_enabled")), False)
    overrides["significance_fold_cutoff"] = _coerce_float(
        example_layout.get("fold_cutoff", _get_input_value(input, "input_significance_fold_cutoff")))
    if overrides["significance_fold_cutoff"] is None or overrides["significance_fold_cutoff"] < 0:
        overrides["significance_fold_cutoff"] = 1.0
    overrides["significance_outline_color"] = _hex_to_rgb(
        _get_input_value(input, "settings_significance_outline_color")
        or _rgb_tuple_to_hex(DEFAULT_SETTINGS.get("significance_outline_color", (179, 40, 48))),
        DEFAULT_SETTINGS.get("significance_outline_color", (179, 40, 48)),
    )
    overrides["show_background_image"] = _to_bool(_get("show_background_image", _bool_default(cfg, "show_background_image")), _bool_default(cfg, "show_background_image"))
    overrides["display_types"] = list(DEFAULT_SETTINGS.get("display_types", []))
    overrides["show_groups"] = _to_bool(
        _get_input_value(input, "settings_show_groups"),
        _bool_default(cfg, "show_groups"),
    )
    if DEBUG_UI_ENABLED:
        overrides["debug_mode"] = _to_bool(
            _get_input_value(input, "settings_debug_mode"),
            False,
        )
    else:
        overrides["debug_mode"] = False
    overrides["show_multi_protein_indicator"] = _to_bool(
        _get_input_value(input, "settings_show_multi_protein_indicator"),
        _bool_default(cfg, "show_multi_protein_indicator"),
    )
    overrides["show_arrows"] = _to_bool(_get("show_arrows", _bool_default(cfg, "show_arrows")), _bool_default(cfg, "show_arrows"))
    overrides["show_text_boxes"] = _to_bool(_get("show_text_boxes", _bool_default(cfg, "show_text_boxes")), _bool_default(cfg, "show_text_boxes"))
    overrides["mode"] = str(cfg.get("mode", "analysis")).strip().lower()
    overrides["simple_kegg_mode"] = _to_bool(_get_input_value(input, _prefixed_id(prefix, "simple_kegg_mode")), prefix == "web")
    overrides["bg_scale"] = DEFAULT_WIKIPATHWAYS_BG_SCALE
    overrides["bg_offset_x"] = DEFAULT_WIKIPATHWAYS_BG_OFFSET_X
    overrides["bg_offset_y"] = DEFAULT_WIKIPATHWAYS_BG_OFFSET_Y
    legacy_neg = _hex_to_rgb(
        _get_input_value(input, "settings_negative_color") or _rgb_tuple_to_hex(DEFAULT_SETTINGS["negative_color"]),
        DEFAULT_SETTINGS["negative_color"],
    )
    legacy_pos = _hex_to_rgb(
        _get_input_value(input, "settings_positive_color") or _rgb_tuple_to_hex(DEFAULT_SETTINGS["positive_color"]),
        DEFAULT_SETTINGS["positive_color"],
    )
    legacy_max_neg = _to_float(
        _get_input_value(input, "settings_max_negative"), DEFAULT_SETTINGS["max_negative"]
    )
    legacy_max_pos = _to_float(
        _get_input_value(input, "settings_max_positive"), DEFAULT_SETTINGS["max_positive"]
    )
    stops_payload = _get_input_value(input, "settings_gradient_stops_json")
    parsed_stops: List[Dict[str, Any]] = []
    if isinstance(stops_payload, dict):
        parsed_stops = _normalize_gradient_stop_entries(stops_payload.get("rows"))
    elif isinstance(stops_payload, str) and stops_payload.strip():
        try:
            payload_obj = json.loads(stops_payload)
            if isinstance(payload_obj, dict):
                parsed_stops = _normalize_gradient_stop_entries(payload_obj.get("rows"))
            elif isinstance(payload_obj, list):
                parsed_stops = _normalize_gradient_stop_entries(payload_obj)
        except Exception:
            parsed_stops = []
    if len(parsed_stops) < 2:
        parsed_stops = _normalize_gradient_stop_entries(
            [
                {"value": legacy_max_neg, "color": list(legacy_neg)},
                {"value": 0.0, "color": [255, 255, 255]},
                {"value": legacy_max_pos, "color": list(legacy_pos)},
            ]
        )
    if len(parsed_stops) < 2:
        parsed_stops = _default_gradient_stops()
    min_stop = parsed_stops[0]
    max_stop = parsed_stops[-1]
    overrides["gradient_stops"] = parsed_stops
    overrides["outline_use_node_gradient"] = _to_bool(_get_input_value(input, "settings_outline_use_node_gradient_saved"), True)
    outline_payload = _get_input_value(input, "settings_outline_gradient_stops_json")
    try:
        outline_payload = json.loads(outline_payload) if isinstance(outline_payload, str) and outline_payload.strip() else outline_payload
    except (TypeError, ValueError):
        outline_payload = None
    overrides["outline_gradient_stops"] = _normalize_gradient_stop_entries(
        outline_payload.get("rows") if isinstance(outline_payload, dict) else outline_payload
    )
    overrides["outline_gradient_stops"] = _outline_stops_from_settings(overrides)
    # Label colors that follow the fold change (docs/label_color_thresholds_plan.md).
    overrides["label_color_rules"] = normalize_label_color_rules(_get_input_value(input, "settings_label_color_rules_json"))

    overrides["negative_color"] = tuple(int(v) for v in list(min_stop.get("color", legacy_neg))[:3])
    overrides["positive_color"] = tuple(int(v) for v in list(max_stop.get("color", legacy_pos))[:3])
    overrides["max_negative"] = float(min_stop.get("value", legacy_max_neg))
    overrides["max_positive"] = float(max_stop.get("value", legacy_max_pos))
    overrides["prot_label_font"] = DEFAULT_SETTINGS["prot_label_font"]
    overrides["prot_label_size"] = DEFAULT_SETTINGS["prot_label_size"]
    overrides["ptm_label_font"] = DEFAULT_SETTINGS["ptm_label_font"]
    overrides["ptm_label_color"] = DEFAULT_SETTINGS["ptm_label_color"]
    overrides["ptm_label_size"] = DEFAULT_SETTINGS["ptm_label_size"]
    overrides["ptm_circle_radius"] = DEFAULT_SETTINGS["ptm_circle_radius"]
    overrides["ptm_circle_spacing"] = DEFAULT_SETTINGS["ptm_circle_spacing"]
    overrides["prot_outline_width"] = DEFAULT_SETTINGS.get("prot_outline_width", 1)
    overrides["ptm_outline_width"] = DEFAULT_SETTINGS.get("ptm_outline_width", 1)
    overrides["use_black_protein_outlines"] = _to_bool(
        _get_input_value(input, "settings_use_black_protein_outlines"),
        DEFAULT_SETTINGS.get("use_black_protein_outlines", False),
    )
    if not overrides["outline_use_node_gradient"]:
        overrides["use_black_protein_outlines"] = False
    overrides["protein_tooltip_columns"] = list(DEFAULT_SETTINGS["protein_tooltip_columns"])
    overrides["include_psp_tooltips"] = bool(_get_input_value(input, "settings_include_psp_tooltips"))
    overrides["species"] = species_label
    overrides["species_code"] = species_code
    overrides["_species_full_name"] = species_full
    # Default to KEGG gene IDs; will override to UniProt for non-KEGG later when dataset headers are known.
    overrides["hsa_id_column"] = "KEGG_Gene_ID"
    # Use KEGG column added during upload-time annotation
    overrides["hsa_id_column"] = "KEGG_Gene_ID"
    return overrides


def _empty_ks_index() -> Dict[str, Any]:
    return {
        "kinases": {},
        "substrates": {},
        "ptms_by_uniprot": {},
        "ptm_headers": [],
        "prot_gene_map": {},
    }


PTM_POSITION_PRIORITY = ["W1", "W2", "E1", "E2", "N1", "S1", "N2", "S2", "N3", "S3", ]
PTM_LABEL_DEFAULTS: Dict[str, Tuple[float, float, str]] = {
    "N1": (-5, -5, "right"), # -5, -5,
    "N2": (0, -11, "center"),
    "N3": (5, -5, "left"), # 5, -5,
    "S1": (-3, 5, "right"),
    "S2": (0, 12, "center"),
    "S3": (3, 5, "left"),
    "W1": (-5, -2, "right"),
    "W2": (-5, 2, "right"),
    "E1": (5, -2, "left"), # 3, -2
    "E2": (5, 2, "left"),   # 3, 2
}

KS_VERTICAL_SPACING = 25
KS_LAYOUT_GAP_X_DEFAULT = 240.0
KS_LAYOUT_CENTER_X_DEFAULT = 260.0
KS_LAYOUT_CENTER_Y_DEFAULT = 200.0
KS_CONCENTRIC_SPACE_DEFAULT = 70.0
KS_CONCENTRIC_RADIUS_DEFAULT = 220.0
KS_CONCENTRIC_ARROW_STOP_DEFAULT = 50.0


def _compute_ptm_position(
    pos_key: str, x: float, y: float, width: float, height: float, spacing: float
) -> Tuple[float, float]:
    half = spacing * 0.5
    positions = {
        "N1": (x + width * 0.2, y - spacing),
        "N2": (x + width * 0.5, y - spacing),
        "N3": (x + width * 0.8, y - spacing),
        "S1": (x + width * 0.2, y + height + spacing),
        "S2": (x + width * 0.5, y + height + spacing),
        "S3": (x + width * 0.8, y + height + spacing),
        "W1": (x - spacing, y + height * 0.33 - half),
        "W2": (x - spacing, y + height * 0.66 + half),
        "E1": (x + width + spacing, y + height * 0.33 - half),
        "E2": (x + width + spacing, y + height * 0.66 + half),
    }
    return positions.get(pos_key, (x, y))


def _gradient_color_from_fold(
    fold_value: Any,
    negative_color: Sequence[float],
    positive_color: Sequence[float],
    max_negative: float,
    max_positive: float,
    gradient_stops: Optional[List[Dict[str, Any]]] = None,
) -> List[int]:
    try:
        if fold_value in (None, "", False):
            return [128, 128, 128]
        fold = float(fold_value)
    except (TypeError, ValueError):
        return [128, 128, 128]
    if not math.isfinite(fold):
        return [128, 128, 128]
    stops = _normalize_gradient_stop_entries(gradient_stops or [])
    if len(stops) >= 2:
        return _gradient_color_from_stops(float(fold), stops)
    neg = [int(v) for v in negative_color][:3]
    pos = [int(v) for v in positive_color][:3]
    neg_limit = abs(max_negative) if max_negative else 1.0
    pos_limit = max_positive if max_positive else 1.0
    pos_limit = pos_limit if pos_limit != 0 else 1.0
    white = (255, 255, 255)
    if fold < 0:
        t = min(abs(fold) / neg_limit, 1.0)
        return [int((1 - t) * white[i] + t * neg[i]) for i in range(3)]
    t = min(fold / pos_limit, 1.0)
    return [int((1 - t) * white[i] + t * pos[i]) for i in range(3)]

def _normalize_fc_suffix(header: str) -> str:
    value = str(header or "").strip()
    if ":" in value:
        value = value.split(":", 1)[1]
    return re.sub(r"\s+", " ", value.strip()).lower()

def _outline_column_map(headers: Sequence[str]) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for col in headers or []:
        col_str = str(col)
        if col_str.strip().lower().startswith("o:"):
            key = _normalize_fc_suffix(col_str)
            if key:
                mapping[key] = col_str
    return mapping

def _resolve_outline_columns(main_columns: Sequence[str], headers: Sequence[str]) -> List[Optional[str]]:
    outline_map = _outline_column_map(headers)
    return [outline_map.get(_normalize_fc_suffix(col)) for col in main_columns or []]


CUSTOM_STYLES = ui.tags.style(
    """
    .pathway-search-wrapper { position: relative; margin-bottom: 0.25rem; }
    .pathway-search-wrapper input.form-control { padding-right: 2.5rem; border-radius: 999px; }
    .pathway-results { position: absolute; top: calc(100% + 4px); left: 0; right: 0; max-height: 220px; overflow-y: auto;
        background: #ffffff; border: 1px solid #cbd3dd; border-radius: 12px; list-style: none; margin: 0;
        padding: 0; box-shadow: 0 18px 32px rgba(17, 24, 39, 0.18); z-index: 1030; }
    .pathway-result-item { padding: 0.55rem 0.9rem; cursor: pointer; border-top: 1px solid #eef1f5; font-size: 0.92rem; }
    .pathway-result-item:first-child { border-top: none; border-radius: 12px 12px 0 0; }
    .pathway-result-item:last-child { border-radius: 0 0 12px 12px; }
    .pathway-result-item:hover { background-color: #eef5ff; }
    .pathway-result-item.active { background-color: #dbe8ff; font-weight: 600; }
    .pathway-search-empty, .pathway-search-error { margin-top: 0.35rem; font-size: 0.85rem; color: #6b7280; padding-left: 0.2rem; }
    .pathway-search-error { color: #b91c1c; }
    .gradient-form label { font-weight: 600; font-size: 0.85rem; margin-bottom: 0.3rem; display: block; }
    .gradient-form input[type="color"] { width: 100%; height: 42px; padding: 0; border: 1px solid #cbd3dd;
        border-radius: 12px; background: none; box-shadow: inset 0 0 6px rgba(17, 24, 39, 0.08); }
    .gradient-preview { margin-top: 1rem; border-radius: 12px; border: 1px solid #cbd3dd; height: 42px;
        display: flex; align-items: center; justify-content: space-between; padding: 0 0.85rem; color: #111827;
        font-weight: 600; letter-spacing: 0.02em; }
    .gradient-preview span { background-color: rgba(255, 255, 255, 0.8); padding: 0.2rem 0.45rem;
        border-radius: 6px; font-size: 0.85rem; }
    #settings_max_negative, #settings_max_positive { height: 48px; font-size: 1rem; }
    #settings_gradient_preview .gradient-preview { margin-top: 0.5rem; }
    .gradient-table-wrap { margin-top: 8px; border: 1px solid #d5dde7; border-radius: 12px; overflow: hidden; background: #fff; }
    .gradient-table { width: 100%; border-collapse: collapse; table-layout: fixed; }
    .gradient-table thead th { background: #f8fafc; color: #334155; font-size: 12px; font-weight: 700; padding: 8px 10px; border-bottom: 1px solid #e5e7eb; }
    .gradient-table tbody td { padding: 8px 10px; border-bottom: 1px solid #eef2f7; vertical-align: middle; }
    .gradient-table thead th:last-child, .gradient-table tbody td:last-child { width: 42px; padding-left: 4px; padding-right: 4px; text-align: center; }
    .gradient-table tbody tr:last-child td { border-bottom: none; }
    .gradient-table .mk-grad-value { width: 100%; height: 34px; border: 1px solid #cbd5e1; border-radius: 8px; padding: 0 8px; font-size: 13px; }
    .gradient-table .mk-grad-color { width: 100%; height: 34px; border: 1px solid #cbd5e1; border-radius: 8px; padding: 0; background: transparent; }
    .mk-grad-remove { width: 26px; height: 26px; border: 0; border-radius: 7px; background: transparent; color: #64748b; font-size: 19px; line-height: 1; cursor: pointer; }
    .mk-grad-remove:hover { background: #fee2e2; color: #b91c1c; }
    .mk-export-spinner { display: inline-flex; align-items: center; gap: 6px; font-size: 12px; color: #1f2937; }
    .mk-export-spinner::before { content: ""; width: 14px; height: 14px; border: 2px solid #cbd5e1;
        border-top-color: #1f2937; border-radius: 50%; animation: mk-spin 0.8s linear infinite; }
    .web-load-spinner { display: none; align-items: center; gap: 6px; font-size: 12px; color: #1f2937; white-space: nowrap; }
    .web-load-spinner::before { content: ""; width: 14px; height: 14px; border: 2px solid #cbd5e1;
        border-top-color: #1f2937; border-radius: 50%; animation: mk-spin 0.8s linear infinite; }
    .web-load-spinner.active { display: inline-flex; }
    .web-load-error { display: inline-flex; align-items: center; font-size: 12px; font-weight: 700; color: #b91c1c; max-width: 520px;
        line-height: 1.35; }
    @keyframes mk-spin { to { transform: rotate(360deg); } }
    .mode-controls { margin-top: 0.75rem; padding-top: 0.75rem; padding-bottom: 0.75rem;
        border-top: 1px solid #e5e7eb; border-bottom: 1px solid #e5e7eb; margin-bottom: 0.75rem; }
    .mode-controls .shiny-input-container { margin-bottom: 0; }
    .mode-controls label.control-label { font-weight: 700; font-size: 0.92rem; color: #1f2937; }
    .mode-controls .form-check { display: flex; align-items: center; gap: 0.5rem; margin-bottom: 0.35rem;
        padding: 0.35rem 0.55rem; border-radius: 10px; border: 1px solid transparent; transition: background 0.15s ease, border 0.15s ease; }
    .mode-controls .form-check:hover { background-color: #f3f4f6; border-color: #d1d5db; }
    .mode-controls .form-check-input { width: 1.1rem; height: 1.1rem; border-radius: 999px; }
    .mode-controls .form-check-input:checked { background-color: #2563eb; border-color: #2563eb; }
    .mode-control-disabled { opacity: 0.5; }
    .ks-search-row { display: flex; gap: 8px; align-items: flex-end; margin-bottom: 0.5rem; }
    .ks-search-row .selectize-control { flex: 1; }
    .ks-search-row .form-control { width: 100%; }
    .ks-mode-toggle { display: flex; flex-direction: column; gap: 4px; }
    .ks-mode-toggle .form-check { display: flex; align-items: center; padding: 10px 14px; margin: 0;
        border: 1px solid #cbd3dd; border-radius: 10px; background: #f8fafc; cursor: pointer; }
    .ks-mode-toggle .form-check-input { width: 1.2rem; height: 1.2rem; margin-right: 8px; }
    .ks-mode-toggle .form-check-input:checked { background-color: #2563eb; border-color: #2563eb; }
    .ks-mode-toggle .form-check:hover { border-color: #2563eb; }
    .ks-filter-button { display: inline-flex; align-items: center; gap: 6px; padding: 8px 12px; border-radius: 10px;
        border: 1px solid #cbd3dd; background: #eef2ff; color: #1e3a8a; font-weight: 600; cursor: pointer; }
    .ks-filter-button:hover { background: #e0e7ff; }
    .ks-filter-panel { position: relative; margin-top: 8px; }
    .ks-filter-popup { position: absolute; z-index: 20; min-width: 320px; background: #fff; border: 1px solid #d4d7dd;
        box-shadow: 0 14px 32px rgba(0,0,0,0.18); border-radius: 12px; padding: 12px; display: none; }
    .ks-filter-popup.active { display: block; }
    .ks-evidence-toggle { margin-bottom: 8px; }
    .ks-evidence-toggle .shiny-input-checkboxgroup { margin-bottom: 0; }
    .ks-evidence-toggle .shiny-options-group { display: flex; flex-wrap: wrap; gap: 8px; }
    .ks-evidence-toggle .checkbox { margin: 0; }
    .ks-evidence-toggle .checkbox label {
        display: inline-flex; align-items: center; gap: 6px; padding: 8px 12px;
        border: 1px solid #d4d7dd; border-radius: 10px; background: #f8fafc; cursor: pointer;
        font-weight: 600; color: #1f2937; transition: background 0.18s ease, border-color 0.18s ease;
    }
    .ks-evidence-toggle .checkbox label:hover { background: #eef2ff; border-color: #b7c4f6; }
    .ks-evidence-toggle input[type="checkbox"] { margin: 0; accent-color: #2563eb; }
    .ks-filter-row { display: flex; gap: 8px; flex-wrap: wrap; margin-bottom: 8px; }
    .ks-filter-row > * { flex: 1; min-width: 140px; }
    .ks-filter-disabled { opacity: 0.45; pointer-events: none; }
    .pathway-catalogue-header { display: flex; align-items: baseline; flex-wrap: wrap; gap: 6px 10px; }
    .pathway-catalogue-title { font-weight: 750; }
    .pathway-catalogue-context { color: #52647a; font-size: 0.9em; font-weight: 400; }
    .pathway-catalogue-context .shiny-html-output { display: inline; }
    .pathway-table-scroll { max-width: 100%; overflow-x: auto; }
    .pathway-table {
        --pathway-source-width: 110px;
        --pathway-name-width: 280px;
        --pathway-nes-width: 120px;
        width: calc(var(--pathway-source-width) + var(--pathway-name-width) + var(--pathway-nes-width) * var(--pathway-nes-columns));
        table-layout: fixed;
        margin-bottom: 0;
    }
    .pathway-table th, .pathway-table td { padding: 6px 8px; line-height: 1.25; vertical-align: middle; }
    .pathway-table tbody tr.table-active > td {
        --bs-table-bg-state: #dbeafe; --bs-table-active-bg: #dbeafe; background-color: #dbeafe;
    }
    .pathway-table th { white-space: nowrap; }
    .pathway-table th:nth-child(1),
    .pathway-table td:nth-child(1) { width: var(--pathway-source-width); }
    .pathway-table th:nth-child(2),
    .pathway-table td:nth-child(2) { width: var(--pathway-name-width); }
    .pathway-table th:nth-child(n+3),
    .pathway-table td:nth-child(n+3) { width: var(--pathway-nes-width); white-space: nowrap; }
    .pathway-table td:nth-child(2) > div {
        display: block;
        white-space: nowrap;
        overflow: hidden;
        text-overflow: ellipsis;
    }
    .pathway-table td:nth-child(2) > small {
        display: block;
        white-space: nowrap;
        overflow: hidden;
        text-overflow: ellipsis;
    }
    .pathway-table-hover-tooltip { display: none; position: fixed; left: 0; top: 0;
        max-width: 420px; padding: 8px 10px; border-radius: 10px; background: rgba(15, 23, 42, 0.96);
        color: #ffffff; font-size: 12px; line-height: 1.35; box-shadow: 0 14px 30px rgba(15, 23, 42, 0.28); z-index: 1200;
        pointer-events: none; white-space: normal; word-break: break-word; }
    .input-page-stack { display: flex; flex-direction: column; row-gap: 16px; width: 100%; }
    .input-page-row { width: 100%; }
    .mk-input-busy-overlay { position: fixed; inset: 0; z-index: 2200; display: none; align-items: center; justify-content: center;
        background: transparent; opacity: 1; pointer-events: auto; }
    .mk-input-busy-overlay.is-visible { display: flex; }
    .mk-input-busy-card { min-width: 280px; max-width: 360px; padding: 22px 24px; border-radius: 18px; background: #ffffff; opacity: 1;
        border: 1px solid #dbe2ea; box-shadow: 0 28px 60px rgba(15, 23, 42, 0.20); display: flex; align-items: center; gap: 14px; }
    .mk-input-busy-spinner { width: 28px; height: 28px; border: 3px solid #dbe5f0; border-top-color: #2563eb; border-radius: 50%;
        animation: mk-spin 0.8s linear infinite; flex: 0 0 auto; }
    .mk-input-busy-copy { min-width: 0; }
    .mk-input-busy-title { font-size: 15px; font-weight: 800; color: #0f172a; line-height: 1.2; }
    .mk-input-busy-text { margin-top: 4px; font-size: 12px; color: #475569; line-height: 1.45; }
    .input-run-btn {
        width: 100%;
        min-height: 48px;
        border: 0;
        border-radius: 14px;
        background: linear-gradient(180deg, #22c55e 0%, #16a34a 100%);
        color: #ffffff;
        font-size: 16px;
        font-weight: 800;
        letter-spacing: 0.01em;
        box-shadow: 0 12px 28px rgba(22, 163, 74, 0.24);
    }
    .input-run-btn:hover,
    .input-run-btn:focus {
        background: linear-gradient(180deg, #1fb956 0%, #15803d 100%);
        color: #ffffff;
    }
    .input-run-btn:disabled {
        opacity: 0.55;
        cursor: not-allowed;
        box-shadow: none;
    }
    .input-run-status {
        margin-top: 10px;
        font-size: 12px;
        line-height: 1.45;
        color: #475569;
        min-height: 34px;
        white-space: normal;
    }
    .input-run-status.is-error {
        color: #b91c1c;
        font-weight: 700;
    }
    .input-sample-download-row { display: inline-flex; align-items: center; gap: 8px; margin-top: 2px; }
    .input-sample-download-btn {
        width: 34px; height: 34px; min-width: 34px; padding: 0; border-radius: 10px;
        display: inline-flex; align-items: center; justify-content: center;
    }
    .input-sample-download-label { font-size: 12px; font-weight: 600; color: #334155; line-height: 1.2; }
    .input-preview-labeled-row { display: flex; align-items: stretch; gap: 14px; width: 100%; }
    .input-preview-side-label {
        flex: 0 0 160px;
        min-width: 160px;
        display: flex;
        align-items: center;
        justify-content: center;
        border-radius: 16px;
        border: 1px solid #d7e3f4;
        background: linear-gradient(180deg, #f8fbff 0%, #e8f0ff 100%);
        box-shadow: 0 12px 28px rgba(15, 23, 42, 0.08);
        color: #0f172a;
        font-size: 16px;
        font-weight: 800;
        letter-spacing: 0.12em;
        text-transform: uppercase;
    }
    .input-preview-side-label.is-protein { color: #1d4ed8; }
    .input-preview-side-label.is-ptm { color: #0f766e; }
    .input-preview-side-label.is-metabolite { color: #7c3aed; }
    .input-preview-table-wrap { flex: 1 1 auto; min-width: 0; }
    .input-preview-section { display: flex; flex-wrap: wrap; gap: 16px; align-items: flex-start; width: 100%; }
    .input-preview-panel { flex: 0 0 auto; min-width: 0; max-width: 100%; }
    .input-preview-wrap { display: inline-block; border: 1px solid #dbe2ea; border-radius: 14px; background: #ffffff; overflow-x: auto;
        box-shadow: 0 12px 28px rgba(15, 23, 42, 0.08); }
    .input-preview-table { margin: 0; min-width: max-content; width: auto; table-layout: fixed; }
    .input-preview-table thead th { background: #f8fafc; color: #0f172a; font-weight: 700; white-space: nowrap; }
    .input-preview-table thead th.input-preview-header-error { color: #b91c1c; }
    .input-preview-table tbody td { color: #334155; white-space: nowrap; }
    .input-preview-table th, .input-preview-table td { padding: 10px 12px; border-color: #e5e7eb;
        overflow: hidden; text-overflow: ellipsis; }
    .input-preview-guide-card { width: 1380px; min-width: 1080px; height: 252px; border: 1px solid #dbe2ea;
        border-radius: 16px; background: linear-gradient(180deg, #f8fbff 0%, #eef5ff 100%);
        box-shadow: 0 18px 36px rgba(15, 23, 42, 0.10); overflow: hidden; }
    .input-preview-guide-layout { display: block; height: 100%; }
    .input-preview-guide-body { display: grid; grid-template-columns: repeat(8, minmax(0, 1fr)); gap: 12px; padding: 16px 18px 16px 18px; height: 100%; }
    .input-preview-guide-pill { background: rgba(255,255,255,0.94); border: 1px solid #d7e3f4; border-radius: 12px; padding: 12px 14px; }
    .input-preview-guide-pill-title { font-size: 13px; font-weight: 700; color: #0f172a; margin-bottom: 6px; }
    .input-preview-guide-required { color: #dc2626; margin-left: 3px; font-weight: 800; }
    .input-preview-guide-pill-text { font-size: 12px; line-height: 1.45; color: #334155; }
    .mk-mode-help-row { position: relative; overflow: visible; }
    .mk-mc-sub-option { margin: -4px 0 6px 22px; font-size: 0.95em; }
    .mk-mc-sub-option.is-disabled { opacity: .55; }
    .mk-mode-help-row .shiny-input-container { margin-bottom: 0; overflow: visible; }
    .mk-mode-help-row .form-check { overflow: visible; }
    .mk-mode-help-row label { overflow: visible; }
    .mk-mode-toggle-group { display: flex; flex-direction: column; gap: 2px; }
    .mk-mode-help-row.mk-badge-row { display: flex; align-items: center; gap: 8px; }
    .mk-badge-row .mk-row-action-btn { margin-left: auto; flex: 0 0 auto; white-space: nowrap; }
    .mk-row-action-btn.is-disabled { opacity: 0.55; }
    .mk-download-diagram-row { display: flex; justify-content: flex-end; }
    .mk-download-diagram-btn.is-disabled { opacity: 0.55; }
    .mk-badge-row .shiny-input-container { width: auto; flex: 0 1 auto; min-width: 0; }
    .mk-mode-toggle-group .form-check { margin-bottom: 0; }
    .mk-inline-help-wrap { position: relative; display: inline-flex; align-items: center; vertical-align: middle; margin-left: 6px; overflow: visible; }
    .mk-inline-help { display: inline-flex; align-items: center; justify-content: center; width: 18px; height: 18px;
        border-radius: 999px; background: #2563eb; color: #ffffff; font-size: 12px; font-weight: 800; line-height: 1;
        cursor: help; user-select: none; box-shadow: 0 2px 6px rgba(37, 99, 235, 0.28); }
    .mk-floating-help-tooltip { display: none; position: fixed; left: 0; top: 0;
        min-width: 310px; max-width: 360px; padding: 10px 12px; border-radius: 12px; background: rgba(15, 23, 42, 0.96);
        color: #ffffff; font-size: 12px; line-height: 1.45; box-shadow: 0 18px 38px rgba(15, 23, 42, 0.28); z-index: 1200; }
    .mk-floating-help-tooltip, .mk-floating-help-tooltip * { color: #ffffff !important; }
    .mk-floating-help-tooltip img { display: block; width: 100%; height: auto; margin-top: 8px; border-radius: 6px; }
    .mk-floating-help-tooltip code { background: rgba(255, 255, 255, 0.12); border-radius: 3px; padding: 1px 3px; }
    .mk-floating-help-tooltip::before { content: ""; position: absolute; left: -6px; top: 50%; width: 12px; height: 12px;
        background: rgba(15, 23, 42, 0.96); transform: translateY(-50%) rotate(45deg); }
    .web-load-ready { background-color: #16a34a !important; border-color: #16a34a !important; color: #ffffff !important; }
    .web-load-ready:hover, .web-load-ready:focus { background-color: #15803d !important; border-color: #15803d !important; color: #ffffff !important; }
    .pathway-viewer-card { position: relative; }
    .viewer-fullscreen-btn, .viewer-overlay-btn { border: 1px solid rgba(107, 114, 128, 0.45);
        background: rgba(107, 114, 128, 0.22); color: #111827; border-radius: 10px; padding: 6px 10px; font-size: 12px;
        font-weight: 600; backdrop-filter: blur(4px); transition: background 0.18s ease, border-color 0.18s ease, color 0.18s ease; }
    .viewer-fullscreen-btn { position: absolute; top: 10px; right: 10px; z-index: 45; }
    .viewer-fullscreen-btn:hover, .viewer-fullscreen-btn:focus, .viewer-overlay-btn:hover, .viewer-overlay-btn:focus {
        background: rgba(75, 85, 99, 0.82); border-color: rgba(75, 85, 99, 0.95); color: #ffffff; }
    .viewer-overlay-panel { position: absolute; top: 52px; right: 10px; z-index: 50; display: flex; flex-direction: column; align-items: flex-end; gap: 5px; }
    .viewer-overlay-settings { min-width: 92px; padding: 6px 12px; font-size: 12px !important; line-height: 1.2; letter-spacing: 0; }
    .viewer-overlay-panel.is-open .viewer-overlay-settings { background: rgba(75, 85, 99, 0.82); border-color: rgba(75, 85, 99, 0.95); color: #ffffff; }
    .viewer-overlay-controls { display: none; flex-direction: column; gap: 8px; align-items: flex-end; }
    .viewer-overlay-panel.is-open .viewer-overlay-controls { display: flex; }
    .viewer-overlay-btn { min-width: 36px; min-height: 32px; display: inline-flex; align-items: center; justify-content: center; padding: 4px 8px; font-size: 16px; line-height: 1; }
    .viewer-overlay-btn.is-off { background: rgba(31, 41, 55, 0.72); border-color: rgba(31, 41, 55, 0.9); color: #ffffff; }
    .viewer-overlay-btn.viewer-overlay-text { font-size: 13px; font-weight: 700; }
    .viewer-overlay-btn[hidden] { display: none !important; }
    .viewer-multi-protein-icon { display: inline-flex; align-items: center; justify-content: center; width: 18px; height: 18px;
        border-radius: 50%; background: #1d4ed8; color: #ffffff; border: 1px solid #ffffff; font: 700 11px Arial, sans-serif; }
    .viewer-overlay-icon, .viewer-create-icon, .viewer-create-select-icon { width: 18px; height: 18px; display: block; color: currentColor; }
    .viewer-create-icon { width: 20px; height: 20px; }
    .viewer-create-panel { position: relative; z-index: 24; width: 100%; max-width: 100%; min-width: 0;
        margin-bottom: 12px; overflow: visible; }
    .viewer-create-scroll { width: 100%; overflow-x: auto; overflow-y: visible; scrollbar-width: thin; }
    .viewer-create-card { display: flex; align-items: flex-end; gap: 12px; flex-wrap: nowrap; width: max-content; min-width: 100%;
        background: rgba(255,255,255,0.94); border: 1px solid rgba(203, 213, 225, 0.9); border-radius: 16px;
        box-shadow: none; backdrop-filter: blur(10px); padding: 10px 12px; }
    .viewer-create-group { display: flex; flex-direction: column; gap: 5px; min-width: 0; flex: 0 0 auto; }
    .viewer-create-group-label { display: none; }
    .viewer-create-group-label.viewer-create-main-label { display: block; font-size: 11px; font-weight: 800; letter-spacing: 0.08em;
        text-transform: uppercase; color: #64748b; margin-bottom: 2px; }
    .viewer-create-section { display: flex; flex-direction: column; gap: 5px; min-width: 0; flex: 0 0 auto; margin-left: 4px; padding-left: 12px;
        border-left: 1px solid #e2e8f0; }
    .viewer-create-section.is-disabled { opacity: 0.5; }
    .viewer-create-section-label { display: block; font-size: 11px; font-weight: 800; letter-spacing: 0.08em; text-transform: uppercase; color: #64748b; margin-bottom: 2px; }
    .viewer-create-more-section { min-width: 54px; }
    .viewer-create-action.viewer-create-more-button, .viewer-create-action.viewer-create-legend-button { border-color: #93b7e8; background: linear-gradient(180deg, #f5faff, #e4f0ff);
        color: #1d4f91; box-shadow: 0 2px 6px rgba(37, 99, 235, 0.16); }
    .viewer-create-action.viewer-create-more-button:hover, .viewer-create-action.viewer-create-more-button:focus-visible,
    .viewer-create-action.viewer-create-more-button[aria-expanded="true"],
    .viewer-create-action.viewer-create-legend-button:hover, .viewer-create-action.viewer-create-legend-button:focus-visible { border-color: #4388dd; background: linear-gradient(180deg, #e7f2ff, #cfe3ff);
        color: #17427d; box-shadow: 0 3px 9px rgba(37, 99, 235, 0.22); }
    .viewer-create-more-icon { width: 21px; height: 21px; }
    .viewer-more-popup { display: none; position: fixed; top: 80px; bottom: 12px; left: 12px;
        width: 33.333vw; min-width: 0; box-sizing: border-box; z-index: 1100; pointer-events: auto;
        background: rgba(255,255,255,0.97); border: 1px solid #cbd5e1; border-radius: 16px;
        box-shadow: 0 18px 48px rgba(15,23,42,0.22); }
    .viewer-more-popup.is-open { display: block; }
    .mk-legend-popup { display: none; overflow: hidden; }
    .mk-legend-popup.is-open { display: flex; flex-direction: column; overflow: hidden; }
    .mk-legend-gallery { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); align-content: start;
        flex: 1 1 auto; min-height: 0; gap: 9px; margin: 12px 0; overflow-y: auto; overscroll-behavior: contain;
        scrollbar-gutter: stable; scrollbar-color: #94a3b8 transparent; }
    .mk-legend-editor { flex: 0 0 auto; min-width: 0; padding-top: 10px; border-top: 1px solid #d6e0ee; background: #fff; }
    .mk-legend-fields { display: grid; gap: 6px 8px; margin-top: 8px; }
    .mk-legend-fields.is-multi { grid-template-columns: repeat(2, minmax(0, 1fr)); }
    .mk-legend-choice { display: flex; flex-direction: column; align-items: stretch; gap: 6px; min-width: 0; padding: 9px; border: 1px solid #d6e0ee; border-radius: 12px; background: #fff; color: #223047; text-align: left; font-size: 12px; font-weight: 650; cursor: pointer; }
    .mk-legend-choice:hover, .mk-legend-choice.is-selected { border-color: #2563eb; background: #eff6ff; }
    .mk-legend-choice-art { display: flex; align-items: center; justify-content: center; height: 66px; overflow: hidden; background: #f8fafc; border-radius: 7px; }
    .mk-legend-choice-art svg { max-width: 100%; max-height: 62px; }
    .mk-legend-preview { display: flex; align-items: center; justify-content: center; min-height: clamp(64px, 12vh, 110px); padding: 8px; border: 1px solid #d6e0ee; border-radius: 12px; background: #f8fafc; overflow: hidden; }
    .mk-legend-preview svg { max-width: 100%; max-height: clamp(64px, 12vh, 110px); }
    .mk-legend-field { display: flex; flex-direction: column; gap: 3px; min-width: 0; color: #334155; font-size: 12px; font-weight: 650; }
    .mk-legend-field input { width: 100%; padding: 6px 8px; border: 1px solid #cbd5e1; border-radius: 8px; font-weight: 400; }
    .mk-legend-actions { display: flex; gap: 8px; align-items: center; margin-top: 14px; }
    .mk-legend-card-controls { display: grid; grid-template-columns: 1fr 1fr; gap: 10px; margin-top: 10px; }
    .mk-legend-size-input { display: flex; align-items: center; gap: 6px; }
    .mk-legend-size-input input { width: 100%; }
    .mk-legend-card-controls select { width: 100%; padding: 6px 8px; border: 1px solid #cbd5e1; border-radius: 8px; font-weight: 400; }
    .mk-legend-card-transparent { display: flex; align-items: center; gap: 8px; margin: 0 0 10px; font-size: 14px; color: #1f2937; cursor: pointer; }
    .mk-legend-card-transparent input { margin: 0; width: 16px; height: 16px; }
    .mk-legend-actions button { padding: 8px 12px; border: 1px solid #2563eb; border-radius: 9px; color: white; background: #2563eb; }
    .viewer-more-popup { padding: 14px; overflow-y: auto; scrollbar-gutter: stable; overscroll-behavior: contain; scrollbar-width: auto; scrollbar-color: #94a3b8 transparent; }
    .viewer-more-popup::-webkit-scrollbar { width: 12px; }
    .viewer-more-popup::-webkit-scrollbar-track { background: transparent; }
    .viewer-more-popup::-webkit-scrollbar-thumb { border: 3px solid transparent; border-radius: 999px; background: #94a3b8; background-clip: content-box; }
    .viewer-more-popup::-webkit-scrollbar-thumb:hover { background: #64748b; background-clip: content-box; }
    .mk-appearance-preview-card { margin: 0 30px 14px 0; padding: 10px; border: 1px solid #dce5f0; border-radius: 14px; background: linear-gradient(145deg,#fbfdff,#f2f7fc); box-shadow: 0 3px 10px rgba(15,23,42,.05); }
    .mk-appearance-preview-card > strong { display: block; font-size: 11px; letter-spacing: .08em; text-transform: uppercase; margin: 0 0 7px; color: #64748b; }
    .mk-appearance-preview-frame { display: block; width: 100%; height: 128px; border: 0; background: #f8fafc; pointer-events: none; }
    .mk-appearance-tabs { display: grid; grid-template-columns: repeat(4,minmax(0,1fr)); gap: 5px; margin: 0 0 12px; padding: 4px; border: 1px solid #e2e8f0; border-radius: 12px; background: #f1f5f9; }
    .mk-appearance-tab { min-height: 34px; border: 1px solid transparent; border-radius: 9px; padding: 6px 5px; background: transparent; color: #64748b; font-size: 10px; line-height: 1.15; font-weight: 700; cursor: pointer; transition: background .15s,border-color .15s,color .15s,box-shadow .15s; }
    .mk-appearance-tab:hover { color: #1e293b; background: rgba(255,255,255,.7); }
    .mk-appearance-tab.is-active { background: #fff; border-color: #dbeafe; color: #1d4ed8; box-shadow: 0 1px 4px rgba(15,23,42,.1); }
    .mk-appearance-panel { display: none; grid-template-columns: minmax(0,1fr); gap: 7px; }
    .mk-appearance-panel.is-active { display: grid; }
    .mk-appearance-group-heading { margin: 8px 2px 0; font-size: 11px; font-weight: 800; letter-spacing: .06em; text-transform: uppercase; color: #64748b; }
    .mk-appearance-group-heading:first-child { margin-top: 0; }
    .mk-appearance-control { display: grid; grid-template-columns: minmax(0,1fr) auto; align-items: center; gap: 6px 10px; padding: 9px 10px; border: 1px solid #e2e8f0; border-radius: 11px; background: #fff; transition: border-color .15s,box-shadow .15s; }
    .mk-appearance-control:focus-within { border-color: #93c5fd; box-shadow: 0 0 0 3px rgba(59,130,246,.1); }
    .mk-appearance-control label { font-size: 11px; font-weight: 700; color: #334155; }
    .mk-appearance-field-label { grid-column: 1; }
    .mk-appearance-control input[type="range"] { width: 100%; grid-column: 1 / -1; accent-color: #2563eb; }
    .mk-appearance-control input[type="color"] { width: 36px; height: 28px; padding: 2px; border: 1px solid #cbd5e1; border-radius: 8px; background: #fff; }
    .mk-appearance-font-select { grid-column: 1 / -1; width: 100%; border: 1px solid #cbd5e1; border-radius: 8px; padding: 7px 8px; color: #334155; background: #fff; font-size: 11px; }
    .mk-appearance-value { grid-column: 2; grid-row: 1; justify-self: end; min-width: 34px; text-align: right; padding: 2px 6px; border-radius: 999px; background: #f1f5f9; color: #475569; font-size: 10px; font-variant-numeric: tabular-nums; }
    .mk-appearance-help { grid-column: 1 / -1; margin: -2px 0 0; color: #64748b; font-size: 10px; line-height: 1.35; }
    .mk-handle-distance-details { border: 1px solid #dbe4ef; border-radius: 11px; background: #f8fafc; overflow: visible; }
    .mk-handle-distance-details > summary { display: flex; align-items: center; gap: 7px; padding: 10px 11px; color: #334155; font-size: 11px; font-weight: 700; cursor: pointer; list-style: none; }
    .mk-handle-distance-details > summary::-webkit-details-marker { display: none; }
    .mk-handle-distance-details > summary::before { content: '›'; display: inline-grid; place-items: center; width: 16px; height: 16px; border-radius: 5px; background: #e2e8f0; color: #475569; font-size: 17px; line-height: 1; transition: transform .15s; }
    .mk-handle-distance-details[open] > summary::before { transform: rotate(90deg); }
    .mk-handle-info { position: relative; display: inline-flex; align-items: center; margin-left: auto; }
    .mk-handle-info-trigger { display: inline-grid; place-items: center; width: 19px; height: 19px; padding: 0; border: 1px solid #7c93aa; border-radius: 50%; background: #fff; color: #315779; font: 700 12px/1 Arial,sans-serif; cursor: help; }
    .mk-handle-info-trigger:focus-visible { outline: 2px solid #1d6bac; outline-offset: 2px; }
    .mk-handle-info-popover { display: none; position: absolute; top: calc(100% + 7px); right: -4px; z-index: 1200; width: min(350px, calc(100vw - 56px)); padding: 10px; border: 1px solid #cbd5e1; border-radius: 11px; background: #fff; box-shadow: 0 10px 28px rgba(15,23,42,.22); color: #334155; white-space: normal; cursor: default; }
    .mk-handle-info:hover .mk-handle-info-popover, .mk-handle-info:focus-within .mk-handle-info-popover { display: block; }
    .mk-handle-info-popover p { margin: 0 0 8px; font-size: 11px; line-height: 1.4; }
    .mk-handle-info-popover img { display: block; width: 100%; height: auto; border-radius: 6px; }
    .mk-handle-distance-grid { display: grid; grid-template-columns: repeat(2,minmax(0,1fr)); gap: 6px; padding: 0 8px 8px; }
    .mk-handle-distance-grid .mk-appearance-control { padding: 7px; gap: 4px 6px; }
    .mk-handle-distance-grid .mk-appearance-control label { font-size: 10px; }
    .mk-appearance-reset-tab, .mk-appearance-reset-all { border: 1px solid #d5dee9; border-radius: 9px; padding: 7px 10px; background: #fff; color: #475569; font-size: 11px; font-weight: 650; cursor: pointer; transition: border-color .15s,background .15s; }
    .mk-appearance-reset-tab:hover, .mk-appearance-reset-all:hover { border-color: #93c5fd; background: #f8fbff; }
    .mk-appearance-reset-tab { justify-self: start; }
    .mk-appearance-code { display: flex; flex-direction: column; gap: 6px; margin-top: 12px; }
    .mk-appearance-code-box { width: 100%; resize: vertical; min-height: 54px; padding: 7px 9px; border: 1px solid #cbd5e1; border-radius: 10px;
        font: 11px/1.35 Consolas, 'Courier New', monospace; color: #0f172a; background: #f8fafc; word-break: break-all; }
    .mk-appearance-code-box:focus { outline: none; border-color: #93c5fd; box-shadow: 0 0 0 3px rgba(59,130,246,.1); }
    .mk-appearance-file-actions { display: flex; gap: 8px; }
    .mk-appearance-file-actions .mk-appearance-reset-all { flex: 1; }
    .mk-appearance-actions { position: sticky; bottom: -14px; display: flex; align-items: center; gap: 8px; margin: 12px -14px -14px; padding: 10px 14px; border-top: 1px solid #e2e8f0; background: rgba(255,255,255,.97); }
    .mk-appearance-status { flex: 1; color: #64748b; font-size: 11px; }
    .mk-appearance-apply { border: 1px solid #1d4ed8; border-radius: 9px; padding: 8px 12px; background: linear-gradient(135deg,#2563eb,#1d4ed8); color: #fff; font-size: 12px; font-weight: 750; cursor: pointer; box-shadow: 0 2px 5px rgba(37,99,235,.2); }
    .mk-appearance-apply:hover, .mk-appearance-apply:focus { background: #1e40af; }
    .viewer-more-close { position: absolute; top: 10px; right: 10px; width: 34px; height: 34px; pointer-events: auto;
        border: 0; border-radius: 9px; background: #dc2626; color: #fff; font-size: 23px; font-weight: 700; line-height: 1; cursor: pointer; }
    .viewer-more-close:hover, .viewer-more-close:focus { background: #b91c1c; }
    .viewer-create-inline { display: flex; align-items: center; gap: 8px; min-width: 0; }
    .viewer-create-select-wrap { position: relative; display: inline-flex; align-items: center; }
    .viewer-create-select-wrap .viewer-create-select-icon { position: absolute; left: 50%; top: 50%; transform: translate(-50%, -50%); pointer-events: none; color: #0f172a; }
    .viewer-create-select-wrap .viewer-create-select-icon.viewer-create-shape-icon { width: 24px; height: 24px; }
    .viewer-create-field { height: 34px; border: 1px solid #cbd5e1; border-radius: 12px; background: #ffffff; color: #0f172a;
        font-size: 12px; padding: 0 10px; box-sizing: border-box; }
    .viewer-create-field:focus { outline: none; border-color: #94a3b8; box-shadow: 0 0 0 3px rgba(148, 163, 184, 0.18); }
    .viewer-create-field.viewer-create-search { width: 190px; }
    .viewer-create-field.viewer-create-select { min-width: 51px; width: 51px; padding-left: 22px; padding-right: 10px; color: transparent; text-shadow: none; }
    .viewer-create-select-wrap.is-active .viewer-create-field.viewer-create-select { background: linear-gradient(180deg, #dbeafe, #bfdbfe);
        border-color: #60a5fa; box-shadow: 0 0 0 3px rgba(96, 165, 250, 0.18); }
    .viewer-create-select-wrap.is-active .viewer-create-select-icon { color: #1d4ed8; }
    .viewer-create-field.viewer-create-select-interaction { width: 51px; min-width: 51px; }
    .viewer-create-field.viewer-create-select-shape { width: 51px; min-width: 51px; }
    .viewer-create-field.viewer-create-select option { color: #0f172a; }
    .viewer-create-field.viewer-create-select-protein { min-width: 220px; max-width: 260px; }
    .viewer-create-action { height: 34px; border: 1px solid #cbd5e1; border-radius: 12px; background: linear-gradient(180deg, #f8fafc, #eef2f7);
        color: #0f172a; padding: 0 12px; font-size: 12px; font-weight: 700; white-space: nowrap; cursor: pointer;
        transition: background 0.16s ease, border-color 0.16s ease, transform 0.16s ease; }
    .viewer-create-action:hover, .viewer-create-action:focus { background: linear-gradient(180deg, #eef2f7, #e2e8f0); border-color: #94a3b8; transform: translateY(-1px); }
    .viewer-create-action:disabled { opacity: 0.55; cursor: default; transform: none; }
    .viewer-create-action.viewer-create-icon-action { width: 44px; min-width: 44px; padding: 0; display: inline-flex; align-items: center; justify-content: center; }
    .viewer-create-action.viewer-create-mode-btn.is-active { background: linear-gradient(180deg, #dbeafe, #bfdbfe); border-color: #60a5fa; color: #1d4ed8; }
    .viewer-create-icon-pair { position: relative; width: 20px; height: 20px; display: inline-flex; align-items: center; justify-content: center; }
    .viewer-create-icon-pair .viewer-create-icon { position: absolute; inset: 0; margin: auto; }
    .viewer-create-icon-secondary { display: none; }
    .viewer-create-action:disabled .viewer-create-icon-primary { display: none; }
    .viewer-create-action:disabled .viewer-create-icon-secondary { display: block; }
    .viewer-create-action.viewer-create-snap-btn .viewer-create-icon-secondary { display: none; }
    .viewer-create-action.viewer-create-snap-btn.is-active .viewer-create-icon-primary { display: block; }
    .viewer-create-action.viewer-create-snap-btn.is-active .viewer-create-icon-secondary { display: none; }
    .viewer-create-action.viewer-create-snap-btn:not(.is-active) .viewer-create-icon-primary { display: none; }
    .viewer-create-action.viewer-create-snap-btn:not(.is-active) .viewer-create-icon-secondary { display: block; }
    .viewer-create-item { position: relative; }
    .viewer-create-popover { display: none; position: absolute; top: calc(100% + 8px); left: 0; z-index: 40; min-width: 150px; background: rgba(255,255,255,0.98);
        border: 1px solid #d7dee8; border-radius: 14px; box-shadow: 0 18px 44px rgba(15, 23, 42, 0.18); backdrop-filter: blur(12px); padding: 8px; }
    .viewer-create-item.is-open .viewer-create-popover { display: block; }
    .viewer-create-option-stack { display: flex; flex-direction: column; gap: 6px; }
    .viewer-create-option { border: 1px solid #d7dee8; border-radius: 12px; background: #f8fafc; color: #0f172a; padding: 9px 10px;
        font-size: 12px; font-weight: 700; text-align: left; cursor: pointer; transition: background 0.16s ease, border-color 0.16s ease; }
    .viewer-create-option:hover, .viewer-create-option:focus { background: #eef2f7; border-color: #94a3b8; }
    .viewer-create-protein-popover-overlay { display: none; position: absolute; z-index: 40; min-width: 240px; max-width: 300px; max-height: 220px; overflow-y: auto; }
    .viewer-create-legend-popover-overlay { display: none; position: absolute; z-index: 50; min-width: 150px; }
    .pathway-viewer-body { min-width: 0; position: relative; }
    .mk-cst-ortholog-notice { display: flex; align-items: flex-start; gap: 8px; margin: 0 0 8px 0; padding: 6px 6px 6px 10px; background: #fff8e1; border: 1px solid #f2c94c; border-left: 4px solid #f2a600; border-radius: 6px; color: #3d2e00; font-size: 12.5px; line-height: 1.4; }
    .mk-cst-ortholog-notice[hidden] { display: none; }
    .mk-cst-ortholog-notice-icon { flex: 0 0 auto; margin-top: 1px; }
    .mk-cst-ortholog-notice p { flex: 1 1 auto; margin: 0; }
    .mk-cst-ortholog-notice-close { flex: 0 0 auto; width: 24px; height: 24px; padding: 0; border: 0; border-radius: 4px; background: transparent; color: #3d2e00; font-size: 18px; line-height: 1; cursor: pointer; }
    .mk-cst-ortholog-notice-close:hover { background: rgba(138, 93, 0, 0.14); }
    .mk-cst-ortholog-notice-close:focus-visible { outline: 2px solid #8a5d00; outline-offset: 1px; }
    .viewer-create-panel.is-hidden-for-cst,
    .pathway-viewer-card:fullscreen .viewer-create-panel.is-hidden-for-cst { display: none !important; }
    .viewer-create-option.viewer-create-protein-option { width: 100%; display: flex; align-items: center; justify-content: space-between; gap: 10px; }
    .viewer-create-protein-label { min-width: 0; flex: 1 1 auto; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
    .viewer-create-protein-swatch { width: 12px; height: 12px; border-radius: 3px; border: 1px solid rgba(15, 23, 42, 0.16); flex: 0 0 auto; }
    .viewer-create-metabolite-swatch { width: 12px; height: 12px; border-radius: 999px; border: 1px solid rgba(15, 23, 42, 0.16); flex: 0 0 auto; }
    .pathway-viewer-card:fullscreen { background: #ffffff; padding: 16px; overflow: auto; box-sizing: border-box;
        width: 100vw; height: 100vh; max-width: none; display: flex; flex-direction: column; align-items: stretch; }
    .pathway-viewer-card:fullscreen > *:not(.viewer-fullscreen-btn):not(.viewer-overlay-panel):not(.mk-legend-context-menu):not(.mk-legend-popup):not(.mk-es-overlay) { width: 100%; max-width: none; }
    .pathway-viewer-card:fullscreen .viewer-create-panel { display: block !important; visibility: visible !important; flex: 0 0 auto;
        align-self: stretch; width: 100%; max-width: 100%; min-width: 0; }
    .pathway-viewer-card:fullscreen .pathway-viewer-body { flex: 1 1 auto; min-height: 0; display: flex; flex-direction: column; overflow: auto; }
    .pathway-viewer-card .svg-container #svgCanvas > svg { width: 100%; height: 100%; display: block; position: absolute; inset: 0; }
    .pathway-viewer-card:fullscreen .pathway-viewer-body > .shiny-html-output { width: 100%; min-width: 0; flex: 1 1 auto; }
    .pathway-viewer-card:fullscreen .svg-container { width: 100% !important; min-width: 100% !important; max-width: none !important; flex: 1 1 auto; min-height: 0; overflow: auto; }
    .pathway-viewer-card:fullscreen #svgCanvas { width: 100% !important; max-width: none !important; }
    .pathway-viewer-card:fullscreen .viewer-fullscreen-btn { top: 16px; right: 16px; z-index: 60; }
    .pathway-viewer-card:fullscreen .viewer-create-more-section,
    .pathway-viewer-card:fullscreen .viewer-more-popup { display: none !important; }
    /* Legend card settings are the one side popup shown over a full-screen viewer. */
    :fullscreen .viewer-more-popup.mk-legend-popup.mk-fullscreen-card-settings.is-open { display: flex !important; z-index: 10001; }
    .pathway-viewer-card:fullscreen .viewer-overlay-panel { top: 58px; right: 16px; }
    .pathway-viewer-card:fullscreen .cst-viewer-shell { flex: 1 1 auto; min-height: 0; display: flex; flex-direction: column; overflow: hidden; }
    .pathway-viewer-card:fullscreen .cst-viewer-stage { flex: 1 1 auto; min-height: 0; height: 100% !important; }
    .pathway-viewer-card:fullscreen .cst-viewer-viewport { height: 100%; max-height: 100%; overflow: auto; }
    .mk-viewer-status-row { display: flex; justify-content: flex-end; }
    .mk-viewer-status-row .mk-tooltip-pin-indicator { margin-top: 10px; }
    .viewer-fullscreen-download-btn { display: none !important; }
    .pathway-viewer-card:fullscreen .viewer-fullscreen-download-btn { display: inline-flex !important; position: absolute; top: 16px; right: 138px; z-index: 60; }
    .mk-tooltip-pin-indicator { display: none; align-items: center; margin-left: auto; padding: 5px 9px;
        border: 1px solid #1d4ed8; border-radius: 7px; background: #dbeafe; color: #1e3a8a;
        font-size: 12px; font-weight: 700; }
    /* ---- Download Diagram window (mk_export_studio.js) ---- */
    html.mk-es-open, html.mk-es-open body { overflow: hidden; }
    .mk-es-overlay { position: fixed; inset: 0; z-index: 10050; background: rgba(15, 23, 42, 0.52); padding: 16px;
        box-sizing: border-box; display: flex; font-family: Segoe UI, Tahoma, sans-serif; color: #0f172a; }
    .mk-es-window { flex: 1 1 auto; min-width: 0; display: flex; flex-direction: column; overflow: hidden;
        background: linear-gradient(180deg, #ffffff 0%, #f8fbff 100%); border: 1px solid #cbd5e1; border-radius: 16px;
        box-shadow: 0 30px 70px rgba(15, 23, 42, 0.28); }
    .mk-es-header { display: flex; align-items: center; justify-content: space-between; gap: 16px; padding: 14px 20px;
        border-bottom: 1px solid #e2e8f0; }
    .mk-es-title { margin: 0; font-size: 22px; font-weight: 800; color: #0b1f33; }
    .mk-es-subtitle { margin-top: 2px; font-size: 13px; color: #475569; }
    .mk-es-close { width: 32px; height: 32px; border: 1px solid #cbd5e1; background: #ffffff; border-radius: 999px;
        font-size: 20px; line-height: 1; cursor: pointer; color: #334155; flex: 0 0 auto; }
    .mk-es-close:hover, .mk-es-close:focus-visible { background: #eef2f7; border-color: #94a3b8; }
    .mk-es-body { flex: 1 1 auto; min-height: 0; display: flex; }
    .mk-es-side { flex: 0 0 380px; max-width: 42vw; overflow-y: auto; padding: 16px 18px 20px; border-right: 1px solid #e2e8f0;
        display: flex; flex-direction: column; gap: 14px; background: #ffffff; }
    .mk-es-section { border: 1px solid #dbeafe; border-radius: 12px; padding: 12px 14px; background: #ffffff;
        display: flex; flex-direction: column; gap: 10px; }
    .mk-es-section-title { margin: 0; font-size: 11px; font-weight: 800; letter-spacing: 0.08em; text-transform: uppercase; color: #475569; }
    .mk-es-note { margin: 0; font-size: 13px; line-height: 1.45; color: #334155; }
    .mk-es-citations { font-size: 13px; }
    .mk-es-citations section { padding: 10px 12px !important; }
    .mk-es-citations h3 { font-size: 15px !important; margin-bottom: 4px !important; }
    .mk-es-citations p { margin: 6px 0 !important; line-height: 1.45; }
    .mk-es-row { display: flex; align-items: center; gap: 10px; flex-wrap: wrap; }
    .mk-es-row-split { justify-content: space-between; }
    .mk-es-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 10px; }
    .mk-es-field { display: flex; flex-direction: column; gap: 4px; margin: 0; }
    .mk-es-field-label { font-size: 12px; font-weight: 700; color: #1f2937; }
    .mk-es-field-hint { margin: 0; font-size: 12px; line-height: 1.4; color: #64748b; }
    .mk-es-check { display: inline-flex; align-items: center; gap: 6px; margin: 0; font-size: 13px; }
    .mk-es-check .form-check-input { margin: 0; }
    .mk-es-pixels { font-size: 12px; color: #1e3a8a; background: #eff6ff; border: 1px solid #dbeafe; border-radius: 8px;
        padding: 5px 9px; align-self: flex-start; }
    .mk-es-pixels.is-capped { color: #92400e; background: #fffbeb; border-color: #fde68a; }
    .mk-es-formats { display: grid; grid-template-columns: repeat(3, 1fr); gap: 8px; }
    .mk-es-format { font-weight: 600; position: relative; }
    .mk-es-format.is-busy .mk-es-format-label { visibility: hidden; }
    .mk-es-format.is-busy::after { content: ""; position: absolute; left: 50%; top: 50%; width: 14px; height: 14px; margin: -7px 0 0 -7px;
        border: 2px solid rgba(255, 255, 255, 0.45); border-top-color: #ffffff; border-radius: 999px; animation: mk-es-spin 0.8s linear infinite; }
    @keyframes mk-es-spin { to { transform: rotate(360deg); } }
    .mk-es-custom-row { display: flex; align-items: center; gap: 10px; }
    .mk-es-custom-row .mk-es-custom { flex: 1 1 auto; }
    .mk-es-custom-row .mk-inline-help { flex: 0 0 auto; }
    .mk-es-status { min-height: 18px; font-size: 12px; color: #475569; }
    .mk-es-status.is-error { color: #b91c1c; }
    .mk-es-main { flex: 1 1 auto; min-width: 0; display: flex; flex-direction: column; }
    .mk-es-toolbar { display: flex; align-items: center; gap: 14px; padding: 10px 16px; border-bottom: 1px solid #e2e8f0; flex-wrap: wrap; }
    .mk-es-toolbar-label { font-size: 11px; font-weight: 800; letter-spacing: 0.08em; text-transform: uppercase; color: #475569; }
    .mk-es-tools { display: inline-flex; align-items: center; gap: 6px; }
    .mk-es-tool { min-width: 32px; height: 30px; padding: 0 10px; border: 1px solid #d7dee8; border-radius: 10px; background: #f8fafc;
        color: #0f172a; font-size: 13px; font-weight: 700; cursor: pointer; }
    .mk-es-tool:hover, .mk-es-tool:focus-visible { background: #eef2f7; border-color: #94a3b8; }
    .mk-es-zoom-value { min-width: 46px; text-align: center; font-size: 12px; font-weight: 700; color: #334155; }
    .mk-es-legend { margin-left: auto; display: inline-flex; align-items: center; gap: 6px; font-size: 12px; color: #475569; }
    .mk-es-stamp-toggle { font-size: 12px; color: #334155; cursor: pointer; user-select: none; }
    /* Version & settings stamp preview: drawn inside the crop box (sized in JS to match the export). */
    .mk-es-stamp { position: absolute; left: 0; bottom: 0; margin: 0; color: #8C939D; white-space: pre; line-height: 1.3;
        font-family: Consolas, 'Courier New', monospace; pointer-events: none; user-select: none; }
    .mk-es-stamp[hidden] { display: none; }
    .mk-es-swatch { width: 18px; height: 11px; border-radius: 2px; display: inline-block; }
    .mk-es-swatch + .mk-es-swatch, .mk-es-legend .mk-es-swatch-page { margin-left: 8px; }
    .mk-es-swatch-crop { border: 2px solid #2563eb; }
    .mk-es-swatch-page { border: 1.5px dashed #64748b; }
    .mk-es-stage { position: relative; flex: 1 1 auto; min-height: 0; overflow: hidden; cursor: grab; touch-action: none; user-select: none;
        background-color: #e2e8f0; }
    .mk-es-stage.is-panning { cursor: grabbing; }
    .mk-es-world { position: absolute; background: #ffffff; box-shadow: 0 1px 4px rgba(15, 23, 42, 0.18); }
    .mk-es-stage.is-transparent .mk-es-world { background-color: #ffffff;
        background-image: linear-gradient(45deg, #e5e7eb 25%, transparent 25%), linear-gradient(-45deg, #e5e7eb 25%, transparent 25%),
            linear-gradient(45deg, transparent 75%, #e5e7eb 75%), linear-gradient(-45deg, transparent 75%, #e5e7eb 75%);
        background-size: 16px 16px; background-position: 0 0, 0 8px, 8px -8px, -8px 0; }
    .mk-es-image { display: block; width: 100%; height: 100%; pointer-events: none; }
    .mk-es-page { position: absolute; border: 1.5px dashed #64748b; pointer-events: none; box-sizing: border-box; }
    .mk-es-crop { position: absolute; box-sizing: border-box; border: 2px solid #2563eb; cursor: move;
        box-shadow: 0 0 0 9999px rgba(15, 23, 42, 0.42); }
    .mk-es-handle { position: absolute; background: #ffffff; border: 2px solid #2563eb; box-sizing: border-box; border-radius: 2px; }
    .mk-es-handle.is-corner { width: 12px; height: 12px; border-radius: 999px; }
    .mk-es-handle-n, .mk-es-handle-s { width: 18px; height: 8px; left: calc(50% - 9px); cursor: ns-resize; }
    .mk-es-handle-e, .mk-es-handle-w { width: 8px; height: 18px; top: calc(50% - 9px); cursor: ew-resize; }
    .mk-es-handle-n { top: -5px; } .mk-es-handle-s { bottom: -5px; }
    .mk-es-handle-w { left: -5px; } .mk-es-handle-e { right: -5px; }
    .mk-es-handle-nw { left: -7px; top: -7px; cursor: nwse-resize; } .mk-es-handle-se { right: -7px; bottom: -7px; cursor: nwse-resize; }
    .mk-es-handle-ne { right: -7px; top: -7px; cursor: nesw-resize; } .mk-es-handle-sw { left: -7px; bottom: -7px; cursor: nesw-resize; }
    .mk-es-size { position: absolute; top: calc(100% + 10px); left: 50%; transform: translateX(-50%); white-space: nowrap;
        padding: 3px 9px; border-radius: 999px; background: #1d4ed8; color: #ffffff; font-size: 12px; font-weight: 700; pointer-events: none; }
    .mk-es-loading { position: absolute; inset: 0; display: flex; align-items: center; justify-content: center; font-size: 14px;
        font-weight: 600; color: #334155; background: rgba(248, 250, 252, 0.85); pointer-events: none; }
    @media (max-width: 900px) {
        .mk-es-body { flex-direction: column; }
        .mk-es-side { flex: 0 0 auto; max-width: none; max-height: 45vh; border-right: 0; border-bottom: 1px solid #e2e8f0; }
    }
    """
)

NAV_LOCK_SCRIPT = ui.tags.script(
    """
    (function(){
        if (!(window.Shiny && Shiny.addCustomMessageHandler)) return;
        Shiny.addCustomMessageHandler("toggle_nav_lock", function(msg){
            var locked = !!(msg && msg.locked);
            var nav = document.getElementById("bookmark_selector");
            if (!nav) return;
            var links = nav.querySelectorAll("a.nav-link");
            links.forEach(function(link){
                var val = link.getAttribute("data-value");
                if (val === "home" || val === "input" || val === "help") return;
                if (locked){
                    if (!link.dataset.prevHref){
                        link.dataset.prevHref = link.getAttribute("href") || "";
                    }
                    link.removeAttribute("href");
                    link.style.pointerEvents = "none";
                    link.style.opacity = "0.55";
                    link.style.cursor = "not-allowed";
                } else {
                    if (link.dataset.prevHref){
                        link.setAttribute("href", link.dataset.prevHref);
                    }
                    link.style.pointerEvents = "";
                    link.style.opacity = "";
                    link.style.cursor = "";
                }
            });
        });
    })();
    """
)

EXPORT_DOWNLOAD_SCRIPT = ui.tags.script(
    """
    (function(){
        if (!(window.Shiny && Shiny.addCustomMessageHandler)) return;
        Shiny.addCustomMessageHandler("download_payload", function(msg){
            var filename = msg && msg.filename ? msg.filename : "custom_pathway.json";
            var content = msg && typeof msg.content === "string" ? msg.content : "";
            var mimeType = msg && msg.mime_type ? msg.mime_type : "application/json;charset=utf-8";
            var blob = new Blob([content], { type: mimeType });
            var url = URL.createObjectURL(blob);
            var link = document.createElement("a");
            link.href = url;
            link.download = filename;
            document.body.appendChild(link);
            link.click();
            document.body.removeChild(link);
            URL.revokeObjectURL(url);
            var btn = msg && msg.button_id ? document.getElementById(msg.button_id) : null;
            if (btn) btn.disabled = false;
            var spinner = msg && msg.spinner_id ? document.getElementById(msg.spinner_id) : null;
            if (spinner) spinner.style.display = "none";
        });
        Shiny.addCustomMessageHandler("export_failed", function(msg){
            var btn = msg && msg.button_id ? document.getElementById(msg.button_id) : null;
            if (btn) btn.disabled = false;
            var spinner = msg && msg.spinner_id ? document.getElementById(msg.spinner_id) : null;
            if (spinner) spinner.style.display = "none";
        });
    })();
    """
)

INPUT_BUSY_SCRIPT = ui.tags.script(
    """
    (function(){
        let datasetLoadPending = false;
        let forcedBusy = false;
        function overlay(){
            return document.getElementById("mk-input-busy-overlay");
        }
        function titleEl(){
            return document.querySelector('#mk-input-busy-overlay .mk-input-busy-title');
        }
        function textEl(){
            return document.querySelector('#mk-input-busy-overlay .mk-input-busy-text');
        }
        function inputTabActive(){
            return !!document.querySelector('#bookmark_selector a.nav-link.active[data-value="input"]');
        }
        function showOverlay(){
            const el = overlay();
            if (!el) return;
            el.classList.add("is-visible");
        }
        function hideOverlay(){
            const el = overlay();
            if (!el) return;
            el.classList.remove("is-visible");
        }
        if (window.Shiny && Shiny.addCustomMessageHandler){
            Shiny.addCustomMessageHandler("set_input_busy_state", function(msg){
                forcedBusy = !!(msg && msg.active);
                const nextTitle = msg && msg.title ? String(msg.title) : '';
                const nextText = msg && msg.text ? String(msg.text) : '';
                const title = titleEl();
                const text = textEl();
                if (nextTitle && title) title.textContent = nextTitle;
                if (nextText && text) text.textContent = nextText;
                if (forcedBusy && inputTabActive()){
                    showOverlay();
                } else {
                    datasetLoadPending = false;
                    hideOverlay();
                }
            });
        }
        document.addEventListener("change", function(ev){
            const target = ev && ev.target;
            if (!target) return;
            if (!["input_protein_upload", "input_ptm_upload", "input_ptm2_upload", "input_ptm3_upload", "input_metabolite_upload"].includes(target.id)) return;
            datasetLoadPending = !!(target.files && target.files.length);
            if (datasetLoadPending && inputTabActive()){
                showOverlay();
            } else if (!datasetLoadPending) {
                hideOverlay();
            }
        }, true);
        document.addEventListener("click", function(ev){
            const target = ev && ev.target && ev.target.closest ? ev.target.closest("#input_run_pipeline") : null;
            if (!target) return;
            if (target.disabled) return;
            forcedBusy = true;
            if (inputTabActive()){
                showOverlay();
            }
        }, true);
        document.addEventListener("shiny:busy", function(){
            if ((datasetLoadPending || forcedBusy) && inputTabActive()){
                showOverlay();
            }
        });
        document.addEventListener("shiny:idle", function(){
            datasetLoadPending = false;
            if (!forcedBusy){
                hideOverlay();
            }
        });
        document.addEventListener("shown.bs.tab", function(){
            if (!((datasetLoadPending || forcedBusy) && inputTabActive())){
                hideOverlay();
            }
        });
    })();
    """
)

INLINE_HELP_TOOLTIP_SCRIPT = ui.tags.script(
    """
    (function(){
        let tooltipEl = null;
        let activeTarget = null;
        function ensureTooltip(){
            if (tooltipEl) return tooltipEl;
            tooltipEl = document.createElement('div');
            tooltipEl.className = 'mk-floating-help-tooltip';
            tooltipEl.setAttribute('role', 'tooltip');
            document.body.appendChild(tooltipEl);
            return tooltipEl;
        }
        function hideTooltip(){
            const el = ensureTooltip();
            el.style.display = 'none';
            el.innerHTML = '';
            activeTarget = null;
        }
        function positionTooltip(target){
            const el = ensureTooltip();
            const rect = target.getBoundingClientRect();
            const margin = 12;
            const desiredLeft = rect.right + margin;
            const maxLeft = window.innerWidth - el.offsetWidth - 12;
            const left = Math.max(12, Math.min(desiredLeft, maxLeft));
            const centerTop = rect.top + (rect.height * 0.5) - (el.offsetHeight * 0.5);
            const top = Math.max(12, Math.min(centerTop, window.innerHeight - el.offsetHeight - 12));
            el.style.left = left + 'px';
            el.style.top = top + 'px';
        }
        function showTooltip(target){
            const html = target.getAttribute('data-help-tooltip-html');
            if (!html) return;
            const el = ensureTooltip();
            activeTarget = target;
            const host = target.closest('.mk-es-overlay') || document.fullscreenElement || document.body;
            if (el.parentNode !== host) host.appendChild(el);
            el.innerHTML = html;
            el.style.display = 'block';
            positionTooltip(target);
        }
        document.addEventListener('mouseenter', function(ev){
            const target = ev.target && ev.target.closest ? ev.target.closest('.mk-inline-help[data-help-tooltip-html]') : null;
            if (!target) return;
            showTooltip(target);
        }, true);
        document.addEventListener('mouseleave', function(ev){
            const target = ev.target && ev.target.closest ? ev.target.closest('.mk-inline-help[data-help-tooltip-html]') : null;
            if (!target) return;
            hideTooltip();
        }, true);
        document.addEventListener('focusin', function(ev){
            const target = ev.target && ev.target.closest ? ev.target.closest('.mk-inline-help[data-help-tooltip-html]') : null;
            if (!target) return;
            showTooltip(target);
        });
        document.addEventListener('focusout', function(ev){
            const target = ev.target && ev.target.closest ? ev.target.closest('.mk-inline-help[data-help-tooltip-html]') : null;
            if (!target) return;
            hideTooltip();
        });
        window.addEventListener('scroll', function(){
            if (activeTarget) positionTooltip(activeTarget);
        }, true);
        window.addEventListener('resize', function(){
            if (activeTarget) positionTooltip(activeTarget);
        });
    })();
    """
)

MODE_BEHAVIOR_SCRIPT = ui.tags.script(
    """
    (function(){
        const MODE_INPUT_ID = "mode_selector";
        const targetIds = [
            "show_background_image",
            "show_groups",
            "show_multi_protein_indicator",
            "show_arrows",
            "show_text_boxes"
        ];
        const CUSTOM_DEFAULTS = {
            show_background_image: false,
            show_groups: false,
            show_multi_protein_indicator: false,
            show_arrows: true,
            show_text_boxes: true
        };
        const MODE_PRESETS = {
            analysis: {
                show_background_image: true,
                show_groups: true,
                show_multi_protein_indicator: false,
                show_arrows: true,
                show_text_boxes: false
            },
            figure: {
                show_background_image: false,
                show_groups: false,
                show_multi_protein_indicator: false,
                show_arrows: true,
                show_text_boxes: true
            }
        };
        let batchDepth = 0;
        const pendingValues = [];
        function pushValue(id, value){
            if (window.Shiny && typeof window.Shiny.setInputValue === "function") {
                window.Shiny.setInputValue(id, value, {priority: "event"});
            } else {
                pendingValues.push([id, value]);
            }
        }
        function beginBatch(){
            batchDepth += 1;
            if (batchDepth === 1){
                pushValue("mode_batch_active", true);
            }
        }
        function endBatch(){
            if (batchDepth === 0){
                return;
            }
            batchDepth -= 1;
            if (batchDepth === 0){
                pushValue("mode_batch_active", false);
                pushValue("mode_batch_flush", Date.now());
            }
        }
        function flushPending(){
            if (!(window.Shiny && typeof window.Shiny.setInputValue === "function")) {
                return;
            }
            while (pendingValues.length){
                const [id, value] = pendingValues.shift();
                window.Shiny.setInputValue(id, value, {priority: "event"});
            }
        }
        document.addEventListener("shiny:connected", flushPending);

        function ready(fn){
            if (document.readyState === "complete" || document.readyState === "interactive") {
                fn();
            } else {
                document.addEventListener("DOMContentLoaded", fn);
            }
        }

        ready(() => {
            const radioWrapper = document.getElementById(MODE_INPUT_ID);
            if (!radioWrapper) {
                return;
            }
            const radioInputs = Array.from(
                radioWrapper.querySelectorAll('input[type="radio"]')
            );
            if (!radioInputs.length) {
                return;
            }
            const targetEls = targetIds
                .map((id) => document.getElementById(id))
                .filter((el) => el);
            if (targetEls.length === 0) {
                return;
            }

            function setTargets(values, lock){
                targetEls.forEach((el) => {
                    const desired = Object.prototype.hasOwnProperty.call(values, el.id) ? values[el.id] : undefined;
                    if (typeof desired === "boolean" && el.checked !== desired){
                        el.checked = desired;
                        pushValue(el.id, desired);
                    }
                    el.disabled = !!lock;
                    const wrapper = el.closest(".form-check");
                    if (wrapper){
                        wrapper.classList.toggle("mode-control-disabled", !!lock);
                    }
                });
            }

            function collectCurrentValues(){
                const snapshot = {};
                targetEls.forEach((el) => {
                    snapshot[el.id] = !!el.checked;
                });
                return snapshot;
            }

            function applyValues(values, lock){
                beginBatch();
                setTargets(values, lock);
                endBatch();
            }

            function getSelectedMode(){
                const active = radioInputs.find((input) => input.checked);
                return active ? active.value : null;
            }

            function sanitizeMode(candidate){
                if (!candidate) {
                    return "custom";
                }
                if (candidate === "custom") {
                    return "custom";
                }
                return Object.prototype.hasOwnProperty.call(MODE_PRESETS, candidate) ? candidate : "custom";
            }

            function syncModeInput(mode){
                radioInputs.forEach((input) => {
                    const shouldCheck = input.value === mode;
                    if (input.checked !== shouldCheck){
                        input.checked = shouldCheck;
                    }
                });
                pushValue(MODE_INPUT_ID, mode);
            }

            let currentMode = sanitizeMode(getSelectedMode());
            let customValues = Object.assign({}, CUSTOM_DEFAULTS);

            function enterCustom(useDefaults){
                currentMode = "custom";
                if (useDefaults) {
                    customValues = Object.assign({}, CUSTOM_DEFAULTS);
                }
                applyValues(customValues, false);
                syncModeInput("custom");
            }

            function applyPreset(mode){
                if (!Object.prototype.hasOwnProperty.call(MODE_PRESETS, mode)){
                    return;
                }
                currentMode = mode;
                applyValues(MODE_PRESETS[mode], true);
                syncModeInput(mode);
            }

            function handleModeSelection(mode, fromUser){
                if (mode === "custom"){
                    if (currentMode !== "custom"){
                        customValues = collectCurrentValues();
                    }
                    enterCustom(!fromUser);
                    return;
                }
                if (!Object.prototype.hasOwnProperty.call(MODE_PRESETS, mode)){
                    return;
                }
                if (currentMode === "custom"){
                    customValues = collectCurrentValues();
                }
                applyPreset(mode);
            }

            radioInputs.forEach((input) => {
                input.addEventListener("change", () => {
                    if (!input.checked){
                        return;
                    }
                    handleModeSelection(input.value, true);
                });
            });

            targetEls.forEach((el) => {
                el.addEventListener("change", () => {
                    if (currentMode === "custom"){
                        customValues[el.id] = !!el.checked;
                    }
                });
            });

            customValues = collectCurrentValues();
            if (currentMode === "custom"){
                enterCustom(true);
            } else {
                applyPreset(currentMode);
            }
            pushValue("mode_batch_active", false);
            flushPending();
        });
    })();
    """
)

GRADIENT_TABLE_SCRIPT = ui.tags.script(
    """
    (function () {
        function setShinyInputValue(id, value, opts) {
            if (!window.Shiny) return false;
            if (typeof window.Shiny.setInputValue === 'function') {
                window.Shiny.setInputValue(id, value, opts || { priority: 'event' });
                return true;
            }
            if (typeof window.Shiny.onInputChange === 'function') {
                window.Shiny.onInputChange(id, value);
                return true;
            }
            return false;
        }
        function collectGradientRows(tableId) {
            const table = document.getElementById(tableId);
            if (!table) return [];
            const rows = [];
            const trs = table.querySelectorAll('tbody tr.mk-gradient-row');
            trs.forEach((tr) => {
                const valueEl = tr.querySelector('input.mk-grad-value');
                const colorEl = tr.querySelector('input.mk-grad-color');
                if (!valueEl || !colorEl) return;
                const rawValueText = String(valueEl.value || '').trim();
                if (!rawValueText) return;
                const rawValue = Number(rawValueText);
                const rawColor = String(colorEl.value || '').trim();
                if (!Number.isFinite(rawValue)) return;
                if (!/^#[0-9a-fA-F]{6}$/.test(rawColor)) return;
                rows.push({ value: rawValue, color: rawColor });
            });
            return rows;
        }
        function updatePreview(tableId, previewId) {
            const preview = document.querySelector('#' + previewId + ' .gradient-preview');
            if (!preview) return;
            const rows = collectGradientRows(tableId).sort((a, b) => Number(a.value) - Number(b.value));
            if (rows.length < 2) return;
            const min = Number(rows[0].value);
            const span = Number(rows[rows.length - 1].value) - min || 1;
            const stops = rows.map((row) => `${row.color} ${(((Number(row.value) - min) / span) * 100).toFixed(3)}%`);
            preview.style.background = 'linear-gradient(90deg, ' + stops.join(', ') + ')';
            preview.replaceChildren(...rows.map((row) => {
                const label = document.createElement('span');
                label.textContent = String(Number(row.value));
                return label;
            }));
        }
        function pushGradientRows(tableId, previewId) {
            updatePreview(tableId, previewId);
        }
        function makeGradientRow(value, color, removable) {
            const row = document.createElement('tr');
            row.className = 'mk-gradient-row';
            const valueCell = document.createElement('td');
            const valueInput = document.createElement('input');
            valueInput.type = 'number';
            valueInput.step = 'any';
            valueInput.className = 'mk-grad-value';
            valueInput.value = value == null ? '' : String(value);
            valueInput.placeholder = 'Enter value';
            valueCell.appendChild(valueInput);
            const colorCell = document.createElement('td');
            const colorInput = document.createElement('input');
            colorInput.type = 'color';
            colorInput.className = 'mk-grad-color';
            colorInput.value = color || '#ffffff';
            colorCell.appendChild(colorInput);
            const removeCell = document.createElement('td');
            if (removable) {
                const removeButton = document.createElement('button');
                removeButton.type = 'button';
                removeButton.className = 'mk-grad-remove';
                removeButton.setAttribute('aria-label', 'Remove gradient stop');
                removeButton.title = 'Remove gradient stop';
                removeButton.textContent = '×';
                removeCell.appendChild(removeButton);
            }
            row.append(valueCell, colorCell, removeCell);
            return row;
        }
        function applyPreset(tableId, previewId, presetName) {
            const colors = {
                main_default: ['#025196', '#fdb338'],
                tan_turquoise: ['#40b0a6', '#ffbe6a'],
                orange_purple: ['#512888', '#eb6123'],
                green_purple: ['#58094f', '#295e11'],
                red_blue: ['#2f67b1', '#bf2c23'],
                pink_blue: ['#10559a', '#db4c77'],
                yellow_pink: ['#db1048', '#f4b301'],
                brown_blue: ['#0f65a1', '#6a4a3c'],
            }[presetName];
            const table = document.getElementById(tableId);
            if (!colors || !table) return;
            const tbody = table.querySelector('tbody');
            if (!tbody) return;
            const presetRows = [[-2, colors[0]], [0, '#ffffff'], [2, colors[1]]]
                .map(([value, color]) => makeGradientRow(value, color, true));
            tbody.replaceChildren(...presetRows);
            pushGradientRows(tableId, previewId);
        }
        window.mkGradientTableUpdate = () => pushGradientRows('settings_gradient_table_editor', 'settings_gradient_preview');
        document.addEventListener('change', function (evt) {
            const target = evt && evt.target;
            if (!target || target.id !== 'settings_gradient_preset') return;
            applyPreset('settings_gradient_table_editor', 'settings_gradient_preview', target.value);
        });
        document.addEventListener('click', function (evt) {
            const addButton = evt.target && evt.target.closest && evt.target.closest('button.mk-gradient-add[data-table-id="settings_gradient_table_editor"]');
            if (addButton) {
                const tableId = addButton.getAttribute('data-table-id');
                const previewId = addButton.getAttribute('data-preview-id');
                const tbody = document.querySelector('#' + tableId + ' tbody');
                if (!tbody) return;
                const row = makeGradientRow(null, '#ffffff', true);
                tbody.appendChild(row);
                pushGradientRows(tableId, previewId);
                row.querySelector('input.mk-grad-value')?.focus();
                return;
            }
            const removeButton = evt.target && evt.target.closest && evt.target.closest('#settings_gradient_table_editor button.mk-grad-remove');
            if (removeButton) {
                const row = removeButton.closest('tr');
                if (row) row.remove();
                pushGradientRows('settings_gradient_table_editor', 'settings_gradient_preview');
                return;
            }
            const button = evt.target && evt.target.closest && evt.target.closest('#settings_apply_gradient');
            if (!button) return;
            const rows = collectGradientRows('settings_gradient_table_editor');
            if (rows.length < 2) return;
            const savedRows = document.getElementById('settings_gradient_stops_json');
            if (savedRows) {
                savedRows.value = JSON.stringify({ rows });
                savedRows.dispatchEvent(new Event('change', { bubbles: true }));
            }
            setShinyInputValue('settings_apply_gradient', { rows, ts: Date.now() }, { priority: 'event' });
        });
        document.addEventListener('change', function (evt) {
            const target = evt && evt.target;
            if (!target || !target.closest) return;
            if (target.closest('#settings_gradient_table_editor')) {
                pushGradientRows('settings_gradient_table_editor', 'settings_gradient_preview');
            }
        });
        document.addEventListener('DOMContentLoaded', function () {
            pushGradientRows('settings_gradient_table_editor', 'settings_gradient_preview');
        });
        setTimeout(() => pushGradientRows('settings_gradient_table_editor', 'settings_gradient_preview'), 300);
    })();
    """
)

OUTLINE_GRADIENT_TABLE_SCRIPT = ui.tags.script(
    str(GRADIENT_TABLE_SCRIPT.children[0])
    .replace("settings_gradient", "settings_outline_gradient")
        .replace("settings_gradient_stops_json", "settings_outline_gradient_stops_json")
        .replace("settings_apply_gradient", "settings_apply_outline_gradient")
    .replace("mkGradientTableUpdate", "mkOutlineGradientTableUpdate")
)

GRADIENT_APPLY_FEEDBACK = ui.TagList(
    ui.tags.style("""
        .gradient-apply-actions { display: flex; align-items: center; gap: 8px; margin-top: 10px; }
        .gradient-apply-actions .btn { height: 38px; min-width: 0; padding: 0 12px; white-space: nowrap; }
        .gradient-apply-success { display: inline-flex; width: 22px; height: 22px; align-items: center; justify-content: center;
            margin-inline-start: auto;
            color: #15803d; font-size: 22px; font-weight: 800; line-height: 1; opacity: 0; visibility: hidden;
            transition: opacity 350ms ease; }
    """),
    ui.tags.script("""
        (function () {
            function registerHandler() {
                if (!(window.Shiny && Shiny.addCustomMessageHandler)) {
                    window.setTimeout(registerHandler, 50);
                    return;
                }
                Shiny.addCustomMessageHandler('mk_gradient_apply_success', function (message) {
                    const mark = document.getElementById(message && message.id);
                    if (!mark) return;
                    window.clearTimeout(mark._hideTimer);
                    window.clearTimeout(mark._removeTimer);
                    mark.style.visibility = 'visible';
                    mark.setAttribute('aria-hidden', 'false');
                    window.requestAnimationFrame(() => { mark.style.opacity = '1'; });
                    mark._hideTimer = window.setTimeout(() => {
                        mark.style.opacity = '0';
                        mark._removeTimer = window.setTimeout(() => {
                            mark.style.visibility = 'hidden';
                            mark.setAttribute('aria-hidden', 'true');
                        }, 400);
                    }, 3000);
                });
            }
            registerHandler();
        })();
    """),
)

SVG_OUTLINE_FONT_BOOTSTRAP_SCRIPT = ui.tags.script(
    f"""
    window.__mkOutlineFontData = {{
        regularB64: {json.dumps(OUTLINE_FONT_REGULAR_B64)},
        boldB64: {json.dumps(OUTLINE_FONT_BOLD_B64)},
        source: "local-segoe"
    }};
    """
)

_CST_ORTHOLOG_NOTICE_ICON = ui.HTML(
    '<svg class="mk-cst-ortholog-notice-icon" viewBox="0 0 24 24" width="18" height="18" aria-hidden="true" focusable="false">'
    '<path d="M12 2.5 1.5 21h21L12 2.5z" fill="#f2a600" stroke="#8a5d00" stroke-width="1.2" stroke-linejoin="round"/>'
    '<path d="M12 9v6" stroke="#1f1600" stroke-width="2.2" stroke-linecap="round"/>'
    '<circle cx="12" cy="18" r="1.3" fill="#1f1600"/></svg>'
)


def _cst_ortholog_notice(prefix: str, cst_payload: Dict[str, Any]) -> Optional[ui.TagList]:
    """Warn mouse and rat users that CST diagrams are human pathways with DIOPT-assigned orthologs.

    The notice sits above the diagram, in the page flow, so it never covers the pathway or its controls.
    It stays until the user closes it, and stays closed for that pathway and species for the browser
    session, so redrawing the same diagram does not bring it back.
    """
    species = str(cst_payload.get("ortholog_species") or "").strip()
    if species not in {"Mouse", "Rat"}:
        return None
    organism = species.lower()
    notice_id = _prefixed_id(prefix, "cst_ortholog_notice")
    dismiss_key = f"mk-cst-ortholog-notice:{species}:{cst_payload.get('id') or cst_payload.get('name') or ''}"
    return ui.TagList(
        ui.div(
            {"id": notice_id, "class": "mk-cst-ortholog-notice", "role": "status", "hidden": True,
             "data-dismiss-key": dismiss_key},
            _CST_ORTHOLOG_NOTICE_ICON,
            ui.tags.p(
                ui.tags.strong("Human pathway, shown with " + organism + " data. "),
                f"CST pathways were drawn for human biology, and the {organism} orthologs for their proteins "
                f"were assigned with DIOPT. The diagram may not fully represent {organism} biology, so assess "
                f"the pathway and its nodes yourself before drawing conclusions for your organism.",
            ),
            ui.tags.button(
                {"type": "button", "class": "mk-cst-ortholog-notice-close",
                 "aria-label": "Dismiss the human pathway notice", "title": "Dismiss"},
                "×",
            ),
        ),
        ui.tags.script(
            f"""
            (function(){{
                const notice = document.getElementById({json.dumps(notice_id)});
                if (!notice) return;
                const key = notice.dataset.dismissKey;
                let dismissed = false;
                try {{ dismissed = window.sessionStorage.getItem(key) === '1'; }} catch (error) {{}}
                if (dismissed) {{ notice.remove(); return; }}
                notice.hidden = false;
                notice.querySelector('.mk-cst-ortholog-notice-close').addEventListener('click', function(){{
                    try {{ window.sessionStorage.setItem(key, '1'); }} catch (error) {{}}
                    notice.remove();
                }});
            }})();
            """
        ),
    )


def _download_citation_metadata(data: Dict[str, Any], prefix: str = "") -> ui.Tag:
    """Keep export attribution next to the rendered pathway, scoped to its viewer."""
    if prefix == "ks":
        # Kinase-Substrate diagrams come from PhosphoSitePlus, not from the default pathway settings.
        return ui.tags.span({
            "hidden": True,
            "data-mk-citation": json.dumps({
                "source": "phosphositeplus", "id": "", "title": "Kinase-Substrate network",
                "url": "https://www.phosphosite.org",
            }),
        })
    settings = data.get("general_data", {}).get("settings", {})
    cst = data.get("_cst_payload") or {}
    source = "cst" if data.get("_viewer_kind") == "cst_pdf" else str(settings.get("pathway_source") or "").lower()
    pathway_id = str(cst.get("id") or settings.get("pathway_id") or "").strip()
    title = str(cst.get("name") or settings.get("pathway_title") or "").strip()
    url = ""
    if source == "cst":
        # Use the scraped source URL rather than guessing a slug from the AI filename.
        key = re.sub(r"[^a-z0-9]", "", title.lower().removesuffix(" pathway"))
        for path in sorted((Path(BASE_DIR) / "cache" / "CST_Pathways").glob("*.json")):
            try:
                entry = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            entry_key = re.sub(r"[^a-z0-9]", "", str(entry.get("pathway_name") or "").lower().removesuffix(" pathway"))
            if key and key == entry_key:
                url = str(entry.get("pathway_url") or "")
                break
        if not url:
            url = "https://www.cellsignal.com/pathways"
    elif source == "wikipathways" and pathway_id:
        pathway_id = pathway_id.upper()
        url = f"https://www.wikipathways.org/pathways/{pathway_id}.html"
        if not title:
            options = _load_wikipathways_catalog_from_local_index(settings.get("species"), settings.get("species_code"))
            title = next((row["name"] for row in options if row["id"].upper() == pathway_id), "")
    elif source == "kegg" and pathway_id:
        url = f"https://www.kegg.jp/pathway/{pathway_id}"
        if not title:
            options = _get_kegg_pathway_options_for_species(str(settings.get("species_code") or pathway_id[:-5]))
            title = next((row["name"] for row in options if pathway_id.endswith(str(row.get("digits") or "-----"))), "")
    return ui.tags.span({
        "hidden": True,
        "data-mk-citation": json.dumps({"source": source, "id": pathway_id, "title": title, "url": url}),
    })


SVG_DOWNLOAD_SCRIPT = ui.tags.script(
    """
    (function(){
        function ensureCitationPopup(){
            var existing = document.getElementById("mk-citation-popup-overlay");
            if (existing) return existing;
            var overlay = document.createElement("div");
            overlay.id = "mk-citation-popup-overlay";
            overlay.setAttribute("aria-hidden", "true");
            overlay.style.cssText = [
                "position:fixed",
                "inset:0",
                "background:rgba(15,23,42,0.52)",
                "display:none",
                "align-items:center",
                "justify-content:center",
                "z-index:9999",
                "padding:16px"
            ].join(";");
            var panel = document.createElement("div");
            panel.style.cssText = [
                "position:relative",
                "width:min(760px,calc(100vw - 32px))",
                "max-height:calc(100dvh - 32px)",
                "overflow-y:auto",
                "box-sizing:border-box",
                "background:linear-gradient(180deg,#ffffff 0%,#f8fbff 100%)",
                "border:1px solid #cbd5e1",
                "border-radius:16px",
                "box-shadow:0 30px 70px rgba(15,23,42,0.28)",
                "padding:18px 20px 18px 20px",
                "font-family:Segoe UI,Tahoma,sans-serif",
                "color:#0f172a"
            ].join(";");
            panel.setAttribute("role", "dialog");
            panel.setAttribute("aria-modal", "true");
            panel.setAttribute("aria-labelledby", "mk-citation-popup-title");
            var closeBtn = document.createElement("button");
            closeBtn.type = "button";
            closeBtn.setAttribute("aria-label", "Close citation popup");
            closeBtn.textContent = "×";
            closeBtn.style.cssText = [
                "position:absolute",
                "top:10px",
                "right:10px",
                "width:30px",
                "height:30px",
                "border:1px solid #cbd5e1",
                "background:#ffffff",
                "border-radius:999px",
                "font-size:20px",
                "line-height:1",
                "cursor:pointer",
                "color:#334155"
            ].join(";");
            closeBtn.addEventListener("click", function(){
                overlay.style.display = "none";
                overlay.setAttribute("aria-hidden", "true");
            });
            var heading = document.createElement("div");
            heading.id = "mk-citation-popup-title";
            heading.textContent = "Citations & pathway permissions";
            heading.style.cssText = "font-size:22px;font-weight:800;margin:0 34px 8px 0;color:#0b1f33;";
            var sub = document.createElement("div");
            sub.textContent = "Please cite the pathway source and Map-Kinase when using this export in a manuscript or presentation.";
            sub.style.cssText = "font-size:14px;line-height:1.45;margin:0 0 12px 0;color:#334155;";
            var citationWrap = document.createElement("div");
            citationWrap.id = "mk-citation-popup-content";
            citationWrap.style.cssText = [
                "background:#f1f5f9",
                "border:1px solid #dbeafe",
                "border-left:4px solid #2563eb",
                "border-radius:12px",
                "padding:12px 13px"
            ].join(";");
            panel.appendChild(closeBtn);
            panel.appendChild(heading);
            panel.appendChild(sub);
            panel.appendChild(citationWrap);
            overlay.appendChild(panel);
            overlay.addEventListener("click", function(ev){
                if (ev.target === overlay){
                    overlay.style.display = "none";
                    overlay.setAttribute("aria-hidden", "true");
                }
            });
            document.addEventListener("keydown", function(ev){
                if (ev.key === "Escape" && overlay.style.display !== "none"){
                    overlay.style.display = "none";
                    overlay.setAttribute("aria-hidden", "true");
                }
            });
            document.body.appendChild(overlay);
            return overlay;
        }
        function citationInfoFor(el){
            var card = el && el.closest(".pathway-viewer-card");
            var metadata = card && card.querySelector("[data-mk-citation]");
            var info = {};
            try { info = JSON.parse(metadata.getAttribute("data-mk-citation")); } catch (_err) {}
            return info || {};
        }
        // Citation sections for one pathway; shared by this popup and the Download Diagram window.
        function renderCitations(content, info){
            info = info || {};
            content.replaceChildren();
            content.style.cssText = "display:grid;gap:16px;font-size:14px;line-height:1.6;overflow-wrap:anywhere;";
            function section(title){
                var el = document.createElement("section");
                el.style.cssText = "background:#f8fafc;border:1px solid #dbeafe;border-left:4px solid #2563eb;border-radius:12px;padding:14px 16px;";
                var heading = document.createElement("h3");
                heading.textContent = title;
                heading.style.cssText = "font-size:17px;font-weight:700;color:#1d4ed8;margin:0 0 10px;";
                el.appendChild(heading);
                content.appendChild(el);
                return el;
            }
            function line(parent, label, text){
                var p = document.createElement("p");
                p.style.cssText = "margin:8px 0;";
                if (label){
                    var strong = document.createElement("strong");
                    strong.textContent = label;
                    p.appendChild(strong);
                    p.appendChild(document.createElement("br"));
                }
                if (text) p.appendChild(document.createTextNode(text));
                parent.appendChild(p);
                return p;
            }
            function link(parent, text, url){
                if (!String(url || "").startsWith("https://")) return;
                var a = document.createElement("a");
                a.textContent = text;
                a.href = url;
                a.target = "_blank";
                a.rel = "noopener noreferrer";
                a.style.color = "#1d4ed8";
                parent.appendChild(a);
            }
            var source;
            if (info.source === "wikipathways"){
                source = section("WikiPathways");
                var db = line(source, "Database citation", "Agrawal, A.; Balcı, H.; Hanspers, K.; Coort, S. L.; Martens, M.; Slenter, D. N.; Ehrhart, F.; Digles, D.; Waagmeester, A.; Wassink, I.; Abbassi-Daloii, T.; Lopes, E. N.; Iyer, A.; Millán Acosta, J.; Willighagen, L. G.; Nishida, K.; Riutta, A.; Basaric, H.; Evelo, C. T.; Willighagen, E. L.; Kutmon, M.; Pico, A. R. WikiPathways 2024: Next Generation Pathway Database. Nucleic Acids Res. 2024, 52 (D1), D679–D689. ");
                link(db, "https://doi.org/10.1093/nar/gkad960", "https://doi.org/10.1093/nar/gkad960");
                var pathway = line(source, "Pathway-specific citation", (info.title || info.id) + " · " + info.id + " · ");
                link(pathway, info.url, info.url);
                var recommendation = line(source, "", "WikiPathways recommends citing the individual pathway permalink as well as its database paper. ");
                link(recommendation, "sandbox.wikipathways.org", "https://sandbox.wikipathways.org");
            } else if (info.source === "kegg"){
                source = section("KEGG");
                link(line(source, "Permission information", ""), "https://www.kegg.jp/feedback/copyright.html", "https://www.kegg.jp/feedback/copyright.html");
            } else if (info.source === "phosphositeplus"){
                source = section("PhosphoSitePlus");
                var psp = line(source, "Database citation", "Hornbeck, P. V.; Zhang, B.; Murray, B.; Kornhauser, J. M.; Latham, V.; Skrzypek, E. PhosphoSitePlus, 2014: Mutations, PTMs and Recalibrations. Nucleic Acids Res. 2015, 43 (D1), D512–D520. ");
                link(psp, "https://doi.org/10.1093/nar/gku1267", "https://doi.org/10.1093/nar/gku1267");
                link(line(source, "Kinase-substrate and regulatory-site data", ""), info.url, info.url);
            } else if (info.source === "cst"){
                source = section("CST");
                var pathway = line(source, "Pathway source", "Cell Signaling Technology, " + info.title + " · ");
                link(pathway, info.url, info.url);
                link(line(source, "Permission Information", ""), "https://www.cellsignal.com/pathways/science-pathways-permission", "https://www.cellsignal.com/pathways/science-pathways-permission");
            }
            line(section("Map-Kinase"), "Citation", "[Map-Kinase citation]");
        }
        function showCitationPopup(btn){
            var overlay = ensureCitationPopup();
            renderCitations(overlay.querySelector("#mk-citation-popup-content"), citationInfoFor(btn));
            (document.fullscreenElement || document.body).appendChild(overlay);
            overlay.style.display = "flex";
            overlay.setAttribute("aria-hidden", "false");
            overlay.querySelector("button").focus();
        }
        function downloadHref(href, filename){
            var link = document.createElement("a");
            link.href = href;
            link.download = filename;
            document.body.appendChild(link);
            link.click();
            link.remove();
        }
        function blobToDataUrl(blob){
            return new Promise(function(resolve, reject){
                var reader = new FileReader();
                reader.onload = function(){ resolve(reader.result); };
                reader.onerror = function(err){ reject(err || new Error("Failed to read blob")); };
                reader.readAsDataURL(blob);
            });
        }
        function coerceNumber(value, fallback){
            var num = Number(value);
            return Number.isFinite(num) ? num : fallback;
        }
        function htmlToExportLines(html){
            var source = String(html || "");
            if (!source) return [];
            var normalized = source
                .replace(/<br\\s*\\/?>/gi, "\\n")
                .replace(/<\\/div\\s*>/gi, "\\n")
                .replace(/<div[^>]*>/gi, "")
                .replace(/<\\/p\\s*>/gi, "\\n")
                .replace(/<p[^>]*>/gi, "")
                .replace(/<\\/li\\s*>/gi, "\\n")
                .replace(/<li[^>]*>/gi, "• ");
            var tmp = document.createElement("div");
            tmp.innerHTML = normalized;
            var text = (tmp.textContent || tmp.innerText || "").replace(/\\r\\n?/g, "\\n");
            return text
                .split("\\n")
                .map(function(line){ return line.replace(/\\s+/g, " ").trim(); })
                .filter(function(line){ return line.length > 0; });
        }
        function replaceForeignObjectsForExport(svg){
            if (!svg || !svg.querySelectorAll) return;
            var SVG_NS = "http://www.w3.org/2000/svg";
            var groups = Array.prototype.slice.call(svg.querySelectorAll('g[data-type="text-box"]'));
            groups.forEach(function(group){
                var foreign = group.querySelector('[data-role="text-fo"]');
                if (!foreign) return;
                var editor = foreign.querySelector('.mk-text-editor');
                if (!editor) {
                    foreign.remove();
                    return;
                }
                var lines = htmlToExportLines(editor.innerHTML);
                if (!lines.length) {
                    lines = htmlToExportLines(editor.textContent || "");
                }
                if (!lines.length) {
                    foreign.remove();
                    return;
                }
                var x = coerceNumber(foreign.getAttribute('x'), 0);
                var y = coerceNumber(foreign.getAttribute('y'), 0);
                var width = coerceNumber(foreign.getAttribute('width'), 160);
                var height = coerceNumber(foreign.getAttribute('height'), 80);
                var fontSize = coerceNumber(editor.style.fontSize, 14);
                var lineHeight = fontSize * 1.2;
                var align = String(editor.style.textAlign || 'left').toLowerCase();
                var justify = String(editor.style.justifyContent || 'flex-start').toLowerCase();
                var xPad = 4;
                var xPos = x + xPad;
                var anchor = 'start';
                if (align === 'center') {
                    xPos = x + width / 2;
                    anchor = 'middle';
                } else if (align === 'right' || align === 'end') {
                    xPos = x + width - xPad;
                    anchor = 'end';
                }
                var textHeight = Math.max(lineHeight, lines.length * lineHeight);
                var startY = y + fontSize;
                if (justify === 'center') {
                    startY = y + (height - textHeight) / 2 + fontSize;
                } else if (justify === 'flex-end' || justify === 'end') {
                    startY = y + height - textHeight + fontSize;
                }
                var textNode = document.createElementNS(SVG_NS, 'text');
                textNode.setAttribute('x', String(xPos));
                textNode.setAttribute('y', String(startY));
                textNode.setAttribute('fill', editor.style.color || '#000000');
                textNode.setAttribute('font-family', editor.style.fontFamily || 'Arial');
                textNode.setAttribute('font-size', String(fontSize));
                textNode.setAttribute('text-anchor', anchor);
                textNode.setAttribute('dominant-baseline', 'alphabetic');
                textNode.setAttribute('pointer-events', 'none');
                if (editor.style.fontWeight) textNode.setAttribute('font-weight', editor.style.fontWeight);
                if (editor.style.fontStyle) textNode.setAttribute('font-style', editor.style.fontStyle);
                if (editor.style.textDecoration && editor.style.textDecoration !== 'none') {
                    textNode.setAttribute('text-decoration', editor.style.textDecoration);
                }
                lines.forEach(function(line, idx){
                    var tspan = document.createElementNS(SVG_NS, 'tspan');
                    tspan.setAttribute('x', String(xPos));
                    if (idx === 0) {
                        tspan.setAttribute('dy', '0');
                    } else {
                        tspan.setAttribute('dy', String(lineHeight));
                    }
                    tspan.textContent = line;
                    textNode.appendChild(tspan);
                });
                group.appendChild(textNode);
                foreign.remove();
            });
        }
        function annotatePublicationLabelMetrics(sourceSvg, cloneSvg){
            if (!sourceSvg || !cloneSvg || !sourceSvg.querySelectorAll || !cloneSvg.querySelectorAll) return;
            var selector = "text.cst-protein-oval-label, text.cst-auto-ptm-site-label, text.cst-auto-ptm-symbol";
            var sourceNodes = Array.prototype.slice.call(sourceSvg.querySelectorAll(selector));
            var cloneNodes = Array.prototype.slice.call(cloneSvg.querySelectorAll(selector));
            var count = Math.min(sourceNodes.length, cloneNodes.length);
            for (var i = 0; i < count; i += 1){
                var src = sourceNodes[i];
                var dst = cloneNodes[i];
                if (!src || !dst || typeof src.getBBox !== "function") continue;
                try {
                    var box = src.getBBox();
                    if (!box) continue;
                    var x = Number(box.x || 0);
                    var y = Number(box.y || 0);
                    var w = Number(box.width || 0);
                    var h = Number(box.height || 0);
                    if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(w) || !Number.isFinite(h)) continue;
                    dst.setAttribute("data-mk-bbox", x.toFixed(3) + "," + y.toFixed(3) + "," + w.toFixed(3) + "," + h.toFixed(3));
                } catch (_bboxErr) {}
            }
        }
        // Elements that only exist for editing (handles, guides, selection outlines).
        var EXPORT_EXCLUDE = "[data-export-exclude]";
        function exportExcludeSelector(extra){
            return extra ? EXPORT_EXCLUDE + "," + extra : EXPORT_EXCLUDE;
        }
        function stripExportExcluded(root, extra){
            Array.prototype.slice.call(root.querySelectorAll(exportExcludeSelector(extra))).forEach(function(el){ el.remove(); });
        }
        // Screen rectangle -> {x, y, width, height} in the svg's own (viewBox) units.
        function screenRectToUser(svg, rect){
            var ctm = svg && svg.getScreenCTM && svg.getScreenCTM();
            if (!ctm || !rect) return null;
            var inv = ctm.inverse();
            var pt = svg.createSVGPoint();
            var xs = [], ys = [];
            [[rect.left, rect.top], [rect.right, rect.top], [rect.left, rect.bottom], [rect.right, rect.bottom]].forEach(function(c){
                pt.x = c[0]; pt.y = c[1];
                var p = pt.matrixTransform(inv);
                xs.push(p.x); ys.push(p.y);
            });
            var x = Math.min.apply(null, xs), y = Math.min.apply(null, ys);
            return { x: x, y: y, width: Math.max.apply(null, xs) - x, height: Math.max.apply(null, ys) - y };
        }
        var NON_DRAWN_TAGS = { defs: 1, clippath: 1, mask: 1, marker: 1, symbol: 1, pattern: 1, lineargradient: 1, radialgradient: 1, filter: 1, style: 1, title: 1, desc: 1, metadata: 1, script: 1 };
        // Bounding box of everything drawn in the svg (diagram units), editing UI and hidden items left out.
        function exportContentBounds(svg, extra){
            if (!svg) return null;
            var selector = exportExcludeSelector(extra);
            var box = null;
            function visit(el){
                if (el.nodeType !== 1) return;
                var tag = String(el.tagName || "").toLowerCase();
                if (NON_DRAWN_TAGS[tag]) return;
                if (el.matches && el.matches(selector)) return;
                if (tag === "g" || tag === "a" || tag === "switch"){
                    Array.prototype.forEach.call(el.children, visit);
                    return;
                }
                var rect = el.getBoundingClientRect();
                if (!rect || (!rect.width && !rect.height)) return;
                var style = window.getComputedStyle(el);
                if (style.display === "none" || style.visibility === "hidden" || Number(style.opacity) === 0) return;
                var user = screenRectToUser(svg, rect);
                if (!user) return;
                if (!box){ box = { x0: user.x, y0: user.y, x1: user.x + user.width, y1: user.y + user.height }; return; }
                box.x0 = Math.min(box.x0, user.x); box.y0 = Math.min(box.y0, user.y);
                box.x1 = Math.max(box.x1, user.x + user.width); box.y1 = Math.max(box.y1, user.y + user.height);
            }
            Array.prototype.forEach.call(svg.children, visit);
            return box ? { x: box.x0, y: box.y0, width: box.x1 - box.x0, height: box.y1 - box.y0 } : null;
        }
        // options: crop {x, y, width, height} in diagram units, exclude (extra selector), includeTooltips.
        function serializeSvg(svg, options){
            if (!svg) return null;
            options = options || {};
            var clone = svg.cloneNode(true);
            if (!clone.getAttribute("xmlns")){
                clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
            }
            replaceForeignObjectsForExport(clone);
            annotatePublicationLabelMetrics(svg, clone);
            stripExportExcluded(clone, options.exclude);
            var crop = options.crop;
            var width, height;
            if (crop && crop.width > 0 && crop.height > 0){
                clone.setAttribute("viewBox", [crop.x, crop.y, crop.width, crop.height].join(" "));
                clone.setAttribute("preserveAspectRatio", "xMidYMid meet");
                clone.style.removeProperty("width");
                clone.style.removeProperty("height");
                width = crop.width;
                height = crop.height;
            } else {
                var vb = clone.viewBox && clone.viewBox.baseVal;
                var rect = svg.getBoundingClientRect();
                width = (vb && vb.width) ? vb.width : (rect.width || 1200);
                height = (vb && vb.height) ? vb.height : (rect.height || 900);
            }
            clone.setAttribute("width", width);
            clone.setAttribute("height", height);
            if (options.includeTooltips !== false) appendPinnedTooltipToSvg(svg, clone, width, height);
            var serializer = new XMLSerializer();
            var text = serializer.serializeToString(clone);
            return { text: text, width: width, height: height };
        }
        function appendPinnedTooltipToSvg(sourceSvg, exportSvg, width, height, overlayContainer){
            var container = overlayContainer || sourceSvg.closest(".svg-container");
            if (!container) return;
            Array.prototype.slice.call(container.querySelectorAll(".mk-pinned-tooltip")).forEach(function(pinned){
            var rawText = String(pinned.innerText || pinned.textContent || "").replace(/\\r/g, "").trim();
            if (!rawText) return;
            var svgRect = sourceSvg.getBoundingClientRect();
            var tipRect = pinned.getBoundingClientRect();
            var viewBox = sourceSvg.viewBox && sourceSvg.viewBox.baseVal;
            var viewX = viewBox ? viewBox.x : 0;
            var viewY = viewBox ? viewBox.y : 0;
            var viewW = viewBox && viewBox.width ? viewBox.width : width;
            var viewH = viewBox && viewBox.height ? viewBox.height : height;
            var scaleX = viewW / Math.max(svgRect.width, 1);
            var scaleY = viewH / Math.max(svgRect.height, 1);
            var fontSize = Math.max(8, 12 * scaleX);
            var pad = Math.max(6, 10 * scaleX);
            var cardWidth = Math.min(Math.max(120 * scaleX, tipRect.width * scaleX), viewW - (16 * scaleX));
            var charsPerLine = Math.max(12, Math.floor((cardWidth - 2 * pad) / (fontSize * 0.55)));
            var lines = [];
            rawText.split(/\\n+/).forEach(function(paragraph){
                var words = paragraph.trim().split(/\\s+/).filter(Boolean);
                var line = "";
                words.forEach(function(word){
                    while (word.length > charsPerLine){
                        if (line) { lines.push(line); line = ""; }
                        lines.push(word.slice(0, charsPerLine));
                        word = word.slice(charsPerLine);
                    }
                    if (line && (line.length + 1 + word.length) > charsPerLine){
                        lines.push(line);
                        line = word;
                    } else {
                        line = line ? line + " " + word : word;
                    }
                });
                if (line) lines.push(line);
            });
            if (!lines.length) return;
            var lineHeight = fontSize * 1.32;
            var cardHeight = lines.length * lineHeight + 2 * pad;
            var marginX = 8 * scaleX;
            var marginY = 8 * scaleY;
            var availableHeight = Math.max(1, viewH - 2 * marginY);
            if (cardHeight > availableHeight){
                var fit = availableHeight / cardHeight;
                fontSize *= fit;
                pad *= fit;
                lineHeight *= fit;
                cardHeight = lines.length * lineHeight + 2 * pad;
            }
            var x = viewX + (tipRect.left - svgRect.left) * scaleX;
            var y = viewY + (tipRect.top - svgRect.top) * scaleY;
            x = Math.max(viewX + marginX, Math.min(x, viewX + viewW - cardWidth - marginX));
            y = Math.max(viewY + marginY, Math.min(y, viewY + viewH - cardHeight - marginY));
            var ns = "http://www.w3.org/2000/svg";
            var group = document.createElementNS(ns, "g");
            group.setAttribute("data-mk-pinned-tooltip-export", "1");
            var background = document.createElementNS(ns, "rect");
            background.setAttribute("x", String(x));
            background.setAttribute("y", String(y));
            background.setAttribute("width", String(cardWidth));
            background.setAttribute("height", String(cardHeight));
            background.setAttribute("rx", String(5 * scaleX));
            background.setAttribute("fill", "#0f172a");
            background.setAttribute("fill-opacity", "0.96");
            group.appendChild(background);
            lines.forEach(function(line, index){
                var textNode = document.createElementNS(ns, "text");
                textNode.setAttribute("x", String(x + pad));
                textNode.setAttribute("y", String(y + pad + (index + 0.82) * lineHeight));
                textNode.setAttribute("fill", "#ffffff");
                textNode.setAttribute("font-family", "Arial, sans-serif");
                textNode.setAttribute("font-size", String(fontSize));
                textNode.textContent = line;
                group.appendChild(textNode);
            });
            exportSvg.appendChild(group);
            });
        }
        window.__mkAppendPinnedTooltipsToSvg = appendPinnedTooltipToSvg;
        function inlineSvgImageResources(text){
            return new Promise(function(resolve){
                try {
                    var parser = new DOMParser();
                    var doc = parser.parseFromString(text, "image/svg+xml");
                    var svgEl = doc.documentElement;
                    if (!svgEl || svgEl.nodeName.toLowerCase() !== "svg"){
                        resolve(text);
                        return;
                    }
                    var images = Array.prototype.slice.call(svgEl.querySelectorAll("image"));
                    if (!images.length){
                        resolve(text);
                        return;
                    }
                    var tasks = images.map(function(node){
                        var rawHref = node.getAttribute("href") || node.getAttribute("xlink:href") || "";
                        rawHref = String(rawHref || "").trim();
                        if (!rawHref || rawHref.indexOf("data:") === 0 || rawHref.indexOf("blob:") === 0){
                            return Promise.resolve();
                        }
                        var resolvedHref = rawHref;
                        try {
                            resolvedHref = String(new URL(rawHref, window.location.href));
                        } catch (_urlErr) {}
                        return fetch(resolvedHref)
                            .then(function(resp){
                                if (!resp.ok) throw new Error("Failed to fetch SVG image resource: " + resolvedHref);
                                return resp.blob();
                            })
                            .then(function(blob){ return blobToDataUrl(blob); })
                            .then(function(dataUrl){
                                node.setAttribute("href", dataUrl);
                                node.setAttribute("xlink:href", dataUrl);
                            })
                            .catch(function(err){
                                console.warn("Failed to inline SVG image resource", resolvedHref, err);
                            });
                    });
                    Promise.all(tasks).then(function(){
                        try {
                            var serializer = new XMLSerializer();
                            resolve(serializer.serializeToString(svgEl));
                        } catch (_serializeErr){
                            resolve(text);
                        }
                    });
                } catch (_err){
                    resolve(text);
                }
            });
        }
        function decodeDataSvgMarkup(uri){
            var raw = String(uri || "").trim();
            if (!raw) return null;
            var prefix = "data:image/svg+xml";
            if (raw.slice(0, prefix.length).toLowerCase() !== prefix){
                return null;
            }
            var commaIndex = raw.indexOf(",");
            if (commaIndex < 0){
                return null;
            }
            var meta = String(raw.slice(prefix.length, commaIndex) || "");
            var payload = String(raw.slice(commaIndex + 1) || "");
            var isBase64 = /;base64/i.test(meta);
            try {
                if (isBase64){
                    var binary = atob(payload.replace(/\\s+/g, ""));
                    try {
                        if (window.TextDecoder){
                            var bytes = new Uint8Array(binary.length);
                            for (var i = 0; i < binary.length; i += 1){
                                bytes[i] = binary.charCodeAt(i);
                            }
                            return new TextDecoder("utf-8").decode(bytes);
                        }
                    } catch (_decodeErr) {}
                    return decodeURIComponent(escape(binary));
                }
                return decodeURIComponent(payload);
            } catch (_err){
                return null;
            }
        }
        function coerceSvgLength(value, fallback){
            if (value == null) return fallback;
            var num = Number(String(value).replace(/px$/i, "").trim());
            return Number.isFinite(num) ? num : fallback;
        }
        function parseSvgViewBox(value){
            var raw = String(value || "").trim();
            if (!raw){
                return { minX: 0, minY: 0, width: 24, height: 24 };
            }
            var parts = raw.split(/[\\s,]+/).filter(function(token){ return token.length > 0; });
            if (parts.length !== 4){
                return { minX: 0, minY: 0, width: 24, height: 24 };
            }
            var nums = parts.map(function(token){ return Number(token); });
            if (!nums.every(function(n){ return Number.isFinite(n); })){
                return { minX: 0, minY: 0, width: 24, height: 24 };
            }
            return { minX: nums[0], minY: nums[1], width: nums[2], height: nums[3] };
        }
        function vectorizeEmbeddedSvgImages(text){
            try {
                var parser = new DOMParser();
                var doc = parser.parseFromString(text, "image/svg+xml");
                var svgEl = doc.documentElement;
                if (!svgEl || String(svgEl.nodeName || "").toLowerCase() !== "svg"){
                    return text;
                }
                var SVG_NS = "http://www.w3.org/2000/svg";
                var XLINK_NS = "http://www.w3.org/1999/xlink";
                var images = Array.prototype.slice.call(svgEl.querySelectorAll("image"));
                images.forEach(function(imageNode){
                    var href = imageNode.getAttribute("href") || imageNode.getAttributeNS(XLINK_NS, "href") || imageNode.getAttribute("xlink:href") || "";
                    href = String(href || "").trim();
                    if (href.slice(0, 18).toLowerCase() !== "data:image/svg+xml"){
                        return;
                    }
                    var embeddedMarkup = decodeDataSvgMarkup(href);
                    if (!embeddedMarkup) return;
                    var embeddedDoc = parser.parseFromString(embeddedMarkup, "image/svg+xml");
                    var embeddedSvg = embeddedDoc && embeddedDoc.documentElement;
                    if (!embeddedSvg || String(embeddedSvg.nodeName || "").toLowerCase() !== "svg"){
                        return;
                    }
                    var imageX = coerceSvgLength(imageNode.getAttribute("x"), 0);
                    var imageY = coerceSvgLength(imageNode.getAttribute("y"), 0);
                    var imageWidth = coerceSvgLength(imageNode.getAttribute("width"), 0);
                    var imageHeight = coerceSvgLength(imageNode.getAttribute("height"), 0);
                    if (!(imageWidth > 0) || !(imageHeight > 0)){
                        return;
                    }
                    var vb = parseSvgViewBox(embeddedSvg.getAttribute("viewBox"));
                    if (!(vb.width > 0) || !(vb.height > 0)){
                        vb.width = 24;
                        vb.height = 24;
                    }
                    var scaleX = imageWidth / vb.width;
                    var scaleY = imageHeight / vb.height;
                    var groupNode = doc.createElementNS(SVG_NS, "g");
                    Array.prototype.slice.call(imageNode.attributes || []).forEach(function(attr){
                        var name = String(attr && attr.name || "");
                        if (!name) return;
                        if (name === "href" || name === "xlink:href" || name === "x" || name === "y" || name === "width" || name === "height"){
                            return;
                        }
                        groupNode.setAttribute(name, attr.value);
                    });
                    groupNode.setAttribute(
                        "transform",
                        "translate(" + imageX + " " + imageY + ") scale(" + scaleX + " " + scaleY + ") translate(" + (-vb.minX) + " " + (-vb.minY) + ")"
                    );
                    Array.prototype.slice.call(embeddedSvg.childNodes || []).forEach(function(child){
                        try {
                            groupNode.appendChild(doc.importNode(child, true));
                        } catch (_childErr) {}
                    });
                    if (groupNode.childNodes.length < 1){
                        return;
                    }
                    if (imageNode.parentNode){
                        imageNode.parentNode.replaceChild(groupNode, imageNode);
                    }
                });
                var serializer = new XMLSerializer();
                return serializer.serializeToString(svgEl);
            } catch (_err){
                return text;
            }
        }
        function makeOfficeSafeSvgText(text){
            return inlineSvgImageResources(text).then(function(inlinedText){
                return vectorizeEmbeddedSvgImages(inlinedText);
            }).catch(function(){
                return text;
            });
        }
        function parseInlineStyleValue(styleText, prop){
            var source = String(styleText || "");
            if (!source) return "";
            var rx = new RegExp("(?:^|;)\\s*" + prop.replace(/[.*+?^${}()|[\\]\\\\]/g, "\\$&") + "\\s*:\\s*([^;]+)", "i");
            var match = source.match(rx);
            return match && match[1] ? String(match[1]).trim() : "";
        }
        function ensureOpenTypeJs(){
            return new Promise(function(resolve, reject){
                if (window.opentype && typeof window.opentype.parse === "function"){
                    resolve(window.opentype);
                    return;
                }
                var existing = document.querySelector("script[data-mk-opentype]");
                if (existing && existing.dataset.loading === "1"){
                    existing.addEventListener("load", function(){
                        if (window.opentype && typeof window.opentype.parse === "function"){
                            resolve(window.opentype);
                        } else {
                            reject(new Error("opentype.js unavailable after load"));
                        }
                    });
                    existing.addEventListener("error", function(){ reject(new Error("Failed to load opentype.js")); });
                    return;
                }
                var script = document.createElement("script");
                script.src = "https://cdnjs.cloudflare.com/ajax/libs/opentype.js/1.3.4/opentype.min.js";
                script.async = true;
                script.dataset.mkOpentype = "1";
                script.dataset.loading = "1";
                script.onload = function(){
                    if (window.opentype && typeof window.opentype.parse === "function"){
                        resolve(window.opentype);
                    } else {
                        reject(new Error("opentype.js loaded but parse API missing"));
                    }
                };
                script.onerror = function(){ reject(new Error("Failed to load opentype.js")); };
                document.head.appendChild(script);
            });
        }
        function loadMkOutlineFonts(){
            if (window.__mkOutlineFontsPromise) return window.__mkOutlineFontsPromise;
            window.__mkOutlineFontsPromise = ensureOpenTypeJs().then(function(opentypeLib){
                var sourceData = window.__mkOutlineFontData || {};
                var regularB64 = String(sourceData.regularB64 || "").trim();
                var boldB64 = String(sourceData.boldB64 || "").trim();
                if (!regularB64 || !boldB64){
                    throw new Error("Local Segoe outline fonts were not found. Expected segoeui.ttf and segoeuib.ttf.");
                }
                var parseOne = function(b64){
                    var clean = String(b64 || "").replace(/\\s+/g, "");
                    if (!clean) throw new Error("Outline font payload was empty.");
                    var binary = atob(clean);
                    var bytes = new Uint8Array(binary.length);
                    for (var i = 0; i < binary.length; i += 1){
                        bytes[i] = binary.charCodeAt(i);
                    }
                    return opentypeLib.parse(bytes.buffer);
                };
                return { regular: parseOne(regularB64), bold: parseOne(boldB64) };
            });
            return window.__mkOutlineFontsPromise;
        }
        function fontWeightToNumber(value){
            var token = String(value || "").trim().toLowerCase();
            var numeric = Number(token);
            if (Number.isFinite(numeric)) return numeric;
            if (token === "bold") return 700;
            if (token === "bolder") return 800;
            if (token === "normal") return 400;
            if (token === "lighter") return 300;
            return 400;
        }
        function svgPathCommandsToD(commands){
            if (!Array.isArray(commands) || !commands.length) return "";
            var parts = [];
            commands.forEach(function(cmd){
                if (!cmd || !cmd.type) return;
                var t = String(cmd.type || "").toUpperCase();
                if (t === "M" || t === "L"){
                    parts.push(t + " " + Number(cmd.x || 0).toFixed(3) + " " + Number(cmd.y || 0).toFixed(3));
                    return;
                }
                if (t === "C"){
                    parts.push(
                        t + " "
                        + Number(cmd.x1 || 0).toFixed(3) + " " + Number(cmd.y1 || 0).toFixed(3) + " "
                        + Number(cmd.x2 || 0).toFixed(3) + " " + Number(cmd.y2 || 0).toFixed(3) + " "
                        + Number(cmd.x || 0).toFixed(3) + " " + Number(cmd.y || 0).toFixed(3)
                    );
                    return;
                }
                if (t === "Q"){
                    parts.push(
                        t + " "
                        + Number(cmd.x1 || 0).toFixed(3) + " " + Number(cmd.y1 || 0).toFixed(3) + " "
                        + Number(cmd.x || 0).toFixed(3) + " " + Number(cmd.y || 0).toFixed(3)
                    );
                    return;
                }
                if (t === "Z"){
                    parts.push("Z");
                }
            });
            return parts.join(" ");
        }
        function parseExportBBoxAttr(node){
            if (!node || !node.getAttribute) return null;
            var raw = String(node.getAttribute("data-mk-bbox") || "").trim();
            if (!raw) return null;
            var parts = raw.split(",");
            if (parts.length !== 4) return null;
            var nums = parts.map(function(v){ return Number(v); });
            if (!nums.every(function(v){ return Number.isFinite(v); })) return null;
            return { x: nums[0], y: nums[1], width: nums[2], height: nums[3] };
        }
        function outlinePublicationLabelsToPaths(text, fontPair, options){
            try {
                if (!fontPair || !fontPair.regular){
                    throw new Error("Publication outline fonts were not available.");
                }
                var debugOverlay = !!(options && options.debugOverlay);
                var parser = new DOMParser();
                var doc = parser.parseFromString(text, "image/svg+xml");
                var svgEl = doc.documentElement;
                if (!svgEl || String(svgEl.nodeName || "").toLowerCase() !== "svg"){
                    throw new Error("Invalid SVG payload for publication outlining.");
                }
                var SVG_NS = "http://www.w3.org/2000/svg";
                var selector = "text.cst-protein-oval-label, text.cst-auto-ptm-site-label, text.cst-auto-ptm-symbol";
                var nodes = Array.prototype.slice.call(svgEl.querySelectorAll(selector));
                if (!nodes.length) return text;
                var unsupportedFamilies = [];
                var convertedCount = 0;
                nodes.forEach(function(node){
                    var value = String(node.textContent || "").replace(/\\s+/g, " ").trim();
                    if (!value) return;
                    var className = String(node.getAttribute("class") || "");
                    var isProteinLabel = className.indexOf("cst-protein-oval-label") >= 0;
                    var isPtmSiteLabel = className.indexOf("cst-auto-ptm-site-label") >= 0;
                    var styleText = String(node.getAttribute("style") || "");
                    var fontSize = coerceSvgLength(node.getAttribute("font-size"), NaN);
                    if (!Number.isFinite(fontSize) || fontSize <= 0){
                        fontSize = coerceSvgLength(parseInlineStyleValue(styleText, "font-size"), 0);
                    }
                    if (!(fontSize > 0)) fontSize = 12;
                    var sourceFamily = String(
                        node.getAttribute("font-family")
                        || parseInlineStyleValue(styleText, "font-family")
                        || ""
                    );
                    var sourceFamilyNormalized = sourceFamily.toLowerCase();
                    if (
                        sourceFamilyNormalized
                        && sourceFamilyNormalized.indexOf("noto sans") < 0
                        && sourceFamilyNormalized.indexOf("arial") < 0
                        && sourceFamilyNormalized.indexOf("sans-serif") < 0
                    ){
                        unsupportedFamilies.push(sourceFamily || "(unknown)");
                        return;
                    }
                    var fontWeightValue = String(
                        node.getAttribute("font-weight")
                        || parseInlineStyleValue(styleText, "font-weight")
                        || "400"
                    );
                    var weight = fontWeightToNumber(fontWeightValue);
                    // CST protein/PTM labels are intended to render bold in publication exports.
                    var font = fontPair.bold || ((weight >= 600 && fontPair.bold) ? fontPair.bold : fontPair.regular);
                    var fill = String(
                        node.getAttribute("fill")
                        || parseInlineStyleValue(styleText, "fill")
                        || "#0f172a"
                    );
                    var x = coerceSvgLength(node.getAttribute("x"), 0);
                    var y = coerceSvgLength(node.getAttribute("y"), 0);
                    var anchor = String(
                        node.getAttribute("text-anchor")
                        || parseInlineStyleValue(styleText, "text-anchor")
                        || "start"
                    ).toLowerCase();
                    var dominant = String(
                        node.getAttribute("dominant-baseline")
                        || parseInlineStyleValue(styleText, "dominant-baseline")
                        || "alphabetic"
                    ).toLowerCase();
                    var bboxHint = parseExportBBoxAttr(node);
                    var startX = x;
                    var baselineY = y;
                    var transformPrefix = "";
                    var glyphPath;
                    if (bboxHint){
                        startX = 0;
                        glyphPath = font.getPath(value, startX, 0, fontSize, { kerning: true });
                        var hintedBox = glyphPath && typeof glyphPath.getBoundingBox === "function" ? glyphPath.getBoundingBox() : null;
                        if (hintedBox){
                            var hbX1 = Number(hintedBox.x1 || 0);
                            var hbY1 = Number(hintedBox.y1 || 0);
                            var hbW = Number(hintedBox.x2 || 0) - hbX1;
                            var hbH = Number(hintedBox.y2 || 0) - hbY1;
                            if (isPtmSiteLabel && hbW > 0.001 && hbH > 0.001 && Number(bboxHint.width || 0) > 0.001 && Number(bboxHint.height || 0) > 0.001){
                                var fitW = Number(bboxHint.width || 0);
                                var fitH = Number(bboxHint.height || 0);
                                var uniformScale = Math.min(fitW / hbW, fitH / hbH);
                                if (!Number.isFinite(uniformScale) || uniformScale <= 0){
                                    uniformScale = fitW / hbW;
                                }
                                // PTM labels look visually larger after bold outlining; trim slightly.
                                uniformScale = uniformScale * 0.94;
                                var scaledW = hbW * uniformScale;
                                var scaledH = hbH * uniformScale;
                                var txBox = Number(bboxHint.x || 0) + ((fitW - scaledW) * 0.5);
                                var tyBox = Number(bboxHint.y || 0) + ((fitH - scaledH) * 0.5);
                                transformPrefix =
                                    "translate(" + txBox.toFixed(3) + " " + tyBox.toFixed(3) + ") "
                                    + "scale(" + uniformScale.toFixed(6) + " " + uniformScale.toFixed(6) + ") "
                                    + "translate(" + (-hbX1).toFixed(3) + " " + (-hbY1).toFixed(3) + ")";
                            } else {
                                var dx = Number(bboxHint.x || 0) - hbX1;
                                var dy = Number(bboxHint.y || 0) - hbY1;
                                if (Number.isFinite(dx) && Number.isFinite(dy)){
                                    transformPrefix = "translate(" + dx.toFixed(3) + " " + dy.toFixed(3) + ")";
                                }
                            }
                        }
                    } else {
                        if (anchor === "middle"){
                            startX = x;
                        } else if (anchor === "end"){
                            startX = x;
                        }
                        var probePath = font.getPath(value, 0, 0, fontSize, { kerning: true });
                        var probeBbox = (probePath && typeof probePath.getBoundingBox === "function") ? probePath.getBoundingBox() : null;
                        if (probeBbox){
                            var centerX = (Number(probeBbox.x1 || 0) + Number(probeBbox.x2 || 0)) * 0.5;
                            if (anchor === "middle"){
                                startX = x - centerX;
                            } else if (anchor === "end"){
                                startX = x - Number(probeBbox.x2 || 0);
                            } else {
                                startX = x - Number(probeBbox.x1 || 0);
                            }
                            var topY = Number(probeBbox.y1 || 0);
                            var bottomY = Number(probeBbox.y2 || 0);
                            var centerY = (topY + bottomY) * 0.5;
                            if (dominant === "middle" || dominant === "central"){
                                baselineY = y - centerY;
                            } else if (dominant === "hanging" || dominant === "text-before-edge"){
                                baselineY = y - topY;
                            } else if (dominant === "ideographic" || dominant === "text-after-edge"){
                                baselineY = y - bottomY;
                            }
                        }
                        glyphPath = font.getPath(value, startX, baselineY, fontSize, { kerning: true });
                    }
                    if (!glyphPath || !Array.isArray(glyphPath.commands) || !glyphPath.commands.length){
                        return;
                    }
                    var d = svgPathCommandsToD(glyphPath.commands);
                    if (!d) return;
                    var proteinShiftY = isProteinLabel ? (fontSize * 0.36) : 0;
                    var opacity = Number(node.getAttribute("opacity"));
                    if (!Number.isFinite(opacity)){
                        opacity = Number(parseInlineStyleValue(styleText, "opacity"));
                    }
                    if (!Number.isFinite(opacity)) opacity = 1;
                    var pathNode = doc.createElementNS(SVG_NS, "path");
                    pathNode.setAttribute("d", d);
                    if (debugOverlay){
                        pathNode.setAttribute("fill", "#ef4444");
                        pathNode.setAttribute("opacity", "0.70");
                    } else {
                        pathNode.setAttribute("fill", fill || "#0f172a");
                        pathNode.setAttribute("opacity", Math.max(0, Math.min(1, opacity)).toFixed(3));
                    }
                    pathNode.setAttribute("stroke", "none");
                    pathNode.setAttribute("pointer-events", "none");
                    pathNode.setAttribute("data-mk-label-outlined", "1");
                    pathNode.setAttribute("data-role", String(node.getAttribute("data-role") || ""));
                    pathNode.setAttribute("data-node-id", String(node.getAttribute("data-node-id") || ""));
                    var ptmId = String(node.getAttribute("data-ptm-id") || "");
                    if (ptmId) pathNode.setAttribute("data-ptm-id", ptmId);
                    var nodeTransform = String(node.getAttribute("transform") || "").trim();
                    var shiftTransform = proteinShiftY ? ("translate(0 " + proteinShiftY.toFixed(3) + ")") : "";
                    var joinedTransform = [transformPrefix, shiftTransform, nodeTransform].filter(function(v){ return !!String(v || "").trim(); }).join(" ").trim();
                    if (joinedTransform){
                        pathNode.setAttribute("transform", joinedTransform);
                    }
                    if (node.parentNode){
                        if (debugOverlay){
                            node.setAttribute("fill", "#2563eb");
                            node.setAttribute("opacity", "1.000");
                            node.parentNode.insertBefore(pathNode, node.nextSibling);
                        } else {
                            node.parentNode.replaceChild(pathNode, node);
                        }
                        convertedCount += 1;
                    }
                });
                if (unsupportedFamilies.length){
                    var familyList = Array.from(new Set(unsupportedFamilies)).slice(0, 6).join(", ");
                    throw new Error("Unsupported label font family for outline conversion: " + familyList + ". Use a supported family or keep standard SVG.");
                }
                if (convertedCount < 1){
                    throw new Error("No publication labels were converted to outlines.");
                }
                var serializer = new XMLSerializer();
                return serializer.serializeToString(svgEl);
            } catch (_err){
                throw _err;
            }
        }
        function makePublicationSafeSvgText(text){
            return makeOfficeSafeSvgText(text).then(function(nextText){
                return loadMkOutlineFonts().then(function(fontPair){
                    return outlinePublicationLabelsToPaths(nextText, fontPair, { debugOverlay: false });
                });
            });
        }
        function makePublicationDebugSvgText(text){
            return makeOfficeSafeSvgText(text).then(function(nextText){
                return loadMkOutlineFonts().then(function(fontPair){
                    return outlinePublicationLabelsToPaths(nextText, fontPair, { debugOverlay: true });
                });
            }).catch(function(){
                return text;
            });
        }
        function ensureJsPdf(){
            return new Promise(function(resolve, reject){
                if (window.jspdf && window.jspdf.jsPDF){
                    resolve(window.jspdf.jsPDF);
                    return;
                }
                var existing = document.querySelector("script[data-mk-jspdf]");
                if (existing && existing.dataset.loading === "1"){
                    existing.addEventListener("load", function(){ resolve(window.jspdf && window.jspdf.jsPDF); });
                    existing.addEventListener("error", function(){ reject(new Error("Failed to load jsPDF")); });
                    return;
                }
                var script = document.createElement("script");
                script.src = "https://cdnjs.cloudflare.com/ajax/libs/jspdf/2.5.1/jspdf.umd.min.js";
                script.async = true;
                script.dataset.mkJspdf = "1";
                script.dataset.loading = "1";
                script.onload = function(){ resolve(window.jspdf && window.jspdf.jsPDF); };
                script.onerror = function(){ reject(new Error("Failed to load jsPDF")); };
                document.head.appendChild(script);
            });
        }
        function ensureCanvg(){
            return new Promise(function(resolve, reject){
                if (window.canvg && window.canvg.Canvg){
                    resolve(window.canvg);
                    return;
                }
                var existing = document.querySelector("script[data-mk-canvg]");
                if (existing && existing.dataset.loading === "1"){
                    existing.addEventListener("load", function(){ resolve(window.canvg); });
                    existing.addEventListener("error", function(){ reject(new Error("Failed to load canvg")); });
                    return;
                }
                var script = document.createElement("script");
                script.src = "https://cdnjs.cloudflare.com/ajax/libs/canvg/3.0.11/umd.min.js";
                script.async = true;
                script.dataset.mkCanvg = "1";
                script.dataset.loading = "1";
                script.onload = function(){ resolve(window.canvg); };
                script.onerror = function(){ reject(new Error("Failed to load canvg")); };
                document.head.appendChild(script);
            });
        }
        function findSvg(btn){
            if (!btn) return null;
            var scoped = btn.closest(".pathway-viewer-card");
            if (scoped){
                var found = scoped.querySelector(".svg-container svg");
                if (found) return found;
            }
            return document.querySelector(".svg-container svg");
        }
        function exportSerializedSvg(payload, format, name){
            if (!payload) return;
            var text = payload.text;
            var width = payload.width;
            var height = payload.height;
            var rasterScale = Number(payload.rasterScale) > 0 ? Number(payload.rasterScale) : 4;
            // Transparent backgrounds only make sense for PNG; PDF and JPEG stay white.
            var clearWhite = !(payload.transparent && format === "png");
            var maxRasterPixels = format === "pdf" ? 24000000 : 48000000;
            if (format === "svg"){
                return makeOfficeSafeSvgText(text).then(function(svgText){
                    var blob = new Blob([svgText], { type: "image/svg+xml" });
                    var href = URL.createObjectURL(blob);
                    downloadHref(href, name + ".svg");
                    setTimeout(function(){ URL.revokeObjectURL(href); }, 1500);
                }).catch(function(err){
                    console.warn("Office-safe SVG export fallback", err);
                    var blob = new Blob([text], { type: "image/svg+xml" });
                    var href = URL.createObjectURL(blob);
                    downloadHref(href, name + ".svg");
                    setTimeout(function(){ URL.revokeObjectURL(href); }, 1500);
                });
                return;
            }
            if (format === "svgprint"){
                return makePublicationSafeSvgText(text).then(function(svgText){
                    var blob = new Blob([svgText], { type: "image/svg+xml" });
                    var href = URL.createObjectURL(blob);
                    downloadHref(href, name + "_print.svg");
                    setTimeout(function(){ URL.revokeObjectURL(href); }, 1500);
                }).catch(function(err){
                    console.error("Publication-safe SVG export failed", err);
                    try {
                        window.alert("SVG Print export failed: " + (err && err.message ? err.message : "outline conversion failed"));
                    } catch (_alertErr) {}
                });
                return;
            }
            if (format === "svgdebug"){
                if (window.MAPKINASE_DEBUG_EXPORTS !== true){
                    console.warn("SVG debug export is disabled in this deployment.");
                    return;
                }
                makePublicationDebugSvgText(text).then(function(svgText){
                    var blob = new Blob([svgText], { type: "image/svg+xml" });
                    var href = URL.createObjectURL(blob);
                    downloadHref(href, name + "_debug.svg");
                    setTimeout(function(){ URL.revokeObjectURL(href); }, 1500);
                }).catch(function(err){
                    console.error("Publication-debug SVG export failed", err);
                    try {
                        window.alert("SVG Debug export failed: " + (err && err.message ? err.message : "debug outline conversion failed"));
                    } catch (_alertErr) {}
                });
                return;
            }
            return inlineSvgImageResources(text).then(function(inlinedText){
                var exportScale = rasterScale;
                var scaledWidth = Math.max(1, Math.round(width * exportScale));
                var scaledHeight = Math.max(1, Math.round(height * exportScale));
                var pixelCount = scaledWidth * scaledHeight;
                if (pixelCount > maxRasterPixels){
                    exportScale = Math.sqrt(maxRasterPixels / Math.max(width * height, 1));
                    scaledWidth = Math.max(1, Math.round(width * exportScale));
                    scaledHeight = Math.max(1, Math.round(height * exportScale));
                }
                var canvas = document.createElement("canvas");
                canvas.width = scaledWidth;
                canvas.height = scaledHeight;
                var ctx = canvas.getContext("2d");
                if (!ctx){ console.error("SVG raster export failed: canvas unavailable"); return; }
                var hasVectorPathwayBackground = false;
                try {
                    var exportDoc = new DOMParser().parseFromString(inlinedText, "image/svg+xml");
                    var backgroundNode = exportDoc.querySelector('image[data-kegg-bg="1"]');
                    var backgroundHref = backgroundNode && (backgroundNode.getAttribute("href") || backgroundNode.getAttribute("xlink:href") || "");
                    hasVectorPathwayBackground = String(backgroundHref || "").toLowerCase().indexOf("data:image/svg+xml") === 0;
                } catch (_backgroundCheckErr) {}
                var renderWithBrowser = function(){
                    return new Promise(function(resolve, reject){
                        var blobUrl = URL.createObjectURL(new Blob([inlinedText], { type: "image/svg+xml" }));
                        var image = new Image();
                        var finished = false;
                        var timer = window.setTimeout(function(){ finish(new Error("Browser SVG rasterization timed out")); }, 30000);
                        function finish(err){
                            if (finished) return;
                            finished = true;
                            window.clearTimeout(timer);
                            URL.revokeObjectURL(blobUrl);
                            if (err) reject(err); else resolve();
                        }
                        image.onload = function(){
                            try {
                                ctx.setTransform(1, 0, 0, 1, 0, 0);
                                ctx.fillStyle = clearWhite ? "white" : "rgba(0,0,0,0)";
                                ctx.fillRect(0, 0, canvas.width, canvas.height);
                                ctx.drawImage(image, 0, 0, canvas.width, canvas.height);
                                finish();
                            } catch (err){ finish(err); }
                        };
                        image.onerror = function(){ finish(new Error("Browser could not render exported SVG")); };
                        image.src = blobUrl;
                    });
                };
                var renderWithCanvg = function(){
                    return ensureCanvg().then(function(canvgLib){
                        if (!canvgLib || !canvgLib.Canvg) throw new Error("canvg unavailable");
                        ctx.save();
                        ctx.setTransform(1, 0, 0, 1, 0, 0);
                        ctx.fillStyle = clearWhite ? "white" : "rgba(0,0,0,0)";
                        ctx.fillRect(0, 0, canvas.width, canvas.height);
                        ctx.scale(exportScale, exportScale);
                        return canvgLib.Canvg.fromString(ctx, inlinedText, {
                            ignoreDimensions: true,
                            ignoreClear: true,
                        }).render().finally(function(){ ctx.restore(); });
                    });
                };
                return (hasVectorPathwayBackground ? renderWithBrowser() : renderWithCanvg()).then(function(){
                    if (format === "pdf"){
                        return ensureJsPdf().then(function(jsPDF){
                            if (!jsPDF){ console.error("jsPDF unavailable"); return; }
                            var orientation = width >= height ? "l" : "p";
                            var pdf = new jsPDF({ orientation: orientation, unit: "pt", format: [width, height] });
                            pdf.addImage(canvas.toDataURL("image/jpeg", 0.92), "JPEG", 0, 0, width, height);
                            pdf.save(name + ".pdf");
                        }).catch(function(err){ console.error("PDF export failed", err); });
                    } else {
                        var mime = format === "jpeg" ? "image/jpeg" : "image/png";
                        var ext = format === "jpeg" ? ".jpeg" : ".png";
                        var data = canvas.toDataURL(mime, 1.0);
                        downloadHref(data, name + ext);
                    }
                }).catch(function(err){
                    console.error("SVG raster export failed", err);
                });
            });
        }
        function exportSvg(svgEl, format, name){
            var payload = serializeSvg(svgEl);
            exportSerializedSvg(payload, format, name);
        }
        function findExportPayload(btn){
            if (!btn) return null;
            var scoped = btn.closest(".pathway-viewer-card");
            if (!scoped) return null;
            var svg = scoped.querySelector(".svg-container svg");
            if (svg){
                return { kind: "svg", value: svg };
            }
            var key = String(btn.getAttribute("data-mk-prefix") || ((scoped.dataset && scoped.dataset.prefix) || "")).toLowerCase();
            if (key && window.__mkExportSvgMap && typeof window.__mkExportSvgMap[key] === "function"){
                try {
                    var payload = window.__mkExportSvgMap[key]();
                    if (payload && payload.text){
                        return { kind: "payload", value: payload };
                    }
                } catch (err){
                    console.error("Custom export payload failed", err);
                }
            }
            svg = document.querySelector(".svg-container svg");
            if (svg){
                return { kind: "svg", value: svg };
            }
            return null;
        }
        document.addEventListener("click", function(ev){
            var btn = ev.target.closest("[data-mk-download]");
            if (!btn) return;
            ev.preventDefault();
            showCitationPopup(btn);
            var format = btn.getAttribute("data-mk-download");
            var target = findExportPayload(btn);
            if (!target){
                console.warn("No export target found for download");
                return;
            }
            var name = btn.getAttribute("data-mk-name") || "pathway";
            if (target.kind === "payload"){
                exportSerializedSvg(target.value, format, name);
            } else {
                exportSvg(target.value, format, name);
            }
        });
        window.mkExportPathwaySvg = exportSvg;
        // Used by the Download Diagram window (mk_export_studio.js) and the viewers' export sources.
        window.mkExportPipeline = {
            serializeSvg: serializeSvg,
            exportSerializedSvg: exportSerializedSvg,
            contentBounds: exportContentBounds,
            screenRectToUser: screenRectToUser,
            stripExcluded: stripExportExcluded,
            renderCitations: renderCitations,
            citationInfoFor: citationInfoFor,
            inlineImages: inlineSvgImageResources
        };
    })();
    """
)

# Download Diagram window: citations, crop preview and the download buttons.
EXPORT_STUDIO_SCRIPT = ui.tags.script(
    f"window.MAPKINASE_VERSION = {json.dumps(MAPKINASE_VERSION)};\n"
    + (Path(CURRENT_DIR) / "mk_export_studio.js").read_text(encoding="utf-8")
)


def _pathway_search_ui(prefix: str) -> ui.div:
    placeholder = "Type regex to search KEGG pathways..." if prefix != "web" else "Search pathways (regex or text)..."
    default_value = "" if prefix == "web" else DEFAULT_SETTINGS["pathway_id"]
    filter_btn_id = _prefixed_id(prefix, "pathway_filter_btn")
    filter_popup_id = _prefixed_id(prefix, "pathway_filter_popup")
    filter_choices = {opt: opt for opt in WEB_PATHWAY_SOURCES}
    children = []
    search_input = ui.input_text(
        _prefixed_id(prefix, "pathway_id"),
        "Pathway ID",
        value=default_value,
        placeholder=placeholder,
        width="100%",
    )
    if prefix == "web":
        children.append(
            ui.div(
                {"style": "display:flex; flex-direction:column; gap:8px; position:relative;", "class": "pathway-search-row"},
                ui.div({"style": "flex:1;"}, search_input),
                ui.div(
                    {"style": "display:flex; align-items:center; justify-content:space-between; gap:12px;"},
                    ui.tags.button(
                        ui.tags.i({"class": "fa fa-filter"}), "Filters",
                        {"id": filter_btn_id, "type": "button", "class": "ks-filter-button pathway-filter-button"}
                    ),
                    ui.div(
                        {"class": "pathway-action-buttons"},
                        ui.input_action_button(
                            _prefixed_id(prefix, "download_pathway_table"),
                            _icon_markup("download", "mk-inline-icon pathway-action-icon"),
                            class_="btn btn-outline-secondary btn-sm pathway-action-btn pathway-icon-btn",
                        ),
                        ui.tags.span("ssGSEA3.0", class_="pathway-method-label"),
                        ui.tags.span(
                            {"class": "mk-inline-help-wrap pathway-info-wrap"},
                            ui.tags.span(
                                {
                                    "class": "mk-inline-help pathway-info-bubble",
                                    "aria-label": "ssGSEA3.0 scoring information",
                                    "tabindex": "0",
                                    "data-help-tooltip-html": (
                                        "For each comparison, ssGSEA3.0 checks whether a pathway's measurements "
                                        "cluster near the high or low end of the ranked fold changes.<br><br>"
                                        "<strong>Protein</strong> scoring uses the largest absolute fold change per gene. "
                                        "<strong>PTM</strong> scoring analyzes each PTM dataset separately and keeps distinct "
                                        "site measurements that map to the same gene.<br><br>"
                                        "Use the absolute normalized enrichment score (NES) only to rank pathways "
                                        "for follow-up within each dataset and comparison. Statistical significance "
                                        "and pathway activity require separate evidence."
                                    ),
                                },
                                "i",
                            ),
                        ),
                    ),
                ),
                ui.div(
                    {"id": _prefixed_id(prefix, "fisher_run_progress"), "class": "fisher-run-progress"},
                    ui.div({"class": "fisher-run-progress-bar"}),
                    ui.div({"class": "fisher-run-progress-text"}, "Calculating ssGSEA3.0 enrichment"),
                ),
                ui.output_ui(_prefixed_id(prefix, "fisher_run_state")),
                ui.div(
                    {"id": filter_popup_id, "class": "ks-filter-popup"},
                    ui.div({"class": "ks-filter-row"},
                        ui.input_checkbox_group(
                            _prefixed_id(prefix, "pathway_filter_sources"),
                            "Sources",
                            choices=filter_choices,
                            selected=list(filter_choices.keys()),
                            inline=False,
                        ),
                    ),
                ),
                ui.tags.style(
                    """
                    .ks-filter-popup { display:none; }
                    .ks-filter-popup.active { display:block; }
                    .pathway-filter-button { gap: 0; }
                    .pathway-filter-button { gap: 0; }
                    .pathway-filter-button .fa { margin-right: 0; }
                    .pathway-action-buttons { display:flex; align-items:center; justify-content:flex-end; gap:8px; margin-left:auto; }
                    .pathway-action-btn {
                        height: 38px;
                        min-height: 38px;
                        display:flex;
                        align-items:center;
                        justify-content:center;
                        flex-wrap: nowrap;
                        gap: 8px;
                        font-weight: 600;
                    }
                    .pathway-icon-btn { width: 38px; min-width: 38px; padding: 0; }
                    .pathway-method-label { color:#334155; font-size:0.9rem; font-weight:500; white-space:nowrap; }
                    .pathway-info-wrap { margin-left:0; }
                    .pathway-info-bubble { width:18px; height:18px; font-size:12px; }
                    .pathway-action-icon { width: 17px; height: 17px; display:block; }
                    .fisher-run-progress {
                        display: none;
                        align-items: center;
                        gap: 10px;
                        margin-top: -2px;
                    }
                    .fisher-run-progress.active { display:flex; }
                    .fisher-run-progress-bar {
                        position: relative;
                        flex: 1 1 auto;
                        height: 6px;
                        border-radius: 999px;
                        overflow: hidden;
                        background: rgba(37, 99, 235, 0.14);
                    }
                    .fisher-run-progress-bar::before {
                        content: "";
                        position: absolute;
                        inset: 0;
                        width: 42%;
                        border-radius: inherit;
                        background: linear-gradient(90deg, #2563eb 0%, #60a5fa 100%);
                        animation: fisher-run-slide 1.1s ease-in-out infinite;
                    }
                    .fisher-run-progress-text {
                        flex: 0 0 auto;
                        color: #1f4fa3;
                        font-size: 0.84rem;
                        font-weight: 600;
                        white-space: nowrap;
                    }
                    @keyframes fisher-run-slide {
                        0% { transform: translateX(-120%); }
                        100% { transform: translateX(260%); }
                    }
                    """
                ),
                ui.tags.script(
                    f"""
                    (function(){{
                        const btn = document.getElementById('{filter_btn_id}');
                        const popup = document.getElementById('{filter_popup_id}');
                        const runProgress = document.getElementById('{_prefixed_id(prefix, "fisher_run_progress")}');
                        if (!btn || !popup) return;
                        btn.addEventListener('click', () => {{
                            popup.classList.toggle('active');
                        }});
                        document.addEventListener('click', (ev) => {{
                            if (!popup.contains(ev.target) && ev.target !== btn && !btn.contains(ev.target)) {{
                                popup.classList.remove('active');
                            }}
                        }}, true);
                    }})();
                    """
                ),
            )
        )
    else:
        children.append(search_input)
    if prefix == "web":
        # Hidden input to carry the selected pathway source (wikipathways/kegg)
        children.append(
            ui.div(
                {"style": "display:none;"},
                ui.input_text(
                    _prefixed_id(prefix, "pathway_source_choice"),
                    None,
                    value="wikipathways",
                    placeholder="",
                    width="100%",
                ),
            )
        )
    # Only non-web bookmarks show inline search results; web shows a full table instead.
    if prefix != "web":
        children.append(ui.output_ui(_prefixed_id(prefix, "pathway_search_results")))
    return ui.div(
        {"class": "pathway-search-wrapper", "id": _prefixed_id(prefix, "pathway_search_wrapper")},
        *children,
    )


def _simple_pathway_search_ui(prefix: str) -> ui.div:
    # Legacy KEGG-only search UI used for the Simple bookmark
    return ui.div(
        {"class": "pathway-search-wrapper", "id": _prefixed_id(prefix, "pathway_search_wrapper")},
        ui.input_text(
            _prefixed_id(prefix, "pathway_id"),
            "Pathway ID",
            value=DEFAULT_SETTINGS["pathway_id"],
            placeholder="Type regex to search KEGG pathways...",
        ),
        ui.output_ui(_prefixed_id(prefix, "pathway_search_results")),
    )


def _web_pathway_table_card(prefix: str) -> ui.card:
    return ui.card(
        ui.card_header(
            ui.div(
                ui.tags.span("Pathway Catalogue", class_="pathway-catalogue-title"),
                ui.div(ui.output_ui(_prefixed_id(prefix, "pathway_catalogue_context")), class_="pathway-catalogue-context"),
                class_="pathway-catalogue-header",
            ),
        ),
        _pathway_search_ui(prefix),
        ui.div(
            {"style": "margin-bottom:6px; color:#4b5563; font-size:0.9rem;"},
            "Click a row to select. Regex search above filters this table.",
        ),
        ui.output_ui(_prefixed_id(prefix, "pathway_table")),
    )


def _gradient_controls(prefix: str) -> ui.div:
    # Bookmark-level view only shows the shared gradient preview (values come from global Settings tab).
    return ui.div(
        {"class": "gradient-form"},
        ui.output_ui(_prefixed_id(prefix, "gradient_preview")),
    )


def _bookmark_gradient_preview(prefix: str) -> ui.div:
    return ui.div(
        {"class": "gradient-form"},
        ui.output_ui(_prefixed_id(prefix, "gradient_preview")),
    )


def _add_objects_panel(prefix: str) -> ui.card:
    settings_id = _prefixed_id(prefix, "spawn_settings_panel")
    mode_id = _prefixed_id(prefix, "spawn_layout_mode")
    grid_x_id = _prefixed_id(prefix, "spawn_grid_x")
    grid_y_id = _prefixed_id(prefix, "spawn_grid_y")
    grid_row_id = _prefixed_id(prefix, "spawn_grid_row")
    conc_arrows_id = _prefixed_id(prefix, "spawn_conc_arrows")
    conc_radius_mode_id = _prefixed_id(prefix, "spawn_conc_radius_mode")
    conc_radius_fixed_id = _prefixed_id(prefix, "spawn_conc_radius_fixed")
    conc_space_id = _prefixed_id(prefix, "spawn_conc_space")
    conc_arrow_stop_id = _prefixed_id(prefix, "spawn_conc_arrow_stop")
    conc_use_tooltip_id = _prefixed_id(prefix, "spawn_conc_use_tooltip")
    conc_tooltip_col_id = _prefixed_id(prefix, "spawn_conc_tooltip_col")

    return ui.card(
        ui.card_header("Add Objects"),
        ui.div(
            {"style": "display:flex; flex-direction:column; gap:8px;"},
            ui.div(
                {"style": "display:flex; gap:10px; align-items:center;"},
                ui.input_action_button(_prefixed_id(prefix, "spawn_protboxes"), "Add Protboxes", width="100%"),
            ),
            ui.div(
                {"class": "mk-input-title-with-help"},
                ui.tags.label({"for": _prefixed_id(prefix, "spawn_protboxes_ids")}, "UniProt IDs"),
                ui.tags.span(
                    {"class": "mk-inline-help-wrap"},
                    ui.tags.span(
                        {
                            "class": "mk-inline-help",
                            "aria-label": "UniProt ID and PTM site input help",
                            "tabindex": "0",
                            "data-help-tooltip-html": (
                                "Enter UniProt ID(s), separated by commas or new lines. To spawn only selected PTM sites, "
                                "append an underscore and the site number(s), separated by semicolons. For example, "
                                "<code>P35579_1369;1370</code>.<br/><br/>"
                                "For alternative UniProt IDs, separate the IDs with semicolons, optionally followed by "
                                "an underscore and the requested site(s), for example <code>A0A0R4J2E8;P43243</code> "
                                "or <code>A0A0R4J2E8;P43243_132</code>. Only PTMs found for those protein ID(s) "
                                "and site(s) will spawn; unmatched sites are ignored. If multiple PTM datasets contain the "
                                "same requested site, all matching PTMs spawn. Without a site suffix, the usual Max PTMs "
                                "setting controls automatic spawning."
                            ),
                        },
                        "i",
                    ),
                ),
            ),
            ui.input_text_area(
                _prefixed_id(prefix, "spawn_protboxes_ids"),
                None,
                rows=8,
                placeholder="e.g. P04637, Q9Y243\nP31749_185\nP35579_1369;1370\nA0A0R4J2E8;P43243_132",
                width="100%",
            ),
            ui.div(
                {"id": settings_id, "style": "border:1px solid #ddd; padding:10px; border-radius:8px; background:#fafafa;"},
                ui.input_radio_buttons(
                    mode_id,
                    "Layout Mode",
                    choices={"grid": "Grid layout", "concentric": "Concentric layout"},
                    selected="grid",
                    inline=True,
                ),
                ui.panel_conditional(
                    f"input.{mode_id} == 'grid'",
                    ui.div(
                        {"style": "display:flex; gap:10px; flex-wrap:wrap;"},
                        ui.input_numeric(grid_x_id, "Horizontal spacing (px)", value=75, min=10, max=400, width="180px"),
                        ui.input_numeric(grid_y_id, "Vertical spacing (px)", value=45, min=10, max=400, width="180px"),
                        ui.input_numeric(grid_row_id, "Boxes per row", value=5, min=1, max=20, width="140px"),
                    ),
                ),
                ui.panel_conditional(
                    f"input.{mode_id} == 'concentric'",
                    ui.div(
                        {"style": "display:flex; flex-direction:column; gap:8px;"},
                        ui.input_checkbox(conc_arrows_id, "Add arrows to center", value=True),
                        ui.input_radio_buttons(
                            conc_radius_mode_id,
                            "Ring radius",
                            choices={"auto": "Auto", "fixed": "Fixed"},
                            selected="auto",
                            inline=True,
                        ),
                        ui.panel_conditional(
                            f"input.{conc_radius_mode_id} == 'fixed'",
                            ui.input_numeric(conc_radius_fixed_id, "Fixed radius (px)", value=220, min=20, max=2000, width="200px"),
                        ),
                        ui.panel_conditional(
                            f"input.{conc_radius_mode_id} == 'auto'",
                            ui.input_numeric(conc_space_id, "Protbox space (auto)", value=70, min=10, max=400, width="200px"),
                        ),
                        ui.input_numeric(conc_arrow_stop_id, "Arrow stop radius (px)", value=50, min=0, max=500, width="220px"),
                        ui.input_checkbox(conc_use_tooltip_id, "Use tooltip column for encircling protboxes", value=False),
                        ui.input_select(
                            conc_tooltip_col_id,
                            "Tooltip column",
                            choices={c: c for c in (DEFAULT_SETTINGS.get("protein_tooltip_columns") or [])},
                            selected=None,
                        ),
                    ),
                ),
            ),
        ),
    )


def _settings_panel(cfg: Dict[str, Any]) -> ui.card:
    prefix = cfg["key"]
    controls: List[Any] = []
    top_controls: List[Any] = []
    is_ks = prefix == "ks"
    is_simple_web = prefix in {"simple", "web"}
    is_simple = prefix == "simple"
    ks_mode_toggle = None
    if is_ks:
        ks_sub_label = ui.span(
            "Substrates ",
            ui.span({"style": "color:#777; font-style:italic;"}, "(& Upstream Kinases)"),
        )
        ks_kin_label = ui.span(
            "Kinases ",
            ui.span({"style": "color:#777; font-style:italic;"}, "(& Downstream Substrates)"),
        )
        ks_mode_toggle = ui.div(
            {"class": "ks-mode-toggle", "style": "margin-bottom:8px;"},
            ui.input_radio_buttons(
                _prefixed_id(prefix, "ks_entity_mode"),
                None,
                choices={"substrate": ks_sub_label, "kinase": ks_kin_label},
                selected="substrate",
                inline=False,
            ),
        )
        controls.append(
            ui.div(
                {"class": "ks-evidence-toggle"},
                ui.input_checkbox_group(
                    _prefixed_id(prefix, "ks_evidence_types"),
                    None,
                    choices={"in_vivo": "in vivo", "in_vitro": "in vitro"},
                    selected=["in_vivo"],
                    inline=True,
                ),
            )
        )
        controls.append(
            ui.div(
                {"class": "ks-filter-panel"},
                ui.div(
                    {"style": "display:flex; align-items:center; gap:8px;"},
                    ui.tags.button(
                        ui.tags.i({"class": "fa fa-filter"}), "Filters",
                        {"id": _prefixed_id(prefix, "ks_filter_btn"), "type": "button", "class": "ks-filter-button"}
                    ),
                    ui.tags.button(
                        ui.tags.span("Refresh"),
                        {
                            "id": _prefixed_id(prefix, "ks_filter_refresh"),
                            "type": "button",
                            "class": "ks-filter-button",
                            "style": "background:#e5f4ff; color:#0f3d64;",
                            "title": "Refresh filters",
                            "onclick": f"Shiny.setInputValue('{_prefixed_id(prefix, 'ks_filter_refresh_evt')}', Date.now(), {{priority:'event'}});"
                        }
                    ),
                ),
                ui.div(
                    {"id": _prefixed_id(prefix, "ks_filter_popup"), "class": "ks-filter-popup"},
                    ui.div({"class": "ks-filter-row"},
                        ui.input_text(
                            _prefixed_id(prefix, "ks_filter_regex"),
                            "Regex search",
                            placeholder="Type regex...",
                        ),
                    ),
                    ui.tags.hr({"style": "margin:6px 0;"}),
                    ui.div(
                        {"style": "margin-top:6px;"},
                        ui.input_checkbox(
                            _prefixed_id(prefix, "ks_filter_reg_only"),
                            "Known regulatory sites only (substrates)",
                            value=False,
                        )
                    ),
                    ui.tags.hr({"style": "margin:6px 0;"}),
                    ui.div({"class": "ks-filter-row"},
                        ui.input_select(
                            _prefixed_id(prefix, "ks_filter_fc_op"),
                            "FC filter",
                            choices={ "": "Any", "gt": ">", "lt": "<", "ge": "â‰¥", "le": "â‰¤", "eq": "=", "ne": "â‰ "},
                            selected="",
                        ),
                        ui.input_text(
                            _prefixed_id(prefix, "ks_filter_fc_val"),
                            "Value",
                            placeholder="Enter number",
                        ),
                    ),
                    ui.tags.hr({"style": "margin:6px 0;"}),
                ),
                ui.tags.script(
                    f"""
                    (function(){{
                        const btn = document.getElementById('{_prefixed_id(prefix, "ks_filter_btn")}');
                        const popup = document.getElementById('{_prefixed_id(prefix, "ks_filter_popup")}');
                        const regexInput = document.getElementById('{_prefixed_id(prefix, "ks_filter_regex")}');
                        if (!btn || !popup) return;
                        const openPopup = () => {{
                            popup.classList.add('active');
                            if (regexInput) {{
                                regexInput.focus();
                                regexInput.select();
                            }}
                        }};
                        btn.addEventListener('click', () => {{
                            popup.classList.toggle('active');
                            if (popup.classList.contains('active')) openPopup();
                        }});
                        document.addEventListener('click', (ev) => {{
                            if (!popup.contains(ev.target) && ev.target !== btn && !btn.contains(ev.target)) {{
                                popup.classList.remove('active');
                            }}
                        }}, true);
                        document.addEventListener('keydown', (ev) => {{
                            if (ev.ctrlKey && ev.key.toLowerCase() === 'f') {{
                                const activeKs = document.querySelector('#bookmark_selector a.nav-link.active[data-value=\"ks\"]');
                                if (activeKs) {{
                                    ev.preventDefault();
                                    openPopup();
                                }}
                            }}
                        }});
                    }})();
                    """
                ),
            )
        )
        ks_layout_mode_id = _prefixed_id(prefix, "ks_layout_mode")
        ks_layout_radius_mode_id = _prefixed_id(prefix, "ks_conc_radius_mode")
        ks_two_col_side_id = _prefixed_id(prefix, "ks_two_col_focus_side")
        ks_two_col_columns_id = _prefixed_id(prefix, "ks_two_col_columns")
        ks_dataset_only_id = _prefixed_id(prefix, "ks_dataset_kinases_only")
        controls.append(
            ui.div(
                {"class": "ks-filter-panel"},
                ui.div(
                    {"style": "display:flex; align-items:center; gap:8px;"},
                    ui.tags.button(
                        ui.tags.i({"class": "fa fa-sliders"}), "Settings",
                        {"id": _prefixed_id(prefix, "ks_layout_btn"), "type": "button", "class": "ks-filter-button"}
                    ),
                    # Here rather than at the card's end, where the substrate table would push it out of view.
                    ui.div({"style": "margin-left:auto;"}, _download_diagram_button(prefix)),
                ),
                ui.div(
                    {"id": _prefixed_id(prefix, "ks_layout_popup"), "class": "ks-filter-popup"},
                    ui.div(
                        {"style": "font-weight:600; margin-bottom:6px;"},
                        "Data filters",
                    ),
                    ui.input_checkbox(
                        ks_dataset_only_id,
                        "Only include kinases represented in your data (table and viewer)",
                        value=False,
                    ),
                    ui.tags.hr({"style": "margin:8px 0;"}),
                    ui.div(
                        {"style": "font-weight:600; margin-bottom:6px;"},
                        "Layout",
                    ),
                    ui.input_radio_buttons(
                        ks_layout_mode_id,
                        "Protbox layout",
                        choices={"two_column": "Two-column layout", "concentric": "Concentric layout"},
                        selected="two_column",
                        inline=True,
                    ),
                    ui.panel_conditional(
                        f"input.{ks_layout_mode_id} == 'two_column'",
                        ui.div(
                            {"class": "ks-filter-row"},
                            ui.input_numeric(
                                _prefixed_id(prefix, "ks_layout_gap_x"),
                                "Horizontal gap (px)",
                                value=int(KS_LAYOUT_GAP_X_DEFAULT),
                                min=80,
                                max=1000,
                                width="180px",
                            ),
                            ui.input_numeric(
                                _prefixed_id(prefix, "ks_layout_spacing_y"),
                                "Vertical spacing (px)",
                                value=int(KS_VERTICAL_SPACING),
                                min=10,
                                max=300,
                                width="180px",
                            ),
                        ),
                        ui.div(
                            {"class": "ks-filter-row"},
                            ui.input_radio_buttons(
                                ks_two_col_side_id,
                                "Single-node side",
                                choices={"left": "Left", "right": "Right", "top": "Top", "bottom": "Bottom"},
                                selected="left",
                                inline=True,
                            ),
                            ui.input_numeric(
                                ks_two_col_columns_id,
                                "Columns on multi-node side",
                                value=1,
                                min=1,
                                max=6,
                                width="180px",
                            ),
                        ),
                        ui.div(
                            {"style": "font-size:11px; color:#666; margin-top:2px;"},
                            "Only nodes in the first column nearest the single node receive arrows.",
                        ),
                    ),
                    ui.panel_conditional(
                        f"input.{ks_layout_mode_id} == 'concentric'",
                        ui.div(
                            {"style": "display:flex; flex-direction:column; gap:8px;"},
                            ui.input_checkbox(_prefixed_id(prefix, "ks_conc_arrows"), "Add arrows to center", value=True),
                            ui.input_radio_buttons(
                                ks_layout_radius_mode_id,
                                "Ring radius",
                                choices={"auto": "Auto", "fixed": "Fixed"},
                                selected="auto",
                                inline=True,
                            ),
                            ui.panel_conditional(
                                f"input.{ks_layout_radius_mode_id} == 'fixed'",
                                ui.input_numeric(
                                    _prefixed_id(prefix, "ks_conc_radius_fixed"),
                                    "Fixed radius (px)",
                                    value=int(KS_CONCENTRIC_RADIUS_DEFAULT),
                                    min=20,
                                    max=2000,
                                    width="220px",
                                ),
                            ),
                            ui.panel_conditional(
                                f"input.{ks_layout_radius_mode_id} == 'auto'",
                                ui.input_numeric(
                                    _prefixed_id(prefix, "ks_conc_space"),
                                    "Protbox space (auto)",
                                    value=int(KS_CONCENTRIC_SPACE_DEFAULT),
                                    min=10,
                                    max=400,
                                    width="220px",
                                ),
                            ),
                            ui.input_numeric(
                                _prefixed_id(prefix, "ks_conc_arrow_stop"),
                                "Arrow stop radius (px)",
                                value=int(KS_CONCENTRIC_ARROW_STOP_DEFAULT),
                                min=0,
                                max=500,
                                width="220px",
                            ),
                        ),
                    ),
                ),
                ui.tags.script(
                    f"""
                    (function(){{
                        const btn = document.getElementById('{_prefixed_id(prefix, "ks_layout_btn")}');
                        const popup = document.getElementById('{_prefixed_id(prefix, "ks_layout_popup")}');
                        if (!btn || !popup) return;
                        const placePopup = () => {{
                            const rect = btn.getBoundingClientRect();
                            const width = Math.min(420, window.innerWidth - 24);
                            const left = Math.max(12, Math.min(rect.left, window.innerWidth - width - 12));
                            const roomBelow = window.innerHeight - rect.bottom - 20;
                            const roomAbove = rect.top - 20;
                            const above = roomBelow < 260 && roomAbove > roomBelow;
                            const available = Math.max(120, above ? roomAbove : roomBelow);
                            popup.style.position = 'fixed';
                            popup.style.zIndex = '2000';
                            popup.style.left = `${{left}}px`;
                            popup.style.width = `${{width}}px`;
                            popup.style.minWidth = '0';
                            popup.style.maxHeight = `${{available}}px`;
                            popup.style.overflowY = 'auto';
                            popup.style.top = above ? 'auto' : `${{rect.bottom + 8}}px`;
                            popup.style.bottom = above ? `${{window.innerHeight - rect.top + 8}}px` : 'auto';
                        }};
                        const closePopup = () => {{
                            popup.classList.remove('active');
                            popup.removeAttribute('style');
                        }};
                        btn.addEventListener('click', () => {{
                            if (popup.classList.contains('active')) {{
                                closePopup();
                            }} else {{
                                placePopup();
                                popup.classList.add('active');
                            }}
                        }});
                        document.addEventListener('click', (ev) => {{
                            if (!popup.contains(ev.target) && ev.target !== btn && !btn.contains(ev.target)) {{
                                closePopup();
                            }}
                        }}, true);
                        document.addEventListener('hide.bs.tab', closePopup);
                        window.addEventListener('resize', () => {{ if (popup.classList.contains('active')) placePopup(); }});
                    }})();
                    """
                ),
            )
        )
        controls.append(ui.output_ui(_prefixed_id(prefix, "ks_table")))
    if not is_ks:
        if cfg.get("show_search", False):
            if is_simple_web:
                load_btn_control = ui.input_action_button(
                    _prefixed_id(prefix, "generate"),
                    "Load Pathway",
                    width="auto",
                    style="white-space: nowrap; min-width: 140px;"
                )
                if cfg.get("key") == "web":
                    load_btn = ui.div(
                        {"style": "display:flex; align-items:center; gap:10px;"},
                        load_btn_control,
                        ui.tags.span(
                            {
                                "id": _prefixed_id(prefix, "generate_spinner"),
                                "class": "web-load-spinner",
                                "aria-live": "polite",
                            },
                            "Loading pathway..."
                        ),
                        ui.output_ui(_prefixed_id(prefix, "generate_feedback")),
                        ui.output_ui(_prefixed_id(prefix, "generate_button_state")),
                    )
                else:
                    load_btn = load_btn_control
                if is_simple:
                    search_ui = _simple_pathway_search_ui(prefix)
                    top_controls.append(
                        ui.div(
                            {"style": "display:flex; align-items:center; gap:10px; flex-wrap:wrap;"},
                            search_ui,
                            load_btn,
                        )
                    )
                else:
                    selected_label = ui.output_text(_prefixed_id(prefix, "selected_pathway_label"))
                    top_controls.append(
                        ui.div(
                            {"style": "display:flex; align-items:flex-end; gap:10px; flex-wrap:wrap;"},
                            load_btn,
                            ui.div({"style": "font-weight:600; color:#1f2937;"}, selected_label),
                        )
                    )
            else:
                controls.append(_pathway_search_ui(prefix))
        elif cfg.get("key") != "figure":
            controls.append(ui.div({"class": "pathway-search-empty"}, "Pathway search is not available for this bookmark."))
    # Buttons and I/O ordering/titles
    clear_btn: Optional[Any] = None
    if not is_ks:
        if cfg.get("start_blank"):
            if cfg.get("key") == "figure":
                clear_btn = ui.input_action_button(_prefixed_id(prefix, "generate"), "Clear Canvas", width="160px")
            else:
                controls.append(ui.input_action_button(_prefixed_id(prefix, "generate"), "Create Blank Canvas", width="100%"))
        else:
            if not is_simple_web:
                controls.append(ui.input_action_button(_prefixed_id(prefix, "generate"), "Generate Pathway", width="100%"))
    export_btn: Optional[Any] = None
    import_btn: Optional[Any] = None
    export_script: Optional[Any] = None
    if cfg.get("show_downloads", True):
        if cfg.get("key") not in {"figure", "web"}:
            controls.append(ui.download_button(_prefixed_id(prefix, "download_json"), "Download JSON", width="100%"))
        export_label = "Export Pathway" if cfg.get("key") == "figure" else "Export Custom Pathway"
        export_btn_id = _prefixed_id(prefix, "export_custom_pathway")
        export_spinner_id = _prefixed_id(prefix, "export_custom_pathway_spinner")
        export_action_btn = ui.input_action_button(export_btn_id, export_label, width="auto")
        # Hidden: the Download Diagram window's "Export as Custom Pathway" button clicks it.
        controls.append(
            ui.div(
                {"class": "mk-custom-export-host", "hidden": "hidden", "aria-hidden": "true"},
                export_action_btn,
                ui.tags.span({"id": export_spinner_id, "class": "mk-export-spinner", "style": "display:none;"}, "Preparing..."),
            )
        )
        # Download Diagram takes the Export button's place.
        export_btn = _download_diagram_button(prefix)
        export_script = ui.tags.script(
            f"""
            (function(){{
                const btn = document.getElementById('{export_btn_id}');
                const spinner = document.getElementById('{export_spinner_id}');
                if (!btn || !spinner) return;
                btn.addEventListener('click', () => {{
                    spinner.style.display = 'inline-flex';
                    btn.disabled = true;
                }});
            }})();
            """
        )
    if cfg.get("show_custom_io", True) and cfg.get("key") != "web":
        import_btn = ui.input_file(_prefixed_id(prefix, "upload_custom_pathway"), "Import Custom Pathway", accept=[".json"], multiple=False)
    if import_btn or export_btn:
        io_children = [btn for btn in (import_btn, export_btn) if btn is not None]
        controls.append(
            ui.div(
                {"style": "display:flex; gap:10px; flex-wrap:wrap; justify-content:flex-start; align-items:center;"},
                *io_children,
            )
        )
        if export_script is not None:
            controls.append(export_script)
    if cfg.get("show_toggles", True):
        toggle_controls = []
        if cfg.get("key") == "web":
            toggle_controls.append(
                ui.div(
                    {"class": "mk-mode-help-row"},
                    ui.input_checkbox(
                        _prefixed_id(prefix, "simple_kegg_mode"),
                        ui.TagList(
                            "Data Analysis Mode",
                            ui.tags.span(
                                {"class": "mk-inline-help-wrap"},
                                ui.tags.span(
                                    {
                                        "class": "mk-inline-help",
                                        "aria-label": "Data Analysis Mode help",
                                        "tabindex": "0",
                                        "data-help-tooltip-html": (
                                            "<strong>When on:</strong> uses the simpler data-analysis view for KEGG, WikiPathways, and CST. "
                                            "KEGG and WikiPathways show the pathway image background, while CST shows the PDF background and keeps imported CST arrows/text hidden.<br/><br/>"
                                            "<strong>When off:</strong> uses the full layout with arrows and text boxes, "
                                            "while the pathway background starts hidden but can be shown again with the Background Image button."
                                            "<br/><br/>Applies to KEGG, WikiPathways, and CST pathways."
                                        ),
                                    },
                                    "i",
                                ),
                            ),
                        ),
                        value=True,
                    ),
                )
            )
            # Badges are always rendered; this checkbox only shows/hides them in the loaded pathway.
            toggle_controls.append(
                ui.div(
                    {"class": "mk-mode-help-row mk-badge-row"},
                    ui.input_checkbox(
                        _prefixed_id(prefix, "viewer_toggle_multiProteins"),
                        ui.TagList(
                            "Show Protein Number Badges",
                            ui.tags.span(
                                {"class": "mk-inline-help-wrap"},
                                ui.tags.span(
                                    {
                                        "class": "mk-inline-help",
                                        "aria-label": "Protein number badge help",
                                        "tabindex": "0",
                                        "data-help-tooltip-html": (
                                            "<strong>Protein number badges</strong><br/>"
                                            "The number shows how many proteins could map to this pathway node. "
                                            "The node displays one selected protein, whose values are used in every comparison. "
                                            "Check the box to show badges instantly; uncheck it to hide them. They start hidden."
                                            "<img src='/viewer-help-assets/info/protein_number_badge.png' "
                                            "alt='Example pathway node with a blue badge showing two candidate proteins.'/>"
                                        ),
                                    },
                                    "i",
                                ),
                            ),
                        ),
                        value=False,
                    ),
                    # Adds one card with every legend sticker available for the open pathway.
                    ui.tags.button(
                        {
                            "type": "button",
                            "class": "btn btn-primary btn-sm mk-legend-card-btn mk-row-action-btn",
                            "data-mk-legend-card": prefix,
                            "title": "Add a card with every legend sticker for the open pathway",
                        },
                        "Add Legend",
                    ),
                    ui.tags.script(_LEGEND_CARD_BUTTON_SCRIPT),
                )
            )
            # One card child keeps the two checkboxes tight instead of using the card's section gap.
            toggle_controls = [ui.div({"class": "mk-mode-toggle-group"}, *toggle_controls)]
        if cfg.get("key") not in {"web", "figure"}:
            toggle_controls.extend([
                ui.input_checkbox(_prefixed_id(prefix, "show_arrows"), "Show arrows", value=_bool_default(cfg, "show_arrows")),
                ui.input_checkbox(_prefixed_id(prefix, "show_text_boxes"), "Show text boxes", value=_bool_default(cfg, "show_text_boxes")),
                ui.input_checkbox(_prefixed_id(prefix, "show_background_image"), "Background Image", value=_bool_default(cfg, "show_background_image")),
            ])
        controls.extend(toggle_controls)
    if export_btn is None and not is_ks:
        controls.append(ui.div({"class": "mk-download-diagram-row"}, _download_diagram_button(prefix)))
    header_rows: List[Any] = []
    if is_ks:
        if ks_mode_toggle:
            header_rows.append(ks_mode_toggle)
        header_rows.append(
            ui.div(
                {
                    "style": (
                        "display:flex; gap:12px; align-items:flex-start; flex-wrap:wrap; "
                        "margin-bottom:8px;"
                    )
                },
                ui.div({"style": "flex:1; min-width:260px;"}, _bookmark_gradient_preview(prefix)),
                ui.div({"style": "width:220px; min-width:200px;"}, ui.output_ui(_prefixed_id(prefix, "fc_selector"))),
            )
        )
    else:
        if cfg.get("key") == "figure" and cfg.get("start_blank"):
            header_rows.append(
                ui.div(
                    {
                        "style": (
                            "display:flex; gap:12px; align-items:center; flex-wrap:wrap; "
                            "margin-bottom:8px;"
                        )
                    },
                    ui.div({"style": "flex:1; min-width:260px;"}, _bookmark_gradient_preview(prefix)),
                    clear_btn if clear_btn else ui.input_action_button(_prefixed_id(prefix, "generate"), "Clear Canvas", width="160px"),
                )
            )
            header_rows.append(
                ui.div(
                    {"style": "margin-bottom:8px;"},
                    ui.output_ui(_prefixed_id(prefix, "fc_selector")),
                )
            )
        else:
            header_rows.append(_bookmark_gradient_preview(prefix))
            header_rows.append(ui.output_ui(_prefixed_id(prefix, "fc_selector")))

    return ui.card(
        ui.card_header(f"{cfg['label']} Settings"),
        *top_controls,
        *header_rows,
        *controls,
    )


def _download_diagram_button(prefix: str, *, classes: str = "btn btn-default") -> ui.Tag:
    """Opens the Download Diagram window (mk_export_studio.js) for this bookmark's viewer."""
    return ui.tags.button(
        {
            "type": "button",
            "class": f"{classes} mk-download-diagram-btn",
            "style": "width:auto;",
            "data-mk-download-diagram": prefix,
            "data-mk-name": f"{prefix}_pathway",
            "title": "Crop the diagram and download it as SVG, PDF, PNG or JPEG",
        },
        "Download Diagram",
    )


def _preview_panel(cfg: Dict[str, Any]) -> ui.card:
    prefix = cfg["key"]
    download_name = f"{prefix}_pathway"
    fullscreen_btn = None
    viewer_controls = None
    create_panel = None
    fullscreen_script = None
    toolbar_script = None
    if cfg.get("key") in {"web", "figure", "ks"}:
        btn_id = _prefixed_id(prefix, "fullscreen_btn")
        card_id = _prefixed_id(prefix, "viewer_card")
        panel_id = _prefixed_id(prefix, "viewer_overlay_panel")
        settings_btn_id = _prefixed_id(prefix, "viewer_settings_btn")
        create_panel_id = _prefixed_id(prefix, "viewer_create_panel")
        more_btn_id = _prefixed_id(prefix, "viewer_create_more")
        more_popup_id = _prefixed_id(prefix, "viewer_more_popup")
        more_close_id = _prefixed_id(prefix, "viewer_more_close")
        protein_search_id = _prefixed_id(prefix, "viewer_create_protein_search")
        protein_item_id = _prefixed_id(prefix, "viewer_create_protein_item")
        protein_popover_id = _prefixed_id(prefix, "viewer_create_protein_popover")
        arrow_select_id = _prefixed_id(prefix, "viewer_create_arrow_select")
        shape_select_id = _prefixed_id(prefix, "viewer_create_shape_select")
        text_add_id = _prefixed_id(prefix, "viewer_create_text_add")
        legend_add_id = _prefixed_id(prefix, "viewer_create_legend_add")
        legend_item_id = _prefixed_id(prefix, "viewer_create_legend_item")
        legend_popover_id = _prefixed_id(prefix, "viewer_create_legend_popover")
        legend_menu_id = _prefixed_id(prefix, "viewer_legend_menu")
        undo_btn_id = _prefixed_id(prefix, "viewer_create_undo")
        redo_btn_id = _prefixed_id(prefix, "viewer_create_redo")
        delete_btn_id = _prefixed_id(prefix, "viewer_create_delete")
        interaction_section_id = _prefixed_id(prefix, "viewer_create_interaction_section")
        edge_auto_btn_id = _prefixed_id(prefix, "viewer_create_edge_auto")
        edge_shortest_btn_id = _prefixed_id(prefix, "viewer_create_edge_shortest")
        edge_type_btn_id = _prefixed_id(prefix, "viewer_create_edge_type")
        edge_dash_btn_id = _prefixed_id(prefix, "viewer_create_edge_dash")
        edge_flip_btn_id = _prefixed_id(prefix, "viewer_create_edge_flip")
        drag_mode_btn_id = _prefixed_id(prefix, "viewer_create_drag_mode")
        select_mode_btn_id = _prefixed_id(prefix, "viewer_create_select_mode")
        protbox_snap_btn_id = _prefixed_id(prefix, "viewer_create_protbox_snap")
        protbox_align_btn_id = _prefixed_id(prefix, "viewer_create_protbox_align")
        arrow_snap_btn_id = _prefixed_id(prefix, "viewer_create_arrow_snap")
        control_specs = [
            ("background", "media-image", "Hide or show the pathway background image."),
            ("protboxes", "xmark-square", "Hide or show protein boxes."),
            ("ptms", "xmark-circle", "Hide or show PTM circles and labels."),
            ("ptmLabels", "phoscircle_label", "Hide or show PTM site labels."),
            ("ptmSymbols", "phoscircle_symbol", "Hide or show PTM symbols."),
            ("arrows", "arrow-right", "Hide or show pathway interactions."),
            ("compounds", "select-point3d", "Hide or show compounds."),
            ("compoundLabels", "metabolite_label", "Hide or show metabolite labels."),
            ("groups", "combine", "Hide or show group shapes."),
            ("tooltips", "edit-pencil", "Turn pathway tooltips on or off."),
        ]
        overlay_buttons = []
        for key, icon_name, title in control_specs:
            overlay_buttons.append(ui.tags.button(
                {
                    "id": _prefixed_id(prefix, f"viewer_toggle_{key}"),
                    "class": "viewer-overlay-btn",
                    "type": "button",
                    "title": title,
                    "aria-label": title,
                },
                _icon_markup(icon_name, "viewer-overlay-icon"),
            ))
        fullscreen_btn = ui.tags.button(
            {
                "id": btn_id,
                "class": "viewer-fullscreen-btn",
                "type": "button",
            },
            "Full Screen",
        )
        viewer_controls = ui.div(
            {"class": "viewer-overlay-panel", "id": panel_id},
            ui.tags.button(
                {
                    "id": settings_btn_id,
                    "class": "viewer-overlay-btn viewer-overlay-settings",
                    "type": "button",
                    "title": "Show or hide viewer display controls.",
                },
                "Hide Objects ^",
            ),
            ui.div(
                {"class": "viewer-overlay-controls"},
                *overlay_buttons,
            ),
        )
        create_panel = ui.div(
            {"class": "viewer-create-panel", "id": create_panel_id},
            ui.div(
                {"class": "viewer-create-scroll"},
                ui.div(
                    {"class": "viewer-create-card"},
                    ui.div(
                        {"class": "viewer-create-group viewer-create-item viewer-create-protein-item", "id": protein_item_id},
                        ui.div({"class": "viewer-create-group-label viewer-create-main-label"}, "Add Objects"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.input({"id": protein_search_id, "class": "viewer-create-field viewer-create-search", "type": "text", "placeholder": "Regex UniProt, gene symbol, HMDB ID, or Wiki ID"}),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group"},
                        ui.div({"class": "viewer-create-group-label"}, "Interaction"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.div(
                                {"class": "viewer-create-select-wrap"},
                                _icon_markup("arrow-right", "viewer-create-select-icon"),
                                ui.tags.select(
                                    {"id": arrow_select_id, "class": "viewer-create-field viewer-create-select viewer-create-select-interaction", "aria-label": "Add Edge"},
                                    ui.tags.option(" ", value="", selected=True, disabled=True),
                                    ui.tags.option("→ Arrow", value="arrow"),
                                    ui.tags.option("⊣ Inhibitor", value="inhibition"),
                                    ui.tags.option("─○ Circle", value="circle"),
                                    ui.tags.option("─➤ Binding", value="binding"),
                                    ui.tags.option("─⟋ Cleavage", value="cleavage"),
                                    ui.tags.option("─ Line", value="line"),
                                    ui.tags.option("⇢ Dashed Arrow", value="dashed_arrow"),
                                    ui.tags.option("╌⊣ Dashed Inhibitor", value="dashed_inhibition"),
                                    ui.tags.option("╌○ Dashed Circle", value="dashed_circle"),
                                    ui.tags.option("╌➤ Dashed Binding", value="dashed_binding"),
                                    ui.tags.option("╌⟋ Dashed Cleavage", value="dashed_cleavage"),
                                    ui.tags.option("╌ Line", value="dashed_line"),
                                ),
                            ),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group"},
                        ui.div({"class": "viewer-create-group-label"}, "Shape"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.div(
                                {"class": "viewer-create-select-wrap"},
                                _icon_markup("shapes", "viewer-create-select-icon viewer-create-shape-icon"),
                                ui.tags.select(
                                    {"id": shape_select_id, "class": "viewer-create-field viewer-create-select viewer-create-select-shape", "aria-label": "Add Shape"},
                                    ui.tags.option(" ", value="", selected=True, disabled=True),
                                    ui.tags.option("□ Square", value="square"),
                                    ui.tags.option("▢ Rounded", value="rounded"),
                                    ui.tags.option("○ Circle", value="circle"),
                                    ui.tags.option("] Bracket", value="bracket"),
                                ),
                            ),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group"},
                        ui.div({"class": "viewer-create-group-label"}, "Text"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": text_add_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Add Textbox", "aria-label": "Add Textbox"}, _icon_markup("text-box", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group viewer-create-item", "id": legend_item_id},
                        ui.div({"class": "viewer-create-group-label"}, "Legend"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": legend_add_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-legend-button", "type": "button", "title": "Add Legend", "aria-label": "Add Legend"}, _icon_markup("key-plus", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section", "id": interaction_section_id},
                        ui.div({"class": "viewer-create-section-label"}, "Interactions"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": edge_shortest_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Auto-add arrows using the shortest side-to-side path. Shortcut: Ctrl+Shift+A", "aria-label": "Shortest Auto Add Arrows", "disabled": "disabled"}, _icon_markup("divide-three-solid", "viewer-create-icon")),
                            ui.tags.button({"id": edge_type_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Cycle the selected interactor type. Shortcut: Ctrl+S", "aria-label": "Cycle Interactor Type", "disabled": "disabled"}, _icon_markup("arrow_head_switch", "viewer-create-icon")),
                            ui.tags.button({"id": edge_dash_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Toggle dashed or solid style for the selected interactor. Shortcut: Ctrl+D", "aria-label": "Toggle Interactor Dash", "disabled": "disabled"}, _icon_markup("data-transfer-up", "viewer-create-icon")),
                            ui.tags.button({"id": edge_flip_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Flip the selected interactor direction. Shortcut: Ctrl+F", "aria-label": "Flip Interactor Direction", "disabled": "disabled"}, _icon_markup("ruler-arrows", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section"},
                        ui.div({"class": "viewer-create-section-label"}, "Edit Controls"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button(
                                {"id": undo_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Undo", "aria-label": "Undo"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("undo", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("undo (1)", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button(
                                {"id": redo_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Redo", "aria-label": "Redo"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("redo", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("redo (1)", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button(
                                {"id": delete_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Select an object to delete.", "aria-label": "Delete Selected Object", "disabled": "disabled"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("xmark (1)", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("xmark (2)", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button({"id": drag_mode_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-mode-btn", "type": "button", "title": "Drag Mode", "aria-label": "Drag Mode"}, _icon_markup("drag-hand-gesture", "viewer-create-icon")),
                            ui.tags.button({"id": select_mode_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-mode-btn", "type": "button", "title": "Selection Mode", "aria-label": "Selection Mode"}, _icon_markup("frame-select", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section"},
                        ui.div({"class": "viewer-create-section-label"}, "Snapping"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button(
                                {"id": protbox_snap_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-snap-btn", "type": "button", "aria-label": "Protbox Snapping"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("protboxes_align", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("protboxes_not_align", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button(
                                {"id": protbox_align_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-snap-btn", "type": "button", "aria-label": "Protbox Alignment"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("align_on", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("align_off", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button(
                                {"id": arrow_snap_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-snap-btn", "type": "button", "aria-label": "Arrow Snapping"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("Arrow_snap", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("Arrow_not_snap", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section viewer-create-more-section"},
                        ui.div({"class": "viewer-create-section-label"}, "More"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": more_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-more-button", "type": "button", "title": "More settings", "aria-label": "More settings", "aria-expanded": "false"}, _icon_markup("settings2", "viewer-create-icon viewer-create-more-icon")),
                        ),
                    ),
                ),
            ),
            _appearance_editor(prefix, more_popup_id, more_close_id),
            _legend_editor(legend_menu_id),
            ui.div(
                {"id": protein_popover_id, "class": "viewer-create-popover viewer-create-protein-popover-overlay"},
            ),
            ui.div(
                {"id": legend_popover_id, "class": "viewer-create-popover viewer-create-legend-popover-overlay"},
                ui.div(
                    {"class": "viewer-create-option-stack"},
                    ui.tags.button({"class": "viewer-create-option", "type": "button", "data-legend-type": "horizontal"}, "Horizontal"),
                    ui.tags.button({"class": "viewer-create-option", "type": "button", "data-legend-type": "vertical"}, "Vertical"),
                ),
            ),
        )
        fullscreen_script = ui.tags.script(
            f"""
            (function(){{
                const btn = document.getElementById('{btn_id}');
                const card = document.getElementById('{card_id}');
                const panel = document.getElementById('{panel_id}');
                const settingsBtn = document.getElementById('{settings_btn_id}');
                const toggleButtons = {{
                    background: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_background")}'),
                    protboxes: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_protboxes")}'),
                    ptms: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_ptms")}'),
                    ptmLabels: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_ptmLabels")}'),
                    ptmSymbols: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_ptmSymbols")}'),
                    arrows: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_arrows")}'),
                    compounds: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_compounds")}'),
                    compoundLabels: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_compoundLabels")}'),
                    groups: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_groups")}'),
                    tooltips: document.getElementById('{_prefixed_id(prefix, "viewer_toggle_tooltips")}'),
                }};
                if (!btn || !card || !panel || !settingsBtn || btn.dataset.bound === '1') return;
                const getViewerKey = () => {{
                    const cstShell = card.querySelector('.cst-viewer-shell[data-cst-viewer-key]');
                    if (cstShell) {{
                        return String(cstShell.dataset.cstViewerKey || '');
                    }}
                    return '{prefix}';
                }};
                const getApi = () => {{
                    const viewerKey = getViewerKey();
                    return viewerKey && window.__mkViewerControls ? window.__mkViewerControls[viewerKey] : null;
                }};
                const updateSettingsLabel = () => {{
                    settingsBtn.textContent = panel.classList.contains('is-open') ? 'Hide Objects ⌄' : 'Hide Objects ^';
                }};
                const setPanelOpen = (open) => {{
                    panel.classList.toggle('is-open', !!open);
                    updateSettingsLabel();
                }};
                const syncToggleButtons = (state) => {{
                    if (!state) return;
                    Object.entries(toggleButtons).forEach(([key, el]) => {{
                        if (!el) return;
                        const enabled = state[key] !== false;
                        el.classList.toggle('is-off', !enabled);
                    }});
                }};
                function syncLabel(){{
                    const active = document.fullscreenElement === card;
                    btn.textContent = active ? 'Exit Full Screen' : 'Full Screen';
                    window.requestAnimationFrame(() => window.requestAnimationFrame(() => {{
                        const api = getApi();
                        if (api && typeof api.syncCanvasSize === 'function') api.syncCanvasSize();
                        window.dispatchEvent(new Event('resize'));
                    }}));
                }}
                btn.addEventListener('click', async () => {{
                    try {{
                        if (document.fullscreenElement === card) {{
                            await document.exitFullscreen();
                        }} else {{
                            await card.requestFullscreen();
                        }}
                    }} catch (err) {{
                        console.log('fullscreen toggle failed', err);
                    }}
                    syncLabel();
                }});
                document.addEventListener('fullscreenchange', syncLabel);
                settingsBtn.addEventListener('click', () => {{
                    setPanelOpen(!panel.classList.contains('is-open'));
                }});
                Object.entries(toggleButtons).forEach(([key, el]) => {{
                    if (!el) return;
                    el.addEventListener('click', () => {{
                        const api = getApi();
                        if (!api || typeof api.toggle !== 'function') return;
                        syncToggleButtons(api.toggle(key));
                    }});
                }});
                // The badge checkbox is the source of truth: it is applied instantly and to every newly loaded pathway.
                const badgeCheckbox = document.getElementById('{_prefixed_id(prefix, "viewer_toggle_multiProteins")}');
                const applyBadgeChoice = () => {{
                    if (!badgeCheckbox) return;
                    const api = getApi();
                    if (!api || typeof api.toggle !== 'function' || typeof api.getState !== 'function') return;
                    const shown = (api.getState() || {{}}).multiProteins === true;
                    if (shown !== !!badgeCheckbox.checked) api.toggle('multiProteins');
                }};
                badgeCheckbox?.addEventListener('change', applyBadgeChoice);
                window.addEventListener('mk-cst-controls-ready', (evt) => {{
                    if (String(evt?.detail?.viewerKey || '') === getViewerKey()) applyBadgeChoice();
                }});
                document.addEventListener('mk-viewer-controls-ready', (evt) => {{
                    if (evt?.detail?.key === getViewerKey()) {{
                        syncToggleButtons(evt.detail.state || {{}});
                        applyBadgeChoice();
                    }}
                }});
                btn.dataset.bound = '1';
                setPanelOpen(false);
                syncLabel();
                window.setTimeout(() => {{
                    const api = getApi();
                    if (api && typeof api.getState === 'function') {{
                        syncToggleButtons(api.getState());
                    }}
                    applyBadgeChoice();
                }}, 0);
            }})();
            """
        )
        toolbar_script = ui.tags.script(
            f"""
            (function(){{
                const panel = document.getElementById('{create_panel_id}');
                if (!panel || panel.dataset.bound === '1') return;
                const moreBtn = document.getElementById('{more_btn_id}');
                const morePopup = document.getElementById('{more_popup_id}');
                const moreClose = document.getElementById('{more_close_id}');
                const viewerCard = document.getElementById('{card_id}');
                const positionMorePopup = () => {{
                    if (!morePopup) return;
                    const activePane = viewerCard?.closest('.tab-pane') || document.querySelector('#bookmark_selector .tab-pane.active');
                    const settingsCard = activePane?.querySelector('.row > div:first-child .card');
                    const tabs = document.querySelector('#bookmark_selector > .nav, #bookmark_selector > ul.nav, #bookmark_selector .nav-tabs');
                    const settingsRect = settingsCard?.getBoundingClientRect();
                    const tabsRect = tabs?.getBoundingClientRect();
                    if (settingsRect && settingsRect.width > 0) {{
                        morePopup.style.left = `${{settingsRect.left}}px`;
                        morePopup.style.width = `${{settingsRect.width}}px`;
                    }}
                    if (tabsRect && tabsRect.height > 0) {{
                        morePopup.style.top = `${{Math.round(tabsRect.bottom + 8)}}px`;
                    }}
                }};
                const setMoreOpen = (open) => {{
                    const visible = !!open && document.fullscreenElement !== viewerCard;
                    if (visible) window.mkLegendMenu?.close();
                    if (visible) positionMorePopup();
                    morePopup?.classList.toggle('is-open', visible);
                    morePopup?.setAttribute('aria-hidden', visible ? 'false' : 'true');
                    moreBtn?.setAttribute('aria-expanded', visible ? 'true' : 'false');
                }};
                moreBtn?.addEventListener('click', () => setMoreOpen(!morePopup?.classList.contains('is-open')));
                moreClose?.addEventListener('click', () => setMoreOpen(false));
                document.addEventListener('fullscreenchange', () => {{
                    if (document.fullscreenElement === viewerCard) setMoreOpen(false);
                }});
                window.addEventListener('resize', positionMorePopup);
                document.addEventListener('shown.bs.tab', positionMorePopup);
                document.addEventListener('keydown', (evt) => {{
                    if (evt.key === 'Escape' && morePopup?.classList.contains('is-open')) setMoreOpen(false);
                }});
                const viewerKey = '{prefix}';
                const getApi = () => window.__mkViewerControls && window.__mkViewerControls[viewerKey];
                const createScroll = panel.querySelector('.viewer-create-scroll');
                const proteinSearch = document.getElementById('{protein_search_id}');
                const proteinItem = document.getElementById('{protein_item_id}');
                const proteinPopover = document.getElementById('{protein_popover_id}');
                const arrowSelect = document.getElementById('{arrow_select_id}');
                const arrowSelectWrap = arrowSelect?.closest('.viewer-create-select-wrap') || null;
                const shapeSelect = document.getElementById('{shape_select_id}');
                const textAdd = document.getElementById('{text_add_id}');
                const legendAdd = document.getElementById('{legend_add_id}');
                const legendItem = document.getElementById('{legend_item_id}');
                const legendPopover = document.getElementById('{legend_popover_id}');
                const undoBtn = document.getElementById('{undo_btn_id}');
                const redoBtn = document.getElementById('{redo_btn_id}');
                const deleteBtn = document.getElementById('{delete_btn_id}');
                const interactionSection = document.getElementById('{interaction_section_id}');
                const edgeAutoBtn = document.getElementById('{edge_auto_btn_id}');
                const edgeShortestBtn = document.getElementById('{edge_shortest_btn_id}');
                const edgeTypeBtn = document.getElementById('{edge_type_btn_id}');
                const edgeDashBtn = document.getElementById('{edge_dash_btn_id}');
                const edgeFlipBtn = document.getElementById('{edge_flip_btn_id}');
                const dragModeBtn = document.getElementById('{drag_mode_btn_id}');
                const selectModeBtn = document.getElementById('{select_mode_btn_id}');
                const protboxSnapBtn = document.getElementById('{protbox_snap_btn_id}');
                const protboxAlignBtn = document.getElementById('{protbox_align_btn_id}');
                const arrowSnapBtn = document.getElementById('{arrow_snap_btn_id}');
                const proteinMatches = new Map();
                const proteinSearchDelayMs = 1500;
                let proteinSearchTimer = null;
                let activeArrowPlacementType = '';
                const clearProteinSearchTimer = () => {{
                    if (proteinSearchTimer) {{
                        window.clearTimeout(proteinSearchTimer);
                        proteinSearchTimer = null;
                    }}
                }};
                const closeProteinResults = () => {{
                    clearProteinSearchTimer();
                    proteinMatches.clear();
                    if (proteinPopover) {{
                        proteinPopover.innerHTML = '';
                        proteinPopover.style.display = 'none';
                    }}
                    proteinItem?.classList.remove('is-open');
                }};
                const positionProteinResults = () => {{
                    if (!panel || !proteinSearch || !proteinPopover) return;
                    const panelRect = panel.getBoundingClientRect();
                    const searchRect = proteinSearch.getBoundingClientRect();
                    const left = Math.max(0, searchRect.left - panelRect.left);
                    const top = Math.max(0, searchRect.bottom - panelRect.top + 8);
                    proteinPopover.style.left = `${{left}}px`;
                    proteinPopover.style.top = `${{top}}px`;
                    proteinPopover.style.minWidth = `${{Math.max(240, Math.round(searchRect.width))}}px`;
                }};
                const syncHistoryButtons = (state = {{}}) => {{
                    const canUndo = !!state.canUndo;
                    const canRedo = !!state.canRedo;
                    if (undoBtn) undoBtn.disabled = !canUndo;
                    if (redoBtn) redoBtn.disabled = !canRedo;
                }};
                const syncSelectionButtons = (state = {{}}) => {{
                    const canDelete = !!state.canDelete;
                    const canAutoConnect = !!state.canAutoConnect;
                    const canModifyInteractor = !!state.canModifyInteractor;
                    if (deleteBtn) {{
                        deleteBtn.disabled = !canDelete;
                        deleteBtn.title = canDelete
                            ? 'Delete selected object.'
                            : 'Select an object to delete.';
                    }}
                    interactionSection?.classList.toggle('is-disabled', !canAutoConnect && !canModifyInteractor);
                    if (edgeAutoBtn) edgeAutoBtn.disabled = !canAutoConnect;
                    if (edgeShortestBtn) edgeShortestBtn.disabled = !canAutoConnect;
                    if (edgeTypeBtn) edgeTypeBtn.disabled = !canModifyInteractor;
                    if (edgeDashBtn) edgeDashBtn.disabled = !canModifyInteractor;
                    if (edgeFlipBtn) edgeFlipBtn.disabled = !canModifyInteractor;
                }};
                const syncMouseModeButtons = (mode = 'drag') => {{
                    dragModeBtn?.classList.toggle('is-active', mode === 'drag');
                    selectModeBtn?.classList.toggle('is-active', mode === 'selection');
                }};
                const syncArrowPlacementState = (state = {{}}) => {{
                    activeArrowPlacementType = state && state.active ? String(state.type || 'arrow') : '';
                    if (arrowSelect) {{
                        arrowSelect.classList.toggle('is-active', !!activeArrowPlacementType);
                        arrowSelect.title = activeArrowPlacementType
                            ? 'Arrow placement is active. Click again to cancel.'
                            : 'Add Arrow';
                    }}
                    arrowSelectWrap?.classList.toggle('is-active', !!activeArrowPlacementType);
                }};
                const syncSnapButtons = (state = {{}}) => {{
                    const protboxSnap = state.protboxSnap !== false;
                    const protboxAlign = state.protboxAlign !== false;
                    const arrowSnap = state.arrowSnap !== false;
                    protboxSnapBtn?.classList.toggle('is-active', protboxSnap);
                    protboxAlignBtn?.classList.toggle('is-active', protboxAlign);
                    arrowSnapBtn?.classList.toggle('is-active', arrowSnap);
                    if (protboxSnapBtn) {{
                        protboxSnapBtn.title = protboxSnap
                            ? 'Protbox snapping is on. Nearby protboxes snap together; hold Shift while dragging to temporarily disable it.'
                            : 'Protbox snapping is off. Nearby protboxes will not snap together; hold Shift while dragging to temporarily enable it.';
                    }}
                    if (protboxAlignBtn) {{
                        protboxAlignBtn.title = protboxAlign
                            ? 'Protbox alignment is on. Protboxes align to matching horizontal or vertical positions; hold Shift while dragging to temporarily disable it.'
                            : 'Protbox alignment is off. Protboxes will not align to shared horizontal or vertical positions; hold Shift while dragging to temporarily enable it.';
                    }}
                    if (arrowSnapBtn) {{
                        arrowSnapBtn.title = arrowSnap
                            ? 'Arrow snapping is on. Interactor ends snap to protbox sides and snap guides are shown.'
                            : 'Arrow snapping is off. Interactor ends do not snap to protbox sides and snap guides are hidden.';
                    }}
                }};
                const positionLegendPopover = () => {{
                    if (!panel || !legendAdd || !legendItem || !legendPopover) return;
                    const panelRect = panel.getBoundingClientRect();
                    const btnRect = legendAdd.getBoundingClientRect();
                    const left = Math.max(0, btnRect.left - panelRect.left);
                    const top = Math.max(0, btnRect.bottom - panelRect.top + 8);
                    legendPopover.style.left = `${{left}}px`;
                    legendPopover.style.top = `${{top}}px`;
                }};
                const closeLegendPopover = () => {{
                    if (legendPopover) {{
                        legendPopover.style.display = 'none';
                    }}
                    legendItem?.classList.remove('is-open');
                }};
                const proteinColorToCss = (value) => {{
                    if (Array.isArray(value) && value.length >= 3) {{
                        const parts = value.slice(0, 3).map((part) => {{
                            const num = Number(part);
                            if (!Number.isFinite(num)) return 0;
                            return Math.max(0, Math.min(255, Math.round(num)));
                        }});
                        return `rgb(${{parts[0]}}, ${{parts[1]}}, ${{parts[2]}})`;
                    }}
                    if (typeof value === 'string' && value.trim()) {{
                        return value.trim();
                    }}
                    return '#d1d5db';
                }};
                const renderProteinResults = async () => {{
                    if (!proteinSearch || !proteinPopover) return;
                    proteinMatches.clear();
                    proteinPopover.innerHTML = '';
                    proteinItem?.classList.remove('is-open');
                    const api = getApi();
                    if (!api || (typeof api.searchObjects !== 'function' && typeof api.searchProteins !== 'function')) {{
                        return;
                    }}
                    const query = proteinSearch.value.trim();
                    if (!query) {{
                        return;
                    }}
                    const payload = (await Promise.resolve(typeof api.searchObjects === 'function'
                        ? api.searchObjects(query, 40)
                        : api.searchProteins(query, 40))) || {{}};
                    // Results come from the server; ignore them if the search text changed meanwhile.
                    if (!proteinSearch || proteinSearch.value.trim() !== query) {{
                        return;
                    }}
                    proteinMatches.clear();
                    proteinPopover.innerHTML = '';
                    if (payload.error) {{
                        return;
                    }}
                    const results = Array.isArray(payload.results) ? payload.results : [];
                    if (!results.length) {{
                        return;
                    }}
                    const stack = document.createElement('div');
                    stack.className = 'viewer-create-option-stack';
                    results.forEach((entry) => {{
                        const isMetabolite = entry.kind === 'metabolite';
                        const label = isMetabolite
                            ? (entry.label || `${{entry.hmdbId || ''}} - ${{entry.wikipediaId || entry.displayLabel || ''}}`.replace(/^\\s*-\\s*|\\s*-\\s*$/g, ''))
                            : `${{entry.uniprot}} - ${{entry.geneSymbol}}`;
                        proteinMatches.set(label, {{
                            kind: isMetabolite ? 'metabolite' : 'protein',
                            value: isMetabolite ? entry.hmdbId : (entry.uniprot || entry.geneSymbol || '')
                        }});
                        const option = document.createElement('button');
                        option.className = 'viewer-create-option viewer-create-protein-option';
                        option.type = 'button';
                        const text = document.createElement('span');
                        text.className = 'viewer-create-protein-label';
                        text.textContent = label;
                        const swatch = document.createElement('span');
                        swatch.className = isMetabolite
                            ? 'viewer-create-metabolite-swatch'
                            : 'viewer-create-protein-swatch';
                        swatch.style.background = proteinColorToCss(entry.color);
                        option.appendChild(text);
                        option.appendChild(swatch);
                        option.addEventListener('click', () => {{
                            const api = getApi();
                            if (isMetabolite) {{
                                if (api && typeof api.addCompound === 'function') {{
                                    api.addCompound(entry.hmdbId);
                                }}
                            }} else if (api && typeof api.addProtbox === 'function') {{
                                api.addProtbox(entry.uniprot || entry.geneSymbol || '');
                            }}
                            if (proteinSearch) {{
                                proteinSearch.value = '';
                            }}
                            closeProteinResults();
                        }});
                        stack.appendChild(option);
                    }});
                    proteinPopover.appendChild(stack);
                    positionProteinResults();
                    proteinPopover.style.display = 'block';
                    proteinItem?.classList.add('is-open');
                }};
                const scheduleProteinResults = () => {{
                    if (!proteinSearch) return;
                    const query = proteinSearch.value.trim();
                    if (!query) {{
                        closeProteinResults();
                        return;
                    }}
                    clearProteinSearchTimer();
                    proteinSearchTimer = window.setTimeout(() => {{
                        proteinSearchTimer = null;
                        renderProteinResults();
                    }}, proteinSearchDelayMs);
                }};
                proteinSearch?.addEventListener('input', scheduleProteinResults);
                proteinSearch?.addEventListener('keydown', (evt) => {{
                    if (evt.key === 'Escape') {{
                        evt.preventDefault();
                        closeProteinResults();
                        return;
                    }}
                    if (evt.key === 'Enter') {{
                        evt.preventDefault();
                        const raw = proteinSearch?.value?.trim() || '';
                        const match = proteinMatches.get(raw) || null;
                        const api = getApi();
                        if (api && match && match.value) {{
                            if (match.kind === 'metabolite' && typeof api.addCompound === 'function') {{
                                api.addCompound(match.value);
                            }} else if (match.kind === 'protein' && typeof api.addProtbox === 'function') {{
                                api.addProtbox(match.value);
                            }} else {{
                                renderProteinResults();
                                return;
                            }}
                            proteinSearch.value = '';
                            closeProteinResults();
                        }} else if (raw) {{
                            renderProteinResults();
                        }}
                    }}
                }});
                proteinSearch?.addEventListener('focus', () => {{
                    if ((proteinSearch?.value || '').trim()) {{
                        scheduleProteinResults();
                    }}
                }});
                createScroll?.addEventListener('scroll', () => {{
                    if (proteinItem?.classList.contains('is-open')) {{
                        positionProteinResults();
                    }}
                    if (legendItem?.classList.contains('is-open')) {{
                        positionLegendPopover();
                    }}
                }});
                window.addEventListener('resize', () => {{
                    if (proteinItem?.classList.contains('is-open')) {{
                        positionProteinResults();
                    }}
                    if (legendItem?.classList.contains('is-open')) {{
                        positionLegendPopover();
                    }}
                }});
                arrowSelect?.addEventListener('change', () => {{
                    const value = arrowSelect?.value || '';
                    if (!value) return;
                    const api = getApi();
                    if (api && typeof api.addArrow === 'function') {{
                        api.addArrow(value);
                    }}
                    arrowSelect.value = '';
                }});
                arrowSelect?.addEventListener('mousedown', (evt) => {{
                    if (!activeArrowPlacementType) return;
                    evt.preventDefault();
                    evt.stopPropagation();
                    const api = getApi();
                    if (api && typeof api.addArrow === 'function') {{
                        api.addArrow(activeArrowPlacementType);
                    }}
                }});
                shapeSelect?.addEventListener('change', () => {{
                    const value = shapeSelect?.value || '';
                    if (!value) return;
                    const api = getApi();
                    if (api && typeof api.addShape === 'function') {{
                        api.addShape(value);
                    }}
                    shapeSelect.value = '';
                }});
                undoBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.undo === 'function') {{
                        syncHistoryButtons(api.undo() || {{}});
                    }}
                }});
                redoBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.redo === 'function') {{
                        syncHistoryButtons(api.redo() || {{}});
                    }}
                }});
                edgeAutoBtn?.addEventListener('click', () => {{
                    if (edgeAutoBtn?.disabled) return;
                    const api = getApi();
                    if (api && typeof api.autoConnectEdges === 'function') {{
                        api.autoConnectEdges();
                    }}
                }});
                edgeShortestBtn?.addEventListener('click', () => {{
                    if (edgeShortestBtn?.disabled) return;
                    const api = getApi();
                    if (api && typeof api.autoConnectShortestEdges === 'function') {{
                        api.autoConnectShortestEdges();
                    }}
                }});
                edgeTypeBtn?.addEventListener('click', () => {{
                    if (edgeTypeBtn?.disabled) return;
                    const api = getApi();
                    if (api && typeof api.cycleSelectedEdgeType === 'function') {{
                        api.cycleSelectedEdgeType();
                    }}
                }});
                edgeDashBtn?.addEventListener('click', () => {{
                    if (edgeDashBtn?.disabled) return;
                    const api = getApi();
                    if (api && typeof api.toggleSelectedEdgeDash === 'function') {{
                        api.toggleSelectedEdgeDash();
                    }}
                }});
                edgeFlipBtn?.addEventListener('click', () => {{
                    if (edgeFlipBtn?.disabled) return;
                    const api = getApi();
                    if (api && typeof api.flipSelectedEdgeDirection === 'function') {{
                        api.flipSelectedEdgeDirection();
                    }}
                }});
                deleteBtn?.addEventListener('click', () => {{
                    if (deleteBtn?.disabled) return;
                    const api = getApi();
                    if (api && typeof api.deleteSelected === 'function') {{
                        syncSelectionButtons(api.deleteSelected() || {{}});
                    }}
                }});
                dragModeBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.setMouseMode === 'function') {{
                        syncMouseModeButtons(api.setMouseMode('drag') || 'drag');
                    }} else {{
                        syncMouseModeButtons('drag');
                    }}
                }});
                selectModeBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.setMouseMode === 'function') {{
                        syncMouseModeButtons(api.setMouseMode('selection') || 'selection');
                    }} else {{
                        syncMouseModeButtons('selection');
                    }}
                }});
                protboxSnapBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.setProtboxSnapEnabled === 'function' && typeof api.getProtboxSnapEnabled === 'function') {{
                        syncSnapButtons(api.setProtboxSnapEnabled(!api.getProtboxSnapEnabled()) || {{}});
                    }}
                }});
                protboxAlignBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.setProtboxAlignEnabled === 'function' && typeof api.getProtboxAlignEnabled === 'function') {{
                        syncSnapButtons(api.setProtboxAlignEnabled(!api.getProtboxAlignEnabled()) || {{}});
                    }}
                }});
                arrowSnapBtn?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.setArrowSnapEnabled === 'function' && typeof api.getArrowSnapEnabled === 'function') {{
                        syncSnapButtons(api.setArrowSnapEnabled(!api.getArrowSnapEnabled()) || {{}});
                    }}
                }});
                textAdd?.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.addText === 'function') {{
                        api.addText();
                    }}
                }});
                legendAdd?.addEventListener('click', () => {{
                    setMoreOpen(false);
                    window.mkLegendMenu?.toggle('{legend_menu_id}', morePopup, getApi());
                }});
                proteinItem?.addEventListener('click', (evt) => evt.stopPropagation());
                legendItem?.addEventListener('click', (evt) => evt.stopPropagation());
                panel.querySelectorAll('[data-legend-type]').forEach((el) => {{
                    el.addEventListener('click', () => {{
                        const api = getApi();
                        if (api && typeof api.addLegend === 'function') {{
                            api.addLegend(el.getAttribute('data-legend-type') || 'vertical');
                        }}
                        closeLegendPopover();
                    }});
                }});
                document.addEventListener('click', () => {{
                    closeProteinResults();
                    closeLegendPopover();
                }});
                document.addEventListener('mk-viewer-history-state', (evt) => {{
                    if (evt?.detail?.key === viewerKey) {{
                        syncHistoryButtons(evt.detail || {{}});
                    }}
                }});
                document.addEventListener('mk-viewer-selection-state', (evt) => {{
                    if (evt?.detail?.key === viewerKey) {{
                        syncSelectionButtons(evt.detail || {{}});
                    }}
                }});
                document.addEventListener('mk-viewer-mouse-mode', (evt) => {{
                    if (evt?.detail?.key === viewerKey) {{
                        syncMouseModeButtons(evt.detail.mode || 'drag');
                    }}
                }});
                document.addEventListener('mk-viewer-arrow-placement-state', (evt) => {{
                    if (evt?.detail?.key === viewerKey) {{
                        syncArrowPlacementState(evt.detail || {{}});
                    }}
                }});
                document.addEventListener('mk-viewer-snap-state', (evt) => {{
                    if (evt?.detail?.key === viewerKey) {{
                        syncSnapButtons(evt.detail || {{}});
                    }}
                }});
                const api = getApi();
                if (api && typeof api.getHistoryState === 'function') {{
                    syncHistoryButtons(api.getHistoryState() || {{}});
                }} else {{
                    syncHistoryButtons({{}});
                }}
                if (api && typeof api.getSelectionState === 'function') {{
                    syncSelectionButtons(api.getSelectionState() || {{}});
                }} else {{
                    syncSelectionButtons({{}});
                }}
                if (api && typeof api.getMouseMode === 'function') {{
                    syncMouseModeButtons(api.getMouseMode() || 'drag');
                }} else {{
                    syncMouseModeButtons('drag');
                }}
                if (api && typeof api.getArrowPlacementMode === 'function') {{
                    const arrowPlacementType = String(api.getArrowPlacementMode() || '');
                    syncArrowPlacementState({{ active: !!arrowPlacementType, type: arrowPlacementType }});
                }} else {{
                    syncArrowPlacementState({{}});
                }}
                if (api && typeof api.getSnapState === 'function') {{
                    syncSnapButtons(api.getSnapState() || {{}});
                }} else {{
                    syncSnapButtons({{}});
                }}
                panel.dataset.bound = '1';
            }})();
            """
        )
    download_controls = ui.div(
        {"class": "mk-viewer-status-row"},
        ui.tags.span(
            {"class": "mk-tooltip-pin-indicator", "data-mk-tooltip-pin-indicator": "1", "role": "status"},
            "Tooltip pin mode on · Ctrl+Alt+T to clear",
        ),
    )
    return ui.card(
        ui.card_header(f"{cfg['label']} Viewer"),
        ui.div(
            {
                "class": "pathway-viewer-card",
                "id": _prefixed_id(prefix, "viewer_card"),
                "data-prefix": prefix,
                "data-download-name": download_name,
            },
            *( [create_panel] if create_panel is not None else [] ),
            ui.div(
                {"class": "pathway-viewer-body"},
                *( [fullscreen_btn] if fullscreen_btn is not None else [] ),
                *( [_download_diagram_button(prefix, classes="btn btn-primary btn-sm viewer-fullscreen-download-btn")] if fullscreen_btn is not None else [] ),
                *( [viewer_controls] if viewer_controls is not None else [] ),
                ui.output_ui(_prefixed_id(prefix, "pathway_preview")),
            ),
            download_controls,
            *( [fullscreen_script] if fullscreen_script is not None else [] ),
            *( [toolbar_script] if toolbar_script is not None else [] ),
        ),
        ui.hr(),
        ui.output_text(_prefixed_id(prefix, "status_message")),
        ui.output_text(_prefixed_id(prefix, "json_summary")),
    )


def _cst_create_panel(prefix: str) -> ui.TagList:
    card_id = _prefixed_id(prefix, "viewer_card")
    panel_id = _prefixed_id(prefix, "cst_create_panel")
    more_btn_id = _prefixed_id(prefix, "cst_create_more")
    more_popup_id = _prefixed_id(prefix, "cst_more_popup")
    more_close_id = _prefixed_id(prefix, "cst_more_close")
    protein_item_id = _prefixed_id(prefix, "cst_create_protein_item")
    protein_search_id = _prefixed_id(prefix, "cst_create_protein_search")
    protein_popover_id = _prefixed_id(prefix, "cst_create_protein_popover")
    legend_item_id = _prefixed_id(prefix, "cst_create_legend_item")
    legend_add_id = _prefixed_id(prefix, "cst_create_legend_add")
    legend_popover_id = _prefixed_id(prefix, "cst_create_legend_popover")
    legend_menu_id = _prefixed_id(prefix, "cst_legend_menu")
    arrow_select_id = _prefixed_id(prefix, "cst_create_arrow_select")
    shape_select_id = _prefixed_id(prefix, "cst_create_shape_select")
    text_add_id = _prefixed_id(prefix, "cst_create_text_add")
    undo_btn_id = _prefixed_id(prefix, "cst_create_undo")
    redo_btn_id = _prefixed_id(prefix, "cst_create_redo")
    delete_btn_id = _prefixed_id(prefix, "cst_create_delete")
    edge_shortest_btn_id = _prefixed_id(prefix, "cst_create_edge_shortest")
    edge_type_btn_id = _prefixed_id(prefix, "cst_create_edge_type")
    edge_dash_btn_id = _prefixed_id(prefix, "cst_create_edge_dash")
    edge_flip_btn_id = _prefixed_id(prefix, "cst_create_edge_flip")
    drag_mode_btn_id = _prefixed_id(prefix, "cst_create_drag_mode")
    select_mode_btn_id = _prefixed_id(prefix, "cst_create_select_mode")
    protbox_snap_btn_id = _prefixed_id(prefix, "cst_create_protbox_snap")
    protbox_align_btn_id = _prefixed_id(prefix, "cst_create_protbox_align")
    arrow_snap_btn_id = _prefixed_id(prefix, "cst_create_arrow_snap")
    return ui.TagList(
        ui.div(
            {"class": "viewer-create-panel", "id": panel_id},
            ui.div(
                {"class": "viewer-create-scroll"},
                ui.div(
                    {"class": "viewer-create-card"},
                    ui.div(
                        {"class": "viewer-create-group viewer-create-item viewer-create-protein-item", "id": protein_item_id},
                        ui.div({"class": "viewer-create-group-label viewer-create-main-label"}, "Add Objects"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.input({"id": protein_search_id, "class": "viewer-create-field viewer-create-search", "type": "text", "placeholder": "Regex UniProt, gene symbol, HMDB ID, or Wiki ID"}),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group"},
                        ui.div({"class": "viewer-create-group-label"}, "Interaction"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.div(
                                {"class": "viewer-create-select-wrap"},
                                _icon_markup("arrow-right", "viewer-create-select-icon"),
                                ui.tags.select(
                                    {"id": arrow_select_id, "class": "viewer-create-field viewer-create-select viewer-create-select-interaction", "aria-label": "Add Edge"},
                                    ui.tags.option(" ", value="", selected=True, disabled=True),
                                    ui.tags.option("→ Arrow", value="arrow"),
                                    ui.tags.option("⊣ Inhibitor", value="inhibition"),
                                    ui.tags.option("─○ Circle", value="circle"),
                                    ui.tags.option("─➤ Binding", value="binding"),
                                    ui.tags.option("─⟋ Cleavage", value="cleavage"),
                                    ui.tags.option("─ Line", value="line"),
                                    ui.tags.option("⇢ Dashed Arrow", value="dashed_arrow"),
                                    ui.tags.option("╌⊣ Dashed Inhibitor", value="dashed_inhibition"),
                                    ui.tags.option("╌○ Dashed Circle", value="dashed_circle"),
                                    ui.tags.option("╌➤ Dashed Binding", value="dashed_binding"),
                                    ui.tags.option("╌⟋ Dashed Cleavage", value="dashed_cleavage"),
                                    ui.tags.option("╌ Line", value="dashed_line"),
                                ),
                            ),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group"},
                        ui.div({"class": "viewer-create-group-label"}, "Shape"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.div(
                                {"class": "viewer-create-select-wrap"},
                                _icon_markup("shapes", "viewer-create-select-icon viewer-create-shape-icon"),
                                ui.tags.select(
                                    {"id": shape_select_id, "class": "viewer-create-field viewer-create-select viewer-create-select-shape", "aria-label": "Add Shape"},
                                    ui.tags.option(" ", value="", selected=True, disabled=True),
                                    ui.tags.option("□ Square", value="square"),
                                    ui.tags.option("▢ Rounded", value="rounded"),
                                    ui.tags.option("○ Circle", value="circle"),
                                    ui.tags.option("] Bracket", value="bracket"),
                                ),
                            ),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group"},
                        ui.div({"class": "viewer-create-group-label"}, "Text"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": text_add_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Add Textbox", "aria-label": "Add Textbox"}, _icon_markup("text-box", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-group viewer-create-item", "id": legend_item_id},
                        ui.div({"class": "viewer-create-group-label"}, "Legend"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": legend_add_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-legend-button", "type": "button", "title": "Add Legend", "aria-label": "Add Legend"}, _icon_markup("key-plus", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section"},
                        ui.div({"class": "viewer-create-section-label"}, "Interactions"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": edge_shortest_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Auto-add arrows using the shortest side-to-side path.", "aria-label": "Shortest Auto Add Arrows", "disabled": "disabled"}, _icon_markup("divide-three-solid", "viewer-create-icon")),
                            ui.tags.button({"id": edge_type_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Cycle the selected interactor type. Shortcut: Ctrl+S", "aria-label": "Cycle Interactor Type", "disabled": "disabled"}, _icon_markup("arrow_head_switch", "viewer-create-icon")),
                            ui.tags.button({"id": edge_dash_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Toggle dashed or solid style for the selected interactor. Shortcut: Ctrl+D", "aria-label": "Toggle Interactor Dash", "disabled": "disabled"}, _icon_markup("data-transfer-up", "viewer-create-icon")),
                            ui.tags.button({"id": edge_flip_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Flip the selected interactor direction.", "aria-label": "Flip Interactor Direction", "disabled": "disabled"}, _icon_markup("ruler-arrows", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section"},
                        ui.div({"class": "viewer-create-section-label"}, "Edit Controls"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button(
                                {"id": undo_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Undo", "aria-label": "Undo"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("undo", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("undo (1)", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button(
                                {"id": redo_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Redo", "aria-label": "Redo"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("redo", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("redo (1)", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button(
                                {"id": delete_btn_id, "class": "viewer-create-action viewer-create-icon-action", "type": "button", "title": "Delete selected object", "aria-label": "Delete Selected Object", "disabled": "disabled"},
                                ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("xmark (1)", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("xmark (2)", "viewer-create-icon viewer-create-icon-secondary")),
                            ),
                            ui.tags.button({"id": drag_mode_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-mode-btn", "type": "button", "title": "Drag Mode", "aria-label": "Drag Mode"}, _icon_markup("drag-hand-gesture", "viewer-create-icon")),
                            ui.tags.button({"id": select_mode_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-mode-btn", "type": "button", "title": "Selection Mode", "aria-label": "Selection Mode"}, _icon_markup("frame-select", "viewer-create-icon")),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section"},
                        ui.div({"class": "viewer-create-section-label"}, "Snapping"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": protbox_snap_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-snap-btn", "type": "button", "aria-label": "Protbox Snapping"},
                                           ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("protboxes_align", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("protboxes_not_align", "viewer-create-icon viewer-create-icon-secondary"))),
                            ui.tags.button({"id": protbox_align_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-snap-btn", "type": "button", "aria-label": "Protbox Alignment"},
                                           ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("align_on", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("align_off", "viewer-create-icon viewer-create-icon-secondary"))),
                            ui.tags.button({"id": arrow_snap_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-snap-btn", "type": "button", "aria-label": "Arrow Snapping"},
                                           ui.span({"class": "viewer-create-icon-pair"}, _icon_markup("Arrow_snap", "viewer-create-icon viewer-create-icon-primary"), _icon_markup("Arrow_not_snap", "viewer-create-icon viewer-create-icon-secondary"))),
                        ),
                    ),
                    ui.div(
                        {"class": "viewer-create-section viewer-create-more-section"},
                        ui.div({"class": "viewer-create-section-label"}, "More"),
                        ui.div(
                            {"class": "viewer-create-inline"},
                            ui.tags.button({"id": more_btn_id, "class": "viewer-create-action viewer-create-icon-action viewer-create-more-button", "type": "button", "title": "More settings", "aria-label": "More settings", "aria-expanded": "false"}, _icon_markup("settings2", "viewer-create-icon viewer-create-more-icon")),
                        ),
                    ),
                ),
            ),
            _appearance_editor(prefix, more_popup_id, more_close_id),
            _legend_editor(legend_menu_id),
            ui.div(
                {"id": protein_popover_id, "class": "viewer-create-popover viewer-create-protein-popover-overlay"},
            ),
            ui.div(
                {"id": legend_popover_id, "class": "viewer-create-popover viewer-create-legend-popover-overlay"},
                ui.div(
                    {"class": "viewer-create-option-stack"},
                    ui.tags.button({"class": "viewer-create-option", "type": "button", "data-legend-type": "horizontal"}, "Horizontal"),
                    ui.tags.button({"class": "viewer-create-option", "type": "button", "data-legend-type": "vertical"}, "Vertical"),
                ),
            ),
        ),
        ui.tags.script(
            f"""
            (function(){{
                const panel = document.getElementById('{panel_id}');
                const card = document.getElementById('{card_id}');
                const moreBtn = document.getElementById('{more_btn_id}');
                const morePopup = document.getElementById('{more_popup_id}');
                const moreClose = document.getElementById('{more_close_id}');
                const positionMorePopup = () => {{
                    if (!morePopup) return;
                    const activePane = card?.closest('.tab-pane') || document.querySelector('#bookmark_selector .tab-pane.active');
                    const settingsCard = activePane?.querySelector('.row > div:first-child .card');
                    const tabs = document.querySelector('#bookmark_selector > .nav, #bookmark_selector > ul.nav, #bookmark_selector .nav-tabs');
                    const settingsRect = settingsCard?.getBoundingClientRect();
                    const tabsRect = tabs?.getBoundingClientRect();
                    if (settingsRect && settingsRect.width > 0) {{
                        morePopup.style.left = `${{settingsRect.left}}px`;
                        morePopup.style.width = `${{settingsRect.width}}px`;
                    }}
                    if (tabsRect && tabsRect.height > 0) {{
                        morePopup.style.top = `${{Math.round(tabsRect.bottom + 8)}}px`;
                    }}
                }};
                const setMoreOpen = (open) => {{
                    const visible = !!open && document.fullscreenElement !== card;
                    if (visible) window.mkLegendMenu?.close();
                    if (visible) positionMorePopup();
                    morePopup?.classList.toggle('is-open', visible);
                    morePopup?.setAttribute('aria-hidden', visible ? 'false' : 'true');
                    moreBtn?.setAttribute('aria-expanded', visible ? 'true' : 'false');
                }};
                moreBtn?.addEventListener('click', () => setMoreOpen(!morePopup?.classList.contains('is-open')));
                moreClose?.addEventListener('click', () => setMoreOpen(false));
                document.addEventListener('fullscreenchange', () => {{
                    if (document.fullscreenElement === card) setMoreOpen(false);
                }});
                window.addEventListener('resize', positionMorePopup);
                document.addEventListener('shown.bs.tab', positionMorePopup);
                document.addEventListener('keydown', (evt) => {{
                    if (evt.key === 'Escape' && morePopup?.classList.contains('is-open')) setMoreOpen(false);
                }});
                const createScroll = panel?.querySelector('.viewer-create-scroll');
                const proteinSearch = document.getElementById('{protein_search_id}');
                const proteinItem = document.getElementById('{protein_item_id}') || panel?.querySelector('.viewer-create-item');
                const proteinPopover = document.getElementById('{protein_popover_id}');
                const legendAdd = document.getElementById('{legend_add_id}');
                const legendItem = document.getElementById('{legend_item_id}');
                const legendPopover = document.getElementById('{legend_popover_id}');
                const arrowSelect = document.getElementById('{arrow_select_id}');
                const shapeSelect = document.getElementById('{shape_select_id}');
                const textAdd = document.getElementById('{text_add_id}');
                const undoBtn = document.getElementById('{undo_btn_id}');
                const redoBtn = document.getElementById('{redo_btn_id}');
                const deleteBtn = document.getElementById('{delete_btn_id}');
                const edgeShortestBtn = document.getElementById('{edge_shortest_btn_id}');
                const edgeTypeBtn = document.getElementById('{edge_type_btn_id}');
                const edgeDashBtn = document.getElementById('{edge_dash_btn_id}');
                const edgeFlipBtn = document.getElementById('{edge_flip_btn_id}');
                const dragModeBtn = document.getElementById('{drag_mode_btn_id}');
                const selectModeBtn = document.getElementById('{select_mode_btn_id}');
                const protboxSnapBtn = document.getElementById('{protbox_snap_btn_id}');
                const protboxAlignBtn = document.getElementById('{protbox_align_btn_id}');
                const arrowSnapBtn = document.getElementById('{arrow_snap_btn_id}');
                if (!panel || !card || panel.dataset.bound === '1') return;
                const proteinMatches = new Map();
                const proteinSearchDelayMs = 1500;
                let proteinSearchTimer = null;
                const getViewerKey = () => {{
                    const shell = card.querySelector('.cst-viewer-shell[data-cst-viewer-key]');
                    return shell ? String(shell.dataset.cstViewerKey || '') : '';
                }};
                const getApi = () => {{
                    const viewerKey = getViewerKey();
                    return viewerKey && window.__mkCstViewerControls ? window.__mkCstViewerControls[viewerKey] : null;
                }};
                const setEnabled = (el, enabled) => {{
                    if (!el) return;
                    el.disabled = !enabled;
                    el.classList.toggle('is-disabled', !enabled);
                }};
                const clearProteinSearchTimer = () => {{
                    if (proteinSearchTimer) {{
                        window.clearTimeout(proteinSearchTimer);
                        proteinSearchTimer = null;
                    }}
                }};
                const closeProteinResults = () => {{
                    clearProteinSearchTimer();
                    proteinMatches.clear();
                    if (proteinPopover) {{
                        proteinPopover.innerHTML = '';
                        proteinPopover.style.display = 'none';
                    }}
                    proteinItem?.classList.remove('is-open');
                }};
                const positionProteinResults = () => {{
                    if (!panel || !proteinSearch || !proteinPopover) return;
                    const panelRect = panel.getBoundingClientRect();
                    const searchRect = proteinSearch.getBoundingClientRect();
                    const left = Math.max(0, searchRect.left - panelRect.left);
                    const top = Math.max(0, searchRect.bottom - panelRect.top + 8);
                    proteinPopover.style.left = `${{left}}px`;
                    proteinPopover.style.top = `${{top}}px`;
                    proteinPopover.style.minWidth = `${{Math.max(240, Math.round(searchRect.width))}}px`;
                }};
                const positionLegendPopover = () => {{
                    if (!panel || !legendAdd || !legendItem || !legendPopover) return;
                    const panelRect = panel.getBoundingClientRect();
                    const btnRect = legendAdd.getBoundingClientRect();
                    const left = Math.max(0, btnRect.left - panelRect.left);
                    const top = Math.max(0, btnRect.bottom - panelRect.top + 8);
                    legendPopover.style.left = `${{left}}px`;
                    legendPopover.style.top = `${{top}}px`;
                }};
                const closeLegendPopover = () => {{
                    if (legendPopover) {{
                        legendPopover.style.display = 'none';
                    }}
                    legendItem?.classList.remove('is-open');
                }};
                const proteinColorToCss = (value) => {{
                    if (Array.isArray(value) && value.length >= 3) {{
                        const parts = value.slice(0, 3).map((part) => {{
                            const num = Number(part);
                            if (!Number.isFinite(num)) return 0;
                            return Math.max(0, Math.min(255, Math.round(num)));
                        }});
                        return `rgb(${{parts[0]}}, ${{parts[1]}}, ${{parts[2]}})`;
                    }}
                    if (typeof value === 'string' && value.trim()) {{
                        return value.trim();
                    }}
                    return '#d1d5db';
                }};
                const renderProteinResults = async () => {{
                    if (!proteinSearch || !proteinPopover) return;
                    proteinMatches.clear();
                    proteinPopover.innerHTML = '';
                    proteinItem?.classList.remove('is-open');
                    const api = getApi();
                    if (!api || (typeof api.searchObjects !== 'function' && typeof api.searchProteins !== 'function')) return;
                    const query = proteinSearch.value.trim();
                    if (!query) return;
                    const payload = (await Promise.resolve(typeof api.searchObjects === 'function'
                        ? api.searchObjects(query, 40)
                        : api.searchProteins(query, 40))) || {{}};
                    // Results come from the server; ignore them if the search text changed meanwhile.
                    if (!proteinSearch || proteinSearch.value.trim() !== query) {{
                        return;
                    }}
                    proteinMatches.clear();
                    proteinPopover.innerHTML = '';
                    if (payload.error) return;
                    const results = Array.isArray(payload.results) ? payload.results : [];
                    if (!results.length) return;
                    const stack = document.createElement('div');
                    stack.className = 'viewer-create-option-stack';
                    results.forEach((entry) => {{
                        const isMetabolite = entry.kind === 'metabolite';
                        const label = isMetabolite
                            ? (entry.label || `${{entry.hmdbId || ''}} - ${{entry.wikipediaId || entry.displayLabel || ''}}`.replace(/^\\s*-\\s*|\\s*-\\s*$/g, ''))
                            : `${{entry.uniprot}} - ${{entry.geneSymbol}}`;
                        proteinMatches.set(label, {{
                            kind: isMetabolite ? 'metabolite' : 'protein',
                            value: isMetabolite ? entry.hmdbId : entry.uniprot
                        }});
                        const option = document.createElement('button');
                        option.className = 'viewer-create-option viewer-create-protein-option';
                        option.type = 'button';
                        const text = document.createElement('span');
                        text.className = 'viewer-create-protein-label';
                        text.textContent = label;
                        const swatch = document.createElement('span');
                        swatch.className = isMetabolite
                            ? 'viewer-create-metabolite-swatch'
                            : 'viewer-create-protein-swatch';
                        swatch.style.background = proteinColorToCss(entry.color || entry.fc_color_1 || entry['fc_color_1']);
                        option.appendChild(text);
                        option.appendChild(swatch);
                        option.addEventListener('click', () => {{
                            const api = getApi();
                            if (isMetabolite) {{
                                if (api && typeof api.addCompound === 'function') {{
                                    api.addCompound(entry.hmdbId);
                                }}
                            }} else if (api && typeof api.addProtbox === 'function') {{
                                api.addProtbox(entry.uniprot || entry.geneSymbol || '');
                            }}
                            if (proteinSearch) proteinSearch.value = '';
                            closeProteinResults();
                            syncState();
                        }});
                        stack.appendChild(option);
                    }});
                    proteinPopover.appendChild(stack);
                    positionProteinResults();
                    proteinPopover.style.display = 'block';
                    proteinItem?.classList.add('is-open');
                }};
                const scheduleProteinResults = () => {{
                    if (!proteinSearch) return;
                    const query = proteinSearch.value.trim();
                    if (!query) {{
                        closeProteinResults();
                        return;
                    }}
                    clearProteinSearchTimer();
                    proteinSearchTimer = window.setTimeout(() => {{
                        proteinSearchTimer = null;
                        renderProteinResults();
                    }}, proteinSearchDelayMs);
                }};
                const syncState = () => {{
                    const api = getApi();
                    const state = api && typeof api.getState === 'function' ? (api.getState() || {{}}) : {{}};
                    setEnabled(undoBtn, !!state.canUndo);
                    setEnabled(redoBtn, !!state.canRedo);
                    setEnabled(deleteBtn, !!state.canDelete);
                    setEnabled(edgeShortestBtn, !!state.canAutoConnect);
                    setEnabled(edgeTypeBtn, !!state.canEdgeEdit);
                    setEnabled(edgeDashBtn, !!state.canEdgeEdit);
                    setEnabled(edgeFlipBtn, !!state.canEdgeEdit);
                    if (dragModeBtn) dragModeBtn.classList.toggle('is-active', String(state.mouseMode || 'drag') === 'drag');
                    if (selectModeBtn) selectModeBtn.classList.toggle('is-active', String(state.mouseMode || 'drag') === 'selection');
                    protboxSnapBtn?.classList.toggle('is-active', state.protboxSnap !== false);
                    protboxAlignBtn?.classList.toggle('is-active', state.protboxAlign !== false);
                    arrowSnapBtn?.classList.toggle('is-active', state.arrowSnap !== false);
                    if (protboxSnapBtn) protboxSnapBtn.title = `Protbox snapping is ${{state.protboxSnap !== false ? 'on' : 'off'}}. Nearby nodes snap together.`;
                    if (protboxAlignBtn) protboxAlignBtn.title = `Protbox alignment is ${{state.protboxAlign !== false ? 'on' : 'off'}}. Nearby node edges align.`;
                    if (arrowSnapBtn) arrowSnapBtn.title = `Arrow snapping is ${{state.arrowSnap !== false ? 'on' : 'off'}}. Arrow ends snap to nearby protein nodes.`;
                }};
                proteinSearch?.addEventListener('input', scheduleProteinResults);
                proteinSearch?.addEventListener('keydown', (evt) => {{
                    if (evt.key === 'Escape') {{
                        evt.preventDefault();
                        closeProteinResults();
                        return;
                    }}
                    if (evt.key === 'Enter') {{
                        evt.preventDefault();
                        const raw = proteinSearch?.value?.trim() || '';
                        const match = proteinMatches.get(raw) || null;
                        const api = getApi();
                        if (api && match && match.value) {{
                            if (match.kind === 'metabolite' && typeof api.addCompound === 'function') {{
                                api.addCompound(match.value);
                            }} else if (match.kind === 'protein' && typeof api.addProtbox === 'function') {{
                                api.addProtbox(match.value);
                            }} else {{
                                renderProteinResults();
                                return;
                            }}
                            proteinSearch.value = '';
                            closeProteinResults();
                            syncState();
                        }} else if (raw) {{
                            renderProteinResults();
                        }}
                    }}
                }});
                proteinSearch?.addEventListener('focus', () => {{
                    if ((proteinSearch?.value || '').trim()) {{
                        scheduleProteinResults();
                    }}
                }});
                createScroll?.addEventListener('scroll', () => {{
                    if (proteinItem?.classList.contains('is-open')) positionProteinResults();
                    if (legendItem?.classList.contains('is-open')) positionLegendPopover();
                }});
                window.addEventListener('resize', () => {{
                    if (proteinItem?.classList.contains('is-open')) positionProteinResults();
                    if (legendItem?.classList.contains('is-open')) positionLegendPopover();
                }});
                if (arrowSelect) {{
                    arrowSelect.addEventListener('change', () => {{
                        const api = getApi();
                        if (api && typeof api.addArrow === 'function' && arrowSelect.value) api.addArrow(arrowSelect.value);
                        arrowSelect.value = '';
                        syncState();
                    }});
                }}
                if (shapeSelect) {{
                    shapeSelect.addEventListener('change', () => {{
                        const api = getApi();
                        if (api && typeof api.addShape === 'function' && shapeSelect.value) api.addShape(shapeSelect.value);
                        shapeSelect.value = '';
                        syncState();
                    }});
                }}
                if (textAdd) textAdd.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.addText === 'function') api.addText(); syncState(); }});
                if (legendAdd) {{
                    legendAdd.addEventListener('click', () => {{
                        setMoreOpen(false);
                        window.mkLegendMenu?.toggle('{legend_menu_id}', morePopup, getApi());
                    }});
                }}
                if (undoBtn) undoBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.undo === 'function') api.undo(); syncState(); }});
                if (redoBtn) redoBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.redo === 'function') api.redo(); syncState(); }});
                if (deleteBtn) deleteBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.deleteSelected === 'function') api.deleteSelected(); syncState(); }});
                if (edgeShortestBtn) edgeShortestBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.autoConnectShortestEdges === 'function') api.autoConnectShortestEdges(); syncState(); }});
                if (edgeTypeBtn) edgeTypeBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.cycleSelectedEdgeType === 'function') api.cycleSelectedEdgeType(); syncState(); }});
                if (edgeDashBtn) edgeDashBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.toggleSelectedEdgeDash === 'function') api.toggleSelectedEdgeDash(); syncState(); }});
                if (edgeFlipBtn) edgeFlipBtn.addEventListener('click', () => {{ const api = getApi(); if (api && typeof api.flipSelectedEdgeDirection === 'function') api.flipSelectedEdgeDirection(); syncState(); }});
                if (dragModeBtn) dragModeBtn.addEventListener('click', () => {{ getApi()?.setMouseMode?.('drag'); syncState(); }});
                if (selectModeBtn) selectModeBtn.addEventListener('click', () => {{
                    const api = getApi();
                    if (api && typeof api.setMouseMode === 'function' && typeof api.getMouseMode === 'function') {{
                        const nextMode = api.getMouseMode() === 'selection' ? 'drag' : 'selection';
                        api.setMouseMode(nextMode);
                    }}
                    syncState();
                }});
                protboxSnapBtn?.addEventListener('click', () => {{ getApi()?.toggleProtboxSnap?.(); syncState(); }});
                protboxAlignBtn?.addEventListener('click', () => {{ getApi()?.toggleProtboxAlign?.(); syncState(); }});
                arrowSnapBtn?.addEventListener('click', () => {{ getApi()?.toggleArrowSnap?.(); syncState(); }});
                proteinItem?.addEventListener('click', (evt) => evt.stopPropagation());
                legendItem?.addEventListener('click', (evt) => evt.stopPropagation());
                panel.querySelectorAll('[data-legend-type]').forEach((el) => {{
                    el.addEventListener('click', () => {{
                        const api = getApi();
                        if (api && typeof api.addLegend === 'function') {{
                            api.addLegend(el.getAttribute('data-legend-type') || 'vertical');
                        }}
                        closeLegendPopover();
                        syncState();
                    }});
                }});
                document.addEventListener('click', () => {{
                    closeProteinResults();
                    closeLegendPopover();
                }});
                window.addEventListener('mk-cst-controls-ready', () => syncState());
                window.addEventListener('mk-cst-viewer-state', (evt) => {{
                    const viewerKey = getViewerKey();
                    if (viewerKey && evt && evt.detail && String(evt.detail.viewerKey || '') === viewerKey) syncState();
                }});
                panel.dataset.bound = '1';
                window.setTimeout(syncState, 50);
            }})();
            """
        ),
    )


def _apply_simple_pathway_payload(payload: Dict[str, Any]) -> Dict[str, Any]:
    payload = dict(payload)
    payload["_active_mode"] = "analysis"
    payload.pop("_full_width_canvas", None)
    # The background image draws the edges; keep their legend rows for the edge-type sticker.
    # An earlier analysis-mode step may already have emptied the arrows and kept the rows.
    payload["edge_legend_entries"] = edge_legend_entries(payload.get("arrows")) or list(payload.get("edge_legend_entries") or [])
    payload["arrows"] = []
    for group in payload.get("groups", []) or []:
        if isinstance(group, dict):
            group["show_box"] = False
    general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
    general_settings["mode"] = "analysis"
    general_settings["show_background_image"] = True
    general_settings["show_text_boxes"] = False
    return payload


def _home_bookmark_card(
    title: str,
    subtitle: str,
    details: Sequence[str],
    image_label: Optional[str] = None,
    image_file: Optional[str] = None,
) -> Any:
    image_block: Any = ""
    image_src = _asset_data_uri(image_file) if image_file else ""
    if image_src:
        image_block = ui.div(
            {"class": "home-shot-image-wrap"},
            ui.tags.img(
                {
                    "src": image_src,
                    "alt": f"{title} screenshot",
                    "class": "home-shot-image",
                }
            ),
        )
    elif image_label:
        image_block = ui.div(
            {"class": "home-shot-placeholder"},
            ui.div({"class": "home-shot-placeholder-title"}, "Screenshot Placeholder"),
            ui.div({"class": "home-shot-placeholder-text"}, image_label),
        )
    return ui.div(
        {"class": "home-detail-card"},
        ui.div({"class": "home-detail-card-title"}, title),
        ui.div({"class": "home-detail-card-subtitle"}, subtitle),
        ui.tags.ul(
            {"class": "home-detail-list"},
            *[ui.tags.li(item) for item in details],
        ),
        image_block,
    )


def _home_resource_notices() -> List[str]:
    resources = [
        (str(Path(PARENT_DIR) / "stored_pathways" / "hmdb_metabolites_parsed.csv"), "HMDB reference", "Metabolite pathway matching will be incomplete."),
        ((os.path.join(BASE_DIR, "annotation_files", "phosphositeplus_files", "Regulatory_sites.gz"), os.path.join(BASE_DIR, "annotation_files", "Regulatory_sites.gz")), "PhosphoSitePlus regulatory sites", "PTM regulatory annotations will be unavailable."),
        ((os.path.join(BASE_DIR, "annotation_files", "phosphositeplus_files", "Kinase_Substrate_Dataset.gz"), os.path.join(BASE_DIR, "annotation_files", "Kinase_Substrate_Dataset.gz")), "PhosphoSitePlus kinase substrates", "Kinase-substrate annotations will be unavailable."),
    ]
    for label, preset, files in INPUT_EXAMPLES.values():
        resources.extend((os.path.join(SAMPLE_DATA_DIR, filename), f"{label} · {filename}",
                          f"The {label} example is unavailable.") for filename in (preset, *files.values()))
    notices: List[str] = []
    lfs_signature = b"version https://git-lfs.github.com/spec/v1"
    for raw_path, label, impact in resources:
        candidates = [Path(candidate) for candidate in raw_path] if isinstance(raw_path, (tuple, list)) else [Path(raw_path)]
        path = next((candidate for candidate in candidates if candidate.is_file()), candidates[0])
        reason = ""
        try:
            if not path.is_file():
                reason = "file is missing"
            else:
                with path.open("rb") as handle:
                    head = handle.read(128)
                if head.startswith(lfs_signature):
                    reason = "file contains a Git LFS pointer; retrieve the actual resource with Git LFS"
                elif not head:
                    reason = "file is empty"
                elif path.suffix.lower() == ".gz" and not head.startswith(b"\x1f\x8b"):
                    reason = "compressed resource is not valid gzip data (it may be an unresolved pointer)"
        except OSError as exc:
            reason = f"file could not be read: {exc}"
        if reason:
            notices.append(f"{label}: {reason}. {impact} Path: {path}")
    return notices


def _home_tab() -> ui.nav_panel:
    hero_gif_src = _asset_data_uri("gif_arrows_add.gif")
    mapkinase_logo_src = _asset_data_uri("MapKinase_logo.png")
    logos_dir = Path(ICONS_DIR) / "Logos"
    combined_logos_src = _asset_data_uri_from_path(logos_dir / "Logos.png")
    resource_notices = _home_resource_notices()
    return ui.nav_panel(
        "Home",
        ui.div(
            {"class": "home-page-shell"},
            ui.div(
                {"class": "home-hero-card"},
                ui.div(
                    {"class": "home-hero-main"},
                    ui.div(
                        {"class": "home-hero-brand-row"},
                        ui.tags.img(
                            {
                                "src": mapkinase_logo_src,
                                "alt": "MapKinase logo",
                                "class": "home-brand-logo",
                            }
                        ) if mapkinase_logo_src else "",
                        ui.span({"class": "home-version-badge", "title": "Map-Kinase application version"}, f"v{MAPKINASE_VERSION}"),
                    ),
                    ui.div({"class": "home-hero-title"}, "Pathway scoring, editing, and figure design in one workspace."),
                    ui.div(
                        {"class": "home-hero-text"},
                        "MapKinase displays protein, PTM, and optional metabolite measurements on pathway diagrams. "
                        "Web Pathways ranks eligible KEGG, WikiPathways, and CST maps using enrichment scores. "
                        "You can edit a loaded map or build a figure on a blank canvas, then export the result.",
                    ),
                    ui.div(
                        {"class": "home-hero-text"},
                        "Choose an example dataset or upload protein, PTM, or metabolite data. After running the analysis, "
                        "choose a pathway, inspect the available scores and measurements, and refine the view with protboxes, "
                        "PTMs, interactions, legends, groups, and text.",
                    ),
                    ui.div(
                        {"class": "home-credit-strip"},
                        ui.div(
                            {"class": "home-credit-copy"},
                            ui.div({"class": "home-credit-label"}, "Credit"),
                            ui.div(
                                {"class": "home-credit-text"},
                                "PTM annotations and kinase-substrate information in MapKinase draw on PhosphoSitePlus resources.",
                            ),
                        ),
                        ui.div(
                            {"class": "home-credit-logo-row"},
                            ui.tags.img(
                                {
                                    "src": combined_logos_src,
                                    "alt": "Project and data source logos",
                                    "class": "home-credit-logo home-credit-logo-combined",
                                }
                            ) if combined_logos_src else "",
                        ),
                    ),
                ),
                ui.div(
                    {"class": "home-hero-side"},
                    ui.div(
                        {"class": "home-hero-media-shell"},
                        ui.div({"class": "home-hero-media-label"}, "Viewer Demo"),
                        ui.div(
                            {"class": "home-hero-media-frame"},
                            ui.tags.img(
                                {
                                    "src": hero_gif_src,
                                    "alt": "MapKinase pathway editing demo",
                                    "class": "home-hero-media",
                                }
                            ) if hero_gif_src else ui.div({"class": "home-shot-placeholder"}, "Add gif_arrows_add.gif here"),
                        ),
                    ),
                    ui.div({"class": "home-side-card-title"}, "Quick Start"),
                    ui.tags.ol(
                        {"class": "home-quickstart-list"},
                        ui.tags.li("In Input, choose an example dataset or upload protein, PTM, or metabolite tables."),
                        ui.tags.li("For your files, map columns, align comparisons, and validate before selecting Run analysis. Examples load with saved mappings."),
                        ui.tags.li("Open a pathway in Web Pathways, build a blank Figure Creation canvas, or inspect a Kinase-Substrate row."),
                        ui.tags.li("Edit the viewer and download a figure or custom layout before ending the session."),
                    ),
                ),
            ),
            ui.div(
                {"role": "status", "aria-live": "polite", "style": "margin:0 0 18px; padding:14px 18px; border:1px solid #f2c879; border-radius:12px; background:#fff8e8; color:#633c00;"},
                ui.div({"style": "font-weight:700; margin-bottom:5px;"}, "Some bundled resources are unavailable"),
                ui.tags.ul({"style": "margin:0; padding-left:20px;"}, *[ui.tags.li(message) for message in resource_notices]),
            ) if resource_notices else "",
            ui.div(
                {"class": "home-section-grid"},
                _home_bookmark_card(
                    "Web Pathways",
                    "Search and load KEGG, WikiPathways, and CST maps.",
                    [
                        "Eligible KEGG, WikiPathways, and CST entries receive ssGSEA3.0 scores for available protein and PTM datasets.",
                        "Scores rank pathways for follow-up. They are not pathway p-values or proof of activation.",
                        "Load a map from the catalogue, then use the viewer tools to edit and export it.",
                    ],
                    image_file="web_pathway (1).png",
                ),
                _home_bookmark_card(
                    "Figure Creation",
                    "Start from a blank viewer and build a custom figure manually.",
                    [
                        "Add protboxes by UniProt ID; matching PTMs from uploaded files can appear alongside text, shapes, legends, and interactions.",
                        "Arrange and style objects with the viewer controls; use the comparison selector to display available measurements.",
                        "Export the figure or save an editable custom pathway layout.",
                    ],
                    image_file="fig_create_pic.png",
                ),
                _home_bookmark_card(
                    "Kinase-Substrate",
                    "Inspect annotated phosphorylation relationships.",
                    [
                        "Uses phosphorylation PTM data and the PhosphoSitePlus kinase-substrate resource.",
                        "Explore upstream kinases for a substrate site or downstream substrates for a kinase; filter annotations by in vivo or in vitro evidence.",
                        "Select a table row to draw its relationship graph. An annotated edge does not establish that the interaction occurred in your sample.",
                    ],
                    image_file="Substrates_pic.png",
                ),
                _home_bookmark_card(
                    "Input and validation",
                    "Upload header-based tables and map their columns.",
                    [
                        "Upload CSV, TSV, or tab-delimited TXT files with headers. Protein rows need UniProt ID and gene symbol; PTM rows need UniProt ID and site position.",
                        "For PTM-only analysis, include a Gene Name column in each PTM file. With a protein file it is optional: it labels proteins that have PTMs but no protein row.",
                        "Assign comparison and optional tooltip, outline, and significance columns; confirm comparison alignment across files.",
                        "Validate the mappings, then select Run analysis. Sample files and an input-settings profile are available in Input.",
                    ],
                ),
            ),

        ),
        value="home",
    )


def _ptm_shape_picker_for(input_id: str = "input_ptm_shape", width: str = "120px") -> Any:
    return ui.input_select(
        input_id,
        None,
        choices={
            "circle": "Circle",
            "square": "Square",
            "diamond": "Diamond",
        },
        selected="circle",
        width=width,
    )


def _ptm_shape_picker() -> Any:
    return _ptm_shape_picker_for("input_ptm_shape", "120px")


@functools.lru_cache(maxsize=2)
def _appearance_preview_document(multi_comparison: bool = False) -> str:
    """Use the real pathway renderer for the appearance editor's mini scene."""
    protein_id = "appearance-preview-mapk"
    protein_x, protein_y, protein_width, protein_height = 45, 25, 46, 17
    ptm_records = {}
    for site_key, label, position in (("appearance-preview-w1", "185", "W1"), ("appearance-preview-n3", "187", "N3"), ("appearance-preview-s3", "189", "S3")):
        if position == "W1":
            ptm_x, ptm_y = protein_x - 4, protein_y + protein_height * 0.33 - 2
        elif position == "N3":
            ptm_x, ptm_y = protein_x + protein_width * 0.8, protein_y - 4
        else:
            ptm_x, ptm_y = protein_x + protein_width * 0.8, protein_y + protein_height + 4
        ptm_records[site_key] = {
            "label": label,
            "symbol": "+",
            "shape": "circle",
            "ptm_position": position,
            "shape_x": ptm_x,
            "shape_y": ptm_y,
        }
    data = {
        "_bookmark_key": "appearance_preview",
        "_initial_viewbox": {"x": 15, "y": 5, "width": 170, "height": 69},
        "general_data": {"settings": {
            "show_arrows": True, "show_text_boxes": False,
            "prot_label_font": DEFAULT_SETTINGS.get("prot_label_font", "Arial"),
            "prot_label_size": DEFAULT_SETTINGS.get("prot_label_size", 9),
            "ptm_label_font": DEFAULT_SETTINGS.get("ptm_label_font", "Arial"),
            "ptm_label_size": DEFAULT_SETTINGS.get("ptm_label_size", 6),
            "ptm_circle_radius": DEFAULT_SETTINGS.get("ptm_circle_radius", 5),
            "ptm_circle_spacing": DEFAULT_SETTINGS.get("ptm_circle_spacing", 4),
            "prot_outline_width": DEFAULT_SETTINGS.get("prot_outline_width", 1),
            "ptm_outline_width": DEFAULT_SETTINGS.get("ptm_outline_width", 1),
            # Compensate for the preview's top baseline to keep the label next to the node.
            "compound_label_size": 10, "compound_label_font": "Arial", "compound_label_offset": 2,
        }},
        "protein_data": {protein_id: {"label": "MAPK", "PTMs": ptm_records}},
        "protbox_data": [{"protbox_id": "appearance-preview-protein", "x": protein_x, "y": protein_y,
                          "width": protein_width, "height": protein_height, "proteins": [protein_id],
                          "selected_uniprot": protein_id}],
        "compound_data": [{"compound_id": "appearance-preview-atp", "x": 150, "y": 33,
                           "width": 7, "height": 7, "label": "ATP", "bgcolor": "#FFFFFF",
                           "border_color": "#000000", "fgcolor": "#000000"}],
        "arrows": [{"x1": protein_x + protein_width + 1, "y1": 33, "x2": 143, "y2": 33,
                    "line": "arrow", "color": "#333333"}],
    }
    if multi_comparison:
        data["general_data"]["settings"].update(temporal_mode=True, main_columns=["A", "B", "C"])
        colors = {"fc_color_1": [60, 141, 190], "fc_color_2": [248, 249, 250], "fc_color_3": [227, 153, 72]}
        for glyph in [data["protein_data"][protein_id], *ptm_records.values(), *data["compound_data"]]:
            glyph.update(colors, measured_comparison_indices=[1, 2, 3])
        ptm_records["appearance-preview-n3"]["shape"] = "square"
        ptm_records["appearance-preview-s3"]["shape"] = "diamond"
    rendered = create_pathway_svg(data).get_html_string()
    return f'''<!doctype html><html><head><meta charset="utf-8"><style>
      html,body{{margin:0;padding:0;width:100%;height:100%;overflow:hidden;background:#f8fafc}}
      .svg-container{{box-sizing:border-box!important;width:100%!important;height:100%!important;padding:0!important;border:0!important;overflow:hidden!important;background:#f8fafc!important}}
      .svg-container>div:first-child{{display:none!important}}
      #svgCanvas{{box-sizing:border-box!important;width:100%!important;height:100%!important;max-width:none!important;position:relative!important;background:#f8fafc!important}}
      #svgCanvas svg{{width:100%!important;height:100%!important;display:block!important;position:absolute!important;inset:0!important}}
      [data-type="compound-label"]{{dominant-baseline:text-before-edge}}
      [data-id$="_appearance-preview-w1_label"]{{translate:-4.3px 0}}
      [data-id$="_appearance-preview-s3_label"]{{translate:0 1.6px}}
      .canvas-controls{{display:none!important}}
    </style><script>window.Shiny={{setInputValue(){{}},addCustomMessageHandler(){{}}}};</script></head><body>
      {rendered}
      <script>(function waitForViewer(){{
        const root=document.querySelector('.svg-container');
        const api=window.__mkViewerControls&&window.__mkViewerControls.appearance_preview;
        const canvas=root&&root.querySelector('#svgCanvas');
        const svg=canvas&&canvas.querySelector('svg');
        if(!api||!svg){{window.setTimeout(waitForViewer,100);return;}}
        api.syncCanvasSize&&api.syncCanvasSize();
        window.__mkAppearancePreviewReady=true;
        window.frameElement?.dispatchEvent(new Event('mk-preview-ready'));
      }})();</script>
    </body></html>'''


# The "Add Legend" button beside Show Protein Number Badges: adds a legend card to
# whichever viewer (KEGG/WikiPathways or CST) shows the open pathway in that tab.
_LEGEND_CARD_BUTTON_SCRIPT = """
(function () {
  if (window.__mkLegendCardButtonBound) return;
  window.__mkLegendCardButtonBound = true;
  document.addEventListener('click', function (event) {
    var button = event.target.closest && event.target.closest('[data-mk-legend-card]');
    if (!button) return;
    var prefix = button.getAttribute('data-mk-legend-card');
    var scope = button.closest('.tab-pane') || document;
    var shells = Array.prototype.filter.call(scope.querySelectorAll('.cst-viewer-shell[data-cst-viewer-key]'),
      function (shell) { return shell.getClientRects().length > 0; });
    var api = shells.length
      ? (window.__mkCstViewerControls || {})[shells[0].dataset.cstViewerKey]
      : (window.__mkViewerControls || {})[prefix];
    var added = !!(api && typeof api.addLegendCard === 'function' && api.addLegendCard());
    if (!added) {
      button.title = 'Load a pathway first';
      button.classList.add('is-disabled');
      setTimeout(function () { button.classList.remove('is-disabled');
        button.title = 'Add a card with every legend sticker for the open pathway'; }, 1500);
    }
  });
})();
"""


def _legend_editor(popup_id: str) -> ui.TagList:
    catalog_json = json.dumps(legend_template_catalog(), ensure_ascii=True).replace("</", "<\\/")
    script = (Path(CURRENT_DIR) / "mk_legend_menu.js").read_text(encoding="utf-8")
    script = script.replace("__MK_LEGEND_CATALOG__", catalog_json)
    return ui.TagList(
        ui.div(
            {"id": popup_id, "class": "viewer-more-popup mk-legend-popup", "aria-hidden": "true"},
            ui.div({"style": "display:flex;align-items:center;justify-content:space-between;gap:10px"},
                   ui.tags.h3({"style": "margin:0;font-size:20px"}, "Legend"),
                   ui.tags.button({"type": "button", "class": "viewer-more-close", "data-legend-close": "", "title": "Close", "aria-label": "Close legend menu"}, ui.HTML("&times;"))),
            ui.tags.p({"style": "font-size:12px;color:#64748b;margin:8px 0"},
                      "Choose a design, edit its labels, then add it to the pathway."),
            # Legend Card Settings only (mk_legend_menu.js shows it in card mode).
            ui.tags.label({"class": "mk-legend-card-transparent", "data-legend-card-only": "", "style": "display:none"},
                          ui.tags.input({"type": "checkbox", "data-legend-card-transparent": ""}),
                          "Transparent card background and outline"),
            ui.div({"class": "mk-legend-gallery", "data-legend-gallery": ""}),
            ui.div({"class": "mk-legend-editor"},
                   ui.tags.h4({"data-legend-heading": "", "style": "font-size:15px;margin:0 0 8px"}),
                   ui.div({"class": "mk-legend-preview", "data-legend-preview": ""}),
                   ui.div({"class": "mk-legend-fields", "data-legend-fields": ""}),
                   # Legend Card Settings only: the selected sticker's size in the card, and the gradient's direction.
                   ui.div({"class": "mk-legend-card-controls", "data-legend-card-controls": "", "style": "display:none"},
                          ui.tags.label({"class": "mk-legend-field"}, "Size in card",
                                        ui.div({"class": "mk-legend-size-input"},
                                               ui.tags.input({"type": "number", "min": "1", "max": "3000", "step": "1", "value": "100",
                                                              "data-legend-card-size": "", "aria-label": "Sticker size in the card (percent)"}),
                                               ui.tags.span("%"))),
                          ui.tags.label({"class": "mk-legend-field", "data-legend-orientation-row": ""}, "Orientation",
                                        ui.tags.select({"data-legend-card-orientation": "", "aria-label": "Gradient orientation"},
                                                       ui.tags.option({"value": "horizontal"}, "Horizontal"),
                                                       ui.tags.option({"value": "vertical"}, "Vertical")))),
                   ui.div({"class": "mk-legend-actions"},
                          ui.tags.select({"data-legend-source": "", "aria-label": "Gradient source"},
                                         ui.tags.option({"value": "fill"}, "Node fill"),
                                         ui.tags.option({"value": "outline"}, "Node outline")),
                          ui.tags.button({"type": "button", "data-legend-add": ""}, "Add to pathway"))),
        ),
        ui.tags.script(script),
    )


def _appearance_editor(prefix: str, popup_id: str, close_id: str) -> ui.TagList:
    """Build the draft-only mini preview and style controls for one viewer."""
    names = {
        "protein": "Protein Nodes",
        "ptm": "PTM Nodes",
        "metabolite": "Metabolite Nodes",
        "edges": "Edges",
    }
    # Each tab: node or shape settings, then label settings; ("__heading", text) starts a group.
    fields = {
        "protein": [
            ("__heading", "Node"),
            ("protein_scale", "Node size", "range", 50, 175, 5, 100, "%"),
            ("protein_opacity", "Node opacity", "range", 10, 100, 5, 100, "%"),
            ("protein_outline_width", "Node outline width", "range", 0.5, 5, 0.5, 1, "px"),
            ("protein_outline", "Node outline color", "color", None, None, None, "#000000", ""),
            ("__heading", "Label"),
            ("protein_label_size", "Label text size", "range", 6, 24, 1, DEFAULT_SETTINGS.get("prot_label_size", 9), "px"),
            ("protein_label_font", "Label font", "select", None, None, None, "Arial", ["Arial", "Georgia", "Verdana", "Tahoma", "Trebuchet MS", "Courier New"]),
            ("protein_text", "Label text color", "color", None, None, None, "#000000", ""),
            ("protein_text_stroke_width", "Label stroke size", "range", 0, 4, 0.25, APPEARANCE_DEFAULTS["protein_text_stroke_width"], "px"),
            ("protein_text_stroke_opacity", "Label stroke opacity", "range", 0, 100, 5, APPEARANCE_DEFAULTS["protein_text_stroke_opacity"], "%"),
            ("protein_text_stroke", "Label stroke color", "stroke_color", None, None, None, "#FFFFFF", ""),
            ("__heading", "Arrow handles"),
            ("protein_handle_distance", "Arrow handle distance", "range", 0, 50, 1, 5, "px"),
        ],
        "ptm": [
            ("__heading", "Shape"),
            ("ptm_scale", "Shape size", "range", 50, 200, 5, 100, "%"),
            ("ptm_opacity", "Shape opacity", "range", 10, 100, 5, 100, "%"),
            ("ptm_outline_width", "Shape outline width", "range", 0.5, 5, 0.5, 1, "px"),
            ("ptm_outline", "Shape outline color", "color", None, None, None, "#000000", ""),
            ("__heading", "Icon and site label"),
            ("ptm_symbol_size", "Icon size", "range", 5, 24, 1, DEFAULT_SETTINGS.get("ptm_label_size", 6), "px"),
            ("ptm_label_size", "Site label text size", "range", 5, 20, 1, DEFAULT_SETTINGS.get("ptm_label_size", 6), "px"),
            ("ptm_label_offset", "Site label distance", "range", 0, 20, 1, 0, "px"),
            ("ptm_label_font", "Icon and site label font", "select", None, None, None, "Arial", ["Arial", "Georgia", "Verdana", "Tahoma", "Trebuchet MS", "Courier New"]),
            ("ptm_text", "Icon and site label color", "color", None, None, None, "#000000", ""),
            ("ptm_text_stroke_width", "Site label stroke size", "range", 0, 4, 0.25, APPEARANCE_DEFAULTS["ptm_text_stroke_width"], "px"),
            ("ptm_text_stroke_opacity", "Site label stroke opacity", "range", 0, 100, 5, APPEARANCE_DEFAULTS["ptm_text_stroke_opacity"], "%"),
            ("ptm_text_stroke", "Site label stroke color", "stroke_color", None, None, None, "#FFFFFF", ""),
            ("ptm_symbol_stroke_width", "Icon stroke size", "range", 0, 4, 0.25, APPEARANCE_DEFAULTS["ptm_symbol_stroke_width"], "px"),
            ("ptm_symbol_stroke_opacity", "Icon stroke opacity", "range", 0, 100, 5, APPEARANCE_DEFAULTS["ptm_symbol_stroke_opacity"], "%"),
            ("ptm_symbol_stroke", "Icon stroke color", "stroke_color", None, None, None, "#FFFFFF", ""),
        ],
        "metabolite": [
            ("__heading", "Node"),
            ("metabolite_scale", "Node size", "range", 50, 175, 5, 100, "%"),
            ("metabolite_opacity", "Node opacity", "range", 10, 100, 5, 100, "%"),
            ("metabolite_outline_width", "Node outline width", "range", 0.5, 5, 0.5, 1, "px"),
            ("metabolite_outline", "Node outline color", "color", None, None, None, "#000000", ""),
            ("__heading", "Label"),
            ("metabolite_label_size", "Label text size", "range", 6, 24, 1, 10, "px"),
            ("metabolite_label_font", "Label font", "select", None, None, None, "Arial", ["Arial", "Georgia", "Verdana", "Tahoma", "Trebuchet MS", "Courier New"]),
            ("metabolite_text", "Label text color", "color", None, None, None, "#000000", ""),
            ("metabolite_text_stroke_width", "Label stroke size", "range", 0, 4, 0.25, APPEARANCE_DEFAULTS["metabolite_text_stroke_width"], "px"),
            ("metabolite_text_stroke_opacity", "Label stroke opacity", "range", 0, 100, 5, APPEARANCE_DEFAULTS["metabolite_text_stroke_opacity"], "%"),
            ("metabolite_text_stroke", "Label stroke color", "stroke_color", None, None, None, "#FFFFFF", ""),
        ],
        "edges": [
            ("edge_color", "Edge color", "color", None, None, None, "#333333", ""),
            ("edge_opacity", "Edge opacity", "range", 10, 100, 5, 95, "%"),
            ("edge_width", "Arrowhead stroke width", "range", 1, 8, 0.5, 1, "px"),
            ("edge_back_trim", "Edge back end trim", "range", 0, 100, 1, 6, "px"),
            ("edge_front_trim", "Edge front end trim", "range", 0, 100, 1, 6, "px"),
        ],
    }
    tabs = []
    panels = []
    for key, title in names.items():
        tabs.append(
            ui.tags.button(
                {
                    "type": "button",
                    "class": "mk-appearance-tab" + (" is-active" if key == "protein" else ""),
                    "data-appearance-tab": key,
                    "aria-selected": "true" if key == "protein" else "false",
                },
                title,
            )
        )
        controls = []
        for entry in fields[key]:
            if entry[0] == "__heading":
                controls.append(ui.div({"class": "mk-appearance-group-heading"}, entry[1]))
                continue
            field, label, kind, minimum, maximum, step, default, unit = entry
            input_id = _prefixed_id(prefix, f"appearance_{field}")
            attrs = {
                "id": input_id,
                "class": "mk-appearance-input",
                "type": "color" if kind == "stroke_color" else kind,
                "data-appearance-key": field,
                "value": str(default),
                "aria-label": label,
            }
            if kind == "range":
                attrs.update({"min": str(minimum), "max": str(maximum), "step": str(step)})
            if kind == "select":
                attrs["class"] += " mk-appearance-font-select"
                control_input = ui.tags.select(attrs, *[ui.tags.option(font, value=font, selected=font == default) for font in unit])
            elif kind == "stroke_color":
                # Always editable: the stroke is turned on by giving it a size above 0.
                attrs["data-appearance-always"] = ""
                control_input = ui.tags.input(attrs)
            elif kind == "color":
                control_input = ui.TagList(
                    ui.tags.input(attrs),
                    ui.tags.label(
                        ui.tags.input({"type": "checkbox", "class": "mk-appearance-color-enable", "data-appearance-enable": field, "title": "Uses this fixed color in place of the current data-driven or default color."}),
                        "Fixed color",
                        class_="mk-appearance-color-enable-label",
                    ),
                )
            else:
                control_input = ui.tags.input(attrs)
            controls.append(
                ui.div(
                    {"class": "mk-appearance-control"},
                    ui.div({"class": "mk-appearance-field-label"}, ui.tags.label({"for": input_id}, label)),
                    control_input,
                    ui.tags.output({"class": "mk-appearance-value", "data-value-for": field}, f"{default}{unit}"),
                    *([ui.tags.small({"class": "mk-appearance-help"}, "Adds space between a PTM shape and its site label. Labels move straight away from the protein: left and right labels move horizontally, while labels above and below move vertically.")] if field == "ptm_label_offset" else []),
                    *([ui.tags.small({"class": "mk-appearance-help"}, "Moves all four arrow snap guides together. PTM-attached guides keep their extra spacing; open side-specific settings to customize each side.")] if field == "protein_handle_distance" else []),
                    *([ui.tags.small({"class": "mk-appearance-help"}, "Hides this much of the line from its plain, non-arrow end. The stored edge endpoint stays in place.")] if field == "edge_back_trim" else []),
                    *([ui.tags.small({"class": "mk-appearance-help"}, "Hides this much of the line from its arrow end and moves the arrowhead or inhibitor marker with the visible line. The stored edge endpoint stays in place.")] if field == "edge_front_trim" else []),
                )
            )
        if key == "protein":
            advanced_fields = [
                ("north", "North: no PTM", 5), ("north", "North: PTM attached", 10),
                ("south", "South: no PTM", 5), ("south", "South: PTM attached", 10),
                ("west", "West: no PTM", 5), ("west", "West: PTM attached", 10),
                ("east", "East: no PTM", 5), ("east", "East: PTM attached", 10),
            ]
            advanced_controls = []
            for field_index, (side, label, default) in enumerate(advanced_fields):
                is_ptm = field_index % 2 == 1
                field = f"protein_handle_{side}_{'ptm' if is_ptm else 'non_ptm'}"
                input_id = _prefixed_id(prefix, f"appearance_{field}")
                attrs = {
                    "id": input_id, "class": "mk-appearance-input", "type": "range",
                    "data-appearance-key": field, "value": str(default), "min": "0", "max": "50", "step": "1",
                    "aria-label": label,
                }
                advanced_controls.append(
                    ui.div(
                        {"class": "mk-appearance-control"},
                        ui.div({"class": "mk-appearance-field-label"}, ui.tags.label({"for": input_id}, label)),
                        ui.tags.input(attrs),
                        ui.tags.output({"class": "mk-appearance-value", "data-value-for": field}, f"{default} px"),
                    )
                )
            controls.append(
                ui.tags.details(
                    {"class": "mk-handle-distance-details"},
                    ui.tags.summary(
                        "Side-specific handle distances",
                        ui.span(
                            {"class": "mk-handle-info"},
                            ui.tags.button({"type": "button", "class": "mk-handle-info-trigger", "aria-label": "About side-specific handle distances", "aria-describedby": _prefixed_id(prefix, "handle_distance_info")}, "i"),
                            ui.div(
                                {"id": _prefixed_id(prefix, "handle_distance_info"), "class": "mk-handle-info-popover", "role": "tooltip"},
                                ui.tags.p("Red guide lines show where arrows snap to a protein box. Set separate distances for each side, with different spacing when a PTM is attached."),
                                ui.tags.img({"src": "/info-images/handle_distance_figure.png", "alt": "Diagram showing how west-side PTM handle distance changes arrow snapping."}),
                            ),
                        ),
                    ),
                    ui.div({"class": "mk-handle-distance-grid"}, *advanced_controls),
                )
            )
        panels.append(
            ui.div(
                {"class": "mk-appearance-panel" + (" is-active" if key == "protein" else ""), "data-appearance-panel": key},
                *controls,
                ui.tags.button({"type": "button", "class": "mk-appearance-reset-tab", "data-reset-tab": key}, "Reset this tab"),
            )
        )
    script = ui.tags.script(
        f"""
        (function(){{
            const prefix = {json.dumps(prefix)};
            const popup = document.getElementById({json.dumps(popup_id)});
            if (!popup || popup.dataset.appearanceBound === '1') return;
            const getCstShell = () => popup.closest('.pathway-viewer-card')?.querySelector('.cst-viewer-shell[data-cst-viewer-key]');
            // Generated from mk_appearance_settings.APPEARANCE_CODE_REGISTRY (current schema defaults).
            const defaults = {{...{json.dumps(APPEARANCE_DEFAULTS)}, get ptm_symbol_size() {{ return getCstShell() ? {CST_DEFAULT_PTM_ICON_SIZE} : {DEFAULT_SETTINGS.get("ptm_label_size", 6)}; }}}};
            window.__mkAppearanceDrafts = window.__mkAppearanceDrafts || {{}};
            window.__mkAppearanceCommitted = window.__mkAppearanceCommitted || {{}};
            const hadDraft = Object.prototype.hasOwnProperty.call(window.__mkAppearanceDrafts, prefix);
            const draft = window.__mkAppearanceDrafts[prefix] || Object.assign({{}}, defaults, window.__mkAppearanceCommitted[prefix] || {{}});
            window.__mkAppearanceDrafts[prefix] = draft;
            let didEdit = hadDraft;
            const status = popup.querySelector('[data-appearance-status]');
            const miniFrame = popup.querySelector('[data-appearance-frame]');
            let miniRetryTimer = null;
            let miniRetryCount = 0;
            const applyMini = () => {{
                const api = miniFrame?.contentWindow?.__mkViewerControls?.appearance_preview;
                if (api && typeof api.applyAppearance === 'function' && api.applyAppearance(draft) !== false) {{
                    miniRetryCount = 0;
                    return;
                }}
                if (!miniRetryTimer && miniRetryCount < 120) {{
                    miniRetryCount += 1;
                    miniRetryTimer = window.setTimeout(() => {{ miniRetryTimer = null; applyMini(); }}, 100);
                }}
            }};
            miniFrame?.addEventListener('load', () => {{ miniRetryCount = 0; applyMini(); }});
            const syncInputs = () => {{
                popup.querySelectorAll('[data-appearance-key]').forEach((el) => {{
                const key = el.dataset.appearanceKey; el.value = draft[key] ?? defaults[key];
                if (el.type === 'color' && !el.hasAttribute('data-appearance-always')) el.disabled = !draft[`${{key}}_enabled`];
                const out = popup.querySelector(`[data-value-for="${{key}}"]`);
                if (out) out.textContent = `${{el.value}}${{el.type === 'range' ? (key.includes('size') || key.includes('width') || key.includes('offset') || key.includes('trim') ? ' px' : '%') : ''}}`;
                }});
                popup.querySelectorAll('[data-appearance-enable]').forEach((el) => {{ el.checked = !!draft[`${{el.dataset.appearanceEnable}}_enabled`]; }});
            }};
            const markDirty = () => {{ if (status) status.textContent = 'Unapplied changes'; }};
            // Settings code (mk_appearance_settings MK3): the server builds and reads codes, so one
            // implementation decides every byte. Viewer-dependent settings (PTM icon size) are sent
            // only when they differ from this viewer's own default.
            const codeBox = popup.querySelector('[data-appearance-code]');
            const viewerDependent = {json.dumps(list(APPEARANCE_VIEWER_DEPENDENT))};
            let pendingEncode = null;
            const requestCode = () => new Promise((resolve, reject) => {{
                if (!window.Shiny?.setInputValue) {{ reject(new Error('The viewer settings server is unavailable.')); return; }}
                if (pendingEncode) pendingEncode.reject(new Error('superseded'));
                const settings = {{}};
                Object.keys(draft).forEach((key) => {{
                    if (viewerDependent.includes(key) && Number(draft[key]) === Number(defaults[key])) return;
                    settings[key] = draft[key];
                }});
                const pending = {{requestId: `${{Date.now()}}-${{Math.random()}}`, resolve, reject}};
                pending.timer = window.setTimeout(() => {{
                    if (pendingEncode !== pending) return;
                    pendingEncode = null;
                    reject(new Error('Making the code timed out. Try Copy code again.'));
                }}, 15000);
                pendingEncode = pending;
                Shiny.setInputValue('viewer_appearance_encode', {{prefix, settings, requestId: pending.requestId}}, {{priority: 'event'}});
            }});
            if (!window.__mkAppearanceCodeHandler && window.Shiny?.addCustomMessageHandler) {{
                window.__mkAppearanceCodeHandler = true;
                Shiny.addCustomMessageHandler('mk_appearance_code', (message) => {{
                    document.dispatchEvent(new CustomEvent('mk-appearance-code', {{detail: message}}));
                }});
            }}
            document.addEventListener('mk-appearance-code', (event) => {{
                const message = event?.detail || {{}};
                if (message.prefix !== prefix || !pendingEncode || message.requestId !== pendingEncode.requestId) return;
                const pending = pendingEncode;
                pendingEncode = null;
                window.clearTimeout(pending.timer);
                if (message.error || !message.code) pending.reject(new Error(String(message.error || 'Could not make a settings code.')));
                else pending.resolve(String(message.code));
            }});
            popup.querySelector('[data-appearance-code-copy]')?.addEventListener('click', async () => {{
                let code;
                if (status) status.textContent = 'Making settings code...';
                try {{
                    code = await requestCode();
                }} catch (error) {{
                    if (error?.message !== 'superseded' && status) status.textContent = String(error?.message || error);
                    return;
                }}
                if (codeBox) {{ codeBox.value = code; codeBox.select(); }}
                try {{
                    await navigator.clipboard.writeText(code);
                    if (status) status.textContent = 'Settings code copied. Paste it here later to load these settings.';
                }} catch (_) {{
                    if (status) status.textContent = 'Settings code is in the box: copy it from there.';
                }}
            }});
            let pendingImport = null;
            const setPendingImport = (pending) => {{
                window.clearTimeout(pendingImport?.timer);
                pendingImport = pending;
                if (applyButton) applyButton.disabled = !!pendingImport;
            }};
            popup.querySelector('[data-appearance-code-load]')?.addEventListener('click', () => {{
                const code = String(codeBox?.value || '').trim();
                setPendingImport(null);
                if (!code) {{ if (status) status.textContent = 'Paste a settings code first.'; return; }}
                if (!window.Shiny?.setInputValue) {{ if (status) status.textContent = 'The viewer settings server is unavailable.'; return; }}
                const pending = {{requestId: `${{Date.now()}}-${{Math.random()}}`}};
                setPendingImport(pending);
                if (status) status.textContent = 'Checking settings code...';
                pending.timer = window.setTimeout(() => {{
                    if (pendingImport !== pending) return;
                    setPendingImport(null);
                    if (status) status.textContent = 'Checking the code timed out. Try Load code again.';
                }}, 15000);
                Shiny.setInputValue('viewer_appearance_import', {{prefix, code, requestId: pending.requestId}}, {{priority: 'event'}});
            }});
            if (!window.__mkAppearanceImportResultHandler && window.Shiny?.addCustomMessageHandler) {{
                window.__mkAppearanceImportResultHandler = true;
                Shiny.addCustomMessageHandler('mk_appearance_import_result', (message) => {{
                    document.dispatchEvent(new CustomEvent('mk-appearance-import-result', {{detail: message}}));
                }});
            }}
            document.addEventListener('mk-appearance-import-result', (event) => {{
                const message = event?.detail || {{}};
                if (message.prefix !== prefix || !pendingImport || message.requestId !== pendingImport.requestId) return;
                setPendingImport(null);
                if (message.error) {{
                    if (status) status.textContent = String(message.error);
                    return;
                }}
                Object.keys(draft).forEach((key) => delete draft[key]);
                Object.assign(draft, defaults, message.settings);
                didEdit = true;
                syncInputs(); applyMini();
                const skipped = Number(message.skipped) || 0;
                if (status) status.textContent = 'Settings loaded into preview. Apply to viewer to use them.'
                    + (skipped ? ` ${{skipped}} setting${{skipped === 1 ? ' was' : 's were'}} not recognised (likely from a newer version) and skipped.` : '');
            }});
            popup.querySelectorAll('[data-appearance-tab]').forEach((btn) => btn.addEventListener('click', () => {{
                popup.querySelectorAll('[data-appearance-tab]').forEach((item) => {{ item.classList.toggle('is-active', item === btn); item.setAttribute('aria-selected', item === btn ? 'true' : 'false'); }});
                popup.querySelectorAll('[data-appearance-panel]').forEach((item) => item.classList.toggle('is-active', item.dataset.appearancePanel === btn.dataset.appearanceTab));
            }}));
            popup.querySelectorAll('[data-appearance-key]').forEach((el) => el.addEventListener('input', () => {{
                const value = el.type === 'range' ? Number(el.value) : el.value;
                const key = el.dataset.appearanceKey;
                draft[key] = value;
                if (key === 'protein_handle_distance') {{
                    const ptmDistance = Math.min(50, value + 5);
                    ['north', 'south', 'west', 'east'].forEach((side) => {{
                        draft[`protein_handle_${{side}}_non_ptm`] = value;
                        draft[`protein_handle_${{side}}_ptm`] = ptmDistance;
                    }});
                }}
                didEdit = true; syncInputs(); applyMini(); markDirty();
            }}));
            popup.querySelectorAll('[data-appearance-enable]').forEach((el) => el.addEventListener('change', () => {{
                draft[`${{el.dataset.appearanceEnable}}_enabled`] = !!el.checked; didEdit = true; syncInputs(); applyMini(); markDirty();
            }}));
            popup.querySelectorAll('[data-reset-tab]').forEach((btn) => btn.addEventListener('click', () => {{
                const tab = btn.dataset.resetTab;
                popup.querySelectorAll(`[data-appearance-panel="${{tab}}"] [data-appearance-key]`).forEach((el) => {{
                    draft[el.dataset.appearanceKey] = defaults[el.dataset.appearanceKey];
                    if (el.type === 'color' && !el.hasAttribute('data-appearance-always')) draft[`${{el.dataset.appearanceKey}}_enabled`] = false;
                }});
                didEdit = true; syncInputs(); applyMini(); markDirty();
            }}));
            popup.querySelector('[data-reset-all]')?.addEventListener('click', () => {{ Object.assign(draft, defaults); didEdit = true; syncInputs(); applyMini(); markDirty(); }});
            const applyButton = popup.querySelector('[data-appearance-apply]');
            applyButton?.addEventListener('click', () => {{
                if (pendingImport) return;
                const regular = window.__mkViewerControls && window.__mkViewerControls[prefix];
                const cstShell = getCstShell();
                const cstKey = String(cstShell?.dataset.cstViewerKey || '');
                const cst = window.__mkCstViewerControls && window.__mkCstViewerControls[cstKey];
                const api = cstShell && cst && typeof cst.applyAppearance === 'function'
                    ? cst
                    : (regular && typeof regular.applyAppearance === 'function' ? regular : cst);
                if (!api || typeof api.applyAppearance !== 'function' || api.applyAppearance(Object.assign({{}}, draft)) === false) {{
                    if (status) status.textContent = 'Viewer is not ready; changes remain unapplied.'; return;
                }}
                window.__mkAppearanceCommitted[prefix] = Object.assign({{}}, draft);
                if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('viewer_appearance_changed', {{prefix, appearance: Object.assign({{}}, draft), ts: Date.now()}}, {{priority:'event'}});
                if (status) status.textContent = 'Applied to this viewer';
            }});
            syncInputs(); applyMini();
            document.addEventListener('mk-viewer-controls-ready', (evt) => {{
                if (String(evt?.detail?.key || '') !== prefix) return;
                if (didEdit || getCstShell()) return;
                const api = window.__mkViewerControls && window.__mkViewerControls[prefix];
                const committed = api && typeof api.getAppearance === 'function' ? api.getAppearance() : {{}};
                draft.ptm_symbol_size = defaults.ptm_symbol_size;
                if (committed && Object.keys(committed).length) {{
                    Object.assign(draft, committed); window.__mkAppearanceCommitted[prefix] = Object.assign({{}}, committed);
                    if (status) status.textContent = 'Applied to this viewer';
                }}
                syncInputs(); applyMini();
            }});
            window.addEventListener('mk-cst-controls-ready', (evt) => {{
                const cstShell = getCstShell();
                if (!cstShell || evt.detail?.viewerKey !== cstShell.dataset.cstViewerKey || didEdit) return;
                const api = window.__mkCstViewerControls && window.__mkCstViewerControls[evt.detail.viewerKey];
                const committed = api && typeof api.getAppearance === 'function' ? api.getAppearance() : {{}};
                draft.ptm_symbol_size = defaults.ptm_symbol_size;
                if (committed && Object.keys(committed).length) {{
                    Object.assign(draft, committed); window.__mkAppearanceCommitted[prefix] = Object.assign({{}}, committed);
                    if (status) status.textContent = 'Applied to this viewer';
                }}
                syncInputs(); applyMini();
            }});
            popup.dataset.appearanceBound = '1';
        }})();
        """
    )
    return ui.TagList(
        ui.div(
            {"id": popup_id, "class": "viewer-more-popup", "aria-hidden": "true", "role": "dialog", "aria-label": "Appearance settings"},
            ui.tags.button({"id": close_id, "class": "viewer-more-close", "type": "button", "title": "Close", "aria-label": "Close"}, ui.HTML("&times;")),
            ui.div(
                {"class": "mk-appearance-preview-card"},
                ui.tags.strong("Preview"),
                ui.tags.iframe({
                    "class": "mk-appearance-preview-frame",
                    "data-appearance-frame": "true",
                    "title": "Live preview rendered by the pathway viewer",
                    "loading": "lazy",
                    "sandbox": "allow-scripts allow-same-origin",
                    "srcdoc": _appearance_preview_document(),
                }),
            ),
            ui.div({"class": "mk-appearance-tabs", "role": "tablist"}, *tabs),
            *panels,
            # Settings code: copy these settings as text, or paste a code to load them into the preview.
            ui.div(
                {"class": "mk-appearance-code"},
                ui.div({"class": "mk-appearance-group-heading"}, "Settings code"),
                ui.tags.textarea({"class": "mk-appearance-code-box", "data-appearance-code": "true", "rows": "3",
                                  "spellcheck": "false", "maxlength": str(APPEARANCE_CODE_MAX_CHARS),
                                  "aria-label": "Settings code",
                                  "placeholder": "Copy a code to save these settings, or paste one here and choose Load code."}),
                ui.div(
                    {"class": "mk-appearance-file-actions"},
                    ui.tags.button({"type": "button", "class": "mk-appearance-reset-all", "data-appearance-code-copy": "true"}, "Copy code"),
                    ui.tags.button({"type": "button", "class": "mk-appearance-reset-all", "data-appearance-code-load": "true"}, "Load code"),
                ),
            ),
            ui.div(
                {"class": "mk-appearance-actions"},
                ui.tags.button({"type": "button", "class": "mk-appearance-reset-all", "data-reset-all": "true"}, "Reset all"),
                ui.tags.span({"class": "mk-appearance-status", "data-appearance-status": "true", "aria-live": "polite"}, "Preview only until applied"),
                ui.tags.button({"type": "button", "class": "mk-appearance-apply", "data-appearance-apply": "true"}, "Apply to viewer"),
            ),
        ),
        script,
    )


def _bookmark_tab(cfg: Dict[str, Any]) -> ui.nav_panel:
    if cfg.get("key") == "figure":
        settings_col = 4
        preview_col = 12 - settings_col
        return ui.nav_panel(
            cfg["label"],
            ui.row(
                ui.column(settings_col, ui.TagList(_settings_panel(cfg), _add_objects_panel(cfg["key"]))),
                ui.column(preview_col, _preview_panel(cfg)),
            ),
            value=cfg["key"],
        )
    settings_col = 4
    preview_col = 12 - settings_col
    settings_children: Any = _settings_panel(cfg)
    if cfg.get("key") == "web":
        settings_children = ui.TagList(settings_children, _web_pathway_table_card(cfg["key"]))
    return ui.nav_panel(
        cfg["label"],
        ui.row(
            ui.column(settings_col, settings_children),
            ui.column(preview_col, _preview_panel(cfg)),
        ),
        value=cfg["key"],
    )


input_tab = ui.nav_panel(
    "Input",
    ui.div(
        {"class": "input-bg"},
        ui.div(
            {"class": "input-wrapper"},
            ui.output_ui("input_data_inputs_panel"),
        ),
    ),
    value="input",
)


BROWSER_COMPATIBILITY_SCRIPT = ui.tags.script("""
(function () {
    const required = {
        Promise: typeof Promise === 'function',
        Fetch: typeof window.fetch === 'function',
        WebSocket: typeof window.WebSocket === 'function',
        SVG: typeof window.SVGSVGElement === 'function',
        Canvas: !!(document.createElement('canvas').getContext),
        ResizeObserver: typeof window.ResizeObserver === 'function',
        ObjectURL: !!(window.URL && typeof window.URL.createObjectURL === 'function')
    };
    const missing = Object.keys(required).filter((feature) => !required[feature]);
    const ua = String(navigator.userAgent || '');
    const brands = navigator.userAgentData && Array.isArray(navigator.userAgentData.brands)
        ? navigator.userAgentData.brands.map((brand) => brand.brand.toLowerCase()) : [];
    const isEdge = ua.includes('Edg/') || brands.some((brand) => brand.includes('edge'));
    const isChrome = !isEdge && (ua.includes('Chrome/') || brands.some((brand) => brand === 'google chrome' || brand === 'chromium'));
    const isFirefox = ua.includes('Firefox/');
    const isVerifiedBrowser = isChrome || isEdge || isFirefox;
    if (isVerifiedBrowser && !missing.length) return;

    function showNotice() {
        if (!document.body || document.getElementById('mk-browser-compatibility-notice')) return;
        const notice = document.createElement('aside');
        notice.id = 'mk-browser-compatibility-notice';
        notice.setAttribute('role', 'alert');
        notice.style.cssText = 'position:relative;z-index:10000;display:flex;align-items:flex-start;gap:14px;padding:14px 20px;background:#fff7e6;border-bottom:1px solid #e8c46a;color:#553b08;font:14px/1.5 Arial,sans-serif;';
        const message = document.createElement('div');
        message.style.flex = '1';
        const title = document.createElement('strong');
        title.textContent = missing.length ? 'Browser compatibility issue' : 'Browser not verified';
        message.appendChild(title);
        const detail = document.createElement('div');
        detail.textContent = missing.length
            ? 'This browser is missing features Map-Kinase needs (' + missing.join(', ') + '). Open the site in a current version of Chrome or Edge for reliable use.'
            : 'Map-Kinase is tested in current versions of Chrome and Edge. This browser may work, but some features may not behave as expected.';
        message.appendChild(detail);
        const dismiss = document.createElement('button');
        dismiss.type = 'button';
        dismiss.textContent = 'Dismiss';
        dismiss.setAttribute('aria-label', 'Dismiss browser compatibility notice');
        dismiss.style.cssText = 'border:1px solid #b59448;border-radius:6px;background:#fff;color:#553b08;padding:5px 10px;font:inherit;cursor:pointer;';
        dismiss.addEventListener('click', () => notice.remove());
        notice.append(message, dismiss);
        document.body.prepend(notice);
    }
    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', showNotice, {once: true});
    else showNotice();
})();
""")


app_ui = ui.page_fluid(
    BROWSER_COMPATIBILITY_SCRIPT,
    CUSTOM_STYLES,
    ui.tags.script(
        f"window.MAPKINASE_DEBUG_EXPORTS = {'true' if DEBUG_EXPORT_ENABLED else 'false'};"
    ),
    ui.tags.style(
        """
        .input-bg { background: #0b4f9c; min-height: 100vh; padding: 32px 24px; }
        .input-wrapper { min-height: 100vh; display: flex; align-items: flex-start; justify-content: flex-start; padding-top: 16px; }
        .data-input-card { max-width: 520px; width: 100%; box-shadow: 0 18px 40px rgba(0,0,0,0.25); border-radius: 16px; }
        .home-page-shell { min-height: 100vh; padding: 28px 18px 40px; background:
            radial-gradient(circle at top left, rgba(14,116,144,0.18), transparent 30%),
            radial-gradient(circle at top right, rgba(30,64,175,0.16), transparent 28%),
            linear-gradient(180deg, #f8fbff 0%, #eef4fb 100%); }
        .home-hero-card, .home-detail-card { background: rgba(255,255,255,0.94); border: 1px solid rgba(148,163,184,0.22);
            box-shadow: 0 24px 54px rgba(15,23,42,0.08); }
        .home-hero-card { border-radius: 26px; padding: 28px; display: grid; grid-template-columns: minmax(0, 1.8fr) minmax(280px, 0.9fr); gap: 22px; margin-bottom: 22px; }
        .home-hero-main { display: flex; flex-direction: column; min-height: 100%; }
        .home-hero-brand-row { display: flex; align-items: center; justify-content: space-between; gap: 16px; margin-bottom: 8px; }
        .home-eyebrow { display: inline-flex; align-items: center; gap: 8px; font-size: 12px; font-weight: 800; letter-spacing: 0.12em; text-transform: uppercase;
            color: #0f766e; background: rgba(204,251,241,0.9); border-radius: 999px; padding: 8px 12px; margin-bottom: 14px; }
        .home-brand-logo { display: block; max-width: 190px; width: 34%; min-width: 120px; height: auto; object-fit: contain; }
        .home-version-badge { display: inline-flex; align-items: center; border: 1px solid rgba(37, 99, 235, 0.25); border-radius: 999px; padding: 4px 9px; color: #1d4ed8; background: rgba(239, 246, 255, 0.9); font-size: 11px; font-weight: 700; letter-spacing: 0.04em; }
        .home-hero-title { font-size: clamp(28px, 3.1vw, 44px); line-height: 1.02; font-weight: 900; color: #0f172a; max-width: 860px; margin-bottom: 18px; }
        .home-hero-text { color: #334155; font-size: 15px; line-height: 1.72; max-width: 900px; margin-bottom: 12px; }
        .home-credit-strip { margin-top: auto; border-radius: 18px; border: 1px solid rgba(148,163,184,0.26); background: #ffffff;
            padding: 12px 16px; display: flex; align-items: stretch; justify-content: space-between; gap: 18px; min-height: 150px; }
        .home-credit-label { font-size: 11px; font-weight: 800; letter-spacing: 0.12em; text-transform: uppercase; color: #0f766e; }
        .home-credit-copy { min-width: 0; max-width: 360px; align-self: flex-start; }
        .home-credit-text { color: #475569; font-size: 13px; line-height: 1.55; margin-top: 4px; }
        .home-credit-logo-row { display: flex; align-items: stretch; justify-content: flex-end; gap: 16px; flex-shrink: 0; }
        .home-credit-logo { display: block; height: auto; object-fit: contain; }
        .home-credit-logo-combined { max-width: 460px; width: 100%; min-width: 220px; height: calc(100% - 8px); margin: 4px 0; object-fit: contain; }
        .home-hero-side { border-radius: 22px; padding: 22px; background: linear-gradient(180deg, #eff6ff 0%, #e0f2fe 100%); border: 1px solid rgba(96,165,250,0.25); }
        .home-hero-media-shell { margin-bottom: 18px; }
        .home-hero-media-label { font-size: 11px; font-weight: 800; letter-spacing: 0.12em; text-transform: uppercase; color: #0369a1; margin-bottom: 8px; }
        .home-hero-media-frame { border-radius: 18px; overflow: hidden; border: 1px solid rgba(148,163,184,0.35); background:
            linear-gradient(135deg, rgba(15,23,42,0.10), rgba(255,255,255,0.72)); box-shadow: inset 0 1px 0 rgba(255,255,255,0.55); }
        .home-hero-media { display: block; width: 100%; height: auto; object-fit: cover; background: #ffffff; }
        .home-side-card-title { font-size: 16px; font-weight: 800; color: #0f172a; margin-bottom: 8px; }
        .home-quickstart-list { margin: 0; padding-left: 18px; color: #334155; line-height: 1.6; font-size: 13px; }
        .home-section-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); gap: 18px; margin-bottom: 22px; }
        .home-detail-card { border-radius: 22px; padding: 20px; }
        .home-detail-card-title { font-size: 18px; font-weight: 800; color: #0f172a; margin-bottom: 8px; }
        .home-detail-card-subtitle { color: #0f4c81; font-size: 14px; font-weight: 700; margin-bottom: 10px; }
        .home-detail-list { margin: 0; padding-left: 18px; color: #334155; line-height: 1.65; }
        .home-detail-list li + li { margin-top: 6px; }
        .home-shot-image-wrap { margin-top: 16px; border-radius: 18px; overflow: hidden; border: 1px solid rgba(148,163,184,0.32);
            background: linear-gradient(180deg, #ffffff, #f8fafc); box-shadow: inset 0 1px 0 rgba(255,255,255,0.65); }
        .home-shot-image { display: block; width: 100%; height: auto; object-fit: cover; }
        .home-shot-placeholder { margin-top: 16px; border-radius: 18px; border: 1px dashed #94a3b8; min-height: 160px; background:
            linear-gradient(135deg, rgba(226,232,240,0.55), rgba(248,250,252,0.95)); display: flex; flex-direction: column; align-items: center; justify-content: center;
            text-align: center; padding: 18px; color: #475569; }
        .home-shot-placeholder-title { font-weight: 800; color: #0f172a; margin-bottom: 6px; }
        .home-shot-placeholder-text { max-width: 220px; line-height: 1.55; }
        .ptm-shape-picker { position: relative; width: 42px; min-width: 42px; }
        .ptm-shape-picker-trigger { width: 42px; height: 38px; border: 1px solid #cbd5e1; border-radius: 12px;
            background: linear-gradient(180deg, #ffffff, #eef2f7); color: #0f172a; display: inline-flex; align-items: center; justify-content: center;
            padding: 0; cursor: pointer; box-shadow: inset 0 1px 0 rgba(255,255,255,0.8); }
        .ptm-shape-picker-trigger:hover, .ptm-shape-picker.is-open .ptm-shape-picker-trigger { border-color: #94a3b8; background: linear-gradient(180deg, #f8fafc, #e2e8f0); }
        .ptm-shape-trigger-icon { display: none; align-items: center; justify-content: center; }
        .ptm-shape-trigger-icon.is-active { display: inline-flex; }
        .ptm-shape-picker-menu { position: absolute; top: calc(100% + 6px); right: 0; display: none; flex-direction: column; gap: 6px;
            padding: 8px; border-radius: 14px; border: 1px solid #d7dee8; background: rgba(255,255,255,0.98);
            box-shadow: 0 18px 44px rgba(15,23,42,0.18); z-index: 20; }
        .ptm-shape-picker.is-open .ptm-shape-picker-menu { display: flex; }
        .ptm-shape-picker-option { width: 42px; height: 38px; border: 1px solid #d7dee8; border-radius: 12px;
            background: #f8fafc; color: #0f172a; display: inline-flex; align-items: center; justify-content: center; padding: 0; cursor: pointer; }
        .ptm-shape-picker-option:hover { background: #e2e8f0; border-color: #94a3b8; }
        .ptm-shape-picker-icon { width: 18px; height: 18px; display: inline-block; color: currentColor; }
        @media (max-width: 900px) {
            .home-hero-card { grid-template-columns: 1fr; }
            .home-hero-brand-row { flex-direction: column; align-items: flex-start; }
            .home-brand-logo { width: auto; max-width: 180px; }
            .home-credit-strip { min-height: 0; flex-direction: column; align-items: flex-start; }
            .home-credit-logo-row { flex-wrap: wrap; justify-content: flex-start; }
            .home-credit-logo-combined { width: auto; max-width: 320px; }
        }
        #bookmark_selector a.nav-link[data-value="simple"] { display: none; }
        """
    ),
    NAV_LOCK_SCRIPT,
    EXPORT_DOWNLOAD_SCRIPT,
    INPUT_BUSY_SCRIPT,
    ui.div(
        {"id": "mk-input-busy-overlay", "class": "mk-input-busy-overlay", "aria-live": "polite", "aria-hidden": "true"},
        ui.div(
            {"class": "mk-input-busy-card", "role": "status"},
            ui.div({"class": "mk-input-busy-spinner"}),
            ui.div(
                {"class": "mk-input-busy-copy"},
                ui.div({"class": "mk-input-busy-title"}, "Processing input"),
                ui.div(
                    {"class": "mk-input-busy-text"},
                    "Validating files or preparing annotations, pathway scoring, and lookup indexes. This may take up to one minute.",
                ),
            ),
        ),
    ),
    INLINE_HELP_TOOLTIP_SCRIPT,
    GRADIENT_TABLE_SCRIPT,
    OUTLINE_GRADIENT_TABLE_SCRIPT,
    GRADIENT_APPLY_FEEDBACK,
    SVG_OUTLINE_FONT_BOOTSTRAP_SCRIPT,
    SVG_DOWNLOAD_SCRIPT,
    EXPORT_STUDIO_SCRIPT,
    ui.navset_tab(
        _home_tab(),
        input_tab,
        *[_bookmark_tab(cfg) for cfg in BOOKMARK_CONFIGS],
        ui.nav_panel(
            "Settings",
            ui.div(
                {"style": "display:flex; gap:16px; align-items:flex-start; flex-wrap:wrap;"},
                ui.div(
                    {"style": "flex:1; min-width:320px;"},
                    ui.card(
                    ui.card_header("Global Settings"),
                    ui.div(
                        {"class": "mk-mode-help-row"},
                        ui.input_checkbox(
                            "settings_temporal_mode",
                            ui.TagList(
                                "Multi-Comparison Mode",
                                ui.tags.span(
                                    {"class": "mk-inline-help-wrap"},
                                    ui.tags.span(
                                        {
                                            "class": "mk-inline-help",
                                            "aria-label": "Multi-Comparison Mode help",
                                            "tabindex": "0",
                                            "data-help-tooltip-html": (
                                                "<strong>When on:</strong> nodes and PTMs display all comparison values as segmented shapes for multi-comparison datasets. "
                                                "Comparisons are matched across Protein, PTM and metabolite files by the exact C: column name, then shown left-to-right in the configured Protein comparison order.<br/><br/>"
                                                "<strong>When off:</strong> nodes and PTMs use the single-comparison style."
                                            ),
                                        },
                                        "i",
                                    ),
                                ),
                            ),
                            value=DEFAULT_SETTINGS.get("temporal_mode", False),
                        ),
                    ),
                    ui.div(
                        {"class": "mk-mode-help-row mk-mc-sub-option"},
                        ui.input_checkbox(
                            "settings_mc_ptm_text_outside",
                            ui.TagList(
                                "Multi-Comparison: PTM labels and icons outside",
                                ui.tags.span(
                                    {"class": "mk-inline-help-wrap"},
                                    ui.tags.span(
                                        {
                                            "class": "mk-inline-help",
                                            "aria-label": "PTM labels and icons outside help",
                                            "tabindex": "0",
                                            "data-help-tooltip-html": (
                                                "<strong>When on:</strong> in Multi-Comparison Mode, each PTM's site label sits outside the PTM "
                                                "with its icon to the right of the label. PTMs are placed where the label and icon do not "
                                                "cover more than 10% of other objects; PTMs you moved yourself stay where you put them.<br/><br/>"
                                                "<strong>When off:</strong> PTMs with three or more comparisons show the label and icon inside the PTM.<br/><br/>"
                                                "Available while Multi-Comparison Mode is on. Applies when a pathway is loaded or Run."
                                            ),
                                        },
                                        "i",
                                    ),
                                ),
                            ),
                            value=False,
                        ),
                    ),
                    ui.tags.script("""
                        (function () {
                            const sync = () => {
                                const multi = document.getElementById('settings_temporal_mode');
                                const outside = document.getElementById('settings_mc_ptm_text_outside');
                                if (!multi || !outside) return;
                                outside.disabled = !multi.checked;
                                const row = outside.closest('.mk-mc-sub-option');
                                if (row) row.classList.toggle('is-disabled', !multi.checked);
                            };
                            document.addEventListener('change', (event) => { if (event.target && event.target.id === 'settings_temporal_mode') sync(); });
                            document.addEventListener('DOMContentLoaded', sync);
                            window.setTimeout(sync, 0);
                        })();
                    """),
                    ui.input_numeric(
                        "settings_ptm_max_display",
                        "PTM Max Display",
                        value=DEFAULT_SETTINGS["ptm_max_display"],
                        min=0,
                    ),
                    ui.input_checkbox(
                        "settings_original_wiki_metabolite_shapes", "Use Original Wikipathway Metabolite Node Shapes",
                        value=DEFAULT_SETTINGS["use_original_wiki_metabolite_shapes"],
                    ),
                    ui.input_checkbox(
                        "settings_include_psp_tooltips",
                        "Include PSP annotations as PTM tooltips",
                        value=True,
                    ),
                    ui.input_checkbox(
                        "settings_show_groups",
                        "Show groups (all bookmarks)",
                        value=_bool_default({"mode": "analysis"}, "show_groups"),
                    ),
                    *(
                        [
                            ui.input_checkbox(
                                "settings_debug_mode",
                                "Debug Mode",
                                value=DEFAULT_SETTINGS.get("debug_mode", False),
                            ),
                        ]
                        if DEBUG_UI_ENABLED
                        else []
                    ),
                    ui.tags.hr(),
                    ui.div({"style": "font-weight:700; margin-bottom:6px;"}, "Significance outline"),
                    _color_picker_input(
                        "settings_significance_outline_color",
                        "Significant node outline color",
                        _rgb_tuple_to_hex(DEFAULT_SETTINGS.get("significance_outline_color", (179, 40, 48))),
                        picker_width="48px",
                    ),
                    ui.p("Used for significant proteins, PTMs, and metabolites in Outline Significance layout.",
                         style="font-size:13px; color:#53677d;"),
                    ),
                    ui.card(ui.card_header("Comparison dividers"),
                            comparison_divider_settings(_appearance_preview_document(multi_comparison=True))),
                ),
                ui.div(
                    {"style": "flex:1; min-width:320px;"},
                    ui.card(
                    ui.card_header("Gradient Settings"),
                    ui.div({"style": "font-weight:700; margin-bottom:6px;"}, "Gradient (applies to all bookmarks)"),
                    ui.input_select(
                        "settings_gradient_preset",
                        "Color preset",
                        choices={
                            "main_default": "Main Default (Orange / Blue)",
                            "tan_turquoise": "Tan / Turquoise",
                            "orange_purple": "Orange / Purple",
                            "green_purple": "Green / Purple",
                            "red_blue": "Red / Blue",
                            "pink_blue": "Pink / Blue",
                            "yellow_pink": "Yellow / Pink",
                            "brown_blue": "Brown / Blue",
                            "custom": "Custom",
                        },
                        selected="main_default",
                    ),
                    ui.output_ui("settings_gradient_table"),
                    ui.div(
                        ui.tags.button({"type": "button", "class": "btn btn-outline-primary mk-gradient-add", "data-table-id": "settings_gradient_table_editor", "data-preview-id": "settings_gradient_preview"}, "+ Add row"),
                        ui.span("✓", id="settings_apply_gradient_success", class_="gradient-apply-success", **{"aria-label": "Node gradient applied", "aria-hidden": "true"}),
                        ui.tags.button({"id": "settings_apply_gradient", "type": "button", "class": "btn btn-success"}, "Apply node gradient"),
                        class_="gradient-apply-actions",
                    ),
                    ui.div(
                        {"style": "display:none;"},
                        ui.input_text("settings_gradient_stops_json", "Gradient stops payload", value=json.dumps({"rows": _default_gradient_stops()}, separators=(",", ":")), width="100%"),
                        ui.input_numeric(
                            "settings_max_negative",
                            "Max negative",
                            value=DEFAULT_SETTINGS["max_negative"],
                            step=0.1,
                            width="100%",
                        ),
                        _color_picker_input(
                            "settings_negative_color",
                            "Negative color",
                            _rgb_tuple_to_hex(DEFAULT_SETTINGS["negative_color"]),
                        ),
                        ui.input_numeric(
                            "settings_max_positive",
                            "Max positive",
                            value=DEFAULT_SETTINGS["max_positive"],
                            step=0.1,
                            width="100%",
                        ),
                        _color_picker_input(
                            "settings_positive_color",
                            "Positive color",
                            _rgb_tuple_to_hex(DEFAULT_SETTINGS["positive_color"]),
                        ),
                    ),
                    ui.output_ui("settings_gradient_preview"),
                    label_color_rules_section(),
                    ui.tags.hr(),
                    ui.div({"style": "font-weight:700; margin-bottom:6px;"}, "Outline gradient"),
                    ui.input_checkbox("settings_outline_use_node_gradient", "Use node gradient for outlines", value=True),
                    ui.p("Uncheck to color outline comparison values with their own gradient.", style="font-size:13px; color:#53677d;"),
                    ui.div({"style": "display:none;"},
                        ui.input_text("settings_outline_gradient_stops_json", None, value=json.dumps({"rows": _default_gradient_stops()}, separators=(",", ":"))),
                        ui.input_checkbox("settings_outline_use_node_gradient_saved", None, value=True),
                    ),
                    ui.panel_conditional("!input.settings_outline_use_node_gradient",
                    ui.input_select(
                        "settings_outline_gradient_preset",
                        "Color preset",
                        choices={
                            "main_default": "Main Default (Orange / Blue)",
                            "tan_turquoise": "Tan / Turquoise",
                            "orange_purple": "Orange / Purple",
                            "green_purple": "Green / Purple",
                            "red_blue": "Red / Blue",
                            "pink_blue": "Pink / Blue",
                            "yellow_pink": "Yellow / Pink",
                            "brown_blue": "Brown / Blue",
                            "custom": "Custom",
                        },
                        selected="main_default",
                    ),

                        ui.output_ui("settings_outline_gradient_table"),
                        ui.output_ui("settings_outline_gradient_preview"),
                    ),
                    ui.div(
                        ui.tags.button({"type": "button", "class": "btn btn-outline-primary mk-gradient-add", "data-table-id": "settings_outline_gradient_table_editor", "data-preview-id": "settings_outline_gradient_preview"}, "+ Add row"),
                        ui.span("✓", id="settings_apply_outline_gradient_success", class_="gradient-apply-success", **{"aria-label": "Outline gradient applied", "aria-hidden": "true"}),
                        ui.tags.button({"id": "settings_apply_outline_gradient", "type": "button", "class": "btn btn-success"}, "Apply outline gradient"),
                        class_="gradient-apply-actions",
                    ),
                    ),
                ),
            ),
            value="settings",
        ),
        ui.nav_panel("Help", build_help_page(), value="help"),
        id="bookmark_selector",
        selected="home",
    ),
)


def server(input, output, session):  # type: ignore[override]
    session_workspace = get_session_workspace(session)
    print(f"Session workspace initialized: {session_workspace}")
    try:
        session.on_ended(lambda: cleanup_session_workspace(session))
    except Exception as exc:
        print(f"Warning: failed to register session cleanup hook: {exc}")

    bookmark_state: Dict[str, Dict[str, reactive.Value]] = {}
    for cfg in BOOKMARK_CONFIGS:
        bookmark_state[cfg["key"]] = {
            "json": reactive.Value(None),
            "status": reactive.Value(STATUS_READY),
            "loading": reactive.Value(False),
            "load_feedback": reactive.Value(""),
            "custom_layout": reactive.Value(None),
            "fc_index": reactive.Value(1),
            "export_snapshot": reactive.Value(None),
            "export_pending": reactive.Value(False),
        }

    protein_validation = reactive.Value(
        {"status": "Upload a protein, PTM, or metabolite file to begin.", "errors": [], "valid": False, "comparisons": []}  # type: ignore[var-annotated]
    )
    ptm_validation = reactive.Value(
        {"status": "No PTM file uploaded.", "errors": [], "valid": False}  # type: ignore[var-annotated]
    )
    metabolite_validation = reactive.Value(
        {"status": "No metabolite file uploaded.", "errors": [], "valid": False, "comparisons": []}  # type: ignore[var-annotated]
    )
    nav_lock_status = reactive.Value("User mode: upload and validate files, then press Run to unlock other tabs.")
    validated_protein_dataset = reactive.Value(None)
    validated_ptm_dataset = reactive.Value(None)
    validated_metabolite_dataset = reactive.Value(None)
    protein_dataset = reactive.Value(None)
    ptm_dataset = reactive.Value(None)
    metabolite_dataset = reactive.Value(None)
    protein_preview_dataset = reactive.Value(None)
    ptm_preview_dataset = reactive.Value(None)
    metabolite_preview_dataset = reactive.Value(None)
    global_catalog_info = reactive.Value(dict(GLOBAL_CATALOG_INFO))
    session_workspace_path = str(session_workspace)
    protein_dataset_path = reactive.Value(None)
    ptm_dataset_path = reactive.Value(None)
    metabolite_dataset_path = reactive.Value(None)
    protein_upload_size_bytes = reactive.Value(0)
    ptm_upload_size_bytes = reactive.Value(0)
    metabolite_upload_size_bytes = reactive.Value(0)
    ptm_input_states = {
        'ptm': {'validation': ptm_validation, 'validated': validated_ptm_dataset,
                'preview': ptm_preview_dataset, 'size': ptm_upload_size_bytes, 'path': ptm_dataset_path},
        **{role: {'validation': reactive.Value({'valid': False, 'errors': [], 'status': 'Optional PTM file.'}),
                  'validated': reactive.Value(None), 'preview': reactive.Value(None),
                  'size': reactive.Value(0), 'path': reactive.Value(None)} for role in PTM_INPUT_SLOTS if role != 'ptm'},
    }
    processed_ptm_datasets = reactive.Value(())
    unmeasured_proteins = reactive.Value(None)

    def _pathway_proteins():
        # The viewers' protein table. With a protein file, unmeasured_proteins holds
        # rows for PTM proteins the file does not list (pathway scores never see them).
        measured = protein_dataset.get()
        if measured:
            return merge_protein_tables(measured, unmeasured_proteins.get())
        return unmeasured_proteins.get()

    def _metabolite_only_run():
        return bool(metabolite_dataset.get()) and not (protein_dataset.get() or processed_ptm_datasets.get())

    def _has_validated_nonprotein_input():
        return bool(metabolite_validation.get().get("valid")) or any(
            state["validation"].get().get("valid") for state in ptm_input_states.values()
        )

    def _current_ptm_datasets():
        with reactive.isolate():
            return list(processed_ptm_datasets.get())

    def _ptm_input_has_errors():
        return any(_validation_has_explicit_error(state['validation'].get()) for state in ptm_input_states.values())
    psp_cache: Dict[str, Any] = {}
    kegg_cache: Dict[str, Dict[str, str]] = {}
    protein_kegg_warning = reactive.Value("")
    species_filter_warning = reactive.Value("")
    ks_index = reactive.Value(_empty_ks_index())
    pathway_score_cache = reactive.Value({
        'status': 'Submit validated inputs to calculate enrichment.',
        'state': 'unavailable', 'fc_columns': [], 'results_by_fc': {}, 'download_rows_by_fc': {},
    })
    enrichment_session = EnrichmentSession()
    session.on_ended(enrichment_session.close)
    analysis_runtime = reactive.Value({
        "processing": None, "enrichment": None, "enrichment_state": "not run"
    })
    analysis_run_id = reactive.Value(0)
    processing_started_at = reactive.Value(None)
    enrichment_started_at = reactive.Value(None)

    @reactive.extended_task
    async def _enrichment_job(ticket):
        try:
            return ticket, await enrichment_session.compute(ticket), None
        except asyncio.CancelledError:
            raise
        except Exception as exc:
            return ticket, None, str(exc)

    @reactive.Effect
    def _publish_enrichment():
        ticket, result, error = _enrichment_job.result()
        if ticket.generation != enrichment_session.generation or ticket.cancelled.is_set():
            return
        if error:
            enrichment_session.invalidate()
            pathway_score_cache.set({"status": "ssGSEA3.0 enrichment failed: " + error, "state": "failed", "fc_columns": ticket.payload['comparisons'], "results_by_fc": {}, "download_rows_by_fc": {}})
        elif enrichment_session.commit(ticket, result):
            pathway_score_cache.set(cache_payload(ticket, result))
        # Timing is diagnostic state, not a trigger to republish enrichment.
        with reactive.isolate():
            runtime = dict(analysis_runtime.get() or {})
            started_at = enrichment_started_at.get()
        if started_at is not None:
            runtime["enrichment"] = max(0.0, time.monotonic() - started_at)
        runtime["enrichment_state"] = "failed" if error else "complete"
        analysis_runtime.set(runtime)

    pipeline_ready = reactive.Value(False)
    legend_run_context = reactive.Value({})
    pipeline_running = reactive.Value(False)
    run_guard_message = reactive.Value("")
    last_accepted_run_monotonic = reactive.Value(None)
    run_attempt_times_monotonic = reactive.Value([])
    cst_session_state_paths: Dict[str, str] = {}

    def _safe_session_id() -> str:
        raw_id = str(getattr(session, "id", "") or getattr(session, "_session_id", "") or "").strip()
        if not raw_id:
            return "unknown"
        return hashlib.sha256(raw_id.encode("utf-8")).hexdigest()[:12]

    def _current_session_workspace() -> Path:
        nonlocal session_workspace_path
        raw = str(session_workspace_path or "").strip()
        if raw:
            return Path(raw)
        workspace = get_session_workspace(session)
        session_workspace_path = str(workspace)
        return workspace

    def _get_cst_session_state_path(pathway_id: Any) -> Optional[Path]:
        key = str(pathway_id or "").strip().lower()
        if not key:
            return None
        raw = str(cst_session_state_paths.get(key) or "").strip()
        return Path(raw) if raw else None

    def _set_cst_session_state_path(pathway_id: Any, path: Path) -> None:
        key = str(pathway_id or "").strip().lower()
        if not key:
            return
        cst_session_state_paths[key] = str(path)

    def _resolve_cst_catalog_entry(pathway_id: Any) -> Optional[Dict[str, Any]]:
        key = str(pathway_id or "").strip().lower()
        if not key:
            return None
        try:
            for row in get_cst_pathway_catalog(Path(BASE_DIR)):
                row_id = str(row.get("id") or "").strip().lower()
                if row_id == key:
                    return dict(row)
        except Exception as exc:
            print(f"Warning: failed to resolve CST pathway catalog entry: {exc}")
        return None

    def _safe_source_label(path_or_name: Any) -> str:
        raw = str(path_or_name or "").strip()
        if not raw:
            return ""
        return Path(raw).name

    def _upload_file_size_bytes(path: str) -> int:
        try:
            return int(Path(path).stat().st_size)
        except OSError:
            return 0

    def _cleanup_upload_temp_file(path: str, reason: str) -> None:
        delete_session_upload(session, path, reason=reason)

    def _write_session_preview_json(payload: Dict[str, Any]) -> None:
        try:
            preview_path = safe_session_path(session, SESSION_PREVIEW_FILENAME)
            with open(preview_path, "w", encoding="utf-8") as preview_fh:
                json.dump(payload, preview_fh, indent=2)
        except OSError as write_err:
            print(f"Warning: could not write session preview JSON: {write_err}")

    def _clear_pathway_scores(status: str = "Submit validated inputs to calculate enrichment.") -> None:
        enrichment_session.invalidate()
        _enrichment_job.cancel()
        pathway_score_cache.set({"status": status, "state": "unavailable", "fc_columns": [], "results_by_fc": {}, "download_rows_by_fc": {}})

    def _mark_pathway_scores_pending(status: str = "Submit validated inputs to calculate enrichment.") -> None:
        _clear_pathway_scores(status)

    def _status_has_blocking_error(status: Any) -> bool:
        text = str(status or "").strip().lower()
        if not text:
            return False
        return any(token in text for token in ("failed", "missing", "could not", "error"))

    def _validation_has_explicit_error(state: Optional[Dict[str, Any]]) -> bool:
        payload = dict(state or {})
        if payload.get("errors"):
            return True
        return _status_has_blocking_error(payload.get("status"))

    def _validation_has_blocking_error(state: Optional[Dict[str, Any]], optional: bool = False) -> bool:
        payload = dict(state or {})
        if _validation_has_explicit_error(payload):
            return True
        if optional and not payload.get("valid"):
            return False
        return not bool(payload.get("valid"))

    def _current_run_upload_sizes() -> List[Tuple[str, int]]:
        sizes: List[Tuple[str, int]] = []
        protein_size = int(protein_upload_size_bytes.get() or 0)
        ptm_size = int(ptm_upload_size_bytes.get() or 0)
        metabolite_size = int(metabolite_upload_size_bytes.get() or 0)
        if protein_size > 0:
            sizes.append(("protein", protein_size))
        if ptm_size > 0:
            sizes.append(("ptm", ptm_size))
        if metabolite_size > 0:
            sizes.append(("metabolite", metabolite_size))
        sizes.extend((role, int(state['size'].get() or 0)) for role, state in ptm_input_states.items()
                     if role != 'ptm' and int(state['size'].get() or 0) > 0)
        return sizes

    def _clear_live_user_datasets(score_status: str = "Validation complete. Click Run to process datasets.") -> None:
        legend_run_context.set({})
        processed_ptm_datasets.set(())
        unmeasured_proteins.set(None)
        protein_dataset.set(None)
        ptm_dataset.set(None)
        metabolite_dataset.set(None)
        protein_kegg_warning.set("")
        species_filter_warning.set("")
        _reset_global_catalog_from_default()
        _write_debug_dump("user_protein_dataset_debug.txt", {"info": "Processed dataset not generated yet"})
        _write_debug_dump("user_ptm_dataset_debug.txt", {"info": "Processed dataset not generated yet"})
        _update_ks_index(reset=True)
        _clear_pathway_scores(score_status)

    def _invalidate_user_run(score_status: str = "Validation complete. Click Run to process datasets.") -> None:
        pipeline_ready.set(False)
        pipeline_running.set(False)
        run_guard_message.set("")
        _clear_live_user_datasets(score_status)

    def _dataset_to_df(dataset: Optional[Dict[str, Any]]) -> pd.DataFrame:
        if not dataset:
            return pd.DataFrame()
        headers = list(dataset.get("headers") or [])
        rows = list(dataset.get("rows") or [])
        if not headers:
            return pd.DataFrame()
        if not rows:
            return pd.DataFrame(columns=headers)
        normalized_rows: List[List[str]] = []
        width = len(headers)
        for row in rows:
            vals = list(row)
            if len(vals) < width:
                vals.extend([""] * (width - len(vals)))
            elif len(vals) > width:
                vals = vals[:width]
            normalized_rows.append(vals)
        return pd.DataFrame(normalized_rows, columns=headers, dtype=str)




    def _coerce_numeric_series(series: pd.Series) -> pd.Series:
        return pd.to_numeric(series.astype(str).str.strip(), errors="coerce")


    def _pathway_uniprots(pathway: Dict[str, Any], index_nodes: Dict[str, Dict[str, Any]], gene_to_uniprot: Dict[str, List[str]]) -> set[str]:
        pathway_uniprots: set[str] = set()
        modules = list(pathway.get("modules", []))
        if modules:
            prebuilt_uniprots = list(pathway.get("resolved_uniprots") or [])
            prebuilt_gene_symbols = list(pathway.get("gene_symbols") or [])
            if prebuilt_uniprots or prebuilt_gene_symbols:
                for uni in prebuilt_uniprots:
                    normalized = normalize_uniprot(uni)
                    if normalized:
                        pathway_uniprots.add(normalized)
                for gene_symbol in prebuilt_gene_symbols:
                    for uni in gene_to_uniprot.get(str(gene_symbol or "").strip().upper(), []):
                        normalized = normalize_uniprot(uni)
                        if normalized:
                            pathway_uniprots.add(normalized)
                return pathway_uniprots
            for module in modules:
                if not isinstance(module, dict):
                    continue
                raw_ids = list(module.get("uniprot_ids") or [])
                if raw_ids:
                    for uni in raw_ids:
                        normalized = normalize_uniprot(uni)
                        if normalized:
                            pathway_uniprots.add(normalized)
                for gene_symbol in list(module.get("gene_symbols") or []):
                    for uni in gene_to_uniprot.get(str(gene_symbol or "").strip().upper(), []):
                        normalized = normalize_uniprot(uni)
                        if normalized:
                            pathway_uniprots.add(normalized)
            return pathway_uniprots
        for node_id in list(pathway.get("nodes", [])):
            node_obj = index_nodes.get(str(node_id), {})
            for uni in candidate_uniprots_for_node(node_obj, gene_to_uniprot):
                normalized = normalize_uniprot(uni)
                if normalized:
                    pathway_uniprots.add(normalized)
        return pathway_uniprots

    def _cst_pathway_id_from_name(name: str) -> str:
        return "cst_" + re.sub(r"[^a-z0-9]+", "_", str(name or "").strip().lower()).strip("_")



    def _resolve_kegg_index_file_for_species(species_code: str) -> str:
        code = (species_code or "").strip().lower()
        if not code:
            return ""
        candidates = [
            os.path.join(INDEX_FILES_DIR, f"kegg_index_{code}.json"),
            os.path.join(INDEX_FILES_DIR, f"{code}_kegg_index.json"),
            os.path.join(INDEX_FILES_DIR, f"kegg_index_{code}_v1.json"),
        ]
        for path in candidates:
            if os.path.exists(path):
                return path
        # Final fallback: if there is only one KEGG index file, use it.
        try:
            all_index_files = [
                os.path.join(INDEX_FILES_DIR, name)
                for name in os.listdir(INDEX_FILES_DIR)
                if name.lower().startswith("kegg_index_") and name.lower().endswith(".json")
            ]
            if len(all_index_files) == 1:
                return all_index_files[0]
        except Exception:
            pass
        return ""

    def _resolve_wikipathways_index_file_for_species(species_code: str) -> str:
        code = (species_code or "").strip().lower()
        if not code:
            return ""
        candidates = [
            os.path.join(INDEX_FILES_DIR, f"wikipathways_index_{code}.json"),
            os.path.join(INDEX_FILES_DIR, f"{code}_wikipathways_index.json"),
            os.path.join(INDEX_FILES_DIR, f"wikipathways_index_{code}_v1.json"),
        ]
        for path in candidates:
            if os.path.exists(path):
                return path
        # Final fallback: if there is only one WikiPathways index file, use it.
        try:
            all_index_files = [
                os.path.join(INDEX_FILES_DIR, name)
                for name in os.listdir(INDEX_FILES_DIR)
                if name.lower().startswith("wikipathways_index_") and name.lower().endswith(".json")
            ]
            if len(all_index_files) == 1:
                return all_index_files[0]
        except Exception:
            pass
        return ""

    def _resolve_cst_index_file_for_species(species_code: str) -> str:
        code = (species_code or "").strip().lower()
        candidates: List[str] = []
        if code:
            candidates.extend([
                os.path.join(INDEX_FILES_DIR, f"cst_index_{code}.json"),
                os.path.join(INDEX_FILES_DIR, f"{code}_cst_index.json"),
            ])
        candidates.append(os.path.join(INDEX_FILES_DIR, "cst_index.json"))
        for path in candidates:
            if os.path.exists(path):
                return path
        try:
            all_index_files = [
                os.path.join(INDEX_FILES_DIR, name)
                for name in os.listdir(INDEX_FILES_DIR)
                if name.lower().startswith("cst_index_") and name.lower().endswith(".json")
            ]
            if len(all_index_files) == 1:
                return all_index_files[0]
        except Exception:
            pass
        return ""


    def _resolve_gene_to_uniprot_file_for_species(species_code: str) -> str:
        code = (species_code or "").strip().lower()
        if not code:
            return ""
        candidates = [
            os.path.join(ANNOTATION_FILES_DIR, f"{code}_id_mapping_table.txt"),
            os.path.join(ANNOTATION_FILES_DIR, f"{code}_mapping_table.txt"),
        ]
        for path in candidates:
            if os.path.exists(path):
                return path
        return ""

    def _refresh_pathway_scores(selected_fc=None, *, species_selection=None) -> None:
        # Invoked only by input submission, never by table/viewer
        # selection. Snapshot reactive data before starting a background task.
        with reactive.isolate():
            if _metabolite_only_run():
                _clear_pathway_scores("Pathway enrichment requires protein or PTM measurements.")
                runtime = dict(analysis_runtime.get() or {})
                runtime.update(enrichment=None, enrichment_state="not run")
                analysis_runtime.set(runtime)
                return
            protein_data = protein_dataset.get()
            ptm_data = _current_ptm_datasets()
            _, species_info = _resolve_species(species_selection if species_selection is not None else input_species_selection())
        try:
            ticket = enrichment_session.begin(protein_data, ptm_data, species_info['code'])
            if ticket is None:
                return
            _enrichment_job.cancel()
            enrichment_started_at.set(time.monotonic())
            runtime = dict(analysis_runtime.get() or {})
            runtime.update(enrichment=None, enrichment_state="running")
            analysis_runtime.set(runtime)
            pathway_score_cache.set({"status": "Calculating ssGSEA3.0 enrichment for all comparisons...", "state": "running", "fc_columns": ticket.payload['comparisons'], "results_by_fc": {}, "download_rows_by_fc": {}})
            _enrichment_job.invoke(ticket)
        except Exception as exc:
            runtime = dict(analysis_runtime.get() or {})
            runtime.update(enrichment=None, enrichment_state="failed to start")
            analysis_runtime.set(runtime)
            _clear_pathway_scores("Enrichment could not start: " + str(exc))

    def _active_bookmark() -> str:
        active = _get_input_value(input, "bookmark_selector")
        if active in {cfg["key"] for cfg in BOOKMARK_CONFIGS}:
            return active
        return BOOKMARK_CONFIGS[0]["key"]

    def _finalize_custom_export(prefix: str, snapshot: Dict[str, Any]) -> None:
        if prefix not in bookmark_state:
            return
        state = bookmark_state[prefix]
        try:
            export_payload = _build_custom_layout_export(snapshot)
            export_json = json.dumps(export_payload, indent=2, ensure_ascii=True)
            _send_custom_message(
                session,
                "download_payload",
                {
                    "filename": f"{prefix}_custom_pathway.json",
                    "content": export_json,
                    "button_id": _prefixed_id(prefix, "export_custom_pathway"),
                    "spinner_id": _prefixed_id(prefix, "export_custom_pathway_spinner"),
                },
            )
        except Exception as exc:
            state["status"].set("Failed to export custom pathway.")
            print(f"_finalize_custom_export error: {exc}")
            _send_custom_message(
                session,
                "export_failed",
                {
                    "button_id": _prefixed_id(prefix, "export_custom_pathway"),
                    "spinner_id": _prefixed_id(prefix, "export_custom_pathway_spinner"),
                },
            )
        finally:
            state["export_pending"].set(False)

    def _detect_delimiter(path: str) -> str:
        ext = os.path.splitext(path)[1].lower()
        return "," if ext == ".csv" else "\t"

    def _load_dataset(path: str) -> Dict[str, Any]:
        delimiter = _detect_delimiter(path)
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                raw_lines = fh.read().splitlines()
            reader = csv.reader(raw_lines, delimiter=delimiter)
            parsed = list(reader)
            if not parsed:
                return {"error": "No rows parsed from file."}
            headers = []
            for idx, h in enumerate(parsed[0]):
                cleaned = h or ""
                if idx == 0:
                    cleaned = cleaned.lstrip("\ufeff")
                headers.append(cleaned.strip())
            rows = parsed[1:]
            return {"headers": headers, "rows": rows}
        except Exception as exc:
            print(f"Warning: dataset preview load failed: {exc}")
            return {"error": "File could not be parsed as tabular text."}

    def _validate_metabolite_file(path: str, required_comparisons: Sequence[str]) -> Namespace:
        errors: List[str] = []
        dataset = _load_dataset(path)
        if dataset.get("error"):
            errors.append(str(dataset.get("error")))
            return Namespace(valid=False, errors=errors, summary={"rows": 0, "comparisons": 0, "tooltips": 0}, comparisons=[])
        headers = [str(h or "").strip() for h in list(dataset.get("headers") or [])]
        rows = list(dataset.get("rows") or [])
        if not headers:
            errors.append("No headers found in metabolite file.")
            return Namespace(valid=False, errors=errors, summary={"rows": 0, "comparisons": 0, "tooltips": 0}, comparisons=[])
        fc_columns = [h for h in headers if str(h).startswith("C:")]
        tooltip_columns = [h for h in headers if str(h).startswith("T:")]
        if not fc_columns:
            errors.append("Metabolite file requires at least one comparison column beginning with 'C:'.")
        numeric_columns = [
            (idx, header) for idx, header in enumerate(headers)
            if header.startswith(("C:", "O:"))
        ]
        for row_idx, row in enumerate(rows, start=2):
            for col_idx, header in numeric_columns:
                cell = str(row[col_idx] or "").strip() if col_idx < len(row) else ""
                if not cell or cell.lower() in {"na", "nan"}:
                    continue
                if not is_finite_measurement_value(cell):
                    errors.append(
                        f"Row {row_idx}, Column {col_idx + 1} ({header}) must be a finite number, NA, or NaN. Found '{cell}'."
                    )
        expected = [str(c or "").strip() for c in list(required_comparisons or []) if str(c or "").strip()]
        if expected:
            missing = [col for col in expected if col not in fc_columns]
            extra = [col for col in fc_columns if col not in expected]
            if missing:
                errors.append("Missing comparison columns from the alignment: " + ", ".join(missing) + ".")
            if extra:
                errors.append("Metabolite comparison columns must match the alignment. Unexpected columns: " + ", ".join(extra) + ".")
        summary = {
            "rows": len(rows),
            "comparisons": len(fc_columns),
            "tooltips": len(tooltip_columns),
        }
        return Namespace(valid=not errors, errors=errors, summary=summary, comparisons=fc_columns)

    def _get_input_preview_content(
        dataset: Optional[Dict[str, Any]],
        fallback_headers: List[str],
    ) -> Tuple[List[str], List[str]]:
        preview_char_limit = 20
        headers: List[str] = []
        row_values: List[str] = []
        if dataset and not dataset.get("error"):
            raw_headers = dataset.get("headers") or []
            raw_rows = dataset.get("rows") or []
            first_data_row = raw_rows[0] if raw_rows else []
            width = max(len(raw_headers), len(first_data_row))
            for idx in range(width):
                header = str(raw_headers[idx]).strip() if idx < len(raw_headers) else ""
                value = str(first_data_row[idx]).strip() if idx < len(first_data_row) else ""
                if header or value:
                    headers.append(header or f"Column {idx + 1}")
                    row_values.append(value[:preview_char_limit])
        if not headers:
            headers = list(fallback_headers)
            row_values = [""] * len(headers)
        return headers, row_values

    def _get_input_preview_widths(*table_contents: Tuple[List[str], List[str]]) -> List[str]:
        max_columns = max((len(headers) for headers, _ in table_contents), default=0)
        widths: List[str] = []
        for idx in range(max_columns):
            placeholder_only = True
            max_chars = 10
            for headers, row_values in table_contents:
                if idx < len(headers):
                    header_text = str(headers[idx]).strip()
                    max_chars = max(max_chars, len(header_text))
                    if header_text != "...":
                        placeholder_only = False
                if idx < len(row_values):
                    cell_text = str(row_values[idx]).strip()
                    max_chars = max(max_chars, len(cell_text))
                    if cell_text:
                        placeholder_only = False
            if placeholder_only:
                widths.append("5ch")
            else:
                widths.append(f"{min(max(max_chars + 2, 10), 24)}ch")
        return widths

    def _extract_problem_column_indexes(headers: List[str], errors: List[str]) -> List[int]:
        if not headers or not errors:
            return []
        problem_indexes: set[int] = set()
        header_map = {str(h).strip(): idx for idx, h in enumerate(headers)}
        for err in errors:
            text = str(err or "").strip()
            if not text:
                continue
            col_match = re.search(r"\bcolumn\s+(\d+)\b", text, flags=re.IGNORECASE)
            if col_match:
                idx = int(col_match.group(1)) - 1
                if 0 <= idx < len(headers):
                    problem_indexes.add(idx)
            invalid_header_match = re.search(r"Invalid header in column\s+(\d+)", text, flags=re.IGNORECASE)
            if invalid_header_match:
                idx = int(invalid_header_match.group(1)) - 1
                if 0 <= idx < len(headers):
                    problem_indexes.add(idx)
            outline_match = re.search(r"Outline header '([^']+)'", text)
            if outline_match:
                header_name = outline_match.group(1).strip()
                idx = header_map.get(header_name)
                if idx is not None:
                    problem_indexes.add(idx)
            missing_match = re.search(r"Missing comparison columns from the alignment:\s*(.+)\.", text)
            if missing_match:
                for part in missing_match.group(1).split(","):
                    idx = header_map.get(part.strip())
                    if idx is not None:
                        problem_indexes.add(idx)
        return sorted(problem_indexes)

    def _build_input_preview_table(
        headers: List[str],
        row_values: List[str],
        column_widths: List[str],
        error_columns: Optional[List[int]] = None,
        fixed_width: Optional[str] = None,
    ) -> Any:
        error_set = set(error_columns or [])
        wrap_style = ""
        table_style = ""
        if fixed_width:
            wrap_style = f"display:block; width:{fixed_width}; max-width:none;"
            table_style = "width:100%;"
        colgroup = ui.tags.colgroup(
            *[
                ui.tags.col(style=f"width:{column_widths[idx]}; min-width:{column_widths[idx]};")
                for idx in range(len(headers))
            ]
        )
        return ui.div(
            {"class": "input-preview-wrap", "style": wrap_style} if wrap_style else {"class": "input-preview-wrap"},
            ui.tags.table(
                {"class": "table table-sm input-preview-table", "style": table_style} if table_style else {"class": "table table-sm input-preview-table"},
                colgroup,
                ui.tags.thead(
                    ui.tags.tr(
                        *[
                            ui.tags.th({"class": "input-preview-header-error"} if idx in error_set else {}, h)
                            for idx, h in enumerate(headers)
                        ]
                    )
                ),
                ui.tags.tbody(ui.tags.tr(*[ui.tags.td(v) for v in row_values])),
            ),
        )

    def _build_input_preview_guide() -> Any:
        return ui.div(
            {"class": "input-preview-guide-card"},
            ui.div(
                {"class": "input-preview-guide-layout"},
                ui.div(
                    {"class": "input-preview-guide-body"},
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div(
                            {"class": "input-preview-guide-pill-title"},
                            "UniProt ID",
                            ui.tags.span({"class": "input-preview-guide-required"}, "*"),
                        ),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Choose the column containing the protein identifier. It can appear anywhere in the file; review the suggested mapping before continuing.",
                        ),
                    ),
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div(
                            {"class": "input-preview-guide-pill-title"},
                            "Gene Symbol",
                            ui.tags.span({"class": "input-preview-guide-required"}, "*"),
                        ),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Choose the gene symbol or display-label column in the Protein file. It can appear anywhere in the file.",
                        ),
                    ),
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div(
                            {"class": "input-preview-guide-pill-title"},
                            "PTM Site",
                            ui.tags.span({"class": "input-preview-guide-required"}, "*"),
                        ),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Choose the modified residue position column in each PTM file. It can appear anywhere in the file.",
                        ),
                    ),
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div(
                            {"class": "input-preview-guide-pill-title"},
                            "Comparisons",
                            ui.tags.span({"class": "input-preview-guide-required"}, "*"),
                        ),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Choose measurement columns, then match each one to a protein comparison. Comparison headers do not need a special prefix in the Input tab.",
                        ),
                    ),
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div(
                            {"class": "input-preview-guide-pill-title"},
                            "HMDB ID",
                            ui.tags.span({"class": "input-preview-guide-required"}, "*"),
                        ),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Choose the HMDB identifier column in the metabolite file. It can appear anywhere in the file.",
                        ),
                    ),
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div({"class": "input-preview-guide-pill-title"}, "Tooltip"),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Optional columns with notes or other details to retain in the tooltip. Select them in the Input mapping.",
                        ),
                    ),
                    ui.div(
                        {"class": "input-preview-guide-pill"},
                        ui.div({"class": "input-preview-guide-pill-title"}, "Dual-Comparison"),
                        ui.div(
                            {"class": "input-preview-guide-pill-text"},
                            "Optional quantitative columns used for outline values. Select and align them in the Input mapping.",
                        ),
                    ),
                ),
            ),
        )

    def _write_debug_dump(filename: str, payload: Dict[str, Any]) -> None:
        if not DEBUG_FILE_OUTPUT_ENABLED:
            return
        try:
            debug_path = safe_session_path(session, f"debug/{Path(filename).name}")
            with open(debug_path, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, indent=2)
        except Exception as exc:
            print(f"Failed to write debug dump {filename}: {exc}")

    def _sync_catalog_into_open_payloads(catalog_info: Dict[str, Any]) -> None:
        for state in bookmark_state.values():
            current = state["json"].get()
            if not current:
                continue
            updated = dict(current)
            updated["_global_protein_catalog"] = dict(catalog_info)
            updated["_persist_token"] = time.time()
            state["json"].set(updated)

    def _reset_global_catalog_from_default() -> None:
        info = dict(GLOBAL_CATALOG_INFO)
        global_catalog_info.set(info)
        _sync_catalog_into_open_payloads(info)

    def _global_catalog_build_inputs(
        species_selection: Optional[str] = None,
    ) -> Optional[Tuple[Dict[str, Any], Dict[str, Any]]]:
        data_override = collect_data_override()
        if not data_override:
            return None
        resolved_species_selection = (
            species_selection
            if species_selection is not None
            else input_species_selection()
        )
        species_choice, species_info = _resolve_species(resolved_species_selection)
        protein_cfg = data_override.get("protein", {}) if isinstance(data_override, dict) else {}
        settings_override = {
            "species": species_choice,
            "species_code": species_info.get("code", ""),
            "prot_uniprot_column": protein_cfg.get("uniprot_column", "Uniprot_ID"),
            "gene_name_column": protein_cfg.get("gene_column", "Gene Symbol"),
            "main_columns": protein_cfg.get("main_columns", []),
            "outline_columns": protein_cfg.get("outline_columns", []),
            "protein_tooltip_columns": protein_cfg.get("tooltip_columns", []),
            "hsa_id_column": protein_cfg.get("kegg_column", protein_cfg.get("uniprot_column", "Uniprot_ID")),
        }
        return data_override, settings_override

    def _apply_global_catalog_payload(payload: Dict[str, Any]) -> None:
        info = {
            "path": "",
            "metadata": payload.get("metadata", {}),
            "protein_catalog": payload.get("protein_catalog", {}),
            "scope": "session",
        }
        global_catalog_info.set(dict(info))
        _sync_catalog_into_open_payloads(dict(info))

    async def _refresh_global_catalog_from_current_async(
        species_selection: Optional[str] = None,
    ) -> None:
        build_inputs = _global_catalog_build_inputs(species_selection=species_selection)
        if build_inputs is None:
            _reset_global_catalog_from_default()
            return
        data_override, settings_override = build_inputs
        try:
            payload = await asyncio.to_thread(
                build_global_protein_catalog,
                data_override=data_override,
                settings_override=settings_override,
            )
        except Exception as exc:
            print(f"Warning: failed to refresh global protein catalog: {exc}")
            return
        _apply_global_catalog_payload(payload)

    def _current_global_catalog_info() -> Dict[str, Any]:
        try:
            with reactive.isolate():
                info = global_catalog_info.get()
        except RuntimeError:
            info = None
        info_dict = dict(info or GLOBAL_CATALOG_INFO)
        if info_dict.get("protein_catalog"):
            return info_dict
        path = info_dict.get("path")
        if path and os.path.exists(path):
            try:
                with open(path, "r", encoding="utf-8") as fh:
                    payload = json.load(fh)
                protein_catalog = payload.get("protein_catalog")
                if isinstance(protein_catalog, dict):
                    info_dict["protein_catalog"] = protein_catalog
            except Exception as exc:
                print(f"Warning: failed to load global protein catalog from {path}: {exc}")
        return info_dict

    def _session_protein_catalog() -> Dict[str, Any]:
        """This session's full protein catalog (the default one is read from disk once)."""
        try:
            with reactive.isolate():
                info = dict(global_catalog_info.get() or GLOBAL_CATALOG_INFO)
        except RuntimeError:
            info = dict(GLOBAL_CATALOG_INFO)
        catalog = info.get("protein_catalog")
        if isinstance(catalog, dict) and catalog:
            return catalog
        return _default_catalog_from_disk(info.get("path") or "")

    async def _protein_catalog_route(request):
        """Pathway pages carry only their own proteins; the viewer's search box and
        add-protein action fetch the rest of this session's catalog here."""
        params = request.query_params
        try:
            limit = max(1, min(int(params.get("limit") or 40), _CATALOG_ROUTE_MAX_ITEMS))
        except ValueError:
            limit = 40
        if params.get("op") == "search":
            return JSONResponse(_catalog_search(_session_protein_catalog(), params.get("q") or "", limit))
        if params.get("op") == "records":
            ids = [token.strip() for token in (params.get("ids") or "").split(",") if token.strip()]
            catalog = _session_protein_catalog()
            records = {uid: catalog[uid] for uid in ids[:_CATALOG_ROUTE_MAX_ITEMS] if uid in catalog}
            return JSONResponse({"records": records})
        if params.get("op") in ("cst_search", "cst_entry"):
            state = bookmark_state.get(str(params.get("prefix") or ""))
            try:
                with reactive.isolate():
                    current = state["json"].get() if state else None
            except RuntimeError:
                current = None
            cst_info = (current or {}).get("_cst_payload") or {}
            if params.get("op") == "cst_search":
                return JSONResponse(cst_catalog_search(cst_info, params.get("q") or "", limit))
            return JSONResponse(cst_catalog_entry(cst_info, params.get("token") or ""))
        return JSONResponse({"error": "Unknown request."}, status_code=400)

    protein_catalog_url = session.dynamic_route("mk_protein_catalog", _protein_catalog_route)

    @reactive.Effect
    @reactive.event(input.export_snapshot)
    def _handle_export_snapshot():
        payload = _get_input_value(input, "export_snapshot") or {}
        prefix = str(payload.get("prefix") or "")
        snapshot = payload.get("payload")
        if not prefix or prefix not in bookmark_state:
            return
        state = bookmark_state[prefix]
        if not state.get("export_pending") or not state["export_pending"].get():
            return
        if not isinstance(snapshot, dict):
            state["status"].set("Export snapshot was invalid.")
            _send_custom_message(
                session,
                "export_failed",
                {
                    "button_id": _prefixed_id(prefix, "export_custom_pathway"),
                    "spinner_id": _prefixed_id(prefix, "export_custom_pathway_spinner"),
                },
            )
            state["export_pending"].set(False)
            return
        state["export_snapshot"].set(snapshot)
        _finalize_custom_export(prefix, snapshot)

    @reactive.Effect
    @reactive.event(input.viewer_tab_snapshot)
    def _persist_viewer_tab_snapshot():
        message = _get_input_value(input, "viewer_tab_snapshot") or {}
        prefix = str(message.get("prefix") or "")
        snapshot = message.get("payload")
        if prefix not in bookmark_state or not isinstance(snapshot, dict):
            return
        state = bookmark_state[prefix]
        current = state["json"].get()
        if not isinstance(current, dict):
            return
        current_token = str(current.get("_persist_token") or "")
        incoming_token = str(message.get("persist_token") or "")
        if current_token != incoming_token:
            return
        # A tab switch only checkpoints the live editor. Mutate the stored
        # payload without invalidating the reactive viewer output; calling
        # state["json"].set here tears down and rebuilds the SVG on return.
        if str(message.get("viewer_kind") or "").strip().lower() == "cst":
            cst_payload = current.get("_cst_payload")
            if not isinstance(cst_payload, dict):
                return
            cst_payload["initial_editable_nodes"] = copy.deepcopy(snapshot.get("editableNodes", []))
            cst_payload["initial_editable_edges"] = copy.deepcopy(snapshot.get("editableEdges", []))
            cst_payload["initial_groups"] = copy.deepcopy(snapshot.get("groups", []))
            cst_payload["initial_auto_ptm_placements"] = copy.deepcopy(snapshot.get("autoPtmPlacements"))
            cst_payload["disable_pdf_reader"] = bool(snapshot.get("disablePdfReader"))
            return
        for key in ("general_data", "protbox_data", "protein_data", "groups", "arrows", "compound_data", "text_data"):
            if key in snapshot:
                current[key] = copy.deepcopy(snapshot[key])

    @reactive.Effect
    @reactive.event(input.viewer_appearance_changed)
    def _persist_viewer_appearance():
        message = _get_input_value(input, "viewer_appearance_changed") or {}
        prefix = str(message.get("prefix") or "")
        if prefix not in bookmark_state:
            return
        appearance = _sanitize_appearance_settings(message.get("appearance"))
        state = bookmark_state[prefix]
        current = state["json"].get()
        if not isinstance(current, dict) or not appearance:
            return
        # Appearance is already applied directly to the mounted SVG by the
        # browser API. Persist it into the existing payload without setting
        # state["json"] again: that reactive update rebuilds the viewer and
        # discards live edits such as moved nodes and PTMs.
        settings = current.setdefault("general_data", {}).setdefault("settings", {})
        overrides = settings.setdefault("appearance_overrides", {})
        overrides[prefix] = appearance

    @reactive.Effect
    @reactive.event(input.viewer_appearance_encode)
    async def _encode_viewer_appearance():
        message = _get_input_value(input, "viewer_appearance_encode") or {}
        if not isinstance(message, dict):
            return
        prefix = str(message.get("prefix") or "")
        if prefix not in bookmark_state:
            return
        reply = {"prefix": prefix, "requestId": message.get("requestId")}
        settings = message.get("settings")
        viewer = str(message.get("viewer") or "")
        if viewer and isinstance(settings, dict):
            # Viewer-dependent defaults (Download Diagram sends the viewer's live appearance):
            # leave them out when they equal that viewer's own default.
            viewer_defaults = {
                "ptm_symbol_size": CST_DEFAULT_PTM_ICON_SIZE if viewer == "cst" else DEFAULT_SETTINGS.get("ptm_label_size", 6),
            }
            settings = {key: value for key, value in settings.items()
                        if not (key in viewer_defaults and value == viewer_defaults[key])}
        try:
            reply["code"] = _encode_appearance_code(settings)
        except (TypeError, ValueError):
            reply["error"] = "Could not make a settings code from these settings."
        await session.send_custom_message("mk_appearance_code", reply)

    @reactive.Effect
    @reactive.event(input.viewer_appearance_import)
    async def _validate_viewer_appearance_import():
        message = _get_input_value(input, "viewer_appearance_import") or {}
        if not isinstance(message, dict):
            return
        prefix = str(message.get("prefix") or "")
        if prefix not in bookmark_state:
            return
        reply = {"prefix": prefix, "requestId": message.get("requestId")}
        try:
            if "code" in message:
                decoded = _decode_appearance_code(message.get("code"))
                reply["settings"] = decoded["settings"]
                reply["skipped"] = decoded["skipped"]
            else:
                reply["settings"] = _validate_appearance_settings_document(message.get("document"))
        except ValueError as exc:
            reply["error"] = str(exc)
        await session.send_custom_message("mk_appearance_import_result", reply)

    def _split_multi_ids(raw: Any) -> List[str]:
        if raw in (None, ""):
            return []
        if isinstance(raw, (list, tuple)):
            values = []
            for item in raw:
                values.extend(_split_multi_ids(item))
            return values
        text = str(raw)
        parts = re.split(r"[;,]", text)
        return [p.strip() for p in parts if p and p.strip()]

    def _clean_site_label(site_raw: str) -> str:
        if not site_raw:
            return ""
        site_str = str(site_raw).strip()
        # If it looks like an Excel-style month conversion (e.g., 2-Sep), fall back to digit+optional AA letter.
        if re.match(r"^\d{1,2}[-/][A-Za-z]{3}$", site_str):
            match = re.search(r"([A-Za-z])?(\d+)", site_str)
            if match:
                letter, digits = match.group(1), match.group(2)
                return f"{letter or ''}{digits}"
            return re.sub(r"[-/]", "", site_str)
        match = re.search(r"([A-Za-z])?(\d+)", site_str)
        if match:
            letter, digits = match.group(1), match.group(2)
            return f"{letter or ''}{digits}"
        return site_str

    def _clean_protein_label(raw: Any, fallback: str) -> str:
        text = str(raw or "").strip()
        if not text:
            return fallback
        if re.match(r"^\d{1,2}[-/][A-Za-z]{3}$", text):
            return fallback
        return text

    def _build_ks_index(ptm_data: Optional[Dict[str, Any]], prot_data: Optional[Dict[str, Any]]) -> Dict[str, Any]:
        if not ptm_data or not ptm_data.get("headers"):
            return _empty_ks_index()
        headers = list(ptm_data.get("headers") or [])
        if len(headers) < 2:
            return _empty_ks_index()
        idx_map = {h: i for i, h in enumerate(headers)}
        vivo_col = "PSP: uniprot_in_vivo_kinases"
        vitro_col = "PSP: uniprot_in_vitro_kinases"
        if vivo_col not in idx_map and vitro_col not in idx_map:
            return _empty_ks_index()
        prot_gene_map: Dict[str, str] = {}
        if prot_data:
            prot_headers = prot_data.get("headers") or []
            if len(prot_headers) >= 2:
                for row in prot_data.get("rows") or []:
                    uid = (row[0] if len(row) > 0 else "").strip()
                    gene = (row[1] if len(row) > 1 else "").strip()
                    if uid:
                        prot_gene_map[uid] = gene or uid
        kinases: Dict[str, Dict[str, Any]] = {}
        substrates: Dict[str, Dict[str, Any]] = {}
        ptms_by_uniprot: Dict[str, List[Dict[str, Any]]] = {}
        ptm_rows = ptm_data.get("rows") or []
        for row in ptm_rows:
            row_vals = list(row)
            row_map = {h: (row_vals[idx] if idx < len(row_vals) else "") for h, idx in idx_map.items()}
            uniprot = str(row_map.get(headers[0], "") or "").strip()
            site = str(row_map.get(headers[1], "") or "").strip()
            site_label = _clean_site_label(site)
            if not uniprot:
                continue
            sub_key = str(row_map.get('T: PTM Observation ID') or (f"{uniprot}:{site}" if site else uniprot))
            ptms_by_uniprot.setdefault(uniprot, []).append(row_map)
            vivo_ids = _split_multi_ids(row_map.get(vivo_col, ""))
            vitro_ids = _split_multi_ids(row_map.get(vitro_col, ""))
            if not (vivo_ids or vitro_ids):
                continue
            sub_entry = substrates.setdefault(
                sub_key,
                {
                    "uniprot": uniprot,
                    "site": site,
                    "site_label": site_label,
                    "types": set(),
                    "gene": prot_gene_map.get(uniprot, uniprot),
                    "kinases": {},
                    "row": row_map,
                },
            )
            if vivo_ids:
                sub_entry["types"].add("in_vivo")
            if vitro_ids:
                sub_entry["types"].add("in_vitro")
            for kin_id in vivo_ids:
                kin_entry = kinases.setdefault(
                    kin_id,
                    {"types": set(), "gene": prot_gene_map.get(kin_id, kin_id), "substrates": set()},
                )
                kin_entry["types"].add("in_vivo")
                kin_entry["substrates"].add(sub_key)
                rel = sub_entry["kinases"].setdefault(kin_id, {"types": set()})
                rel["types"].add("in_vivo")
            for kin_id in vitro_ids:
                kin_entry = kinases.setdefault(
                    kin_id,
                    {"types": set(), "gene": prot_gene_map.get(kin_id, kin_id), "substrates": set()},
                )
                kin_entry["types"].add("in_vitro")
                kin_entry["substrates"].add(sub_key)
                rel = sub_entry["kinases"].setdefault(kin_id, {"types": set()})
                rel["types"].add("in_vitro")
        return {
            "kinases": kinases,
            "substrates": substrates,
            "ptms_by_uniprot": ptms_by_uniprot,
            "ptm_headers": headers,
            "prot_gene_map": prot_gene_map,
        }

    def _update_ks_index(reset: bool = False):
        if reset:
            ks_index.set(_empty_ks_index())
            return
        with reactive.isolate():
            ptm_data = combined_ptm_table(_current_ptm_datasets(), modification_type='phosphorylation')
            prot_data = _pathway_proteins()
        ks_index.set(_build_ks_index(ptm_data, prot_data))

    def _get_psp_map():
        cached = psp_cache.get("data")
        if not cached:
            psp_cache["data"] = _slim_psp_records(load_regulatory_sites(BASE_DIR), _PSP_REGULATORY_FIELDS)
        return psp_cache.get("data") or {}

    def _get_psp_ks_map():
        cached = psp_cache.get("ks")
        if not cached:
            psp_cache["ks"] = _slim_psp_records(load_kinase_substrate_map(BASE_DIR), _PSP_KINASE_FIELDS)
        return psp_cache.get("ks") or {}

    def _get_kegg_map(species_code: str):
        key = (species_code or "").strip().lower()
        if key not in kegg_cache:
            kegg_cache[key] = load_kegg_map(BASE_DIR, key)
        return kegg_cache.get(key) or {}

    def _send_custom_message_safe(msg_type: str, payload: Dict[str, Any]) -> None:
        try:
            result = session.send_custom_message(msg_type, payload)
            if asyncio.iscoroutine(result):
                asyncio.create_task(result)
        except Exception as exc:
            print(f"Warning: send_custom_message failed: {exc}")

    def _clear_input_busy_state(message: str = "") -> None:
        _send_custom_message_safe(
            "set_input_busy_state",
            {
                "active": False,
                "title": "Processing input",
                "text": message or "Validation finished. Review the input status before running again.",
            },
        )

    def collect_data_override() -> Dict[str, Any]:  # type: ignore[override]
        with reactive.isolate():
            protein_valid = protein_validation.get().get("valid")
            metabolite_valid = metabolite_validation.get().get("valid")
            protein_data = _pathway_proteins()
            metabolite_data = metabolite_dataset.get()
            if not (protein_valid or _has_validated_nonprotein_input()):
                return {}
        if not protein_data:
            # A viewer adapter with zero protein rows is not an abundance input
            # and is never submitted to enrichment as a measured protein dataset.
            columns = [h for d in _current_ptm_datasets() for h in d.get('headers', []) if h.startswith('C:')]
            protein_data = unmeasured_protein_table(list(dict.fromkeys(columns)))
        species_choice, species_info = _resolve_species(input_species_selection())
        species_code = species_info.get("code", "")
        shape_choice = (_get_input_value(input, "input_ptm_shape") or "circle").strip().title()

        # Protein columns: first = uniprot, second = gene, KEGG column added by annotator
        prot_headers = list(protein_data.get("headers") or [])
        if len(prot_headers) < 2:
            return {}
        prot_uniprot = prot_headers[0]
        prot_gene = prot_headers[1]
        prot_kegg = "KEGG_Gene_ID"
        if prot_kegg not in prot_headers:
            prot_headers.append(prot_kegg)
            padded_rows: List[List[str]] = []
            for row in protein_data.get("rows") or []:
                new_row = list(row)
                new_row.append("")
                padded_rows.append(new_row)
            protein_data["rows"] = padded_rows
            protein_data["headers"] = prot_headers
        prot_main = [h for h in prot_headers if h.startswith("C:")]
        prot_tooltips = [h for h in prot_headers if h.startswith("T:") and not h.startswith("T:__MK_SIGNIFICANCE_")]
        prot_outline = _resolve_outline_columns(prot_main, prot_headers)

        ptm_entries = ptm_engine_configs(
            _current_ptm_datasets(), prot_main, DEFAULT_DATA['ptm'][0]['ptm_symbol_list'],
            include_psp=bool(_get_input_value(input, 'settings_include_psp_tooltips')),
        )

        data_override = {
            "protein": {
                "data_headers": prot_headers,
                "data_rows": protein_data.get("rows") or [],
                "file_path": _safe_source_label(protein_dataset_path.get() or ""),
                "uniprot_column": prot_uniprot,
                "kegg_column": prot_kegg,
                "gene_column": prot_gene,
                "main_columns": prot_main,
                "outline_columns": prot_outline,
                "tooltip_columns": prot_tooltips,
            },
            "ptm": ptm_entries,
        }
        if metabolite_valid and metabolite_data:
            metabolite_headers = list(metabolite_data.get("headers") or [])
            if metabolite_headers:
                metabolite_hmdb = metabolite_headers[0]
                data_override["metabolite"] = {
                    "data_headers": metabolite_headers,
                    "data_rows": metabolite_data.get("rows") or [],
                    "file_path": _safe_source_label(metabolite_dataset_path.get() or ""),
                    "hmdb_column": metabolite_hmdb,
                    "main_columns": aligned_columns(prot_main, [h for h in metabolite_headers if h.startswith("C:")]),
                    "measured_comparison_indices": list(metabolite_data.get("measured_comparison_indices") or range(1, len(prot_main) + 1)),
                    "tooltip_columns": [h for h in metabolite_headers if h.startswith("T:") and not h.startswith("T:__MK_SIGNIFICANCE_")],
                }
        return data_override

    _input_mapping = register_input_mapping(
        input, output, session,
        states={
            "protein": {"validation": protein_validation, "validated": validated_protein_dataset,
                        "preview": protein_preview_dataset, "size": protein_upload_size_bytes, "path": protein_dataset_path},
            **ptm_input_states,
            "metabolite": {"validation": metabolite_validation, "validated": validated_metabolite_dataset,
                           "preview": metabolite_preview_dataset, "size": metabolite_upload_size_bytes, "path": metabolite_dataset_path},
        },
        helpers={"session_id": _safe_session_id, "file_size": _upload_file_size_bytes,
                 "cleanup": _cleanup_upload_temp_file, "invalidate": _invalidate_user_run, "clear_busy": _clear_input_busy_state,
                 "send": _send_custom_message_safe,
                 "validate_metabolite": _validate_metabolite_file},
        settings={"accept": UPLOAD_ACCEPT_TYPES, "species": SPECIES_OPTIONS, "default_species": DEFAULT_SPECIES,
                  "data_warning": DATA_USE_WARNING_TEXT, "shape_picker": _ptm_shape_picker, "sample_dir": SAMPLE_DATA_DIR},
    )
    _mapping_is_current = _input_mapping["is_current"]

    def input_species_selection():
        example = _input_mapping["example_settings"]()
        return (example or {}).get("species") or _get_input_value(input, "input_species")

    def collect_viewer_settings(cfg):
        return collect_settings(input, cfg, example_settings=_input_mapping["example_settings"]())

    @render.download(filename="map-kinase-input-settings.json", media_type="application/json")
    def download_input_mapping_settings():
        yield _input_mapping["download"]()

    # Help tab as Word: converted from the live Help page on every click, so it never goes stale.
    @render.download(
        filename=lambda: f"Map-Kinase_Help_v{MAPKINASE_VERSION}.docx",
        media_type="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
    )
    def help_download_docx():
        yield build_help_docx(STATIC_ASSET_DIRS, MAPKINASE_VERSION)

    @reactive.Effect
    @reactive.event(input.settings_apply_gradient)
    def _commit_node_gradient_settings():
        action = _get_input_value(input, "settings_apply_gradient")
        rows = _normalize_gradient_stop_entries(action.get("rows") if isinstance(action, dict) else None)
        if len(rows) < 2:
            return
        session.send_input_message("settings_gradient_stops_json", {"value": json.dumps({"rows": rows})})
        _send_custom_message(session, "mk_gradient_apply_success", {"id": "settings_apply_gradient_success"})

    @reactive.Effect
    @reactive.event(input.settings_apply_outline_gradient)
    def _commit_outline_gradient_settings():
        action = _get_input_value(input, "settings_apply_outline_gradient")
        rows = _normalize_gradient_stop_entries(action.get("rows") if isinstance(action, dict) else None)
        if len(rows) < 2:
            return
        linked = _to_bool(_get_input_value(input, "settings_outline_use_node_gradient"), True)
        session.send_input_message("settings_outline_gradient_stops_json", {"value": json.dumps({"rows": rows})})
        session.send_input_message("settings_outline_use_node_gradient_saved", {"value": linked})
        _send_custom_message(session, "mk_gradient_apply_success", {"id": "settings_apply_outline_gradient_success"})

    @reactive.Effect
    @reactive.event(input.settings_apply_label_colors)
    def _commit_label_color_settings():
        action = _get_input_value(input, "settings_apply_label_colors")
        config = normalize_label_color_rules(action.get("config") if isinstance(action, dict) else None)
        session.send_input_message("settings_label_color_rules_json", {"value": json.dumps(config)})
        _send_custom_message(session, "mk_gradient_apply_success", {"id": "settings_apply_label_colors_success"})

    @reactive.Effect
    def _send_label_color_comparison_counts():
        # In Multi-Comparison Mode, a node type whose dataset has several comparisons is split into slices,
        # so the Label colors block locks that type's checkbox (mk_label_color_rules_ui.py).
        ready = bool(pipeline_ready.get())
        protein_count = len((legend_run_context.get() or {}).get("protein_comparisons") or []) if ready else 0
        metabolite = metabolite_dataset.get() if ready else None
        metabolite_count = 0
        if isinstance(metabolite, dict) and metabolite.get("rows"):
            measured = metabolite.get("measured_comparison_indices")
            metabolite_count = len(measured) if measured else protein_count
        _send_custom_message(session, "mk_label_rules_comparisons",
                             {"protein": protein_count, "metabolite": metabolite_count})

    @output
    @render.text
    def input_protein_status():
        data = protein_validation.get()
        return data.get("status", "")

    @output
    @render.ui
    def input_protein_preview_guide():
        return _build_input_preview_guide()

    @output
    @render.ui
    def input_protein_preview():
        protein_preview_data = protein_preview_dataset.get()
        protein_headers, protein_row = _get_input_preview_content(
            protein_preview_data,
            ["Uniprot", "GeneSymbol", "C: Comparison (1)", "...", "T: Tooltip(1)", "...", "O: Outline(1)", "..."],
        )
        ptm_headers, ptm_row = _get_input_preview_content(
            ptm_preview_dataset.get(),
            ["Uniprot", "PTM Site", "C: Comparison (1)", "...", "T: Tooltip(1)", "...", "O: Outline(1)", "..."],
        )
        metabolite_headers, metabolite_row = _get_input_preview_content(
            metabolite_preview_dataset.get(),
            ["HMDB ID", "C: Comparison (1)", "...", "T: Tooltip(1)", "..."],
        )
        return ui.div(
            {"class": "input-preview-labeled-row"},
            ui.div({"class": "input-preview-side-label is-protein"}, "Protein"),
            ui.div(
                {"class": "input-preview-table-wrap"},
                _build_input_preview_table(
                    protein_headers,
                    protein_row,
                    _get_input_preview_widths((protein_headers, protein_row), (ptm_headers, ptm_row), (metabolite_headers, metabolite_row)),
                    _extract_problem_column_indexes(protein_headers, protein_validation.get().get("errors") or []),
                    None if protein_preview_data else "1104px",
                ),
            ),
        )

    @output
    @render.ui
    def input_protein_errors():
        data = protein_validation.get()
        errs = data.get("errors") or []
        if not errs:
            return ui.div()
        items = [ui.tags.li(err) for err in errs[:50]]
        if len(errs) > 50:
            items.append(ui.tags.li(f"...and {len(errs) - 50} more errors."))
        return ui.tags.ul(*items, style="color:#b00020;")

    @output
    @render.text
    def input_protein_kegg_warning():
        return protein_kegg_warning.get()

    @output
    @render.ui
    def input_species_filter_warning():
        message = species_filter_warning.get()
        if not message:
            return ui.div()
        return ui.div(
            {"class": "alert alert-warning", "role": "status", "style": "margin:0 0 10px 0; padding:8px 10px; font-size:13px;"},
            message,
        )

    @output
    @render.text
    def input_ptm_status():
        data = ptm_validation.get()
        return data.get("status", "")

    @output
    @render.ui
    def input_ptm_preview():
        ptm_preview_data = ptm_preview_dataset.get()
        protein_headers, protein_row = _get_input_preview_content(
            protein_preview_dataset.get(),
            ["Uniprot", "GeneSymbol", "C: Comparison (1)", "...", "T: Tooltip(1)", "...", "O: Outline(1)", "..."],
        )
        ptm_headers, ptm_row = _get_input_preview_content(
            ptm_preview_data,
            ["Uniprot", "PTM Site", "C: Comparison (1)", "...", "T: Tooltip(1)", "...", "O: Outline(1)", "..."],
        )
        metabolite_headers, metabolite_row = _get_input_preview_content(
            metabolite_preview_dataset.get(),
            ["HMDB ID", "C: Comparison (1)", "...", "T: Tooltip(1)", "..."],
        )
        return ui.div(
            {"class": "input-preview-labeled-row"},
            ui.div({"class": "input-preview-side-label is-ptm"}, "PTM"),
            ui.div(
                {"class": "input-preview-table-wrap"},
                _build_input_preview_table(
                    ptm_headers,
                    ptm_row,
                    _get_input_preview_widths((protein_headers, protein_row), (ptm_headers, ptm_row), (metabolite_headers, metabolite_row)),
                    _extract_problem_column_indexes(ptm_headers, ptm_validation.get().get("errors") or []),
                    None if ptm_preview_data else "1104px",
                ),
            ),
        )

    @output
    @render.ui
    def input_metabolite_preview():
        protein_headers, protein_row = _get_input_preview_content(
            protein_preview_dataset.get(),
            ["Uniprot", "GeneSymbol", "C: Comparison (1)", "...", "T: Tooltip(1)", "...", "O: Outline(1)", "..."],
        )
        ptm_headers, ptm_row = _get_input_preview_content(
            ptm_preview_dataset.get(),
            ["Uniprot", "PTM Site", "C: Comparison (1)", "...", "T: Tooltip(1)", "...", "O: Outline(1)", "..."],
        )
        metabolite_preview_data = metabolite_preview_dataset.get()
        metabolite_headers, metabolite_row = _get_input_preview_content(
            metabolite_preview_data,
            ["HMDB ID", "C: Comparison (1)", "...", "T: Tooltip(1)", "..."],
        )
        metabolite_headers = [
            metabolite_headers[0] if len(metabolite_headers) > 0 else "HMDB ID",
            "",
            metabolite_headers[1] if len(metabolite_headers) > 1 else "C: Comparison (1)",
            metabolite_headers[2] if len(metabolite_headers) > 2 else "...",
            metabolite_headers[3] if len(metabolite_headers) > 3 else "T: Tooltip(1)",
            metabolite_headers[4] if len(metabolite_headers) > 4 else "...",
            "",
            "",
        ]
        metabolite_row = [
            metabolite_row[0] if len(metabolite_row) > 0 else "",
            "",
            metabolite_row[1] if len(metabolite_row) > 1 else "",
            metabolite_row[2] if len(metabolite_row) > 2 else "",
            metabolite_row[3] if len(metabolite_row) > 3 else "",
            metabolite_row[4] if len(metabolite_row) > 4 else "",
            "",
            "",
        ]
        return ui.div(
            {"class": "input-preview-labeled-row"},
            ui.div({"class": "input-preview-side-label is-metabolite"}, "Metabolite"),
            ui.div(
                {"class": "input-preview-table-wrap"},
                _build_input_preview_table(
                    metabolite_headers,
                    metabolite_row,
                    _get_input_preview_widths((protein_headers, protein_row), (ptm_headers, ptm_row), (metabolite_headers, metabolite_row)),
                    None,
                    None if metabolite_preview_data else "1104px",
                ),
            ),
        )

    @output
    @render.ui
    def input_ptm_errors():
        data = ptm_validation.get()
        errs = data.get("errors") or []
        if not errs:
            return ui.div()
        items = [ui.tags.li(err) for err in errs[:50]]
        if len(errs) > 50:
            items.append(ui.tags.li(f"...and {len(errs) - 50} more errors."))
        return ui.tags.ul(*items, style="color:#b00020;")

    @output
    @render.ui
    def input_metabolite_errors():
        data = metabolite_validation.get()
        errs = data.get("errors") or []
        if not errs:
            return ui.div()
        items = [ui.tags.li(err) for err in errs[:50]]
        if len(errs) > 50:
            items.append(ui.tags.li(f"...and {len(errs) - 50} more errors."))
        return ui.tags.ul(*items, style="color:#b00020;")

    @output
    @render.text
    def input_nav_lock_status():
        return nav_lock_status.get()

    @output
    @render.text
    def input_analysis_runtime():
        runtime = analysis_runtime.get() or {}
        processing = runtime.get("processing")
        enrichment = runtime.get("enrichment")
        processing_text = f"{processing:.2f} s" if isinstance(processing, (int, float)) else "—"
        state = runtime.get("enrichment_state", "not run")
        enrichment_text = f"{enrichment:.2f} s" if isinstance(enrichment, (int, float)) else state
        return f"Analysis timing · Processing (without GSEA): {processing_text} · ssGSEA3.0: {enrichment_text}"

    @output
    @render.ui
    def input_run_button_state():
        running = bool(pipeline_running.get())
        current_protein_validation = protein_validation.get() or {}
        protein_errors = list(current_protein_validation.get("errors") or [])
        duplicate_only = bool(protein_errors) and all(
            str(error).startswith("Duplicate UniProt ID ") for error in protein_errors
        )

        protein_valid = bool(current_protein_validation.get("valid")) or duplicate_only
        protein_error = bool(protein_errors) and not duplicate_only
        if not protein_error and not duplicate_only:
            protein_error = _validation_has_explicit_error(current_protein_validation)
        ptm_error = _ptm_input_has_errors()
        metabolite_error = _validation_has_explicit_error(metabolite_validation.get())
        disabled = (running or not (protein_valid or _has_validated_nonprotein_input())
                    or protein_error or ptm_error or metabolite_error or not _mapping_is_current())
        run_guard_active = bool(str(run_guard_message.get() or "").strip())
        return ui.tags.script(
            f"""
            (function(){{
                const btn = document.getElementById('input_run_pipeline');
                if (btn) btn.disabled = {str(disabled).lower()};
                const status = document.querySelector('.input-run-status');
                if (status) status.classList.toggle('is-error', {str(run_guard_active).lower()});
            }})();
            """
        )

    @reactive.Effect
    @reactive.event(input.input_run_pipeline)
    async def _run_validated_input_pipeline():
        if pipeline_running.get():
            return
        if not _mapping_is_current():
            msg = "Review and apply your current column mappings before running."
            _invalidate_user_run(msg)
            _clear_input_busy_state(msg)
            return
        run_guard_message.set("")
        species_filter_warning.set("")
        duplicate_errors = [
            str(error) for error in (protein_validation.get() or {}).get("errors", [])
            if str(error).startswith("Duplicate UniProt ID ")
        ]
        if duplicate_errors:
            message = "Protein dataset rejected. " + " ".join(duplicate_errors)
            run_guard_message.set(message)
            nav_lock_status.set(message)
            _clear_input_busy_state(message)
            return
        if not (protein_validation.get().get("valid") or _has_validated_nonprotein_input()):
            msg = "Upload and validate a protein, PTM, or metabolite dataset before running."
            _invalidate_user_run(msg)
            _clear_input_busy_state(msg)
            return
        if _validation_has_explicit_error(protein_validation.get()):
            msg = "Fix the Protein dataset errors before running."
            _invalidate_user_run(msg)
            _clear_input_busy_state(msg)
            return
        if _ptm_input_has_errors():
            msg = "Fix the PTM dataset errors before running."
            _invalidate_user_run(msg)
            _clear_input_busy_state(msg)
            return
        if _validation_has_explicit_error(metabolite_validation.get()):
            msg = "Fix the Metabolite dataset errors before running."
            _invalidate_user_run(msg)
            _clear_input_busy_state(msg)
            return
        raw_protein = validated_protein_dataset.get() or {}
        raw_ptm_datasets = [state['validated'].get() for state in ptm_input_states.values() if state['validated'].get()]
        raw_metabolite = validated_metabolite_dataset.get() or {}
        if not (raw_protein.get("headers") or raw_ptm_datasets or raw_metabolite.get("headers")):
            msg = "Upload and validate a protein, PTM, or metabolite dataset before running."
            _invalidate_user_run(msg)
            _clear_input_busy_state(msg)
            return

        # H) Apply per-session analysis-run throttling before expensive processing.
        # This guard tracks attempted runs (not only accepted runs) so repeated rapid clicks are limited.
        now_monotonic = time.monotonic()
        allow_run, throttle_message, updated_attempts = evaluate_run_throttle(
            now_monotonic=now_monotonic,
            last_accepted_run_monotonic=last_accepted_run_monotonic.get(),
            prior_attempt_times_monotonic=run_attempt_times_monotonic.get() or [],
            min_seconds_between_runs=MIN_SECONDS_BETWEEN_RUNS,
            max_runs_per_minute=MAX_RUNS_PER_MINUTE,
        )
        run_attempt_times_monotonic.set(updated_attempts)
        if not allow_run:
            run_guard_message.set(throttle_message)
            nav_lock_status.set(throttle_message)
            _clear_input_busy_state(throttle_message)
            log_run_guard_event(
                session_id=_safe_session_id(),
                reason=throttle_message,
                run_attempt_count=len(updated_attempts),
            )
            return
        run_guard_message.set("")

        # G) Validate combined upload size before expensive processing.
        upload_sizes = _current_run_upload_sizes()
        _size_ok, total_upload_size = validate_total_upload_size_from_sizes([size for _role, size in upload_sizes])
        if total_upload_size is None:
            msg = "Upload rejected: one or more uploaded files could not be read."
            run_guard_message.set(msg)
            nav_lock_status.set(msg)
            _clear_input_busy_state(msg)
            log_run_guard_event(session_id=_safe_session_id(), reason="uploaded file size missing during run-size validation")
            return
        if not _size_ok:
            msg = f"Upload rejected: combined upload size cannot exceed {MAX_TOTAL_UPLOAD_SIZE_MB} MB per analysis run."
            run_guard_message.set(msg)
            nav_lock_status.set(msg)
            _clear_input_busy_state(msg)
            log_run_guard_event(
                session_id=_safe_session_id(),
                reason="combined upload size exceeded",
                total_size_bytes=total_upload_size,
                run_attempt_count=len(updated_attempts),
            )
            return
        last_accepted_run_monotonic.set(now_monotonic)

        analysis_run_id.set(analysis_run_id.get() + 1)
        processing_started_at.set(time.monotonic())
        enrichment_started_at.set(None)
        analysis_runtime.set({
            "processing": None,
            "enrichment": None,
            "enrichment_state": "not run",
        })
        pipeline_running.set(True)
        pipeline_ready.set(False)
        _send_custom_message_safe(
            "set_input_busy_state",
            {
                "active": True,
                "title": "Running pipeline",
                "text": ("Annotating datasets, rebuilding indexes, and scoring pathways."
                         if raw_protein or raw_ptm_datasets else "Preparing metabolite comparisons for the pathway viewers."),
            },
        )
        try:
            _species_key, species_info = _resolve_species(input_species_selection())
            species_choice = str(species_info.get("label") or _species_key or "").strip().lower()
            species_code = str(species_info.get("code") or "").strip().lower()

            species_accessions = set()
            if raw_protein or raw_ptm_datasets:
                try:
                    species_accessions = load_species_accessions(species_code, ANNOTATION_FILES_DIR)
                    species_accessions.update(load_cst_species_accessions(species_code, Path(BASE_DIR)))
                except Exception as exc:
                    message = f"Species filtering could not run: {exc}"
                    run_guard_message.set(message)
                    nav_lock_status.set(message)
                    _clear_input_busy_state(message)
                    return
            processed_protein, protein_species_warning, _protein_species_counts = filter_dataset_rows(
                raw_protein or None, species_accessions, "protein"
            )
            processed_ptms = []
            ptm_species_warnings = []
            for raw_dataset in raw_ptm_datasets:
                processed, warning, _counts = filter_dataset_rows(
                    raw_dataset, species_accessions, raw_dataset.get('name', 'PTM'),
                    allow_canonical_isoforms=not raw_protein,
                )
                if warning:
                    ptm_species_warnings.append(warning)
                processed_ptms.append(processed)
            species_filter_warning.set(' '.join(value for value in [protein_species_warning, *ptm_species_warnings] if value))
            kegg_map = {}
            try:
                if raw_protein or raw_ptm_datasets:
                    kegg_map = _get_kegg_map(species_code)
                if processed_protein:
                    processed_protein = annotate_protein_with_kegg(processed_protein, species_code, kegg_map)
                headers = (processed_protein or {}).get("headers") or []
                kegg_idx = headers.index("KEGG_Gene_ID") if "KEGG_Gene_ID" in headers else -1
                kegg_matches = 0
                if kegg_idx >= 0:
                    for row in processed_protein.get("rows") or []:
                        if len(row) > kegg_idx and str(row[kegg_idx] or "").strip():
                            kegg_matches += 1
                if processed_protein and kegg_matches <= 5:
                    protein_kegg_warning.set("Few KEGG matches detected. Check species selection or mapping file.")
                else:
                    protein_kegg_warning.set("")
            except Exception as exc:
                print(f"Warning: KEGG annotation failed: {exc}")
                protein_kegg_warning.set("")
            for index, processed in enumerate(processed_ptms):
                processed = annotate_selected_ptm_dataset(processed, species_choice, processed['modification_type'], _get_psp_map, _get_psp_ks_map)
                processed_ptms[index] = processed

            processed_metabolite: Optional[Dict[str, Any]] = raw_metabolite if raw_metabolite and raw_metabolite.get("headers") else None

            if processed_protein is not None and 'measured_comparison_indices' in raw_protein:
                processed_protein['measured_comparison_indices'] = list(raw_protein['measured_comparison_indices'])
            for processed, raw in zip(processed_ptms, raw_ptm_datasets):
                if 'measured_comparison_indices' in raw:
                    processed['measured_comparison_indices'] = list(raw['measured_comparison_indices'])
            derived_proteins = None
            if not raw_protein and processed_ptms:
                derived_proteins = ptm_only_protein_table(processed_ptms)
                derived_kegg_map = {
                    accession: kegg_map.get(accession) or kegg_map.get(re.sub(r"-\d+$", "", accession), "")
                    for accession, *_ in derived_proteins["rows"]
                }
                derived_proteins = annotate_protein_with_kegg(
                    derived_proteins, species_code, derived_kegg_map,
                )
                if not derived_proteins["rows"]:
                    message = "No individual PTM UniProt accessions matched the selected species for pathway display."
                    species_filter_warning.set(" ".join([species_filter_warning.get(), message]).strip())
            elif processed_protein and processed_ptms:
                # PTMs whose protein is not in the protein file still get a node to sit on.
                derived_proteins = ptm_supplement_protein_table(processed_protein, processed_ptms)
                if derived_proteins:
                    derived_proteins = annotate_protein_with_kegg(derived_proteins, species_code, {
                        accession: kegg_map.get(accession) or kegg_map.get(re.sub(r"-\d+$", "", accession), "")
                        for accession, *_ in derived_proteins["rows"]
                    })
            elif not raw_protein and processed_metabolite:
                derived_proteins = unmeasured_protein_table(
                    [column for column in processed_metabolite["headers"] if column.startswith("C:")],
                )
            protein_dataset.set(processed_protein)
            unmeasured_proteins.set(derived_proteins)
            processed_ptm_datasets.set(tuple(processed_ptms))
            ptm_dataset.set(combined_ptm_table(processed_ptms))
            metabolite_dataset.set(processed_metabolite)
            _write_debug_dump("user_protein_dataset_debug.txt", processed_protein)
            _write_debug_dump("user_ptm_dataset_debug.txt", processed_ptms or {"info": "No PTM dataset loaded"})
            await _refresh_global_catalog_from_current_async()
            _update_ks_index()
            _refresh_pathway_scores()
            started_at = processing_started_at.get()
            if started_at is not None:
                runtime = dict(analysis_runtime.get() or {})
                runtime["processing"] = max(0.0, time.monotonic() - started_at)
                analysis_runtime.set(runtime)
            protein_headers = (processed_protein or {}).get("main_columns") or [
                header for header in (processed_protein or {}).get("headers") or ()
                if str(header).lower().startswith("c:")
            ]
            legend_run_context.set({
                "protein_comparisons": comparison_headers(protein_headers),
                "ptm_names": ptm_names_by_shape(processed_ptms),
                "ptm_context": ptm_legend_context(processed_ptms),
            })
            pipeline_ready.set(True)
        except Exception as exc:
            started_at = processing_started_at.get()
            if started_at is not None:
                runtime = dict(analysis_runtime.get() or {})
                runtime["processing"] = max(0.0, time.monotonic() - started_at)
                analysis_runtime.set(runtime)
            print(f"Warning: input processing run failed: {exc}")
            _invalidate_user_run("Run failed during dataset processing.")
        finally:
            pipeline_running.set(False)
            _send_custom_message_safe(
                "set_input_busy_state",
                {
                    "active": False,
                    "title": "Processing input",
                    "text": "Validating files or preparing annotations, pathway scoring, and lookup indexes. This may take up to one minute.",
                },
            )

    @reactive.Effect
    def _enforce_nav_lock():
        selected = _get_input_value(input, "bookmark_selector") or "home"
        protein_ok = bool(protein_validation.get().get("valid"))
        protein_blocked = _validation_has_explicit_error(protein_validation.get())
        ptm_blocked = _ptm_input_has_errors()
        metabolite_blocked = _validation_has_explicit_error(metabolite_validation.get())
        ready = bool(pipeline_ready.get())
        locked = not ready
        if locked and selected not in {"input", "home", "help"}:
            session.send_input_message("bookmark_selector", {"value": "home"})
        guard_text = str(run_guard_message.get() or "").strip()
        if guard_text:
            nav_lock_status.set(guard_text)
        elif ready:
            nav_lock_status.set("Analysis run complete. Navigation unlocked.")
        elif pipeline_running.get():
            nav_lock_status.set("Processing datasets. Tabs will unlock when processing finishes.")
        elif protein_blocked or ptm_blocked or metabolite_blocked:
            nav_lock_status.set("Fix input errors, then press Run.")
        elif protein_ok or _has_validated_nonprotein_input():
            nav_lock_status.set("Validation complete. Press Run to process datasets and unlock other tabs.")
        else:
            nav_lock_status.set("Upload tables or load an example, then validate and run the analysis.")
        _send_custom_message_safe("toggle_nav_lock", {"locked": locked})

    @reactive.Effect
    @reactive.event(input.input_species)
    def _refresh_scores_for_species():
        if _input_mapping["example_settings"]() is not None:
            return
        with reactive.isolate():
            protein_ok = bool(protein_validation.get().get("valid"))
        if protein_ok or _has_validated_nonprotein_input():
            _invalidate_user_run("Species changed. Press Run to reprocess datasets for the selected organism.")

    def _gradient_stops_from_settings_inputs(outline=False) -> List[Dict[str, Any]]:
        payload = _get_input_value(input, "settings_outline_gradient_stops_json" if outline else "settings_gradient_stops_json")
        parsed_stops: List[Dict[str, Any]] = []
        if isinstance(payload, dict):
            parsed_stops = _normalize_gradient_stop_entries(payload.get("rows"))
        elif isinstance(payload, str) and payload.strip():
            try:
                parsed_obj = json.loads(payload)
                if isinstance(parsed_obj, dict):
                    parsed_stops = _normalize_gradient_stop_entries(parsed_obj.get("rows"))
                elif isinstance(parsed_obj, list):
                    parsed_stops = _normalize_gradient_stop_entries(parsed_obj)
            except Exception:
                parsed_stops = []
        if len(parsed_stops) >= 2:
            return parsed_stops
        if outline:
            return _default_gradient_stops()
        neg_hex = str(_get_input_value(input, "settings_negative_color") or _rgb_tuple_to_hex(DEFAULT_SETTINGS["negative_color"]))
        pos_hex = str(_get_input_value(input, "settings_positive_color") or _rgb_tuple_to_hex(DEFAULT_SETTINGS["positive_color"]))
        neg_val = _to_float(_get_input_value(input, "settings_max_negative"), DEFAULT_SETTINGS["max_negative"])
        pos_val = _to_float(_get_input_value(input, "settings_max_positive"), DEFAULT_SETTINGS["max_positive"])
        return _normalize_gradient_stop_entries(
            [
                {"value": neg_val, "color": neg_hex},
                {"value": 0.0, "color": "#ffffff"},
                {"value": pos_val, "color": pos_hex},
            ]
        ) or _default_gradient_stops()

    def _gradient_editor_rows(outline=False) -> List[Dict[str, Any]]:
        stops = _gradient_stops_from_settings_inputs(outline)
        rows = sorted(stops, key=lambda item: float(item["value"]), reverse=True)
        for idx, row in enumerate(rows, start=1):
            if "_row_id" not in row:
                row["_row_id"] = f"stop_{idx}"
        return rows

    def _gradient_preview_style_and_labels(outline=False) -> Tuple[str, List[str]]:
        stops = _gradient_stops_from_settings_inputs(outline)
        if len(stops) < 2:
            stops = _default_gradient_stops()
        min_val = float(stops[0]["value"])
        max_val = float(stops[-1]["value"])
        span = (max_val - min_val) if max_val != min_val else 1.0
        gradient_parts: List[str] = []
        for stop in stops:
            value = float(stop["value"])
            pct = max(0.0, min(100.0, ((value - min_val) / span) * 100.0))
            color_hex = _rgb_tuple_to_hex(tuple(int(c) for c in list(stop["color"])[:3]))
            gradient_parts.append(f"{color_hex} {pct:.3f}%")
        style = "background: linear-gradient(90deg, " + ", ".join(gradient_parts) + ");"
        labels = [f"{float(stop['value']):g}" for stop in sorted(stops, key=lambda item: float(item["value"]))]
        return style, labels

    def _render_gradient_table(outline=False):
        rows = _gradient_editor_rows(outline)
        callback = "mkOutlineGradientTableUpdate" if outline else "mkGradientTableUpdate"
        editor_id = "settings_outline_gradient_table_editor" if outline else "settings_gradient_table_editor"
        body_rows: List[Any] = []
        for row in rows:
            row_id = str(row.get("_row_id") or "")
            raw_value = row.get("value")
            value_str = "" if raw_value in (None, "") else f"{float(raw_value):g}"
            raw_color = row.get("color")
            color_val = "#ffffff"
            if isinstance(raw_color, str) and re.match(r"^#[0-9a-fA-F]{6}$", raw_color):
                color_val = raw_color
            elif isinstance(raw_color, (list, tuple)) and len(raw_color) >= 3:
                try:
                    color_val = _rgb_tuple_to_hex(tuple(int(float(c)) for c in list(raw_color)[:3]))
                except Exception:
                    color_val = "#ffffff"
            value_input = ui.tags.input(
                {
                    "type": "number",
                    "step": "any",
                    "class": "mk-grad-value",
                    "value": value_str,
                    "placeholder": "Enter value",
                    "onchange": f"window.{callback} && window.{callback}();",
                    "data-row-id": row_id,
                }
            )
            color_input = ui.tags.input(
                {
                    "type": "color",
                    "class": "mk-grad-color",
                    "value": color_val,
                    "onchange": f"window.{callback} && window.{callback}();",
                    "data-row-id": row_id,
                }
            )
            remove_cell = ui.tags.td(
                ui.tags.button(
                    "×",
                    {
                        "type": "button",
                        "class": "mk-grad-remove",
                        "aria-label": "Remove gradient stop",
                        "title": "Remove gradient stop",
                    },
                )
                if value_str
                else None
            )
            body_rows.append(ui.tags.tr({"class": "mk-gradient-row"}, ui.tags.td(value_input), ui.tags.td(color_input), remove_cell))
        return ui.div(
            {"class": "gradient-table-wrap"},
            ui.tags.table(
                {"id": editor_id, "class": "gradient-table"},
                ui.tags.thead(ui.tags.tr(ui.tags.th("Value"), ui.tags.th("Color"), ui.tags.th(""))),
                ui.tags.tbody(*body_rows),
            ),
        )

    @output
    @render.ui
    def settings_gradient_table():
        return _render_gradient_table()

    @output
    @render.ui
    def settings_outline_gradient_table():
        return _render_gradient_table(True)

    @output
    @render.ui
    def settings_outline_gradient_preview():
        style, labels = _gradient_preview_style_and_labels(True)
        return ui.div({"class": "gradient-preview", "style": style}, *[ui.tags.span(label) for label in labels])

    @output
    @render.ui
    def settings_gradient_preview():
        style, labels = _gradient_preview_style_and_labels()
        if not labels:
            labels = ["-2", "0", "2"]
        return ui.div(
            {"class": "gradient-preview", "style": style},
            *[ui.tags.span(label) for label in labels],
        )

    def _color_override_from_settings(settings_override: Dict[str, Any]) -> Dict[str, Any]:
        gradient_stops = _normalize_gradient_stops_with_fallback(settings_override.get("gradient_stops"))
        min_stop = gradient_stops[0]
        max_stop = gradient_stops[-1]
        return {
            "negative_color": _rgb_tuple_to_list(settings_override.get("negative_color", tuple(min_stop["color"]))),
            "positive_color": _rgb_tuple_to_list(settings_override.get("positive_color", tuple(max_stop["color"]))),
            "max_negative": settings_override.get("max_negative", float(min_stop["value"])),
            "max_positive": settings_override.get("max_positive", float(max_stop["value"])),
            "gradient_stops": gradient_stops,
            "outline_gradient_stops": _outline_stops_from_settings(settings_override),
            "outline_use_node_gradient": settings_override.get("outline_use_node_gradient", True),
            "use_black_protein_outlines": settings_override.get("use_black_protein_outlines", False),
            "input_layout": settings_override.get("input_layout", "basic"),
            "significance_source": settings_override.get("significance_source", "p_q"),
            "significance_threshold": settings_override.get("significance_threshold", 0.05),
            "significance_fold_cutoff_enabled": settings_override.get("significance_fold_cutoff_enabled", False),
            "significance_fold_cutoff": settings_override.get("significance_fold_cutoff", 1.0),
            "significance_outline_color": _rgb_tuple_to_list(
                settings_override.get("significance_outline_color", (179, 40, 48))
            ),
            "label_color_rules": normalize_label_color_rules(settings_override.get("label_color_rules")),
        }

    def _apply_color_metadata(payload: Dict[str, Any], color_override: Dict[str, Any]) -> None:
        general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
        if color_override.get("input_layout") in {"outline_significance", "static_significance"}:
            with reactive.isolate():
                tables = (protein_dataset.get(), ptm_dataset.get(), metabolite_dataset.get())
                individual_ptms = processed_ptm_datasets.get() or ()
            ptm_source_headers = {str(dataset.get("dataset_id")): dataset.get("significance_source_headers") or {}
                                  for dataset in individual_ptms if isinstance(dataset, dict)}
            indexes = []
            for table, id_column in zip(tables, (None, "T: PTM Observation ID", None)):
                lookup = {}
                headers = list((table or {}).get("headers") or [])
                rows = list((table or {}).get("rows") or [])
                key_header = id_column or (headers[0] if headers else None)
                if key_header in headers:
                    for row in rows:
                        record = dict(zip(headers, row))
                        key = str(record.get(key_header) or "").strip()
                        if key:
                            values = {f"significance_value_{index}": record[header]
                                      for index in range(1, 1 + len([name for name in headers if name.startswith("C:")]))
                                      if (header := SIGNIFICANCE_HEADER.format(index)) in record}
                            provenance = (ptm_source_headers.get(str(record.get("T: PTM Dataset ID")), {})
                                          if id_column else (table.get("significance_source_headers") or {}))
                            values.update({f"significance_header_{index}": name
                                           for key_index, name in provenance.items()
                                           if str(key_index).isdigit() and (index := int(key_index)) >= 1})
                            lookup[key] = values
                indexes.append(lookup)
            proteins, ptms, metabolites = indexes
            comparison_labels = [name[2:].strip() for name in (tables[0] or {}).get("headers", [])
                                 if name.startswith("C:")]
            def attach_significance(value, key_hint=""):
                if isinstance(value, list):
                    for child in value:
                        attach_significance(child)
                elif isinstance(value, dict):
                    if any(key.startswith("fold_change_") for key in value):
                        observation = str(value.get("observation_id") or "").strip()
                        hmdb = str(value.get("hmdb_id") or value.get("compoundHmdbId") or "").strip()
                        accession = str(value.get("uniprot_id") or value.get("uniprot") or
                                        value.get("matchedUniprot") or value.get("matched_uniprot") or key_hint or "").strip()
                        source = ptms.get(observation) if observation else None
                        if source is None and hmdb:
                            source = metabolites.get(hmdb)
                        if source is None:
                            source = proteins.get(accession)
                        if source:
                            value.update(source)
                            details = []
                            for index, label in enumerate(comparison_labels, 1):
                                raw = source.get(f"significance_value_{index}")
                                if raw is None:
                                    continue
                                state = significance_state(raw, color_override.get("significance_source", "p_q"),
                                                           color_override.get("significance_threshold", 0.05),
                                                           source.get(f"fold_change_{index}"),
                                                           color_override.get("significance_fold_cutoff", 1.0)
                                                           if color_override.get("significance_fold_cutoff_enabled") else None)
                                status = {"significant": "significant", "not_significant": "not significant",
                                          "unknown": "unknown (missing value)"}[state]
                                measure = "p/q" if color_override.get("significance_source") == "p_q" else "+ flag"
                                shown = str(raw).strip() or "blank"
                                header = source.get(f"significance_header_{index}") or measure
                                details.append(f"<strong>{html.escape(label)} significance:</strong> "
                                               f"{status} ({html.escape(str(header))}: {html.escape(shown)})")
                            if details:
                                existing = str(value.setdefault("_mk_base_tooltip_html", value.get("tooltip_html") or ""))
                                value["tooltip_html"] = "<br/>".join([part for part in (existing, *details) if part])
                    for key, child in value.items():
                        if isinstance(child, (dict, list)):
                            attach_significance(child, str(key))
            attach_significance(payload)
        general_settings["negative_color"] = color_override["negative_color"]
        general_settings["positive_color"] = color_override["positive_color"]
        general_settings["max_negative"] = color_override["max_negative"]
        general_settings["max_positive"] = color_override["max_positive"]
        general_settings["gradient_stops"] = color_override.get("gradient_stops", _default_gradient_stops())
        general_settings["outline_gradient_stops"] = color_override.get("outline_gradient_stops", general_settings["gradient_stops"])
        general_settings["outline_use_node_gradient"] = color_override.get("outline_use_node_gradient", True)
        general_settings["use_black_protein_outlines"] = color_override.get("use_black_protein_outlines", False)
        general_settings["input_layout"] = color_override.get("input_layout", "basic")
        general_settings["significance_source"] = color_override.get("significance_source", "p_q")
        general_settings["significance_threshold"] = color_override.get("significance_threshold", 0.05)
        general_settings["significance_fold_cutoff_enabled"] = color_override.get("significance_fold_cutoff_enabled", False)
        general_settings["significance_fold_cutoff"] = color_override.get("significance_fold_cutoff", 1.0)
        general_settings["significance_outline_color"] = color_override.get("significance_outline_color", [179, 40, 48])
        general_settings["label_color_rules"] = color_override.get("label_color_rules", default_label_color_rules())
        payload["_color_preview_override"] = color_override
        _apply_color_overrides(payload, color_override)

    def _register_bookmark(cfg: Dict[str, Any]) -> None:
        prefix = cfg["key"]
        state = bookmark_state[prefix]
        web_sort_col = reactive.Value("prot_nes") if prefix == "web" else None
        web_sort_dir = reactive.Value("desc") if prefix == "web" else None
        web_selected_label = reactive.Value("")
        web_selected_id = reactive.Value("") if prefix == "web" else None
        web_selected_source = reactive.Value("wikipathways") if prefix == "web" else None
        web_filter_options = reactive.Value(list(WEB_PATHWAY_SOURCES)) if prefix == "web" else None
        web_filter_selected = reactive.Value(list(WEB_PATHWAY_SOURCES)) if prefix == "web" else None
        web_filter_tick = reactive.Value(0) if prefix == "web" else None
        web_filter_refresh_evt = reactive.Value(0) if prefix == "web" else None
        web_page = reactive.Value(1) if prefix == "web" else None

        def _set_load_feedback(message: str = "") -> None:
            state["load_feedback"].set(str(message or "").strip())

        def _get_custom_layout():
            # Access reactive value safely even outside a reactive context
            with reactive.isolate():
                return state["custom_layout"].get()

        def _fc_choices() -> List[str]:
            prot_data = _pathway_proteins()
            if prot_data:
                return [h for h in (prot_data.get('headers') or []) if h.startswith('C:')]
            cached = (pathway_score_cache.get() or {}).get('fc_columns', [])
            if cached:
                return list(cached)
            return list(dict.fromkeys(c for state in ptm_input_states.values() for c in (state['validation'].get().get('comparisons') or [])))

        is_ks_bookmark = prefix == "ks"
        ks_sort_col = reactive.Value("gene")
        ks_sort_dir = reactive.Value("asc")
        ks_last_choice = reactive.Value("")
        ks_last_choice_cache: Dict[str, str] = {"value": ""}

        def _remember_ks_choice(value: Any) -> None:
            choice_val = str(value or "")
            ks_last_choice_cache["value"] = choice_val
            try:
                ks_last_choice.set(choice_val)
            except Exception:
                pass

        def _last_ks_choice() -> str:
            try:
                return str(ks_last_choice.get() or "")
            except Exception:
                return str(ks_last_choice_cache.get("value") or "")

        def _ks_selected_types() -> set:
            raw = _get_input_value(input, _prefixed_id(prefix, "ks_evidence_types"))
            if raw in (None, "", False):
                return {"in_vivo"}
            values = raw if isinstance(raw, (list, tuple, set)) else [raw]
            selected = {str(value).strip().lower() for value in values if value not in (None, "", False)}
            return selected.intersection({"in_vivo", "in_vitro"})

        def _ks_mode_value() -> str:
            selected = _ks_selected_types()
            if selected == {"in_vivo", "in_vitro"}:
                return "both"
            if selected == {"in_vitro"}:
                return "in_vitro"
            if selected == {"in_vivo"}:
                return "in_vivo"
            return "none"

        def _ks_allowed_types(mode: str) -> set:
            if mode == "both":
                return {"in_vivo", "in_vitro"}
            if mode == "in_vivo":
                return {"in_vivo"}
            if mode == "in_vitro":
                return {"in_vitro"}
            return set()

        def _ks_evidence_label(types: set) -> str:
            clean_types = set(types or set())
            if {"in_vivo", "in_vitro"}.issubset(clean_types):
                return "both"
            if "in_vivo" in clean_types:
                return "in vivo"
            if "in_vitro" in clean_types:
                return "in vitro"
            return ""

        def _ks_context(include_all_ptms: bool = False) -> Dict[str, Any]:
            data_override = collect_data_override()
            prot_cfg = data_override.get("protein") or {}
            with reactive.isolate():
                prot_data_val = protein_dataset.get()
                ptm_data_val = ptm_dataset.get()
            # Prefer validated protein/PTM data (matches other bookmarks) when available
            if prot_data_val and prot_data_val.get("headers") and prot_data_val.get("rows"):
                prot_cfg = {
                    **prot_cfg,
                    "data_headers": prot_data_val.get("headers") or prot_cfg.get("data_headers") or [],
                    "data_rows": prot_data_val.get("rows") or prot_cfg.get("data_rows") or [],
                    "main_columns": prot_data_val.get("main_columns") or prot_cfg.get("main_columns") or [],
                    "tooltip_columns": prot_data_val.get("tooltip_columns") or prot_cfg.get("tooltip_columns") or [],
                }
            ptm_cfg_list = data_override.get("ptm") or []
            ptm_cfg = ptm_cfg_list[0] if ptm_cfg_list else {}
            if ptm_data_val and ptm_data_val.get("headers") and ptm_data_val.get("rows"):
                ptm_cfg = {
                    **ptm_cfg,
                    "data_headers": ptm_data_val.get("headers") or ptm_cfg.get("data_headers") or [],
                    "data_rows": ptm_data_val.get("rows") or ptm_cfg.get("data_rows") or [],
                    "main_columns": ptm_data_val.get("main_columns") or ptm_cfg.get("main_columns") or [],
                    "tooltip_columns": ptm_data_val.get("tooltip_columns") or ptm_cfg.get("tooltip_columns") or [],
                }
            if include_all_ptms:
                combined_ptms = combined_ptm_table(_current_ptm_datasets())
                if combined_ptms:
                    ptm_cfg = {
                        **ptm_cfg,
                        "data_headers": combined_ptms.get("headers") or [],
                        "data_rows": combined_ptms.get("rows") or [],
                        "main_columns": combined_ptms.get("main_columns") or [],
                    }
            prot_headers = prot_cfg.get("data_headers") or []
            prot_rows = prot_cfg.get("data_rows") or []
            prot_row_map: Dict[str, Dict[str, Any]] = {}
            for row in prot_rows:
                if not prot_headers:
                    continue
                uid = (row[0] if len(row) > 0 else "") or ""
                if not str(uid).strip():
                    continue
                row_dict = {h: (row[i] if i < len(row) else "") for i, h in enumerate(prot_headers)}
                prot_row_map[str(uid).strip()] = row_dict
            ptm_headers = ptm_cfg.get("data_headers") or []
            ptm_rows = ptm_cfg.get("data_rows") or []
            ptm_main = comparison_headers(ptm_cfg.get("main_columns") or [])
            prot_main = prot_cfg.get("main_columns") or [h for h in prot_headers if h.startswith("C:")]
            if ptm_headers:
                ptm_main = aligned_columns(prot_main, ptm_main)
            prot_outline = _resolve_outline_columns(prot_main, prot_headers)
            ptm_outline = _resolve_outline_columns(ptm_main, ptm_headers)
            ptm_measured_indices_by_dataset = {
                str(dataset.get("dataset_id")): list(dataset.get("measured_comparison_indices") or range(1, len(ptm_main) + 1))
                for dataset in _current_ptm_datasets() if dataset.get("dataset_id")
            }
            prot_label_map: Dict[str, str] = {}
            if prot_headers:
                for uid, row_map in prot_row_map.items():
                    gene_raw = row_map.get(prot_headers[1], "") if len(prot_headers) > 1 else ""
                    prot_label_map[uid] = _clean_protein_label(gene_raw, uid)
            ctx = {
                "prot_headers": prot_headers,
                "prot_rows_by_uniprot": prot_row_map,
                "protein_main_columns": prot_main,
                "protein_outline_columns": prot_outline,
                "protein_tooltips": prot_cfg.get("tooltip_columns") or [],
                "ptm_headers": ptm_headers,
                "ptm_rows": ptm_rows,
                "ptm_main_columns": ptm_main,
                "ptm_outline_columns": ptm_outline,
                "ptm_measured_indices_by_dataset": ptm_measured_indices_by_dataset,
                "ptm_tooltips": ptm_cfg.get("tooltip_columns") or [],
                "ptm_shape": ptm_cfg.get("shape", "Circle"),
                "ptm_type": ptm_cfg.get("type", "ptm_0"),
                "prot_label_map": prot_label_map,
            }
            with reactive.isolate():
                ks_data = ks_index.get() or _empty_ks_index()
            def ptm_priority(row):
                return site_priority(row.get(ptm_headers[1], ''), is_regulatory(row.get('PSP: regulatory_site', '')),
                    maximum_change(row, ptm_main), row.get(ptm_headers[0], ''))[:3] + (str(row.get('T: PTM Tie Token', '')), str(row.get('T: PTM Observation ID', '')))
            ctx["ptms_by_uniprot"] = {uid: sorted(rows, key=ptm_priority) for uid, rows in (ks_data.get("ptms_by_uniprot", {}) or {}).items()}
            if include_all_ptms and ptm_headers:
                # Figure imports use every current PTM dataset, including nonphosphorylation.
                # A source row may list alternative accessions in one cell, so
                # index it under each accession as well as retaining the row's
                # original identifier in its metadata.
                current_rows = {}
                for row in ptm_rows:
                    row_map = dict(zip(ptm_headers, row))
                    uid = str(row_map.get(ptm_headers[0]) or '').strip()
                    if uid:
                        aliases = [
                            normalize_uniprot(alias)
                            for alias in re.split(r"[;,|\s]+", uid)
                            if normalize_uniprot(alias)
                        ] or [uid]
                        for alias in aliases:
                            current_rows.setdefault(alias, []).append(row_map)
                ctx['ptms_by_uniprot'] = {uid: sorted(rows, key=ptm_priority) for uid, rows in current_rows.items()}
            ctx["ptm_priority"] = ptm_priority
            ctx["gene_map"] = ks_data.get("prot_gene_map", {})
            ctx["ks_data"] = ks_data
            return ctx

        def _prepare_base_payload(settings_override: Dict[str, Any], main_columns: List[str]) -> Dict[str, Any]:
            settings_override = dict(settings_override)
            settings_override["ptm_max_display"] = max(0, int(settings_override.get("ptm_max_display", 4)))
            settings_override["main_columns"] = main_columns or settings_override.get("main_columns", [])
            settings_override["show_arrows"] = True
            color_override = _color_override_from_settings(settings_override)
            catalog_info = _current_global_catalog_info()
            payload = _build_blank_canvas(catalog_info)
            _apply_color_metadata(payload, color_override)
            general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
            general_settings["show_background_image"] = False
            general_settings["show_groups"] = bool(settings_override.get("show_groups", False))
            general_settings["show_multi_protein_indicator"] = bool(settings_override.get("show_multi_protein_indicator", False))
            general_settings["show_arrows"] = True
            general_settings["show_text_boxes"] = True
            general_settings["debug_mode"] = bool(settings_override.get("debug_mode", False))
            general_settings["temporal_mode"] = bool(settings_override.get("temporal_mode", DEFAULT_SETTINGS.get("temporal_mode", False)))
            general_settings["pathway_id"] = settings_override.get("pathway_id")
            general_settings["pathway_source"] = settings_override.get("pathway_source")
            general_settings["ptm_max_display"] = settings_override["ptm_max_display"]
            general_settings["prot_label_size"] = settings_override.get("prot_label_size", DEFAULT_SETTINGS["prot_label_size"])
            general_settings["ptm_label_size"] = settings_override.get("ptm_label_size", DEFAULT_SETTINGS["ptm_label_size"])
            general_settings["ptm_label_font"] = settings_override.get("ptm_label_font", DEFAULT_SETTINGS["ptm_label_font"])
            base_radius = settings_override.get("ptm_circle_radius", DEFAULT_SETTINGS["ptm_circle_radius"])
            if cfg.get("key") == "ks":
                base_radius = max(1, base_radius - 1)
            general_settings["ptm_circle_radius"] = base_radius
            general_settings["ptm_circle_spacing"] = settings_override.get("ptm_circle_spacing", DEFAULT_SETTINGS["ptm_circle_spacing"])
            general_settings["prot_outline_width"] = settings_override.get("prot_outline_width", DEFAULT_SETTINGS.get("prot_outline_width", 1))
            general_settings["ptm_outline_width"] = settings_override.get("ptm_outline_width", DEFAULT_SETTINGS.get("ptm_outline_width", 1))
            general_settings["use_black_protein_outlines"] = bool(settings_override.get("use_black_protein_outlines", DEFAULT_SETTINGS.get("use_black_protein_outlines", False)))
            general_settings["negative_color"] = color_override["negative_color"]
            general_settings["positive_color"] = color_override["positive_color"]
            general_settings["max_negative"] = color_override["max_negative"]
            general_settings["max_positive"] = color_override["max_positive"]
            general_settings["main_columns"] = settings_override["main_columns"]
            general_settings["legend_significance"] = significance_legend_text(settings_override)
            general_settings["protein_tooltip_columns"] = settings_override.get("protein_tooltip_columns", [])
            general_settings["species"] = settings_override.get("species")
            general_settings["species_code"] = settings_override.get("species_code")
            general_settings["bg_scale"] = settings_override.get("bg_scale", DEFAULT_WIKIPATHWAYS_BG_SCALE)
            general_settings["bg_offset_x"] = settings_override.get("bg_offset_x", DEFAULT_WIKIPATHWAYS_BG_OFFSET_X)
            general_settings["bg_offset_y"] = settings_override.get("bg_offset_y", DEFAULT_WIKIPATHWAYS_BG_OFFSET_Y)
            payload["_kegg_preview"] = _background_preview_from_settings(settings_override, show=False)
            payload["_box_preview"] = {"y_stretch": DEFAULT_BOX_Y_STRETCH}
            payload["_active_mode"] = settings_override.get("mode", cfg["mode"])
            payload["_full_width_canvas"] = True
            payload["_custom_layout_applied"] = False
            payload["_bookmark_key"] = cfg.get("key", prefix)
            payload["_persist_token"] = time.time()
            payload["_global_protein_catalog"] = dict(catalog_info)
            return payload

        def _make_protein_entry(
            uniprot_id: str,
            protein_row: Dict[str, Any],
            ctx: Dict[str, Any],
            settings_override: Dict[str, Any],
            ptms: Dict[str, Any],
        ) -> Dict[str, Any]:
            label = (
                ctx.get("gene_map", {}).get(uniprot_id)
                or ctx.get("prot_label_map", {}).get(uniprot_id)
                or protein_row.get(ctx.get("prot_headers", [None, None])[1] if ctx.get("prot_headers") else "", "")
                or uniprot_id
            )
            label = _clean_protein_label(label, uniprot_id)
            entry: Dict[str, Any] = {
                "label": label,
                "gene_symbol": label,
                "label_color": [0, 0, 0],
                "transcriptomic_color": [],
                "annotations": "",
                "tooltip": "",
                "tooltip_html": "",
                "PTMs": ptms,
            }
            tooltip_plain: List[str] = []
            tooltip_html: List[str] = []
            ptm_only_protein = PTM_ONLY_PROTEIN_COLUMN in ctx.get("prot_headers", ())
            if ptm_only_protein:
                entry["ptm_only_protein"] = True
                tooltip_plain.append(PTM_ONLY_PROTEIN_STATUS)
                tooltip_html.append(PTM_ONLY_PROTEIN_STATUS)
            for col in ctx.get("protein_tooltips", []):
                val = str(protein_row.get(col, "") or "").strip()
                if not val:
                    continue
                tooltip_plain.append(f"{col}: {val}")
                tooltip_html.append(f"<strong>{html.escape(col)}:</strong> {html.escape(val)}")
            entry["tooltip"] = "\n".join(tooltip_plain)
            entry["tooltip_html"] = "<br/>".join(tooltip_html)
            ann_values = []
            for col in ctx.get("protein_tooltips", []):
                val = str(protein_row.get(col, "") or "").strip()
                if val:
                    ann_values.append(f'"{val}"')
            entry["annotations"] = ",".join(ann_values)
            neg = settings_override.get("negative_color", DEFAULT_SETTINGS["negative_color"])
            pos = settings_override.get("positive_color", DEFAULT_SETTINGS["positive_color"])
            max_neg = settings_override.get("max_negative", DEFAULT_SETTINGS["max_negative"])
            max_pos = settings_override.get("max_positive", DEFAULT_SETTINGS["max_positive"])
            gradient_stops = _normalize_gradient_stops_with_fallback(settings_override.get("gradient_stops"))
            outline_cols = ctx.get("protein_outline_columns", [])
            use_black_protein_outlines = bool(settings_override.get("use_black_protein_outlines", DEFAULT_SETTINGS.get("use_black_protein_outlines", False)))
            for idx, col in enumerate(ctx.get("protein_main_columns", []), 1):
                raw = protein_row.get(col, "")
                try:
                    fc_val = float(raw)
                except (TypeError, ValueError):
                    fc_val = None
                entry[f"fold_change_{idx}"] = fc_val
                entry[f"fc_color_{idx}"] = [255, 255, 255] if ptm_only_protein else _gradient_color_from_fold(
                    fc_val, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops
                )
                outline_col = outline_cols[idx - 1] if idx - 1 < len(outline_cols) else None
                outline_raw = protein_row.get(outline_col, "") if outline_col else ""
                try:
                    outline_val = float(outline_raw)
                    if not math.isfinite(outline_val):
                        outline_val = None
                except (TypeError, ValueError):
                    outline_val = None
                entry[f"outline_fold_change_{idx}"] = outline_val
                entry[f"outline_color_{idx}"] = (
                    [0, 0, 0]
                    if use_black_protein_outlines
                    else (
                        _gradient_color_from_fold(
                            outline_val,
                            neg,
                            pos,
                            max_neg,
                            max_pos,
                            gradient_stops=_outline_stops_from_settings(settings_override),
                        )
                        if outline_val is not None
                        else [0, 0, 0]
                    )
                )
            if not ctx.get("protein_main_columns"):
                entry["fold_change_1"] = None
                entry["fc_color_1"] = [255, 255, 255] if ptm_only_protein else [128, 128, 128]
                entry["outline_fold_change_1"] = None
                entry["outline_color_1"] = [0, 0, 0]
            return entry

        def _ptm_display_position(index: int, settings: Dict[str, Any]) -> Optional[str]:
            limit = max(0, int(settings.get("ptm_max_display", 4)))
            return PTM_POSITION_PRIORITY[index] if index < min(limit, len(PTM_POSITION_PRIORITY)) else None

        def _make_ptm_entry(
            row_map: Dict[str, Any],
            ptm_key: str,
            pos_key: str,
            box_x: float,
            box_y: float,
            box_width: float,
            box_height: float,
            ctx: Dict[str, Any],
            settings_override: Dict[str, Any],
            display_label: Optional[str] = None,
        ) -> Dict[str, Any]:
            spacing = settings_override.get("ptm_circle_spacing", DEFAULT_SETTINGS["ptm_circle_spacing"])
            shape_x, shape_y = (
                _compute_ptm_position(pos_key, box_x, box_y, box_width, box_height, spacing)
                if pos_key else (None, None)
            )
            label_dx, label_dy, label_center = PTM_LABEL_DEFAULTS.get(pos_key, (0, -6, "center"))
            tooltip_plain: List[str] = []
            tooltip_html: List[str] = []
            for col in ctx.get("ptm_tooltips", []):
                val = str(row_map.get(col, "") or "").strip()
                if not val:
                    continue
                tooltip_plain.append(f"{col}: {val}")
                tooltip_html.append(f"<strong>{html.escape(col)}:</strong> {html.escape(val)}")
            reg_site_val = str(row_map.get("PSP: regulatory_site", "") or "").strip()
            symbol_class = str(row_map.get("Phosphosite_Classification", "") or "").strip()
            modification_type = normalize_ptm_type(row_map.get("T: PTM Type", row_map.get("modification_type", "phosphorylation")))
            if not symbol_class and modification_type == "phosphorylation":
                classification_input = pd.DataFrame([row_map])
                symbol_rules = copy.deepcopy(DEFAULT_DATA["ptm"][0].get("ptm_symbol_list") or [])
                for rule in symbol_rules:
                    for rule_key, rule_config in rule.items():
                        if isinstance(rule_config, dict):
                            rule_config["header_to_search"] = (
                                "PSP: regulatory_site" if rule_key == "symbol_label_4_dict" else "PSP: ON_FUNCTION"
                            )
                if symbol_rules:
                    classified = classify_phosphosite_function(
                        classification_input,
                        ptm_symbol_list=symbol_rules,
                        reg_site_col="PSP: regulatory_site",
                        reg_function_col="PSP: ON_FUNCTION",
                        output_col="Phosphosite_Classification",
                    )
                    symbol_class = str(classified.iloc[0].get("Phosphosite_Classification") or "none").strip()
            symbol_text = ""
            symbol_icon = None
            annotated_flag = ""
            if symbol_class and symbol_class.lower() != "none":
                symbol_key = f"{symbol_class}_dict"
                symbol_dict = next((rule.get(symbol_key) for rule in DEFAULT_DATA["ptm"][0].get("ptm_symbol_list", [])
                                    if isinstance(rule, dict) and isinstance(rule.get(symbol_key), dict)), None)
                if symbol_dict:
                    symbol_text = str(symbol_dict.get("symbol") or "")
                    symbol_icon = _resolve_symbol_icon(symbol_dict)
                annotated_flag = "+"
            elif reg_site_val:
                # Keep regulatory annotation state distinct from its rendered
                # function symbol. Unknown functions use the generic plus mark.
                symbol_text = "+"
                annotated_flag = "+"
            neg = settings_override.get("negative_color", DEFAULT_SETTINGS["negative_color"])
            pos = settings_override.get("positive_color", DEFAULT_SETTINGS["positive_color"])
            max_neg = settings_override.get("max_negative", DEFAULT_SETTINGS["max_negative"])
            max_pos = settings_override.get("max_positive", DEFAULT_SETTINGS["max_positive"])
            gradient_stops = _normalize_gradient_stops_with_fallback(settings_override.get("gradient_stops"))
            payload: Dict[str, Any] = {
                'observation_id': row_map.get('T: PTM Observation ID'),
                'dataset_id': row_map.get('T: PTM Dataset ID'),
                'measured_comparison_indices': list(ctx.get('ptm_measured_indices_by_dataset', {}).get(str(row_map.get('T: PTM Dataset ID')), range(1, len(ctx.get('ptm_main_columns', [])) + 1))),
                'dataset_name': row_map.get('T: PTM Dataset Name'),
                'modification_type': row_map.get('T: PTM Type', 'phosphorylation'),
                "ptm_type": ctx.get("ptm_type", "ptm_0"),
                "uniprot_id": row_map.get(ctx.get("ptm_headers", [None, None])[0] if ctx.get("ptm_headers") else "", ""),
                "fc_color_1": [128, 128, 128],
                "outline_color_1": [0, 0, 0],
                "outline_fold_change_1": None,
                "label": display_label or str(row_map.get(ctx.get("ptm_headers", [None, None])[1] if ctx.get("ptm_headers") else "", "") or ""),
                "label_color": [0, 0, 0],
                "symbol_type": symbol_class,
                "annotated": annotated_flag,
                "shape": row_map.get('T: PTM Shape') or ctx.get("ptm_shape", "Circle"),
                "symbol": symbol_text,
                "symbol_icon": symbol_icon,
                "symbol_color": [0, 0, 0],
                "symbol_font": "Arial",
                "symbol_size": 6,
                "tooltip": "\n".join(tooltip_plain),
                "tooltip_html": "<br/>".join(tooltip_html),
                "ptm_position": pos_key,
                "shape_x": float(shape_x) if shape_x is not None else None,
                "shape_y": float(shape_y) if shape_y is not None else None,
                "label_x": float(shape_x + label_dx) if shape_x is not None else None,
                "label_y": float(shape_y + label_dy) if shape_y is not None else None,
                "label_centering": label_center,
                "symbol_x": float(shape_x) if shape_x is not None else None,
                "symbol_y": float(shape_y) if shape_y is not None else None,
            }
            outline_cols = ctx.get("ptm_outline_columns", [])
            for idx, col in enumerate(ctx.get("ptm_main_columns", []), 1):
                raw = row_map.get(col, "")
                try:
                    fc_val = float(raw)
                except (TypeError, ValueError):
                    fc_val = None
                payload[f"fold_change_{idx}"] = fc_val
                payload[f"fc_color_{idx}"] = _gradient_color_from_fold(
                    fc_val, neg, pos, max_neg, max_pos, gradient_stops=gradient_stops
                )
                outline_col = outline_cols[idx - 1] if idx - 1 < len(outline_cols) else None
                outline_raw = row_map.get(outline_col, "") if outline_col else ""
                try:
                    outline_val = float(outline_raw)
                    if not math.isfinite(outline_val):
                        outline_val = None
                except (TypeError, ValueError):
                    outline_val = None
                payload[f"outline_fold_change_{idx}"] = outline_val
                payload[f"outline_color_{idx}"] = (
                    _gradient_color_from_fold(
                        outline_val,
                        neg,
                        pos,
                        max_neg,
                        max_pos,
                        gradient_stops=_outline_stops_from_settings(settings_override),
                    )
                    if outline_val is not None
                    else [0, 0, 0]
                )
            if pos_key is None:
                # Retain hidden measurements for the PTM menu without a drawn glyph.
                for key in ("shape_x", "shape_y", "label_x", "label_y", "symbol_x", "symbol_y"):
                    payload[key] = None
            return payload

        def _hydrate_custom_layout_from_current_dataset(payload: Dict[str, Any], ctx: Dict[str, Any], settings_override: Dict[str, Any]) -> Dict[str, int]:
            if not isinstance(payload, dict):
                return {"boxes_with_ids": 0, "matched_boxes": 0, "matched_proteins": 0}
            protboxes = payload.get("protbox_data") or []
            if not isinstance(protboxes, list):
                return {"boxes_with_ids": 0, "matched_boxes": 0, "matched_proteins": 0}
            protein_rows_raw = ctx.get("prot_rows_by_uniprot", {}) or {}
            ptm_rows_raw = ctx.get("ptms_by_uniprot", {}) or {}
            protein_rows_by_norm: Dict[str, Tuple[str, Dict[str, Any]]] = {}
            ptm_rows_by_norm: Dict[str, List[Dict[str, Any]]] = {}
            for uid, row_map in protein_rows_raw.items():
                norm_uid = normalize_uniprot(uid)
                if norm_uid and norm_uid not in protein_rows_by_norm:
                    protein_rows_by_norm[norm_uid] = (str(uid), row_map)
            for uid, rows in ptm_rows_raw.items():
                norm_uid = normalize_uniprot(uid)
                if norm_uid and norm_uid not in ptm_rows_by_norm:
                    ptm_rows_by_norm[norm_uid] = list(rows or [])

            protein_data: Dict[str, Any] = {}
            boxes_with_ids = 0
            matched_boxes = 0
            matched_proteins = set()
            ptm_limit = int(settings_override.get("ptm_max_display", DEFAULT_SETTINGS["ptm_max_display"]) or DEFAULT_SETTINGS["ptm_max_display"])
            if ptm_limit <= 0:
                ptm_limit = len(PTM_POSITION_PRIORITY)
            ptm_limit = min(ptm_limit, len(PTM_POSITION_PRIORITY))

            for pb in protboxes:
                if not isinstance(pb, dict):
                    continue
                candidates = _custom_layout_protbox_uniprots(pb)
                if candidates:
                    boxes_with_ids += 1
                matched_ids: List[str] = []
                for candidate in candidates:
                    match = protein_rows_by_norm.get(candidate)
                    if not match:
                        continue
                    dataset_uid, protein_row = match
                    if dataset_uid not in matched_ids:
                        matched_ids.append(dataset_uid)
                    if dataset_uid in protein_data:
                        continue
                    ptm_entries: Dict[str, Any] = {}
                    ptm_rows = ptm_rows_by_norm.get(candidate, [])
                    box_x = float(_coerce_float(pb.get("x")) or 0.0)
                    box_y = float(_coerce_float(pb.get("y")) or 0.0)
                    box_width = float(_coerce_float(pb.get("width")) or 46.0)
                    box_height = float(_coerce_float(pb.get("height")) or 17.0)
                    for ptm_idx, row_map in enumerate(ptm_rows):
                        site_label = _clean_site_label(
                            str(row_map.get(ctx.get("ptm_headers", [None, None])[1] if ctx.get("ptm_headers") else "", "") or "")
                        )
                        ptm_key = str(row_map.get("T: PTM Observation ID") or f"{dataset_uid}_{site_label or (ptm_idx + 1)}")
                        ptm_entries[ptm_key] = _make_ptm_entry(
                            row_map,
                            ptm_key,
                            _ptm_display_position(ptm_idx, settings_override),
                            box_x,
                            box_y,
                            box_width,
                            box_height,
                            ctx,
                            settings_override,
                            display_label=site_label or None,
                        )
                    protein_data[dataset_uid] = _make_protein_entry(dataset_uid, protein_row, ctx, settings_override, ptm_entries)
                    matched_proteins.add(dataset_uid)
                if matched_ids:
                    matched_boxes += 1
                    pb["proteins"] = matched_ids
                    pb["selected_uniprot"] = matched_ids[0]
                    primary_entry = protein_data.get(matched_ids[0]) or {}
                    pb["backup_label"] = primary_entry.get("label") or pb.get("backup_label") or matched_ids[0]
                    pb["tooltip"] = primary_entry.get("tooltip") or pb.get("tooltip") or ""
                    pb["tooltip_html"] = primary_entry.get("tooltip_html") or pb.get("tooltip_html") or ""
                    stretch = float((payload.get('_box_preview') or {}).get('y_stretch', 1))
                    slots = ['N1','N3','S1','S3','W1','E1','W2','E2','N2','S2']
                    if settings_override.get('temporal_mode'):
                        slots = [slot for slot in slots if slot not in {'N2','S2'}]
                    positions = {slot: _compute_ptm_position(slot, float(pb.get('x') or 0),
                        round(float(pb.get('y') or 0)*stretch), float(pb.get('width') or 46),
                        float(pb.get('height') or 17), settings_override.get('ptm_circle_spacing', 4)) for slot in slots}
                    pb['ptm_overrides'] = {}
                    for uid in matched_ids:
                        apply_ranked_ptm_layout(pb, uid, protein_data[uid]['PTMs'], positions, ptm_limit,
                            PTM_LABEL_DEFAULTS, stretch, settings_override.get('ptm_circle_radius', 5))
                elif candidates:
                    pb["proteins"] = candidates
                    pb["selected_uniprot"] = candidates[0]
            payload["protein_data"] = protein_data
            return {
                "boxes_with_ids": boxes_with_ids,
                "matched_boxes": matched_boxes,
                "matched_proteins": len(matched_proteins),
            }

        def _first_fc_value(row_map: Dict[str, Any], columns: List[str]) -> Optional[float]:
            for col in columns:
                raw = row_map.get(col, "")
                try:
                    return float(raw)
                except (TypeError, ValueError):
                    continue
            return None

        def _resolve_gene_label(uniprot_id: str, info: Dict[str, Any], ctx: Dict[str, Any]) -> str:
            gene = info.get("gene")
            if not gene:
                gene = ctx.get("prot_label_map", {}).get(uniprot_id)
            if not gene:
                row = ctx.get("prot_rows_by_uniprot", {}).get(uniprot_id, {})
                headers = ctx.get("prot_headers", [])
                if len(headers) > 1:
                    gene = row.get(headers[1], "")
            return _clean_protein_label(gene, uniprot_id)

        def _ks_thresholds() -> Tuple[float, float]:
            max_pos = _to_float(_get_input_value(input, "settings_max_positive"), DEFAULT_SETTINGS["max_positive"])
            max_neg = _to_float(_get_input_value(input, "settings_max_negative"), DEFAULT_SETTINGS["max_negative"])
            return max_pos, max_neg

        def _ks_dataset_kinases_only() -> bool:
            return bool(_get_input_value(input, _prefixed_id(prefix, "ks_dataset_kinases_only")))

        def _ks_protein_in_dataset(uniprot_id: str, ctx: Dict[str, Any]) -> bool:
            prot_rows = ctx.get("prot_rows_by_uniprot", {}) or {}
            return str(uniprot_id or "") in prot_rows

        def _ks_kinase_in_dataset(kinase_id: str, ctx: Dict[str, Any]) -> bool:
            return _ks_protein_in_dataset(kinase_id, ctx)

        def _ks_layout_config() -> Dict[str, Any]:
            mode = str(_get_input_value(input, _prefixed_id(prefix, "ks_layout_mode")) or "two_column").strip().lower()
            gap_x = _to_float(_get_input_value(input, _prefixed_id(prefix, "ks_layout_gap_x")), KS_LAYOUT_GAP_X_DEFAULT)
            spacing_y = _to_float(_get_input_value(input, _prefixed_id(prefix, "ks_layout_spacing_y")), KS_VERTICAL_SPACING)
            radius_mode = str(_get_input_value(input, _prefixed_id(prefix, "ks_conc_radius_mode")) or "auto").strip().lower()
            fixed_radius = _to_float(_get_input_value(input, _prefixed_id(prefix, "ks_conc_radius_fixed")), KS_CONCENTRIC_RADIUS_DEFAULT)
            auto_space = _to_float(_get_input_value(input, _prefixed_id(prefix, "ks_conc_space")), KS_CONCENTRIC_SPACE_DEFAULT)
            arrow_stop = _to_float(_get_input_value(input, _prefixed_id(prefix, "ks_conc_arrow_stop")), KS_CONCENTRIC_ARROW_STOP_DEFAULT)
            two_col_focus_side = str(_get_input_value(input, _prefixed_id(prefix, "ks_two_col_focus_side")) or "left").strip().lower()
            two_col_columns = int(
                max(1, _to_float(_get_input_value(input, _prefixed_id(prefix, "ks_two_col_columns")), 1) or 1)
            )
            return {
                "mode": mode if mode in {"two_column", "concentric"} else "two_column",
                "gap_x": max(80.0, float(gap_x if gap_x is not None else KS_LAYOUT_GAP_X_DEFAULT)),
                "spacing_y": max(10.0, float(spacing_y if spacing_y is not None else KS_VERTICAL_SPACING)),
                "center_x": KS_LAYOUT_CENTER_X_DEFAULT,
                "center_y": KS_LAYOUT_CENTER_Y_DEFAULT,
                "two_col_focus_side": two_col_focus_side if two_col_focus_side in {"left", "right", "top", "bottom"} else "left",
                "two_col_columns": min(6, max(1, two_col_columns)),
                "conc_add_arrows": bool(_get_input_value(input, _prefixed_id(prefix, "ks_conc_arrows"))),
                "conc_radius_mode": radius_mode if radius_mode in {"auto", "fixed"} else "auto",
                "conc_radius_fixed": max(20.0, float(fixed_radius if fixed_radius is not None else KS_CONCENTRIC_RADIUS_DEFAULT)),
                "conc_space": max(10.0, float(auto_space if auto_space is not None else KS_CONCENTRIC_SPACE_DEFAULT)),
                "conc_arrow_stop": max(0.0, float(arrow_stop if arrow_stop is not None else KS_CONCENTRIC_ARROW_STOP_DEFAULT)),
            }

        def _ks_two_col_arrow_sides(
            focus_side: str, direction: str = "single_to_multi"
        ) -> Tuple[str, str]:
            side = str(focus_side or "left").strip().lower()
            single_to_multi = {
                "left": ("East", "West"),
                "right": ("West", "East"),
                "top": ("South", "North"),
                "bottom": ("North", "South"),
            }
            source_side, target_side = single_to_multi.get(side, ("East", "West"))
            if str(direction or "").strip().lower() == "multi_to_single":
                return target_side, source_side
            return source_side, target_side

        def _ks_stable_persist_token(
            selection_value: str,
            mode: str,
            ctx: Dict[str, Any],
            settings_override: Dict[str, Any],
        ) -> str:
            # A user can replace a dataset while keeping the same column names.
            # Include its rows so an older diagram cannot be restored for the
            # new table from the browser's viewer cache.
            dataset_digest = hashlib.sha1(
                json.dumps(
                    [ctx.get("ptm_rows") or [], ctx.get("prot_rows_by_uniprot") or {}],
                    sort_keys=True, separators=(",", ":"), default=str,
                ).encode("utf-8")
            ).hexdigest()
            token_payload = {
                "selection": str(selection_value or ""),
                "mode": str(mode or ""),
                "dataset_digest": dataset_digest,
                "layout": _ks_layout_config(),
                "dataset_kinases_only": _ks_dataset_kinases_only(),
                "ptm_max_display": int(settings_override.get("ptm_max_display", DEFAULT_SETTINGS["ptm_max_display"]) or DEFAULT_SETTINGS["ptm_max_display"]),
                "protein_main_columns": list(ctx.get("protein_main_columns") or []),
                "ptm_main_columns": list(ctx.get("ptm_main_columns") or []),
                "protein_outline_columns": list(ctx.get("protein_outline_columns") or []),
                "ptm_outline_columns": list(ctx.get("ptm_outline_columns") or []),
                "use_black_protein_outlines": bool(
                    settings_override.get(
                        "use_black_protein_outlines",
                        DEFAULT_SETTINGS.get("use_black_protein_outlines", False),
                    )
                ),
            }
            digest = hashlib.sha1(
                json.dumps(token_payload, sort_keys=True, separators=(",", ":"), default=str).encode("utf-8")
            ).hexdigest()
            return f"ks:{digest}"

        def _ks_concentric_radius(node_count: int, layout_cfg: Dict[str, Any]) -> float:
            if node_count <= 0:
                return KS_CONCENTRIC_RADIUS_DEFAULT
            if layout_cfg.get("conc_radius_mode") == "fixed":
                return float(layout_cfg.get("conc_radius_fixed", KS_CONCENTRIC_RADIUS_DEFAULT))
            space = float(layout_cfg.get("conc_space", KS_CONCENTRIC_SPACE_DEFAULT))
            return max(60.0, (node_count * space) / (2 * math.pi) * 2.0)

        def _ks_two_column_positions(
            node_ids: List[str],
            layout_cfg: Dict[str, Any],
            center_x: float,
            center_y: float,
            half_w: float,
            half_h: float,
            protbox_width: float,
        ) -> Tuple[float, float, Dict[str, Tuple[float, float]], set]:
            spacing_y = float(layout_cfg.get("spacing_y", KS_VERTICAL_SPACING))
            gap_x = float(layout_cfg.get("gap_x", KS_LAYOUT_GAP_X_DEFAULT))
            focus_side = str(layout_cfg.get("two_col_focus_side", "left"))
            columns = int(layout_cfg.get("two_col_columns", 1) or 1)
            columns = max(1, columns)
            # Keep additional columns much tighter so multi-column KS layouts remain readable.
            if columns > 1:
                col_spacing = max(protbox_width + 10.0, min(120.0, gap_x * 0.32))
            else:
                col_spacing = max(protbox_width + 16.0, min(220.0, gap_x * 0.75))

            if focus_side == "right":
                rows = max(1, math.ceil(len(node_ids) / columns)) if node_ids else 1
                total_span = spacing_y * (rows - 1)
                start_y = center_y - (total_span / 2.0) - half_h
                focus_x = center_x + (gap_x * 0.5) - half_w
                near_x = center_x - (gap_x * 0.5) - half_w
                col_x = lambda col_idx: near_x - (col_idx * col_spacing)
                row_y = lambda row_idx: start_y + row_idx * spacing_y
            else:
                if focus_side == "top":
                    depth_rows = columns
                    cols_across = max(1, math.ceil(len(node_ids) / depth_rows)) if node_ids else 1
                    across_spacing = max(protbox_width + 8.0, min(160.0, spacing_y))
                    depth_spacing = max(protbox_width + 10.0, min(120.0, gap_x * 0.32))
                    focus_y = center_y - (gap_x * 0.5) - half_h
                    near_y = center_y + (gap_x * 0.5) - half_h
                    start_x = center_x - (across_spacing * (cols_across - 1) * 0.5) - half_w
                    col_x = lambda col_idx: start_x + col_idx * across_spacing
                    row_y = lambda row_idx: near_y + (row_idx * depth_spacing)
                    focus_x = center_x - half_w
                elif focus_side == "bottom":
                    depth_rows = columns
                    cols_across = max(1, math.ceil(len(node_ids) / depth_rows)) if node_ids else 1
                    across_spacing = max(protbox_width + 8.0, min(160.0, spacing_y))
                    depth_spacing = max(protbox_width + 10.0, min(120.0, gap_x * 0.32))
                    focus_y = center_y + (gap_x * 0.5) - half_h
                    near_y = center_y - (gap_x * 0.5) - half_h
                    start_x = center_x - (across_spacing * (cols_across - 1) * 0.5) - half_w
                    col_x = lambda col_idx: start_x + col_idx * across_spacing
                    row_y = lambda row_idx: near_y - (row_idx * depth_spacing)
                    focus_x = center_x - half_w
                else:
                    rows = max(1, math.ceil(len(node_ids) / columns)) if node_ids else 1
                    total_span = spacing_y * (rows - 1)
                    start_y = center_y - (total_span / 2.0) - half_h
                    focus_x = center_x - (gap_x * 0.5) - half_w
                    near_x = center_x + (gap_x * 0.5) - half_w
                    col_x = lambda col_idx: near_x + (col_idx * col_spacing)
                    row_y = lambda row_idx: start_y + row_idx * spacing_y

            positions: Dict[str, Tuple[float, float]] = {}
            arrow_targets: set = set()
            for idx, node_id in enumerate(node_ids):
                if focus_side in {"top", "bottom"}:
                    depth_rows = columns
                    cols_across = max(1, math.ceil(len(node_ids) / depth_rows)) if node_ids else 1
                    row_idx = idx // cols_across
                    col_idx = idx % cols_across
                else:
                    rows = max(1, math.ceil(len(node_ids) / columns)) if node_ids else 1
                    col_idx = idx // rows
                    row_idx = idx % rows
                positions[str(node_id)] = (col_x(col_idx), row_y(row_idx))
                nearest_band = row_idx == 0 if focus_side in {"top", "bottom"} else col_idx == 0
                if nearest_band:
                    arrow_targets.add(str(node_id))
            focus_y_out = center_y - half_h
            if focus_side == "top":
                focus_y_out = focus_y
            elif focus_side == "bottom":
                focus_y_out = focus_y
            return focus_x, focus_y_out, positions, arrow_targets

        def _build_view_for_kinase(
            kinase_id: str, mode: str, ctx: Dict[str, Any], settings_override: Dict[str, Any]
        ) -> Dict[str, Any]:
            ks_data = ctx.get("ks_data") or _empty_ks_index()
            kin_entry = ks_data.get("kinases", {}).get(kinase_id)
            allowed_types = _ks_allowed_types(mode)
            if _ks_dataset_kinases_only() and not _ks_kinase_in_dataset(kinase_id, ctx):
                state["status"].set("The selected kinase is not represented in your data.")
                return _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            if not kin_entry:
                state["status"].set(f"No kinase data found for {kinase_id}.")
                return _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            sub_keys: List[str] = []
            for sub_key in kin_entry.get("substrates", []):
                sub_entry = ks_data.get("substrates", {}).get(sub_key, {}) or {}
                sub_uid = str(sub_entry.get("uniprot") or "").strip()
                if _ks_dataset_kinases_only() and (not sub_uid or not _ks_protein_in_dataset(sub_uid, ctx)):
                    continue
                rel_types = (
                    sub_entry
                    .get("kinases", {})
                    .get(kinase_id, {})
                    .get("types", set())
                )
                if rel_types and rel_types.intersection(allowed_types):
                    sub_keys.append(sub_key)
            if not sub_keys:
                state["status"].set("No substrates matched this kinase and evidence filter.")
                return _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            sub_keys = sorted(sub_keys)
            grouped: Dict[str, List[str]] = {}
            for sk in sub_keys:
                sub_entry = ks_data.get("substrates", {}).get(sk, {}) or {}
                uid = str(sub_entry.get("uniprot") or "").strip()
                if not uid:
                    # Older indexes used accession:site keys. Current
                    # dataset-scoped observation IDs are opaque, so resolve
                    # ownership from the substrate record whenever possible.
                    uid = sk.split(":", 1)[0].strip()
                if uid:
                    grouped.setdefault(uid, []).append(sk)
            for uid, keys in grouped.items():
                keys.sort(key=lambda key: ctx["ptm_priority"]((ks_data.get("substrates", {}).get(key) or {}).get("row", {})))
            grouped_items = sorted(grouped.items(), key=lambda kv: kv[0])
            protbox_width = 46
            protbox_height = 17
            layout_cfg = _ks_layout_config()
            mode_layout = layout_cfg.get("mode", "two_column")
            center_x = float(layout_cfg.get("center_x", KS_LAYOUT_CENTER_X_DEFAULT))
            center_y = float(layout_cfg.get("center_y", KS_LAYOUT_CENTER_Y_DEFAULT))
            half_w = protbox_width * 0.5
            half_h = protbox_height * 0.5
            payload = _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            protein_data: Dict[str, Any] = {}
            protboxes: List[Dict[str, Any]] = []
            arrows: List[Dict[str, Any]] = []
            substrate_positions: Dict[str, Tuple[float, float]] = {}
            first_column_targets: set = set()
            kin_pb_id = f"{prefix}_kinase"

            if mode_layout == "concentric":
                kinase_x = center_x - half_w
                kinase_y = center_y - half_h
                radius = _ks_concentric_radius(len(grouped_items), layout_cfg)
                for idx, (sub_uid, _) in enumerate(grouped_items):
                    angle = (2.0 * math.pi * idx) / max(1, len(grouped_items))
                    sub_cx = center_x + radius * math.cos(angle)
                    sub_cy = center_y + radius * math.sin(angle)
                    substrate_positions[sub_uid] = (sub_cx - half_w, sub_cy - half_h)
            else:
                ordered_sub_uids = [sub_uid for (sub_uid, _) in grouped_items]
                kinase_x, kinase_y, substrate_positions, first_column_targets = _ks_two_column_positions(
                    ordered_sub_uids,
                    layout_cfg,
                    center_x,
                    center_y,
                    half_w,
                    half_h,
                    protbox_width,
                )

            kinase_ptms: Dict[str, Any] = {}
            kinase_ptm_rows = ctx.get("ptms_by_uniprot", {}).get(kinase_id, [])
            for idx, row_map in enumerate(kinase_ptm_rows):
                pos_key = _ptm_display_position(idx, settings_override)
                ptm_key = str(row_map.get("T: PTM Observation ID") or f"{kinase_id}_{str(row_map.get(ctx.get('ptm_headers', [None, None])[1] if ctx.get('ptm_headers') else '', '')).strip()}")
                kinase_ptms[ptm_key] = _make_ptm_entry(
                    row_map,
                    ptm_key,
                    pos_key,
                    kinase_x,
                    kinase_y,
                    protbox_width,
                    protbox_height,
                    ctx,
                    settings_override,
                )
            kinase_row = ctx.get("prot_rows_by_uniprot", {}).get(kinase_id, {})
            protein_data[kinase_id] = _make_protein_entry(kinase_id, kinase_row, ctx, settings_override, kinase_ptms)
            kin_label = protein_data[kinase_id].get("label") or kin_entry.get("gene") or kinase_id
            kin_tooltip = protein_data[kinase_id].get("tooltip") or ""
            protboxes.append(
                {
                    "protbox_id": kin_pb_id,
                    "proteins": [kinase_id],
                    "backup_label": kin_label,
                    "x": kinase_x,
                    "y": kinase_y,
                    "width": protbox_width,
                    "height": protbox_height,
                    "ptm_data": kinase_ptms,
                    "tooltip": kin_tooltip,
                }
            )
            for idx, (sub_uid, sub_list) in enumerate(grouped_items):
                sub_x, sub_y = substrate_positions.get(sub_uid, (center_x - half_w, center_y - half_h))
                ptm_entries: Dict[str, Any] = {}
                for ptm_idx, sub_key in enumerate(sub_list):
                    row_map = ks_data.get("substrates", {}).get(sub_key, {}).get("row", {}) or {}
                    if not row_map:
                        continue
                    sub_info = ks_data.get("substrates", {}).get(sub_key, {}) or {}
                    site_label = sub_info.get("site_label") or sub_info.get("site") or str(
                        row_map.get(ctx.get("ptm_headers", [None, None])[1] if ctx.get("ptm_headers") else "", "")
                    )
                    pos_key = _ptm_display_position(ptm_idx, settings_override)
                    ptm_key = str(row_map.get("T: PTM Observation ID") or f"{sub_uid}_{site_label}")
                    ptm_entries[ptm_key] = _make_ptm_entry(
                        row_map,
                        ptm_key,
                        pos_key,
                        sub_x,
                        sub_y,
                        protbox_width,
                        protbox_height,
                        ctx,
                        settings_override,
                        display_label=site_label,
                    )
                sub_row = ctx.get("prot_rows_by_uniprot", {}).get(sub_uid, {})
                if sub_uid in protein_data:
                    # The same accession can be both the selected kinase and
                    # one of its substrates (autophosphorylation). Keep the
                    # accession-level catalog complete, while each protbox
                    # below renders its role-specific PTM list.
                    catalog_ptms = protein_data[sub_uid].setdefault("PTMs", {})
                    for ptm_key, ptm_entry in ptm_entries.items():
                        catalog_ptms.setdefault(ptm_key, ptm_entry)
                else:
                    protein_data[sub_uid] = _make_protein_entry(sub_uid, sub_row, ctx, settings_override, ptm_entries)
                sub_info = ks_data.get("substrates", {}).get(sub_list[0], {}) or {}
                sub_label = _resolve_gene_label(sub_uid, sub_info, ctx)
                protein_data[sub_uid]["label"] = sub_label
                protein_data[sub_uid]["gene_symbol"] = sub_label
                # Evidence filters change both the membership and the order of
                # the substrate list. An ordinal ID can then be reused for a
                # different protein, causing saved viewer positions to attach
                # to the wrong node when the filter changes.
                stable_sub_id = hashlib.sha1(str(sub_uid).encode("utf-8")).hexdigest()[:12]
                pb_id = f"{prefix}_sub_{stable_sub_id}"
                protboxes.append(
                    {
                        "protbox_id": pb_id,
                        "proteins": [sub_uid],
                        "backup_label": sub_label,
                        "x": sub_x,
                        "y": sub_y,
                        "width": protbox_width,
                        "height": protbox_height,
                        "ptm_data": ptm_entries,
                    }
                )
                if mode_layout == "concentric":
                    if layout_cfg.get("conc_add_arrows"):
                        target_x = sub_x + half_w
                        target_y = sub_y + half_h
                        center_x_node = kinase_x + half_w
                        center_y_node = kinase_y + half_h
                        vx = target_x - center_x_node
                        vy = target_y - center_y_node
                        dist = math.hypot(vx, vy) or 1.0
                        stop_r = float(layout_cfg.get("conc_arrow_stop", KS_CONCENTRIC_ARROW_STOP_DEFAULT))
                        stop = min(stop_r, dist * 0.45) if stop_r else 0.0
                        source_x = center_x_node + (vx / dist) * stop if stop else center_x_node
                        source_y = center_y_node + (vy / dist) * stop if stop else center_y_node
                        end_x = target_x - (vx / dist) * stop if stop else target_x
                        end_y = target_y - (vy / dist) * stop if stop else target_y
                        arrows.append(
                            {
                                "x1": source_x,
                                "y1": source_y,
                                "x2": end_x,
                                "y2": end_y,
                                "protbox_id_1": kin_pb_id,
                                "protbox_id_2": pb_id,
                                "line": "arrow",
                                "type": "",
                            }
                        )
                else:
                    if str(sub_uid) not in first_column_targets:
                        continue
                    focus_side = str(layout_cfg.get("two_col_focus_side", "left"))
                    kin_side, sub_side = _ks_two_col_arrow_sides(focus_side, "single_to_multi")
                    arrows.append(
                        {
                            "protbox_id_1": kin_pb_id,
                            "protbox_id_2": pb_id,
                            "protbox_id_1_side": kin_side,
                            "protbox_id_2_side": sub_side,
                            "line": "arrow",
                            "type": "",
                        }
                    )
            payload["protein_data"] = protein_data
            payload["protbox_data"] = protboxes
            payload["arrows"] = arrows
            state["status"].set(
                f"Loaded kinase {kin_label} with {len(grouped_items)} substrate protein(s) and {len(sub_keys)} substrate PTM(s)."
            )
            return payload

        def _build_view_for_ptm(
            sub_key: str, mode: str, ctx: Dict[str, Any], settings_override: Dict[str, Any]
        ) -> Dict[str, Any]:
            ks_data = ctx.get("ks_data") or _empty_ks_index()
            sub_entry = ks_data.get("substrates", {}).get(sub_key)
            allowed_types = _ks_allowed_types(mode)
            if not sub_entry or not (sub_entry.get("types", set()) & allowed_types):
                state["status"].set("No PTM entry matched the evidence filter.")
                return _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            kin_ids = []
            for kin_id, rel in (sub_entry.get("kinases") or {}).items():
                rel_types = rel.get("types", set())
                if rel_types and rel_types.intersection(allowed_types):
                    kin_ids.append(kin_id)
            if _ks_dataset_kinases_only():
                kin_ids = [kin_id for kin_id in kin_ids if _ks_kinase_in_dataset(kin_id, ctx)]
            if not kin_ids:
                state["status"].set("No known kinases found for this PTM with the selected evidence filter.")
                return _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            kin_ids = sorted(set(kin_ids))
            protbox_width = 46
            protbox_height = 17
            layout_cfg = _ks_layout_config()
            mode_layout = layout_cfg.get("mode", "two_column")
            center_x = float(layout_cfg.get("center_x", KS_LAYOUT_CENTER_X_DEFAULT))
            center_y = float(layout_cfg.get("center_y", KS_LAYOUT_CENTER_Y_DEFAULT))
            half_w = protbox_width * 0.5
            half_h = protbox_height * 0.5
            payload = _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
            protein_data: Dict[str, Any] = {}
            protboxes: List[Dict[str, Any]] = []
            arrows: List[Dict[str, Any]] = []
            kinase_positions: Dict[str, Tuple[float, float]] = {}
            first_column_targets: set = set()
            ptm_x = center_x - half_w
            ptm_y = center_y - half_h

            if mode_layout == "concentric":
                radius = _ks_concentric_radius(len(kin_ids), layout_cfg)
                for idx, kin_id in enumerate(kin_ids):
                    angle = (2.0 * math.pi * idx) / max(1, len(kin_ids))
                    kin_cx = center_x + radius * math.cos(angle)
                    kin_cy = center_y + radius * math.sin(angle)
                    kinase_positions[kin_id] = (kin_cx - half_w, kin_cy - half_h)
            else:
                ptm_x, ptm_y, kinase_positions, first_column_targets = _ks_two_column_positions(
                    kin_ids,
                    layout_cfg,
                    center_x,
                    center_y,
                    half_w,
                    half_h,
                    protbox_width,
                )

            ptm_row = sub_entry.get("row", {}) or {}
            ptm_label = sub_entry.get("site_label") or sub_entry.get("site") or str(
                ptm_row.get(ctx.get("ptm_headers", [None, None])[1] if ctx.get("ptm_headers") else "", "")
            )
            ptm_key = str(ptm_row.get("T: PTM Observation ID") or f"{sub_entry.get('uniprot', '')}_{ptm_label}")
            ptm_entries = {
                ptm_key: _make_ptm_entry(
                    ptm_row,
                    ptm_key,
                    "W1",
                    ptm_x,
                    ptm_y,
                    protbox_width,
                    protbox_height,
                    ctx,
                    settings_override,
                    display_label=ptm_label,
                )
            }
            sub_uid = sub_entry.get("uniprot", "")
            sub_row = ctx.get("prot_rows_by_uniprot", {}).get(sub_uid, {})
            protein_data[sub_uid] = _make_protein_entry(sub_uid, sub_row, ctx, settings_override, ptm_entries)
            sub_label = protein_data[sub_uid].get("label") or sub_entry.get("gene") or sub_uid
            ptm_pb_id = f"{prefix}_ptm"
            protboxes.append(
                {
                    "protbox_id": ptm_pb_id,
                    "proteins": [sub_uid],
                    "backup_label": sub_label,
                    "x": ptm_x,
                    "y": ptm_y,
                    "width": protbox_width,
                    "height": protbox_height,
                    "ptm_data": ptm_entries,
                }
            )
            for idx, kin_id in enumerate(kin_ids):
                kin_x, kin_y = kinase_positions.get(kin_id, (center_x - half_w, center_y - half_h))
                kin_ptms: Dict[str, Any] = {}
                kin_ptm_rows = ctx.get("ptms_by_uniprot", {}).get(kin_id, [])
                for ptm_idx, row_map in enumerate(kin_ptm_rows):
                    pos_key = _ptm_display_position(ptm_idx, settings_override)
                    kin_ptm_key = str(row_map.get("T: PTM Observation ID") or f"{kin_id}_{str(row_map.get(ctx.get('ptm_headers', [None, None])[1] if ctx.get('ptm_headers') else '', '')).strip()}")
                    kin_ptms[kin_ptm_key] = _make_ptm_entry(
                        row_map,
                        kin_ptm_key,
                        pos_key,
                        kin_x,
                        kin_y,
                        protbox_width,
                        protbox_height,
                        ctx,
                        settings_override,
                    )
                kin_row = ctx.get("prot_rows_by_uniprot", {}).get(kin_id, {})
                if kin_id in protein_data:
                    catalog_ptms = protein_data[kin_id].setdefault("PTMs", {})
                    for ptm_key, ptm_entry in kin_ptms.items():
                        catalog_ptms.setdefault(ptm_key, ptm_entry)
                else:
                    protein_data[kin_id] = _make_protein_entry(kin_id, kin_row, ctx, settings_override, kin_ptms)
                kin_label = protein_data[kin_id].get("label") or ks_data.get("kinases", {}).get(kin_id, {}).get("gene") or kin_id
                kin_pb_id = f"{prefix}_kin_{idx + 1}"
                protboxes.append(
                    {
                        "protbox_id": kin_pb_id,
                        "proteins": [kin_id],
                        "backup_label": kin_label,
                        "x": kin_x,
                        "y": kin_y,
                        "width": protbox_width,
                        "height": protbox_height,
                        "ptm_data": kin_ptms,
                    }
                )
                if mode_layout == "concentric":
                    if layout_cfg.get("conc_add_arrows"):
                        source_x = kin_x + half_w
                        source_y = kin_y + half_h
                        target_x = ptm_x + half_w
                        target_y = ptm_y + half_h
                        vx = target_x - source_x
                        vy = target_y - source_y
                        dist = math.hypot(vx, vy) or 1.0
                        stop_r = float(layout_cfg.get("conc_arrow_stop", KS_CONCENTRIC_ARROW_STOP_DEFAULT))
                        stop = min(stop_r, dist * 0.45) if stop_r else 0.0
                        source_x = source_x + (vx / dist) * stop if stop else source_x
                        source_y = source_y + (vy / dist) * stop if stop else source_y
                        end_x = target_x - (vx / dist) * stop if stop else target_x
                        end_y = target_y - (vy / dist) * stop if stop else target_y
                        arrows.append(
                            {
                                "x1": source_x,
                                "y1": source_y,
                                "x2": end_x,
                                "y2": end_y,
                                "protbox_id_1": kin_pb_id,
                                "protbox_id_2": ptm_pb_id,
                                "line": "arrow",
                                "type": "",
                            }
                        )
                else:
                    if str(kin_id) not in first_column_targets:
                        continue
                    focus_side = str(layout_cfg.get("two_col_focus_side", "left"))
                    kin_side, ptm_side = _ks_two_col_arrow_sides(focus_side, "multi_to_single")
                    arrows.append(
                        {
                            "protbox_id_1": kin_pb_id,
                            "protbox_id_2": ptm_pb_id,
                            "protbox_id_1_side": kin_side,
                            "protbox_id_2_side": ptm_side,
                            "line": "arrow",
                            "type": "",
                        }
                    )
            payload["protein_data"] = protein_data
            payload["protbox_data"] = protboxes
            payload["arrows"] = arrows
            state["status"].set(
                f"Loaded PTM {sub_label} with {len(kin_ids)} known kinase(s) ({mode})."
            )
            return payload

        def build_json(apply_pending=False):
            # Kinase-Substrate has no Load/Run button: every rebuild (choosing a kinase or substrate,
            # changing its layout) uses the current comparison and Multi-Comparison settings.
            if cfg.get("key") == "ks":
                apply_pending = True
            settings_override = collect_viewer_settings(cfg)
            with reactive.isolate():
                previous = state["json"].get() or {}
                pending_index = state["fc_index"].get() or 1
            applied = previous.get("_applied_comparison_settings") or {}
            if not apply_pending and applied:
                settings_override.update(applied)
            else:
                settings_override["active_fc_index"] = pending_index
            run_scope = {key: settings_override[key] for key in
                         ("active_fc_index", "temporal_mode", "mc_ptm_text_outside", "displayed_comparison_columns") if key in settings_override}
            def publish(payload):
                payload["_active_fc_index"] = run_scope.get("active_fc_index", 1)
                payload["_applied_comparison_settings"] = dict(run_scope)
                if payload.get("_viewer_kind") != "cst_pdf":
                    general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
                    with reactive.isolate():
                        run_legend = legend_run_context.get() or {}
                    ptm_datasets = _current_ptm_datasets()
                    general_settings.update({
                        "legend_protein_comparisons": run_legend.get("protein_comparisons", []),
                        "legend_ptm_names": ptm_names_by_shape(ptm_datasets) if ptm_datasets else run_legend.get("ptm_names", {}),
                        "legend_ptm_context": ptm_legend_context(ptm_datasets) if ptm_datasets else run_legend.get("ptm_context", {}),
                        "legend_significance": significance_legend_text(settings_override),
                    })
                    general_settings.update(run_scope)
                state["json"].set(payload)
            settings_override["session_workspace_dir"] = str(_current_session_workspace())
            if DEBUG_FILE_OUTPUT_ENABLED:
                try:
                    settings_override["debug_output_dir"] = str(safe_session_path(session, "debug"))
                except Exception:
                    settings_override["debug_output_dir"] = ""
            web_simple_pathway = (
                cfg.get("key") == "web"
                and str(settings_override.get("pathway_source", "")).lower() in {"kegg", "wikipathways"}
                and bool(settings_override.get("simple_kegg_mode"))
            )
            if web_simple_pathway:
                settings_override["mode"] = "analysis"
                settings_override["show_background_image"] = True
                settings_override["show_text_boxes"] = False
            if cfg.get("key") == "web":
                selected_id = ""
                selected_source = ""
                if web_selected_id is not None:
                    try:
                        selected_id = web_selected_id.get() or ""
                    except Exception:
                        selected_id = ""
                if web_selected_source is not None:
                    try:
                        selected_source = str(web_selected_source.get() or "").strip().lower()
                    except Exception:
                        selected_source = ""
                if selected_id:
                    settings_override["pathway_id"] = selected_id
                if selected_source:
                    settings_override["pathway_source"] = selected_source
                current_id = str(settings_override.get("pathway_id") or "").strip()
                if not selected_id or not current_id or selected_id.strip().lower() != current_id.lower():
                    pass  # Preserve the last completed pathway on failure.
                    state["status"].set("Select a pathway from the table, then click Load Pathway.")
                    return
                selected_label = str(web_selected_label.get() or "")
                if " | " in selected_label:
                    settings_override["pathway_title"] = selected_label.split(" | ", 1)[1].strip()
                if str(settings_override.get("pathway_source") or "").strip().lower() == "cst":
                    with reactive.isolate():
                        prot_data = _pathway_proteins()
                        metabolite_data = metabolite_dataset.get()
                        ptm_data = ptm_dataset.get()
                    cst_state_path = _get_cst_session_state_path(selected_id)
                    cst_payload = load_cst_pathway_payload(
                        selected_id,
                        Path(BASE_DIR),
                        species_code=settings_override.get("species_code"),
                        protein_dataset=prot_data,
                        metabolite_dataset=metabolite_data,
                        ptm_datasets=_current_ptm_datasets(),
                        ptm_settings={
                            "ptm_max_display": settings_override.get("ptm_max_display", DEFAULT_SETTINGS["ptm_max_display"]),
                            "ptm_label_font": settings_override.get("ptm_label_font", DEFAULT_SETTINGS["ptm_label_font"]),
                            "ptm_label_color": settings_override.get("ptm_label_color", DEFAULT_SETTINGS["ptm_label_color"]),
                            "ptm_label_size": settings_override.get("ptm_label_size", DEFAULT_SETTINGS["ptm_label_size"]),
                            "ptm_circle_radius": settings_override.get("ptm_circle_radius", DEFAULT_SETTINGS["ptm_circle_radius"]),
                            "ptm_circle_spacing": settings_override.get("ptm_circle_spacing", DEFAULT_SETTINGS["ptm_circle_spacing"]),
                            "ptm_outline_width": settings_override.get("ptm_outline_width", DEFAULT_SETTINGS["ptm_outline_width"]),
                            "ptm_shape": (_get_input_value(input, "input_ptm_shape") or "circle"),
                            "input_layout": settings_override.get("input_layout", "basic"),
                            "significance_source": settings_override.get("significance_source", "p_q"),
                            "significance_threshold": settings_override.get("significance_threshold", 0.05),
                            "significance_fold_cutoff_enabled": settings_override.get("significance_fold_cutoff_enabled", False),
                            "significance_fold_cutoff": settings_override.get("significance_fold_cutoff", 1.0),
                        },
                        negative_color=settings_override.get("negative_color", DEFAULT_SETTINGS["negative_color"]),
                        positive_color=settings_override.get("positive_color", DEFAULT_SETTINGS["positive_color"]),
                        max_negative=settings_override.get("max_negative", DEFAULT_SETTINGS["max_negative"]),
                        max_positive=settings_override.get("max_positive", DEFAULT_SETTINGS["max_positive"]),
                        gradient_stops=settings_override.get("gradient_stops"),
                        outline_gradient_stops=_outline_stops_from_settings(settings_override),
                        prot_outline_width=settings_override.get("prot_outline_width", DEFAULT_SETTINGS["prot_outline_width"]),
                        use_black_protein_outlines=bool(settings_override.get("use_black_protein_outlines", DEFAULT_SETTINGS.get("use_black_protein_outlines", False))),
                        simple_kegg_mode=bool(settings_override.get("simple_kegg_mode", True)),
                        temporal_mode=bool(settings_override.get("temporal_mode", DEFAULT_SETTINGS.get("temporal_mode", False))),
                        overlay_state_path=cst_state_path,
                        selection_settings=run_scope,
                    )
                    if not cst_payload:
                        pass  # Preserve the last completed pathway on failure.
                        state["status"].set("The selected CST pathway file could not be loaded.")
                        return
                    nodes = cst_payload.get("initial_editable_nodes") or cst_payload.get("overlay_nodes") or []
                    colored_count = sum(
                        bool(node.get("hasDatasetMatch") or node.get("has_dataset_match"))
                        or any(member.get("has_dataset_match") for member in
                               (node.get("complexDisplayMembers") or node.get("complex_display_members") or ()))
                        for node in nodes
                    )
                    payload = {
                        "_viewer_kind": "cst_pdf",
                        "_cst_payload": cst_payload,
                        "_bookmark_key": cfg["key"],
                        "_persist_token": time.time(),
                    }
                    _apply_color_metadata(payload, _color_override_from_settings(settings_override))
                    publish(payload)
                    if _metabolite_only_run():
                        compound_matches = sum(bool(node.get("isCompoundNode") and node.get("hasDatasetMatch"))
                                               for node in nodes)
                        details = (f"Matched {compound_matches} metabolite {'node' if compound_matches == 1 else 'nodes'}."
                                   if compound_matches else "No metabolite measurements matched the saved compound nodes.")
                        state["status"].set(f"Loaded CST pathway: {cst_payload.get('name', selected_id)}. {details}")
                    elif cst_payload.get("ortholog_species") and not cst_payload.get("has_embedded_orthologs"):
                        state["status"].set(
                            f"{cst_payload.get('name', selected_id)} has no stored {cst_payload['ortholog_species']} orthologs."
                        )
                    elif colored_count:
                        state["status"].set(
                            f"Loaded CST pathway: {cst_payload.get('name', selected_id)}. Applied protein fold-change colors to {colored_count} CST nodes."
                        )
                    else:
                        state["status"].set(
                            f"Loaded CST pathway: {cst_payload.get('name', selected_id)}. No mapped protein fold-change colors were found for the current dataset."
                        )
                    return
            if settings_override.get("pathway_source") == "wikipathways" and not settings_override.get("pathway_id"):
                pass  # Preserve the last completed pathway on failure.
                state["status"].set("Select a WikiPathways entry, then click Load Pathway.")
                return
            if is_ks_bookmark:
                ctx = _ks_context()
                if ctx.get("protein_main_columns"):
                    settings_override["main_columns"] = list(ctx.get("protein_main_columns", []))
                if ctx.get("protein_tooltips"):
                    settings_override["protein_tooltip_columns"] = list(ctx.get("protein_tooltips", []))
                mode = _ks_mode_value()
                selection_input = _get_input_value(input, _prefixed_id(prefix, "ks_choice"))
                if selection_input:
                    _remember_ks_choice(selection_input)
                selection = selection_input or _last_ks_choice()
                selection_str = str(selection or "")

                def _set_ks_payload(next_payload: Dict[str, Any]) -> None:
                    payload_with_token = dict(next_payload or {})
                    _apply_color_metadata(payload_with_token, _color_override_from_settings(settings_override))
                    payload_with_token["_bookmark_key"] = cfg.get("key", prefix)
                    payload_with_token["_persist_token"] = _ks_stable_persist_token(
                        selection_str,
                        mode,
                        ctx,
                        settings_override,
                    )
                    payload_with_token["_ks_selection"] = selection_str
                    publish(payload_with_token)

                if not ctx.get("prot_headers") or not ctx.get("ptm_headers"):
                    payload = _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
                    _set_ks_payload(payload)
                    state["status"].set("Upload a phosphorylation PTM dataset to use Kinase-Substrate.")
                    return
                if not selection:
                    payload = _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
                    _set_ks_payload(payload)
                    state["status"].set("Select a kinase or substrate, then click Load.")
                    return
                if selection_str.startswith("kinase|"):
                    payload = _build_view_for_kinase(selection_str.split("|", 1)[1], mode, ctx, settings_override)
                elif selection_str.startswith("ptm|"):
                    payload = _build_view_for_ptm(selection_str.split("|", 1)[1], mode, ctx, settings_override)
                else:
                    payload = _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
                    state["status"].set("Choose a kinase or substrate option, then click Load.")
                _set_ks_payload(payload)
                return
            data_override = collect_data_override()
            if data_override:
                protein_cfg = data_override.get("protein", {})
                if protein_cfg.get("main_columns"):
                    settings_override["main_columns"] = list(protein_cfg["main_columns"])
                with reactive.isolate():
                    prot_data = _pathway_proteins()
                prot_headers = list(prot_data.get("headers") or []) if prot_data else []
                if len(prot_headers) >= 2:
                    settings_override["prot_uniprot_column"] = prot_headers[0]
                    settings_override["gene_name_column"] = prot_headers[1]
                    tooltip_cols = [prot_headers[1], prot_headers[0]]
                    tooltip_cols.extend([h for h in prot_headers if h.startswith("T:") and not h.startswith("T:__MK_SIGNIFICANCE_")])
                    settings_override["protein_tooltip_columns"] = tooltip_cols
                    # Set ID column for matching based on source: KEGG uses KEGG_Gene_ID; others use UniProt (first column)
                    if settings_override.get("pathway_source", "").lower() == "kegg":
                        settings_override["hsa_id_column"] = "KEGG_Gene_ID"
                    else:
                        settings_override["hsa_id_column"] = prot_headers[0]
            # Uploaded tables and bundled examples use the same mapped columns.
            if data_override:
                with reactive.isolate():
                    prot_data = _pathway_proteins()
                if prot_data:
                    headers = prot_data.get("headers") or []
                    if len(headers) >= 2:
                        settings_override["prot_uniprot_column"] = headers[0]
                        settings_override["gene_name_column"] = headers[1]
                        if settings_override.get("pathway_source", "").lower() == "kegg":
                            settings_override["hsa_id_column"] = "KEGG_Gene_ID"
                        else:
                            settings_override["hsa_id_column"] = headers[0]
                # KEGG column already forced to KEGG_Gene_ID in collect_settings; keep consistent
            catalog_info = _current_global_catalog_info()
            color_override = _color_override_from_settings(settings_override)
            if cfg.get("start_blank"):
                payload = _build_blank_canvas(catalog_info)
                payload = dict(payload)
                seed_payload = None
                # Only seed from data override for non-figure modes; figure clear should start empty
                if data_override and cfg.get("key") != "figure":
                    try:
                        seed_payload = get_default_json(
                            data_override=data_override,
                            settings_override=settings_override,
                            skip_disk_write=True,
                            debug_write=DEBUG_FILE_OUTPUT_ENABLED,
                        )
                    except Exception as exc:
                        print(f"Warning: failed to build seed payload for blank canvas: {exc}")
                merged_settings = dict(DEFAULT_SETTINGS)
                merged_settings.update(settings_override)
                merged_settings["pathway_id"] = settings_override.get("pathway_id", DEFAULT_SETTINGS["pathway_id"])
                merged_settings["pathway_source"] = settings_override.get("pathway_source", DEFAULT_SETTINGS["pathway_source"])
                merged_settings["mode"] = settings_override.get("mode", cfg["mode"])
                merged_settings["show_background_image"] = False
                merged_settings["temporal_mode"] = bool(settings_override.get("temporal_mode", DEFAULT_SETTINGS.get("temporal_mode", False)))
                merged_settings["show_groups"] = bool(settings_override.get("show_groups", False))
                merged_settings["show_multi_protein_indicator"] = bool(settings_override.get("show_multi_protein_indicator", False))
                merged_settings["show_arrows"] = bool(settings_override.get("show_arrows", True))
                merged_settings["show_text_boxes"] = bool(settings_override.get("show_text_boxes", True))
                merged_settings["use_original_protbox_size"] = bool(settings_override.get("use_original_protbox_size", DEFAULT_SETTINGS.get("use_original_protbox_size", True)))
                merged_settings["ptm_max_display"] = max(
                    1, int(settings_override.get("ptm_max_display", DEFAULT_SETTINGS["ptm_max_display"]) or DEFAULT_SETTINGS["ptm_max_display"])
                )
                merged_settings["prot_label_size"] = settings_override.get("prot_label_size", DEFAULT_SETTINGS["prot_label_size"])
                merged_settings["ptm_label_size"] = settings_override.get("ptm_label_size", DEFAULT_SETTINGS["ptm_label_size"])
                merged_settings["ptm_label_font"] = settings_override.get("ptm_label_font", DEFAULT_SETTINGS["ptm_label_font"])
                base_radius = settings_override.get("ptm_circle_radius", DEFAULT_SETTINGS["ptm_circle_radius"])
                merged_settings["ptm_circle_radius"] = max(1, base_radius)
                merged_settings["ptm_circle_spacing"] = settings_override.get("ptm_circle_spacing", DEFAULT_SETTINGS["ptm_circle_spacing"])
                merged_settings["prot_outline_width"] = settings_override.get("prot_outline_width", DEFAULT_SETTINGS.get("prot_outline_width", 1))
                merged_settings["ptm_outline_width"] = settings_override.get("ptm_outline_width", DEFAULT_SETTINGS.get("ptm_outline_width", 1))
                merged_settings["use_black_protein_outlines"] = bool(settings_override.get("use_black_protein_outlines", DEFAULT_SETTINGS.get("use_black_protein_outlines", False)))
                merged_settings["main_columns"] = settings_override.get("main_columns", [])
                merged_settings["legend_significance"] = significance_legend_text(settings_override)
                merged_settings["protein_tooltip_columns"] = settings_override.get("protein_tooltip_columns", DEFAULT_SETTINGS.get("protein_tooltip_columns", []))
                merged_settings["species"] = settings_override.get("species")
                merged_settings["species_code"] = settings_override.get("species_code")
                merged_settings["bg_scale"] = settings_override.get("bg_scale", DEFAULT_WIKIPATHWAYS_BG_SCALE)
                merged_settings["bg_offset_x"] = settings_override.get("bg_offset_x", DEFAULT_WIKIPATHWAYS_BG_OFFSET_X)
                merged_settings["bg_offset_y"] = settings_override.get("bg_offset_y", DEFAULT_WIKIPATHWAYS_BG_OFFSET_Y)
                if merged_settings.get("pathway_source", "").lower() == "kegg":
                    merged_settings["hsa_id_column"] = "KEGG_Gene_ID"
                else:
                    # Default to first protein column when available; otherwise fall back to UniProt_ID
                    if prot_data and prot_data.get("headers"):
                        merged_settings["hsa_id_column"] = prot_data["headers"][0]
                    else:
                        merged_settings["hsa_id_column"] = "Uniprot_ID"
                general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
                general_settings.clear()
                general_settings.update(merged_settings)
                if seed_payload:
                    payload["protein_data"] = seed_payload.get("protein_data", {}) or {}
                    payload["compound_data"] = seed_payload.get("compound_data", []) or []
                    payload["text_data"] = seed_payload.get("text_data", []) or []
                _apply_color_metadata(payload, color_override)
                payload["_bookmark_key"] = cfg["key"]
                payload["_persist_token"] = time.time()
                payload["_global_protein_catalog"] = dict(catalog_info)
                payload["_kegg_preview"] = _background_preview_from_settings(settings_override, show=False)
                payload["_box_preview"] = {"y_stretch": DEFAULT_BOX_Y_STRETCH}
                payload["_active_mode"] = settings_override.get("mode", cfg["mode"])
                if cfg["key"] in {"figure", "web"}:
                    payload["_full_width_canvas"] = True
                layout_override = _get_custom_layout()
                if layout_override:
                    _apply_custom_layout(payload, layout_override, include_missing=(cfg["key"] == "figure"))
                    if cfg["key"] == "figure":
                        match_stats = _hydrate_custom_layout_from_current_dataset(payload, _ks_context(include_all_ptms=True), settings_override)
                        payload["_custom_layout_dataset_match_stats"] = match_stats
                        _apply_color_metadata(payload, color_override)
                    payload["_custom_layout_applied"] = True
                else:
                    payload["_custom_layout_applied"] = False
                publish(payload)
                state["status"].set("Blank canvas ready. Use the viewer to add protboxes and elements.")
                return
            try:
                payload = get_default_json(
                    data_override=data_override if data_override else None,
                    settings_override=settings_override,
                    skip_disk_write=True,
                    debug_write=DEBUG_FILE_OUTPUT_ENABLED,
                )
                generation_error = str(payload.get("_generation_error") or "").strip() if isinstance(payload, dict) else ""
                if generation_error:
                    if prefix == "web":
                        _set_load_feedback("Pathway generation failed.")
                    state["status"].set("Error generating pathway data.")
                    return
                show_bg_flag = bool(settings_override.get("show_background_image", False))
                payload, _ = _attach_pathway_background_image(payload, force=show_bg_flag)
                payload = dict(payload)
                payload["_bookmark_key"] = cfg["key"]
                payload["_persist_token"] = time.time()
                payload["_global_protein_catalog"] = dict(catalog_info)
                _apply_color_metadata(payload, color_override)
                payload["_kegg_preview"] = _background_preview_from_settings(settings_override, show=show_bg_flag)
                payload["_box_preview"] = {"y_stretch": DEFAULT_BOX_Y_STRETCH}
                active_mode = settings_override.get("mode", cfg["mode"])
                payload["_active_mode"] = active_mode
                if cfg["key"] in {"figure", "web"}:
                    payload["_full_width_canvas"] = True
                if str(active_mode).lower() == "analysis":
                    # Keep the edge-type legend rows before the arrows are dropped.
                    payload["edge_legend_entries"] = edge_legend_entries(payload.get("arrows"))
                    payload["arrows"] = []
                if cfg["key"] == "simple":
                    for group in payload.get("groups", []) or []:
                        if isinstance(group, dict):
                            group["show_box"] = False
                if web_simple_pathway:
                    payload = _apply_simple_pathway_payload(payload)
                    payload["_bookmark_key"] = cfg["key"]
                    payload["_persist_token"] = time.time()
                    payload["_global_protein_catalog"] = dict(catalog_info)
                    payload["_kegg_preview"] = _background_preview_from_settings(settings_override, show=True)
                layout_override = _get_custom_layout()
                if layout_override:
                    _apply_custom_layout(payload, layout_override, include_missing=(cfg["key"] == "figure"))
                    if cfg["key"] == "figure":
                        match_stats = _hydrate_custom_layout_from_current_dataset(payload, _ks_context(include_all_ptms=True), settings_override)
                        payload["_custom_layout_dataset_match_stats"] = match_stats
                        _apply_color_metadata(payload, color_override)
                    payload["_custom_layout_applied"] = True
                else:
                    payload["_custom_layout_applied"] = False
                _write_session_preview_json(payload)
                publish(payload)
                if prefix == "web":
                    _set_load_feedback("")
                state["status"].set(f"{cfg['label']} pathway generated.")
            except Exception as exc:
                if prefix == "web":
                    _set_load_feedback("Pathway generation failed.")
                print(f"Warning: pathway JSON generation failed: {exc}")
                state["status"].set("Error generating pathway data.")

        if is_ks_bookmark:
            def _ks_table_rows() -> List[Dict[str, Any]]:
                ctx = _ks_context()
                ks_data = ctx.get("ks_data") or _empty_ks_index()
                entity_mode = str(_get_input_value(input, _prefixed_id(prefix, "ks_entity_mode")) or "substrate").lower()
                allowed_types = _ks_allowed_types(_ks_mode_value())
                dataset_kinase_only = _ks_dataset_kinases_only()
                if not allowed_types:
                    return []
                fc_choices_local = _fc_choices()
                fc_idx = state["fc_index"].get() or 1
                selected_fc = fc_choices_local[fc_idx - 1] if fc_idx >= 1 and fc_idx <= len(fc_choices_local) else None
                search_term = str(_get_input_value(input, _prefixed_id(prefix, "ks_filter_regex")) or "").strip()
                search_re = None
                if search_term:
                    try:
                        search_re = re.compile(search_term, re.IGNORECASE)
                    except re.error:
                        search_re = None
                max_pos, max_neg = _ks_thresholds()
                fc_op = str(_get_input_value(input, _prefixed_id(prefix, "ks_filter_fc_op")) or "")
                fc_val_raw = _get_input_value(input, _prefixed_id(prefix, "ks_filter_fc_val"))
                try:
                    fc_val = float(fc_val_raw) if fc_val_raw not in (None, "", False) else None
                except (TypeError, ValueError):
                    fc_val = None
                reg_only = bool(_get_input_value(input, _prefixed_id(prefix, "ks_filter_reg_only")))
                def _is_sig(fc: Optional[float]) -> bool:
                    return fc is not None and (fc >= max_pos or fc <= max_neg)

                def _fc_matches(value: Optional[float]) -> bool:
                    if fc_val is None or not fc_op:
                        return True
                    if value is None:
                        return False
                    if fc_op == "gt":
                        return value > fc_val
                    if fc_op == "lt":
                        return value < fc_val
                    if fc_op == "ge":
                        return value >= fc_val
                    if fc_op == "le":
                        return value <= fc_val
                    if fc_op == "eq":
                        return value == fc_val
                    if fc_op == "ne":
                        return value != fc_val
                    return True
                rows: List[Dict[str, Any]] = []
                if entity_mode == "kinase":
                    for kin_id, info in (ks_data.get("kinases") or {}).items():
                        if dataset_kinase_only and not _ks_kinase_in_dataset(kin_id, ctx):
                            continue
                        gene = _resolve_gene_label(kin_id, info, ctx)
                        prot_row = ctx.get("prot_rows_by_uniprot", {}).get(kin_id, {})
                        prot_fc_cols = [selected_fc] if selected_fc else ctx.get("protein_main_columns", [])
                        fc_val = _first_fc_value(prot_row, prot_fc_cols)
                        sig_count = 0
                        sub_count = 0
                        visible_types: set = set()
                        for sub_key in info.get("substrates", []):
                            sub_entry = (ks_data.get("substrates") or {}).get(sub_key, {})
                            sub_uid = str(sub_entry.get("uniprot") or "").strip()
                            if dataset_kinase_only and (not sub_uid or not _ks_protein_in_dataset(sub_uid, ctx)):
                                continue
                            rel_types = (sub_entry.get("kinases", {}).get(kin_id, {}) or {}).get("types", set())
                            matched_types = set(rel_types or set()).intersection(allowed_types)
                            if not matched_types:
                                continue
                            visible_types.update(matched_types)
                            sub_count += 1
                            sub_fc = _first_fc_value(sub_entry.get("row", {}), ctx.get("ptm_main_columns", []))
                            if _is_sig(sub_fc):
                                sig_count += 1
                        if not sub_count:
                            continue
                        evid_label = _ks_evidence_label(visible_types)
                        if not _fc_matches(fc_val):
                            continue
                        has_reg = ""
                        for row_map in ctx.get("ptms_by_uniprot", {}).get(kin_id, []):
                            if str(row_map.get("PSP: regulatory_site", "")).strip():
                                has_reg = "+"
                                break
                        reg_display = has_reg
                        display = gene
                        if search_re:
                            if not (search_re.search(display) or search_re.search(str(gene)) or search_re.search(kin_id)):
                                continue
                        rows.append(
                            {
                                "id": f"kinase|{kin_id}",
                                "gene": gene,
                                "label": display,
                                "fc": fc_val,
                                "reg": reg_display,
                                "sig_pct": (sig_count / sub_count * 100.0) if sub_count else None,
                                "evidence": evid_label,
                                "count": sub_count,
                            }
                        )
                else:
                    for sub_key, info in (ks_data.get("substrates") or {}).items():
                        sub_uid = info.get("uniprot", "")
                        gene = _resolve_gene_label(sub_uid, info, ctx)
                        site = info.get("site_label") or info.get("site") or ""
                        ptm_fc_cols = []
                        if selected_fc and selected_fc in (ctx.get("ptm_main_columns") or []):
                            ptm_fc_cols = [selected_fc]
                        else:
                            ptm_fc_cols = ctx.get("ptm_main_columns", [])
                        ptm_fc_val = _first_fc_value(info.get("row", {}), ptm_fc_cols)
                        kin_count = 0
                        visible_types: set = set()
                        for kin_id, rel in (info.get("kinases") or {}).items():
                            if dataset_kinase_only and not _ks_kinase_in_dataset(kin_id, ctx):
                                continue
                            matched_types = set((rel or {}).get("types", set()) or set()).intersection(allowed_types)
                            if not matched_types:
                                continue
                            kin_count += 1
                            visible_types.update(matched_types)
                        if not kin_count:
                            continue
                        reg_val = str(info.get("row", {}).get("PSP: regulatory_site", "")).strip()
                        evid_label = _ks_evidence_label(visible_types)
                        if not _fc_matches(ptm_fc_val):
                            continue
                        if reg_only:
                            if not reg_val:
                                continue
                        display = f"{gene} {site}".strip()
                        if search_re:
                            if not (search_re.search(display) or search_re.search(str(gene)) or search_re.search(sub_uid) or search_re.search(site)):
                                continue
                        rows.append(
                            {
                                "id": f"ptm|{sub_key}",
                                "gene": gene,
                                "site": site,
                                "fc": ptm_fc_val,
                                "reg": reg_val,
                                "evidence": evid_label,
                                "count": kin_count,
                            }
                        )
                sort_col = ks_sort_col.get() or "gene"
                sort_dir = ks_sort_dir.get() or "asc"
                reverse = sort_dir == "desc"
                def sort_key(entry):
                    val = entry.get(sort_col)
                    if isinstance(val, str):
                        return val.lower()
                    return val if val is not None else -float("inf")
                rows.sort(key=sort_key, reverse=reverse)
                return rows

            @output(id=_prefixed_id(prefix, "ks_table"))
            @render.ui
            def ks_table():
                rows = _ks_table_rows()
                entity_mode = str(_get_input_value(input, _prefixed_id(prefix, "ks_entity_mode")) or "substrate").lower()
                sort_col = ks_sort_col.get() or "gene"
                sort_dir = ks_sort_dir.get() or "asc"
                if not rows:
                    return ui.div({"style": "font-size:12px; color:#555; margin-top:6px;"}, "No matches. Upload data and adjust search or filters.")
                def header(label: str, col_key: str) -> Any:
                    arrow = "▲" if sort_col == col_key and sort_dir == "asc" else ("▼" if sort_col == col_key else "")
                    return ui.tags.th(
                        {
                            "style": "cursor:pointer; user-select:none;",
                            "onclick": f"Shiny.setInputValue('{_prefixed_id(prefix, 'ks_sort')}', {{col:'{col_key}', ts:Date.now()}}, {{priority:'event'}});"
                        },
                        ui.tags.span(label),
                        ui.tags.span(f" {arrow}" if arrow else ""),
                    )
                headers = []
                if entity_mode == "kinase":
                    headers = [
                        header("Protein", "gene"),
                        header("Regulatory site", "reg"),
                        header("FC", "fc"),
                        header("Significant PTMs (%)", "sig_pct"),
                        header("Substrates", "count"),
                    ]
                else:
                    headers = [
                        header("Protein", "gene"),
                        header("Site", "site"),
                        header("FC", "fc"),
                        header("Regulatory site", "reg"),
                        header("Kinases", "count"),
                    ]
                body_rows = []
                selected_id = str(_get_input_value(input, _prefixed_id(prefix, "ks_choice")) or "")
                if not selected_id:
                    selected_id = _last_ks_choice()
                for entry in rows:
                    row_id = entry.get("id", "")
                    row_classes = []
                    if selected_id and selected_id == row_id:
                        row_classes.append("table-active")
                    row_attrs = {
                        "style": "cursor:pointer;",
                        "onclick": (
                            f"Shiny.setInputValue('{_prefixed_id(prefix, 'ks_choice')}', '{row_id}', {{priority:'event'}});"
                        ),
                    }
                    if row_classes:
                        row_attrs["class"] = " ".join(row_classes)
                    if entity_mode == "kinase":
                        cells = [
                            ui.tags.td(entry.get("gene", "")),
                            ui.tags.td(entry.get("reg", "")),
                            ui.tags.td("N/A" if entry.get("fc") is None else f"{entry['fc']:.3g}"),
                            ui.tags.td("N/A" if entry.get("sig_pct") is None else f"{entry['sig_pct']:.1f}%"),
                            ui.tags.td(str(entry.get("count", 0))),
                        ]
                    else:
                        cells = [
                            ui.tags.td(entry.get("gene", "")),
                            ui.tags.td(entry.get("site", "")),
                            ui.tags.td("" if entry.get("fc") is None else f"{entry['fc']:.3g}"),
                            ui.tags.td(entry.get("reg", "")),
                            ui.tags.td(str(entry.get("count", 0))),
                        ]
                    body_rows.append(ui.tags.tr(*cells, **row_attrs))
                return ui.tags.table(
                    {"class": "table table-sm table-hover", "style": "margin-top:6px;"},
                    ui.tags.thead(ui.tags.tr(*headers)),
                    ui.tags.tbody(*body_rows),
                )

            @reactive.Effect
            @reactive.event(getattr(input, _prefixed_id(prefix, "ks_sort")))
            def _update_ks_sort():
                payload = _get_input_value(input, _prefixed_id(prefix, "ks_sort")) or {}
                col = str(payload.get("col") or "")
                if col not in {"gene", "site", "fc", "count", "reg", "sig_pct", "evidence"}:
                    return
                current_col = ks_sort_col.get()
                current_dir = ks_sort_dir.get()
                if col == current_col:
                    ks_sort_dir.set("desc" if current_dir == "asc" else "asc")
                else:
                    ks_sort_col.set(col)
                    ks_sort_dir.set("asc")

            @reactive.Effect
            @reactive.event(getattr(input, _prefixed_id(prefix, "ks_filter_refresh_evt")))
            def _reset_ks_filters():
                session.send_input_message(_prefixed_id(prefix, "ks_filter_regex"), {"value": ""})
                session.send_input_message(_prefixed_id(prefix, "ks_filter_reg_only"), {"value": False})
                session.send_input_message(_prefixed_id(prefix, "ks_filter_fc_op"), {"value": ""})
                session.send_input_message(_prefixed_id(prefix, "ks_filter_fc_val"), {"value": ""})

            @reactive.Effect
            @reactive.event(getattr(input, _prefixed_id(prefix, "ks_choice")))
            def _build_kinase_substrate_view():
                choice = _get_input_value(input, _prefixed_id(prefix, "ks_choice"))
                if choice:
                    _remember_ks_choice(choice)
                    build_json()

            @reactive.Effect
            @reactive.event(getattr(input, _prefixed_id(prefix, "ks_evidence_types")))
            def _sync_ks_evidence_types():
                current_choice = _get_input_value(input, _prefixed_id(prefix, "ks_choice")) or _last_ks_choice()
                if current_choice:
                    build_json()

            @reactive.Effect
            @reactive.event(
                getattr(input, _prefixed_id(prefix, "ks_layout_mode")),
                getattr(input, _prefixed_id(prefix, "ks_layout_gap_x")),
                getattr(input, _prefixed_id(prefix, "ks_layout_spacing_y")),
                getattr(input, _prefixed_id(prefix, "ks_two_col_focus_side")),
                getattr(input, _prefixed_id(prefix, "ks_two_col_columns")),
                getattr(input, _prefixed_id(prefix, "ks_conc_arrows")),
                getattr(input, _prefixed_id(prefix, "ks_conc_radius_mode")),
                getattr(input, _prefixed_id(prefix, "ks_conc_radius_fixed")),
                getattr(input, _prefixed_id(prefix, "ks_conc_space")),
                getattr(input, _prefixed_id(prefix, "ks_conc_arrow_stop")),
                getattr(input, _prefixed_id(prefix, "ks_dataset_kinases_only")),
            )
            def _sync_ks_layout_and_filters():
                current_choice = _get_input_value(input, _prefixed_id(prefix, "ks_choice")) or _last_ks_choice()
                if current_choice:
                    build_json()

            @reactive.Effect
            @reactive.event(getattr(input, "ks_spawn_ptm_kinases"))
            def _append_ks_ptm_kinases():
                payload = _get_input_value(input, "ks_spawn_ptm_kinases") or {}
                target_pb_id = str(payload.get("protbox_id") or "").strip()
                ptm_key_raw = str(payload.get("ptm_key") or "").strip()
                sub_uniprot = str(payload.get("uniprot") or "").strip()
                if not (target_pb_id and ptm_key_raw and sub_uniprot):
                    return
                ctx = _ks_context()
                ks_data = ctx.get("ks_data") or {}
                mode = _ks_mode_value()
                allowed_types = _ks_allowed_types(mode)
                def _match_sub_key() -> Optional[str]:
                    suffix = ptm_key_raw.split("_", 1)[-1] if "_" in ptm_key_raw else ptm_key_raw
                    for key, entry in (ks_data.get("substrates") or {}).items():
                        if entry.get("uniprot") != sub_uniprot:
                            continue
                        if suffix and (entry.get("site_label") == suffix or entry.get("site") == suffix):
                            return key
                    for key, entry in (ks_data.get("substrates") or {}).items():
                        if entry.get("uniprot") == sub_uniprot:
                            return key
                    return None
                sub_key = None
                if ptm_key_raw in (ks_data.get("substrates") or {}):
                    sub_key = ptm_key_raw
                else:
                    sub_key = _match_sub_key()
                sub_entry = (ks_data.get("substrates") or {}).get(sub_key) if sub_key else None
                if not sub_entry:
                    state["status"].set("No matching substrate found for this PTM.")
                    return
                kin_ids: List[str] = []
                for kin_id, rel in (sub_entry.get("kinases") or {}).items():
                    rel_types = rel.get("types", set())
                    if rel_types and rel_types.intersection(allowed_types):
                        kin_ids.append(kin_id)
                if _ks_dataset_kinases_only():
                    kin_ids = [kin_id for kin_id in kin_ids if _ks_kinase_in_dataset(kin_id, ctx)]
                kin_ids = sorted(set(kin_ids))
                if not kin_ids:
                    state["status"].set("No known kinases for this substrate.")
                    return
                settings_override = collect_viewer_settings(cfg)
                if ctx.get("protein_main_columns"):
                    settings_override["main_columns"] = list(ctx.get("protein_main_columns", []))
                if ctx.get("protein_tooltips"):
                    settings_override["protein_tooltip_columns"] = list(ctx.get("protein_tooltips", []))
                if ctx.get("ptm_main_columns"):
                    settings_override["ptm_main_columns"] = list(ctx.get("ptm_main_columns", []))
                current_payload = state["json"].get()
                if not current_payload:
                    current_payload = _prepare_base_payload(settings_override, ctx.get("protein_main_columns", []))
                protein_data = current_payload.setdefault("protein_data", {})
                protboxes = current_payload.setdefault("protbox_data", [])
                arrows = current_payload.setdefault("arrows", [])
                target_pb = None
                for pb in protboxes:
                    if str(pb.get("protbox_id")) == target_pb_id:
                        target_pb = pb
                        break
                if not target_pb:
                    target_pb = {
                        "protbox_id": target_pb_id,
                        "proteins": [sub_uniprot],
                        "backup_label": sub_entry.get("gene") or sub_uniprot,
                        "x": 380,
                        "y": 200,
                        "width": 46,
                        "height": 17,
                    }
                    protboxes.append(target_pb)
                pb_width = float(target_pb.get("width") or 46)
                pb_height = float(target_pb.get("height") or 17)
                pb_x = float(target_pb.get("x") or 380)
                pb_y = float(target_pb.get("y") or 200)
                protbox_by_uniprot: Dict[str, Dict[str, Any]] = {}
                for pb in protboxes:
                    for uid in pb.get("proteins") or []:
                        protbox_by_uniprot[str(uid)] = pb
                next_idx = len(protboxes) + 1
                spacing = KS_VERTICAL_SPACING
                total_span = spacing * (len(kin_ids) - 1) if kin_ids else 0
                start_y = pb_y - (total_span / 2.0)
                base_x_left = pb_x - 200
                ptm_headers = ctx.get("ptm_headers", [])
                for idx, kin_id in enumerate(kin_ids):
                    y_pos = start_y + idx * spacing
                    kin_pb = protbox_by_uniprot.get(kin_id)
                    if not kin_pb:
                        kin_ptms: Dict[str, Any] = {}
                        kin_ptm_rows = ctx.get("ptms_by_uniprot", {}).get(kin_id, [])
                        for ptm_idx, row_map in enumerate(kin_ptm_rows):
                            pos_key = _ptm_display_position(ptm_idx, settings_override)
                            site_val = str(row_map.get(ptm_headers[1] if len(ptm_headers) > 1 else "", "")).strip()
                            kin_ptm_key = str(row_map.get("T: PTM Observation ID") or f"{kin_id}_{site_val}")
                            kin_ptms[kin_ptm_key] = _make_ptm_entry(
                                row_map,
                                kin_ptm_key,
                                pos_key,
                                base_x_left,
                                y_pos,
                                pb_width,
                                pb_height,
                                ctx,
                                settings_override,
                            )
                        kin_row = ctx.get("prot_rows_by_uniprot", {}).get(kin_id, {})
                        protein_data.setdefault(kin_id, _make_protein_entry(kin_id, kin_row, ctx, settings_override, kin_ptms))
                        kin_label = protein_data[kin_id].get("label") or kin_id
                        kin_pb = {
                            "protbox_id": f"{prefix}_ks_add_{next_idx}",
                            "proteins": [kin_id],
                            "backup_label": kin_label,
                            "x": base_x_left,
                            "y": y_pos,
                            "width": pb_width,
                            "height": pb_height,
                        }
                        next_idx += 1
                        protboxes.append(kin_pb)
                        protbox_by_uniprot[kin_id] = kin_pb
                    target_id = target_pb.get("protbox_id")
                    kin_pb_id = kin_pb.get("protbox_id")
                    if target_id and kin_pb_id:
                        exists = False
                        for ar in arrows:
                            if (
                                str(ar.get("protbox_id_1")) == str(kin_pb_id) and str(ar.get("protbox_id_2")) == str(target_id)
                            ) or (
                                str(ar.get("protbox_id_1")) == str(target_id) and str(ar.get("protbox_id_2")) == str(kin_pb_id)
                            ):
                                exists = True
                                break
                        if not exists:
                            arrows.append(
                                {
                                    "protbox_id_1": kin_pb_id,
                                    "protbox_id_2": target_id,
                                    "protbox_id_1_side": "East",
                                    "protbox_id_2_side": "West",
                                    "line": "arrow",
                                    "type": "",
                                }
                            )
                current_payload["protbox_data"] = protboxes
                current_payload["protein_data"] = protein_data
                current_payload["arrows"] = arrows
                state["json"].set(current_payload)
                state["status"].set(f"Added {len(kin_ids)} kinase(s) for this substrate.")

        if cfg.get("show_search"):
            @output(id=_prefixed_id(prefix, "pathway_search_results"))
            @render.ui
            def pathway_search_results():
                if cfg.get("key") == "web":
                    return ui.div({"class": "pathway-search-empty"}, "Use the table below to pick a pathway.")
                query = (str(_get_input_value(input, _prefixed_id(prefix, "pathway_id"))) or "").strip()
                matches: List[Dict[str, str]] = []
                if cfg.get("key") == "web":
                    species_key, species_info = _resolve_species(input_species_selection())
                    species_label = species_info.get("label") or species_key
                    species_full = species_info.get("species") or species_label
                    wp_options = _load_wikipathways_catalog(species_label, fallback=species_full)
                    if not wp_options:
                        msg = f"No WikiPathways catalogue found for {species_label or 'selected species'}."
                        return ui.div({"class": "pathway-search-empty"}, msg)
                    def _wp_match_entry(opt: Dict[str, Any]) -> Optional[Dict[str, str]]:
                        path_id = str(opt.get("id") or "").strip().upper()
                        if not path_id:
                            return None
                        label = opt.get("label") or f"{path_id} | {opt.get('name', '')}".strip()
                        return {"value": path_id, "label": label}

                    if not query:
                        for opt in wp_options[:WIKIPATHWAYS_MAX_MATCHES]:
                            entry = _wp_match_entry(opt)
                            if entry:
                                matches.append(entry)
                    else:
                        try:
                            pattern = re.compile(query, re.IGNORECASE)
                        except re.error:
                            return ui.div({"class": "pathway-search-error"}, "Invalid regex pattern")
                        for opt in wp_options:
                            search_target = f"{opt.get('id', '')} | {opt.get('name', '')} | {opt.get('species', '')}"
                            if pattern.search(search_target):
                                entry = _wp_match_entry(opt)
                                if entry:
                                    matches.append(entry)
                            if len(matches) >= WIKIPATHWAYS_MAX_MATCHES:
                                break
                    if not matches:
                        msg = f"No pathways matched your search for {species_label or 'selection'}."
                        return ui.div({"class": "pathway-search-empty"}, msg)
                else:
                    species_key, species_info = _resolve_species(input_species_selection())
                    species_code = species_info["code"]
                    kegg_options = _get_kegg_pathway_options_for_species(species_code)
                    if not kegg_options:
                        return ui.div({"class": "pathway-search-empty"}, "No KEGG catalogue found.")
                    if not query:
                        # Show all options when empty; list is scrollable in UI.
                        for opt in kegg_options:
                            species_id = f"{species_code}{opt['digits']}"
                            matches.append({"value": species_id, "label": f"{species_id} | {opt['name']}"})
                    else:
                        try:
                            pattern = re.compile(query, re.IGNORECASE)
                        except re.error:
                            return ui.div({"class": "pathway-search-error"}, "Invalid regex pattern")
                        for opt in kegg_options:
                            species_id = f"{species_code}{opt['digits']}"
                            search_target = f"{species_id} | {opt['raw_id']} | {opt['name']}"
                            if pattern.search(search_target):
                                matches.append({"value": species_id, "label": f"{species_id} | {opt['name']}"})
                            if len(matches) >= KEGG_PATHWAY_MAX_MATCHES:
                                break
                    if not matches:
                        return ui.div({"class": "pathway-search-empty"}, "No pathways matched your search.")
                active_value = (str(_get_input_value(input, _prefixed_id(prefix, "pathway_id"))) or "").strip()
                items = []
                for opt in matches:
                    classes = ["pathway-result-item"]
                    if active_value and active_value == opt["value"]:
                        classes.append("active")
                    items.append(
                        ui.tags.li(
                            {
                                "class": " ".join(classes),
                                "data-value": opt["value"],
                                "onclick": f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_id_choice')}', this.dataset.value, {{priority: 'event'}})",
                            },
                            opt["label"],
                        )
                    )
                return ui.TagList(
                    ui.tags.ul({"class": "pathway-results"}, *items),
                    ui.tags.script(
                        f"""
                        (function(){{
                            const wrapper = document.getElementById('{_prefixed_id(prefix, "pathway_search_wrapper")}');
                            if (!wrapper) return;
                            const results = wrapper.querySelector('.pathway-results');
                            if (!results) return;
                            results.style.display = '';
                            if (wrapper.dataset.bound === '1') {{
                                return;
                            }}
                            const input = wrapper.querySelector('input');
                            function hideResults(){{
                                if (results){{
                                    results.style.display = 'none';
                                }}
                            }}
                            function handleDocClick(ev){{
                                if (!wrapper.contains(ev.target) && results){{
                                    hideResults();
                                }}
                            }}
                            function showResults(){{
                                if (results){{
                                    results.style.display = '';
                                }}
                            }}
                            document.addEventListener('click', handleDocClick, true);
                            if (input){{
                                input.addEventListener('focus', showResults);
                                input.addEventListener('input', showResults);
                                input.addEventListener('blur', () => {{
                                    setTimeout(hideResults, 120);
                                }});
                            }}
                            if (results){{
                                results.addEventListener('click', hideResults);
                            }}
                            wrapper.dataset.bound = '1';
                        }})();
                        """
                    ),
                )

            @reactive.Effect
            @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_id_choice")))
            def _apply_pathway_choice():
                selection = _get_input_value(input, _prefixed_id(prefix, "pathway_id_choice"))
                value = selection
                source_val = _get_input_value(input, _prefixed_id(prefix, "pathway_source_choice"))
                name_val = ""
                if isinstance(selection, dict):
                    value = selection.get("value") or selection.get("id")
                    if selection.get("source"):
                        source_val = selection.get("source")
                    name_val = selection.get("name") or ""
                if value:
                    if cfg.get("key") == "web":
                        if web_selected_id is not None:
                            web_selected_id.set(str(value))
                        if web_selected_source is not None:
                            web_selected_source.set(str(source_val or "wikipathways").strip().lower())
                    else:
                        session.send_input_message(_prefixed_id(prefix, "pathway_id"), {"value": value})
                if source_val and cfg.get("key") == "web":
                    session.send_input_message(_prefixed_id(prefix, "pathway_source_choice"), {"value": source_val})
                if cfg.get("key") == "web":
                    label_src = str(source_val or "").upper()
                    label_val = str(value or "").upper()
                    label = f"{label_src}: {label_val}" if value else ""
                    if name_val:
                        label = f"{label} | {name_val}" if label else name_val
                    if web_selected_label is not None:
                        web_selected_label.set(label)
                    _set_load_feedback("")
                state["status"].set("Pathway selected. Click Load Pathway to load with current settings.")

            if cfg.get("key") == "web":
                @output(id=_prefixed_id(prefix, "generate_feedback"))
                @render.ui
                def generate_feedback():
                    feedback = str(state.get("load_feedback").get() or "").strip()
                    loading = bool(state.get("loading").get()) if state.get("loading") is not None else False
                    if loading or not feedback:
                        return None
                    return ui.tags.span(
                        {
                            "class": "web-load-error",
                            "aria-live": "polite",
                        },
                        feedback,
                    )

                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_id")))
                def _sync_web_selection_input():
                    return

                @output(id=_prefixed_id(prefix, "generate_button_state"))
                @render.ui
                def generate_button_state():
                    selected = (web_selected_id.get() if web_selected_id is not None else "") or ""
                    loading = bool(state.get("loading").get()) if state.get("loading") is not None else False
                    class_name = "web-load-ready" if str(selected).strip() else ""
                    return ui.tags.script(
                        f"""
                        (function(){{
                            const btn = document.getElementById('{_prefixed_id(prefix, "generate")}');
                            const spinner = document.getElementById('{_prefixed_id(prefix, "generate_spinner")}');
                            if (!btn || !spinner) return;
                            if (btn.dataset.mkLoadBound !== '1') {{
                                btn.addEventListener('click', function(){{
                                    if (btn.disabled) return;
                                    spinner.classList.add('active');
                                    btn.disabled = true;
                                }});
                                btn.dataset.mkLoadBound = '1';
                            }}
                            btn.classList.toggle('web-load-ready', {str(bool(class_name)).lower()});
                            btn.disabled = {str(loading).lower()};
                            spinner.classList.toggle('active', {str(loading).lower()});
                        }})();
                        """
                    )

            if cfg.get("key") == "web":
                @output(id=_prefixed_id(prefix, "fisher_run_state"))
                @render.ui
                def fisher_run_state():
                    score_state = pathway_score_cache.get() or {}
                    running = score_state.get("state") == "running"
                    metabolite_only = _metabolite_only_run()
                    return ui.TagList(ui.tags.script(f"""(() => {{
                        const progress=document.getElementById('{_prefixed_id(prefix, 'fisher_run_progress')}');
                        if(progress)progress.classList.toggle('active',{str(running).lower()});
                        const download=document.getElementById('{_prefixed_id(prefix, 'download_pathway_table')}');
                        if(download)download.disabled={str(metabolite_only).lower()};
                    }})();"""),
                        ui.div(score_state["status"], class_="pathway-catalogue-context") if metabolite_only else None,
                    )

            if cfg.get("key") == "web":
                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_table_sort")))
                def _handle_web_sort():
                    payload = _get_input_value(input, _prefixed_id(prefix, "pathway_table_sort")) or {}
                    col = str(payload.get("col") or "").lower()
                    numeric_cols = ({"prot_nes"} if protein_dataset.get() else set()) | {
                        f"ptm_nes_{i}" for i in range(len(processed_ptm_datasets.get()))
                    }
                    if col not in {"source", "pathway"} | numeric_cols:
                        return
                    current_col = web_sort_col.get()
                    if current_col not in {"source", "pathway"} | numeric_cols:
                        current_col = "prot_nes" if "prot_nes" in numeric_cols else "ptm_nes_0" if numeric_cols else "pathway"
                        web_sort_col.set(current_col)
                    current_dir = web_sort_dir.get()
                    if col == current_col:
                        web_sort_dir.set("desc" if current_dir == "asc" else "asc")
                    else:
                        web_sort_col.set(col)
                        web_sort_dir.set("desc" if col in numeric_cols else "asc")
                    if web_page is not None:
                        web_page.set(1)

            if cfg.get("key") == "web":
                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_filter_sources")))
                def _sync_web_filter_sources():
                    raw = _get_input_value(input, _prefixed_id(prefix, "pathway_filter_sources"))
                    selected: List[str] = []
                    canonical = {s.lower(): s for s in WEB_PATHWAY_SOURCES}
                    if isinstance(raw, (list, tuple, set)):
                        selected = [canonical.get(str(r).lower(), str(r)) for r in raw if r]
                    elif raw:
                        selected = [canonical.get(str(raw).lower(), str(raw))]
                    if web_filter_options is not None:
                        with reactive.isolate():
                            options = web_filter_options.get() or []
                        selected = [s for s in selected if s in options]
                    if not selected:
                        selected = list(WEB_PATHWAY_SOURCES)
                    if web_filter_selected is not None:
                        web_filter_selected.set(selected)
                    if web_filter_tick is not None:
                        try:
                            current = web_filter_tick.get() or 0
                        except Exception:
                            current = 0
                        web_filter_tick.set(current + 1)
                    if web_page is not None:
                        web_page.set(1)

            if cfg.get("key") == "web":
                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_id")))
                def _reset_web_page_for_search():
                    if web_page is not None:
                        web_page.set(1)

            if cfg.get("key") == "web":
                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_table_page_nav")))
                def _handle_web_page_nav():
                    if web_page is None:
                        return
                    payload = _get_input_value(input, _prefixed_id(prefix, "pathway_table_page_nav")) or {}
                    action = str(payload.get("action") or "").strip().lower()
                    current_page = max(1, int(web_page.get() or 1))
                    if action == "prev":
                        web_page.set(max(1, current_page - 1))
                    elif action == "next":
                        web_page.set(current_page + 1)

            if cfg.get("key") == "web":
                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "pathway_filter_refresh_evt")))
                def _sync_web_filter_refresh():
                    # Treat refresh as a manual bump to the tick used by the table render
                    if web_filter_tick is not None:
                        try:
                            current = web_filter_tick.get() or 0
                        except Exception:
                            current = 0
                        web_filter_tick.set(current + 1)
                    if web_filter_refresh_evt is not None:
                        try:
                            current = web_filter_refresh_evt.get() or 0
                        except Exception:
                            current = 0
                        web_filter_refresh_evt.set(current + 1)
                    if web_page is not None:
                        web_page.set(1)

            if cfg.get("key") == "web":
                @output(id=_prefixed_id(prefix, "pathway_catalogue_context"))
                @render.ui
                def pathway_catalogue_context():
                    fc_choices = _fc_choices()
                    fc_idx = state["fc_index"].get() or 1
                    if fc_idx < 1 or fc_idx > len(fc_choices):
                        fc_idx = 1
                    selected_fc = fc_choices[fc_idx - 1] if fc_choices else ""
                    multi = bool(collect_viewer_settings(cfg).get("temporal_mode"))
                    label = "Multi-Comparison" if multi else selected_fc.removeprefix("C:")
                    return ui.tags.span(label) if label else None

                @output(id=_prefixed_id(prefix, "pathway_table"))
                @render.ui
                def pathway_table():
                    if web_filter_tick is not None:
                        # Depend on tick so table refreshes when checkboxes change
                        _ = web_filter_tick.get()
                    fc_choices = _fc_choices()
                    fc_idx = state["fc_index"].get() or 1
                    if fc_idx < 1 or fc_idx > len(fc_choices):
                        fc_idx = 1
                    selected_fc = fc_choices[fc_idx - 1] if fc_choices and fc_idx >= 1 else ""
                    score_cache = pathway_score_cache.get() or {}
                    enrichment_settings = collect_viewer_settings(cfg)
                    enrichment_settings['active_fc_index'] = fc_idx
                    multi = bool(enrichment_settings.get('temporal_mode'))
                    displayed = representative_columns(fc_choices, enrichment_settings)
                    protein_option = protein_dataset.get()
                    ptm_options = processed_ptm_datasets.get()
                    selected_comparisons = set(displayed if multi else [selected_fc])

                    def has_selected_comparison(dataset):
                        columns = [name for name in dataset["headers"] if name.startswith("C:")]
                        measured = dataset.get("measured_comparison_indices", range(1, len(columns) + 1))
                        return any(name in selected_comparisons and index in measured
                                   for index, name in enumerate(columns, 1))

                    protein_comparison = bool(protein_option and has_selected_comparison(protein_option))
                    ptm_comparisons = [has_selected_comparison(dataset) for dataset in ptm_options]
                    source_score_maps, _ = cached_view(score_cache, selected_fc, multi, displayed)
                    source_score_maps = copy.deepcopy(source_score_maps)
                    for ptm_index, ptm_source in enumerate(ptm_options):
                        dataset_maps, _ = cached_view(score_cache, selected_fc, multi, displayed, ptm_source['dataset_id'])
                        for source_key, pathway_scores in dataset_maps.items():
                            for pathway_key, dataset_score in pathway_scores.items():
                                entry = source_score_maps.setdefault(source_key, {}).setdefault(pathway_key, dict(dataset_score))
                                entry[f'ptm_nes_{ptm_index}'] = dataset_score.get('phos_nes')
                                entry[f'ptm_comparison_{ptm_index}'] = dataset_score.get('phos_comparison')
                                entry[f'ptm_result_{ptm_index}'] = dataset_score.get('phos_result')
                    species_key, species_info = _resolve_species(input_species_selection())
                    species_label = species_info.get("label") or species_key
                    species_full = species_info.get("species") or species_label
                    options = _load_wikipathways_catalog(species_label, fallback=species_full)
                    cst_options = get_cst_pathway_catalog(Path(BASE_DIR))
                    species_code = species_info.get("code", "")
                    kegg_options = _get_kegg_pathway_options_for_species(species_code)
                    kegg_rows: List[Dict[str, Any]] = []
                    for opt in kegg_options:
                        species_id = f"{species_code}{opt['digits']}"
                        kegg_rows.append(
                            {
                                "id": species_id,
                                "pathway": opt["name"],
                                "source": "KEGG",
                                "prot_nes": None,
                                "phos_nes": None,
                            }
                        )
                    wp_rows: List[Dict[str, str]] = []
                    if not options:
                        if not kegg_rows:
                            return ui.div({"class": "pathway-search-empty"}, "No pathway catalogue found for this species.")
                    else:
                        wp_rows = [
                            {
                                "id": str(opt.get("id") or "").strip(),
                                "pathway": str(opt.get("name") or "").strip(),
                                "source": "WikiPathways",
                                "species": str(opt.get("species") or ""),
                                "prot_nes": None,
                                "phos_nes": None,
                            }
                            for opt in options
                            if opt.get("id") and opt.get("name")
                        ]
                    cst_rows: List[Dict[str, Any]] = [
                        {
                            "id": str(opt.get("id") or "").strip(),
                            "pathway": str(opt.get("name") or "").strip(),
                            "source": "CST",
                            "has_save_file": bool(opt.get("has_save_file")),
                            "has_saved_edges": bool(opt.get("has_saved_edges")),
                            "has_saved_textboxes": bool(opt.get("has_saved_textboxes")),
                            "prot_nes": None,
                            "phos_nes": None,
                        }
                        for opt in cst_options
                        if opt.get("id") and opt.get("name")
                    ]
                    query = (str(_get_input_value(input, _prefixed_id(prefix, "pathway_id"))) or "").strip()
                    combined_rows: List[Dict[str, Any]] = []
                    pattern = None
                    if query:
                        try:
                            pattern = re.compile(query, re.IGNORECASE)
                        except re.error:
                            return ui.div({"class": "pathway-search-error"}, "Invalid regex pattern")
                    for opt in wp_rows:
                        search_target = f"{opt['id']} | {opt['pathway']} | {opt.get('species', '')} | {opt['source']}"
                        if pattern and not pattern.search(search_target):
                            continue
                        combined_rows.append(dict(opt))
                    for opt in kegg_rows:
                        search_target = f"{opt['id']} | {opt['pathway']} | {opt['source']}"
                        if pattern and not pattern.search(search_target):
                            continue
                        combined_rows.append(opt)
                    for opt in cst_rows:
                        search_target = f"{opt['id']} | {opt['pathway']} | {opt['source']}"
                        if pattern and not pattern.search(search_target):
                            continue
                        combined_rows.append(dict(opt))
                    available_sources = list(WEB_PATHWAY_SOURCES)
                    if web_filter_options is not None:
                        web_filter_options.set(available_sources)
                    raw_selected = _get_input_value(input, _prefixed_id(prefix, "pathway_filter_sources"))
                    selected_sources: Optional[List[str]] = None
                    if isinstance(raw_selected, (list, tuple, set)):
                        selected_sources = [str(s) for s in raw_selected if s]
                    elif isinstance(raw_selected, str) and raw_selected:
                        selected_sources = [str(raw_selected)]
                    if selected_sources is None and web_filter_selected is not None:
                        try:
                            selected_sources = web_filter_selected.get()
                        except Exception:
                            selected_sources = None
                    if selected_sources is None:
                        selected_sources = available_sources
                    selected_sources = [s for s in (selected_sources or []) if s in available_sources]
                    if not selected_sources:
                        selected_sources = available_sources
                        if web_filter_selected is not None:
                            web_filter_selected.set(selected_sources)
                    if selected_sources:
                        selected_lower = {s.lower() for s in selected_sources}
                        combined_rows = [row for row in combined_rows if str(row.get("source", "")).lower() in selected_lower]

                    if isinstance(source_score_maps, dict):
                        for row in combined_rows:
                            source_key = str(row.get("source", "")).strip().lower()
                            pid = str(row.get("id", "")).strip().lower()
                            source_map = source_score_maps.get(source_key, {})
                            score_entry = source_map.get(pid) if isinstance(source_map, dict) else None
                            if not isinstance(score_entry, dict):
                                continue
                            row.update(score_entry)
                    if not combined_rows:
                        return ui.div({"class": "pathway-search-empty"}, "No pathways matched your search.")
                    sort_col = (web_sort_col.get() or "prot_nes") if web_sort_col else "prot_nes"
                    sort_dir = (web_sort_dir.get() or "desc") if web_sort_dir else "desc"
                    numeric_fields = (["prot_nes"] if protein_option else []) + [
                        f"ptm_nes_{i}" for i in range(len(ptm_options))
                    ]
                    if sort_col not in {"source", "pathway", *numeric_fields}:
                        sort_col, sort_dir = (numeric_fields[0], "desc") if numeric_fields else ("pathway", "asc")
                    field = sort_col
                    def _pathway_name_sort_key(row: Dict[str, Any]) -> Tuple[int, str]:
                        pathway_name = str(row.get("pathway", "")).strip().lower()
                        starts_with_number = bool(pathway_name) and pathway_name[0].isdigit()
                        return (1 if starts_with_number else 0, pathway_name)

                    if field in numeric_fields:
                        ascending = sort_dir == "asc"

                        def _numeric_sort_key(row: Dict[str, Any]) -> Tuple[int, float, float, Tuple[int, str]]:
                            raw_val = row.get(field)
                            parsed_val: Optional[float] = None
                            if raw_val not in (None, ""):
                                try:
                                    parsed_val = float(raw_val)
                                except (TypeError, ValueError):
                                    parsed_val = None
                            if parsed_val is None:
                                # Missing values always sort after real pathway statistics.
                                missing_rank = 1
                                sort_val = 0.0
                            else:
                                missing_rank = 0
                                sort_val = abs(parsed_val) if ascending else -abs(parsed_val)
                            secondary = 0.0
                            return (missing_rank, sort_val, secondary, _pathway_name_sort_key(row))

                        combined_rows.sort(key=_numeric_sort_key)
                    else:
                        reverse = sort_dir == "desc"
                        combined_rows.sort(
                            key=lambda r: (
                                str(r.get(field, "")).lower(),
                                _pathway_name_sort_key(r),
                            ),
                            reverse=reverse,
                        )
                    rows_per_page = 20
                    total_rows = len(combined_rows)
                    total_pages = max(1, math.ceil(total_rows / rows_per_page))
                    current_page = max(1, int(web_page.get() or 1)) if web_page is not None else 1
                    current_page = min(current_page, total_pages)
                    page_start = (current_page - 1) * rows_per_page
                    page_end = page_start + rows_per_page
                    page_rows = combined_rows[page_start:page_end]
                    # Row clicks update the highlight locally. Use the saved choice
                    # on table rebuilds without resetting scroll on every click.
                    with reactive.isolate():
                        active_value = str(web_selected_id.get() or "").strip().lower()
                        active_source = str(web_selected_source.get() or "").strip().lower()
                    def _fmt_metric(raw: Any, digits: int = 4) -> str:
                        if raw is None or raw == "":
                            return ""
                        try:
                            return f"{float(raw):.{digits}g}"
                        except (TypeError, ValueError):
                            return str(raw)

                    table_rows: List[Any] = []
                    def _metric_title(entry, prefix_name, label, comparison_available):
                        score_key = prefix_name + '_nes' if prefix_name == 'prot' else 'ptm_nes_' + prefix_name.removeprefix('ptm_')
                        comparison_key = prefix_name + '_comparison' if prefix_name == 'prot' else 'ptm_comparison_' + prefix_name.removeprefix('ptm_')
                        result_key = prefix_name + '_result' if prefix_name == 'prot' else 'ptm_result_' + prefix_name.removeprefix('ptm_')
                        detail = entry.get(result_key) or {}
                        if not comparison_available:
                            status = "The dataset does not measure the selected comparison."
                        elif not detail and entry.get("source") == "CST" and score_cache.get("state") == "complete":
                            status = "No stored CST protein mappings for the selected species."
                        else:
                            status = {
                                "scored": "Scored",
                                "insufficient_measured_genes": "Fewer than 10 distinct measured pathway genes.",
                                "no_valid_measurements": "No usable measurements mapped to genes for this comparison.",
                                "undefined_raw_ES": "Enrichment could not be calculated from these measurements and background.",
                                "insufficient_bootstrap_support": "Insufficient resampling support for a normalized score.",
                                "undefined_normalization_denominator": "A normalization factor could not be calculated.",
                                "undefined_NES": "A normalized score could not be calculated.",
                            }.get(detail.get("status"), (
                                "No enrichment result for this pathway."
                                if score_cache.get("state") == "complete"
                                else score_cache.get("status") or "Unavailable"
                            ))
                        return (f"Native NES: {_fmt_metric(entry.get(score_key), 6) or 'Unavailable'}\n"
                                f"Dataset: {label}\n"
                                f"Comparison: {entry.get(comparison_key) or ('Multi-Comparison' if multi else selected_fc)}\n"
                                f"Measured genes: {detail.get('measured_genes', 'NA')}\n"
                                f"Measured PTMs: {detail.get('measured_PTMs', 'NA')}\n"
                                f"Status: {status}\n"
                                "Exploratory ranking; NES sign is not activation/inhibition.")

                    for entry in page_rows:
                        selected = bool(active_value and active_value == str(entry["id"]).strip().lower()
                                        and active_source == str(entry.get("source", "")).strip().lower())
                        table_rows.append(
                            ui.tags.tr(
                                {
                                    "data-value": entry["id"],
                                    "data-source": entry.get("source", ""),
                                    "data-name": entry.get("pathway", ""),
                                    "data-pathway-full-name": entry.get("pathway", ""),
                                    "class": "table-active" if selected else "",
                                    "aria-selected": "true" if selected else "false",
                                    "onclick": (
                                        "(() => {"
                                        "const row=this;"
                                        "const table=row.closest('table');"
                                        "if(table){table.querySelectorAll('tbody tr.table-active').forEach((el)=>{el.classList.remove('table-active');el.setAttribute('aria-selected','false');});}"
                                        "row.classList.add('table-active');"
                                        "row.setAttribute('aria-selected','true');"
                                        "const data={value:this.dataset.value,source:this.dataset.source||'wikipathways',name:this.dataset.name||''};"
                                        f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_id_choice')}', data, {{priority:'event'}});"
                                        f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_source_choice')}', data.source, {{priority:'event'}});"
                                        "})();"
                                    ),
                                },
                                ui.tags.td(entry["source"]),
                                ui.tags.td(
                                    ui.tags.div(
                                        {},
                                        entry["pathway"],
                                    ),
                                    ui.tags.small({"style": "color:#6b7280;"}, entry["id"]),
                                ),
                                ui.tags.td(_fmt_metric(entry.get("prot_nes"), 5),
                                           title=_metric_title(entry, "prot", "Protein abundance", protein_comparison))
                                if protein_option else None,
                                *(ui.tags.td(_fmt_metric(entry.get(f"ptm_nes_{i}"), 5),
                                             title=_metric_title(entry, f"ptm_{i}", d['name'], ptm_comparisons[i]))
                                  for i, d in enumerate(ptm_options)),
                            )
                        )
                    source_arrow = "▲" if sort_col == "source" and sort_dir == "asc" else ("▼" if sort_col == "source" else "")
                    pathway_arrow = "▲" if sort_col == "pathway" and sort_dir == "asc" else ("▼" if sort_col == "pathway" else "")
                    prot_q_arrow = "▲" if sort_col == "prot_nes" and sort_dir == "asc" else ("▼" if sort_col == "prot_nes" else "")
                    page_nav_input_id = _prefixed_id(prefix, "pathway_table_page_nav")
                    table_id = _prefixed_id(prefix, "pathway_table_element")

                    def _pagination_controls(location: str) -> Any:
                        prev_attrs: Dict[str, Any] = {
                            "type": "button",
                            "class": "btn btn-outline-secondary btn-sm",
                            "onclick": (
                                f"Shiny.setInputValue('{page_nav_input_id}', "
                                "{action:'prev', ts:Date.now()}, {priority:'event'});"
                            ),
                        }
                        next_attrs: Dict[str, Any] = {
                            "type": "button",
                            "class": "btn btn-outline-secondary btn-sm",
                            "onclick": (
                                f"Shiny.setInputValue('{page_nav_input_id}', "
                                "{action:'next', ts:Date.now()}, {priority:'event'});"
                            ),
                        }
                        if current_page <= 1:
                            prev_attrs["disabled"] = True
                        if current_page >= total_pages:
                            next_attrs["disabled"] = True
                        return ui.div(
                            {
                                "class": f"pathway-table-pagination pathway-table-pagination-{location}",
                                "style": "display:flex; align-items:center; justify-content:space-between; gap:12px; margin:8px 0;",
                            },
                            ui.tags.div(
                                {"style": "color:#4b5563; font-size:0.9rem;"},
                                f"Showing {page_start + 1}-{min(page_end, total_rows)} of {total_rows}",
                            ),
                            ui.tags.div(
                                {"style": "display:flex; align-items:center; gap:8px;"},
                                ui.tags.button("Previous", prev_attrs),
                                ui.tags.span(
                                    {"style": "min-width:92px; text-align:center; color:#374151; font-size:0.9rem;"},
                                    f"Page {current_page} / {total_pages}",
                                ),
                                ui.tags.button("Next", next_attrs),
                            ),
                        )

                    table = ui.tags.table(
                        {
                            "id": table_id,
                            "class": "table table-sm table-hover pathway-table",
                            "style": f"--pathway-nes-columns: {len(numeric_fields)};",
                        },
                        ui.tags.thead(
                            ui.tags.tr(
                                ui.tags.th(
                                    {"style": "cursor:pointer;", "onclick": f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_table_sort')}', {{col:'source', ts:Date.now()}}, {{priority:'event'}});"},
                                    ui.tags.span("Source"),
                                    ui.tags.span(f" {source_arrow}" if source_arrow else ""),
                                ),
                                ui.tags.th(
                                    {"style": "cursor:pointer;", "onclick": f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_table_sort')}', {{col:'pathway', ts:Date.now()}}, {{priority:'event'}});"},
                                    ui.tags.span("Pathway"),
                                    ui.tags.span(f" {pathway_arrow}" if pathway_arrow else ""),
                                ),
                                ui.tags.th(
                                    {
                                        "style": "cursor:pointer;",
                                        "title": "Protein native NES (normalized enrichment score). Sorted by absolute magnitude.",
                                        "onclick": f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_table_sort')}', {{col:'prot_nes', ts:Date.now()}}, {{priority:'event'}});",
                                        "aria-sort": "ascending" if sort_col == "prot_nes" and sort_dir == "asc" else ("descending" if sort_col == "prot_nes" else "none"),
                                    },
                                    ui.tags.span("Protein NES"),
                                    ui.tags.span(f" {prot_q_arrow}" if prot_q_arrow else ""),
                                ) if protein_option else None,
                                *(ui.tags.th({"style":"cursor:pointer;", "title":f"{d['name']} native NES (normalized enrichment score). Sorted by absolute magnitude.",
                                    "onclick":f"Shiny.setInputValue('{_prefixed_id(prefix, 'pathway_table_sort')}', {{col:'ptm_nes_{i}', ts:Date.now()}}, {{priority:'event'}});",
                                    "aria-sort":"ascending" if sort_col==f"ptm_nes_{i}" and sort_dir=="asc" else ("descending" if sort_col==f"ptm_nes_{i}" else "none")},
                                    ui.tags.span(f"{d['name']} NES"),
                                    ui.tags.span(" ▲" if sort_dir=="asc" else " ▼") if sort_col==f"ptm_nes_{i}" else None)
                                  for i,d in enumerate(ptm_options)),
                            )
                        ),
                        ui.tags.tbody(*table_rows),
                    )
                    return ui.TagList(
                        _pagination_controls("top"),
                        ui.div(
                            table,
                            class_="pathway-table-scroll",
                            role="region",
                            tabindex="0",
                            **{"aria-label": "Pathway catalogue table"},
                        ),
                        _pagination_controls("bottom"),
                        ui.tags.script(
                            f"""
                            (function(){{
                                const table = document.getElementById('{table_id}');
                                if(!table) return;
                                const tooltipId = '{table_id}_hover_tooltip';
                                let tooltip = document.getElementById(tooltipId);
                                if(!tooltip){{
                                    tooltip = document.createElement('div');
                                    tooltip.id = tooltipId;
                                    tooltip.className = 'pathway-table-hover-tooltip';
                                    document.body.appendChild(tooltip);
                                }}
                                let hoverTimer = null;
                                let activeRow = null;
                                let lastX = 0;
                                let lastY = 0;

                                const hideTooltip = () => {{
                                    if (hoverTimer) {{
                                        clearTimeout(hoverTimer);
                                        hoverTimer = null;
                                    }}
                                    activeRow = null;
                                    tooltip.style.display = 'none';
                                }};

                                const positionTooltip = (x, y) => {{
                                    const margin = 14;
                                    const maxLeft = window.innerWidth - tooltip.offsetWidth - margin;
                                    const maxTop = window.innerHeight - tooltip.offsetHeight - margin;
                                    const left = Math.max(margin, Math.min(x + 16, maxLeft));
                                    const top = Math.max(margin, Math.min(y + 18, maxTop));
                                    tooltip.style.left = left + 'px';
                                    tooltip.style.top = top + 'px';
                                }};

                                const scheduleTooltip = (row) => {{
                                    hideTooltip();
                                    if (!row) return;
                                    const fullName = row.getAttribute('data-pathway-full-name') || '';
                                    if (!fullName) return;
                                    activeRow = row;
                                    hoverTimer = window.setTimeout(() => {{
                                        if (activeRow !== row) return;
                                        tooltip.textContent = fullName;
                                        tooltip.style.display = 'block';
                                        positionTooltip(lastX, lastY);
                                    }}, 500);
                                }};

                                table.addEventListener('click', (ev) => {{
                                    const row = ev.target.closest('tr');
                                    if(!row || !row.dataset.value) return;
                                    hideTooltip();
                                }});
                                table.addEventListener('mousemove', (ev) => {{
                                    lastX = ev.clientX;
                                    lastY = ev.clientY;
                                    const row = ev.target.closest('tbody tr[data-pathway-full-name]');
                                    if (row !== activeRow) {{
                                        scheduleTooltip(row);
                                        return;
                                    }}
                                    if (tooltip.style.display === 'block') {{
                                        positionTooltip(lastX, lastY);
                                    }}
                                }});
                                table.addEventListener('mouseleave', hideTooltip);
                                table.addEventListener('mousedown', hideTooltip);
                                window.addEventListener('scroll', hideTooltip, true);
                                window.addEventListener('resize', hideTooltip);
                                document.addEventListener('keydown', hideTooltip);
                                document.addEventListener('mousedown', (ev) => {{
                                    if (!table.contains(ev.target)) hideTooltip();
                                }});
                            }})();
                            """
                        ),
                    )

                @reactive.Effect
                @reactive.event(getattr(input, _prefixed_id(prefix, "download_pathway_table")))
                def _download_pathway_table():
                    if _metabolite_only_run():
                        return
                    fc_choices = _fc_choices()
                    fc_idx = state["fc_index"].get() or 1
                    if fc_idx < 1 or fc_idx > len(fc_choices):
                        fc_idx = 1
                    selected_fc = fc_choices[fc_idx - 1] if fc_choices and fc_idx >= 1 else ""
                    score_cache = pathway_score_cache.get() or {}
                    enrichment_settings = collect_viewer_settings(cfg)
                    enrichment_settings['active_fc_index'] = fc_idx
                    multi = bool(enrichment_settings.get('temporal_mode'))
                    displayed = representative_columns(fc_choices, enrichment_settings)
                    ptm_options = score_cache.get('ptm_datasets', [])
                    _, entries = cached_view(score_cache, selected_fc, multi, displayed)
                    rows_by_path = {(e['pathway_source'],e['pathway_id']):{
                        'pathway_source':e['pathway_source'],'pathway_id':e['pathway_id'],'name':e['name'],
                        'summary_kind':'maximum_absolute_individual_NES' if multi else 'individual_NES',
                        'prot_nes':e.get('prot_nes'),'prot_comparison':e.get('prot_comparison'),
                        'prot_status':(e.get('prot_result') or {}).get('status'),
                        'prot_measured_genes':(e.get('prot_result') or {}).get('measured_genes')}
                        for e in entries}
                    columns = ['pathway_source','pathway_id','name','summary_kind','prot_nes','prot_comparison','prot_status','prot_measured_genes']
                    for i,dataset in enumerate(ptm_options):
                        _, ptm_entries = cached_view(score_cache, selected_fc, multi, displayed, dataset['id'])
                        stem=f'ptm_{i}'
                        columns.extend([stem+'_dataset_id',stem+'_dataset_name',stem+'_nes',stem+'_comparison',stem+'_status',stem+'_measured_genes',stem+'_measured_PTMs'])
                        for entry in ptm_entries:
                            key=(entry['pathway_source'],entry['pathway_id'])
                            row=rows_by_path.setdefault(key,dict(pathway_source=key[0],pathway_id=key[1],name=entry['name'],summary_kind='maximum_absolute_individual_NES' if multi else 'individual_NES'))
                            detail=entry.get('phos_result') or {}
                            row.update({stem+'_dataset_id':dataset['id'],stem+'_dataset_name':dataset['name'],
                                stem+'_nes':entry.get('phos_nes'),stem+'_comparison':entry.get('phos_comparison'),
                                stem+'_status':detail.get('status'),stem+'_measured_genes':detail.get('measured_genes'),
                                stem+'_measured_PTMs':detail.get('measured_PTMs')})
                    rows=list(rows_by_path.values())
                    buffer = io.StringIO()
                    writer = csv.DictWriter(buffer, fieldnames=columns, extrasaction="ignore")
                    writer.writeheader()
                    for row in rows:
                        safe_row = {
                            key: _neutralize_spreadsheet_formula_cell(row.get(key))
                            for key in columns
                        }
                        writer.writerow(safe_row)
                    _send_custom_message_safe(
                        "download_payload",
                        {
                            "filename": "web_pathway_table.csv",
                            "content": buffer.getvalue(),
                            "mime_type": "text/csv;charset=utf-8",
                        },
                    )

                @output(id=_prefixed_id(prefix, "selected_pathway_label"))
                @render.text
                def selected_pathway_label():
                    label = web_selected_label.get() if web_selected_label else ""
                    if not label:
                        raw_value = (str(_get_input_value(input, _prefixed_id(prefix, "pathway_id"))) or "").strip()
                        if raw_value:
                            if cfg.get("key") == "web":
                                source_hint = str(_get_input_value(input, _prefixed_id(prefix, "pathway_source_choice")) or "wikipathways").strip().upper() or "WIKIPATHWAYS"
                            else:
                                source_hint = "KEGG"
                            label = f"{source_hint}: {raw_value}"
                    return label or "Selected: none"

        @output(id=_prefixed_id(prefix, "gradient_preview"))
        @render.ui
        def gradient_preview():
            style, labels = _gradient_preview_style_and_labels()
            if not labels:
                labels = ["-2", "0", "2"]
            return ui.div(
                {"class": "gradient-preview", "style": style},
                *[ui.tags.span(label) for label in labels],
            )

        @output(id=_prefixed_id(prefix, "fc_selector"))
        @render.ui
        def fc_selector():
            choices = _fc_choices()
            if not choices:
                return ui.div({"style": "font-size:12px; color:#666;"}, "No comparison columns available yet.")
            # A selection updates the pending comparison without rebuilding its input control.
            with reactive.isolate():
                current_idx = state["fc_index"].get() or 1
            if current_idx > len(choices):
                current_idx = 1
                state["fc_index"].set(current_idx)
            select_choices = {str(i + 1): label for i, label in enumerate(choices)}
            return ui.input_select(
                _prefixed_id(prefix, "fc_select"),
                "Fold-change column",
                choices=select_choices,
                selected=str(current_idx),
            )

        @reactive.Effect
        @reactive.event(getattr(input, _prefixed_id(prefix, "fc_select")))
        def _sync_fc_choice():
            val = _get_input_value(input, _prefixed_id(prefix, "fc_select"))
            choices = _fc_choices()
            if not choices:
                return
            try:
                idx = int(val)
            except Exception:
                idx = 1
            idx = max(1, min(idx, len(choices)))
            state["fc_index"].set(idx)

        def _save_colors_from_settings(outline=False, labels=False):
            current = state["json"].get()
            if not current:
                return
            try:
                settings_override = collect_viewer_settings(cfg)
                current_settings = (current.get("general_data") or {}).get("settings") or {}
                rows = []
                if labels:
                    # Commit only the label colors; both gradients stay as this pathway last saved them.
                    action = _get_input_value(input, "settings_apply_label_colors")
                    settings_override["label_color_rules"] = normalize_label_color_rules(
                        action.get("config") if isinstance(action, dict) else None
                    )
                    saved_node_stops = _normalize_gradient_stops_with_fallback(current_settings.get("gradient_stops"))
                    settings_override["gradient_stops"] = saved_node_stops
                    settings_override["negative_color"] = tuple(saved_node_stops[0]["color"])
                    settings_override["positive_color"] = tuple(saved_node_stops[-1]["color"])
                    settings_override["max_negative"] = float(saved_node_stops[0]["value"])
                    settings_override["max_positive"] = float(saved_node_stops[-1]["value"])
                    settings_override["outline_use_node_gradient"] = bool(current_settings.get("outline_use_node_gradient", True))
                    settings_override["outline_gradient_stops"] = _normalize_gradient_stops_with_fallback(
                        current_settings.get("outline_gradient_stops")
                    )
                    settings_override["use_black_protein_outlines"] = bool(current_settings.get("use_black_protein_outlines", False))
                else:
                    action_id = "settings_apply_outline_gradient" if outline else "settings_apply_gradient"
                    action = _get_input_value(input, action_id)
                    rows = _normalize_gradient_stop_entries(action.get("rows") if isinstance(action, dict) else None)
                    if len(rows) < 2:
                        return
                if outline:
                    settings_override["outline_gradient_stops"] = rows
                    settings_override["outline_use_node_gradient"] = _to_bool(
                        _get_input_value(input, "settings_outline_use_node_gradient"),
                        bool(current_settings.get("outline_use_node_gradient", True)),
                    )
                    # Keep the saved node gradient intact while committing only
                    # the outline draft from this button.
                    saved_node_stops = _normalize_gradient_stops_with_fallback(current_settings.get("gradient_stops"))
                    settings_override["gradient_stops"] = saved_node_stops
                    settings_override["negative_color"] = tuple(saved_node_stops[0]["color"])
                    settings_override["positive_color"] = tuple(saved_node_stops[-1]["color"])
                    settings_override["max_negative"] = float(saved_node_stops[0]["value"])
                    settings_override["max_positive"] = float(saved_node_stops[-1]["value"])
                    settings_override["use_black_protein_outlines"] = (
                        bool(current_settings.get("use_black_protein_outlines", False))
                        if settings_override["outline_use_node_gradient"] else False
                    )
                elif not labels:
                    settings_override["gradient_stops"] = rows
                    settings_override["negative_color"] = tuple(rows[0]["color"])
                    settings_override["positive_color"] = tuple(rows[-1]["color"])
                    settings_override["max_negative"] = float(rows[0]["value"])
                    settings_override["max_positive"] = float(rows[-1]["value"])
                    # The node button must not commit unsaved outline edits.
                    settings_override["outline_use_node_gradient"] = bool(current_settings.get("outline_use_node_gradient", True))
                    settings_override["outline_gradient_stops"] = _normalize_gradient_stops_with_fallback(
                        current_settings.get("outline_gradient_stops")
                    )
                    settings_override["use_black_protein_outlines"] = bool(current_settings.get("use_black_protein_outlines", False))
                color_override = _color_override_from_settings(settings_override)
                payload = copy.deepcopy(current)
                _apply_color_metadata(payload, color_override)
                if is_ks_bookmark:
                    ctx = _ks_context()
                    mode = _ks_mode_value()
                    selection = str(_get_input_value(input, _prefixed_id(prefix, "ks_choice")) or "")
                    payload["_bookmark_key"] = cfg.get("key", prefix)
                    payload["_persist_token"] = _ks_stable_persist_token(selection, mode, ctx, settings_override)
                else:
                    payload["_persist_token"] = time.time()
                state["json"].set(payload)
                if outline:
                    session.send_input_message(
                        "settings_outline_gradient_stops_json",
                        {"value": json.dumps({"rows": rows})},
                    )
                    session.send_input_message(
                        "settings_outline_use_node_gradient_saved",
                        {"value": bool(settings_override["outline_use_node_gradient"])},
                    )
                elif not labels:  # The label commit effect saves the label colors once for all bookmarks.
                    session.send_input_message(
                        "settings_gradient_stops_json",
                        {"value": json.dumps({"rows": rows})},
                    )
            except Exception as exc:
                print(f"Warning: failed to apply gradient settings for bookmark {prefix}: {exc}")

        @reactive.Effect
        @reactive.event(input.settings_apply_gradient)
        def _apply_node_gradient_settings():
            _save_colors_from_settings(outline=False)

        @reactive.Effect
        @reactive.event(input.settings_apply_outline_gradient)
        def _apply_outline_gradient_settings():
            _save_colors_from_settings(outline=True)

        @reactive.Effect
        @reactive.event(input.settings_apply_label_colors)
        def _apply_label_color_settings():
            _save_colors_from_settings(labels=True)

        if DEBUG_UI_ENABLED:
            @reactive.Effect
            @reactive.event(input.settings_debug_mode)
            def _sync_debug_mode():
                current = state["json"].get()
                if not current:
                    return
                try:
                    debug_mode = _to_bool(_get_input_value(input, "settings_debug_mode"), False)
                    payload = copy.deepcopy(current)
                    general_settings = payload.setdefault("general_data", {}).setdefault("settings", {})
                    general_settings["debug_mode"] = debug_mode
                    if is_ks_bookmark:
                        settings_override = collect_viewer_settings(cfg)
                        ctx = _ks_context()
                        mode = _ks_mode_value()
                        selection = str(_get_input_value(input, _prefixed_id(prefix, "ks_choice")) or "")
                        payload["_bookmark_key"] = cfg.get("key", prefix)
                        payload["_persist_token"] = _ks_stable_persist_token(selection, mode, ctx, settings_override)
                    else:
                        payload["_persist_token"] = time.time()
                    state["json"].set(payload)
                except Exception as exc:
                    print(f"Warning: failed to sync debug mode for bookmark {prefix}: {exc}")

        @reactive.Effect
        @reactive.event(getattr(input, _prefixed_id(prefix, "spawn_protboxes")))
        def _spawn_protboxes():
            if cfg.get("key") != "figure":
                return
            raw = _get_input_value(input, _prefixed_id(prefix, "spawn_protboxes_ids")) or ""
            requests: List[Dict[str, Any]] = []
            for part in re.split(r"[,\n]+", str(raw)):
                cleaned = part.strip()
                if cleaned:
                    accession_field, separator, site_field = cleaned.rpartition("_")
                    if separator:
                        sites = parse_site_positions(site_field)
                        accessions = [value.strip() for value in accession_field.split(";") if value.strip()]
                        if not sites or not accessions:
                            state["status"].set(f"Invalid UniProt/PTM entry: {cleaned}")
                            return
                        requests.append({"accessions": accessions, "sites": sites})
                    else:
                        accessions = [value.strip() for value in cleaned.split(";") if value.strip()]
                        requests.append({"accessions": accessions, "sites": None})
            if not requests:
                state["status"].set("No Uniprot IDs provided.")
                return
            current = state["json"].get()
            if not current:
                state["status"].set("Canvas not ready. Click Clear Canvas first.")
                return
            payload = copy.deepcopy(current)
            prot_data = payload.setdefault("protein_data", {})
            # Imported or restored pathways may store these collections as tuples.
            # Add Objects mutates them, so give this payload its own mutable lists.
            protboxes = list(payload.get("protbox_data") or [])
            payload["protbox_data"] = protboxes
            arrows = list(payload.get("arrows") or [])
            payload["arrows"] = arrows
            existing_ids = {str(pb.get("protbox_id")) for pb in protboxes}
            catalog_info = payload.get("_global_protein_catalog") or _current_global_catalog_info()
            current_ctx = _ks_context(include_all_ptms=True)
            current_settings = collect_viewer_settings(cfg)
            protein_rows_by_uniprot = {
                normalize_uniprot(uid): (uid, row)
                for uid, row in (current_ctx.get("prot_rows_by_uniprot") or {}).items()
                if normalize_uniprot(uid)
            }
            ptm_rows_by_uniprot = current_ctx.get("ptms_by_uniprot") or {}

            def _catalog_lookup(uniprot: str) -> Dict[str, Any]:
                if not isinstance(catalog_info, dict):
                    return {}
                cat_map = catalog_info.get("protein_catalog")
                if not isinstance(cat_map, dict):
                    path = catalog_info.get("path")
                    if path and os.path.exists(path):
                        try:
                            with open(path, "r", encoding="utf-8") as fh:
                                cat_payload = json.load(fh)
                            cat_map = cat_payload.get("protein_catalog", {})
                            if isinstance(cat_map, dict):
                                catalog_info["protein_catalog"] = cat_map
                        except Exception:
                            cat_map = {}
                if isinstance(cat_map, dict) and uniprot in cat_map:
                    return cat_map.get(uniprot) or {}
                return {}

            def _resolve_protein_entry(uniprot: str) -> Dict[str, Any]:
                existing_entry = payload.get("protein_data", {}).get(uniprot) if isinstance(payload, dict) else None
                cat_entry = _catalog_lookup(uniprot)
                base_entry: Dict[str, Any] = {}
                if isinstance(existing_entry, dict):
                    base_entry = copy.deepcopy(existing_entry)
                elif isinstance(cat_entry, dict) and cat_entry:
                    base_entry = copy.deepcopy(cat_entry)
                if not base_entry:
                    if PTM_ONLY_PROTEIN_COLUMN in current_ctx["prot_headers"]:
                        base_entry = _make_protein_entry(uniprot, {}, current_ctx, current_settings, {})
                    else:
                        base_entry = {"label": uniprot, "gene_symbol": uniprot, "PTMs": {}}
                else:
                    # If existing PTMs are empty but catalog has them, merge them in
                    base_ptms = base_entry.get("PTMs") if isinstance(base_entry, dict) else {}
                    cat_ptms = cat_entry.get("PTMs") if isinstance(cat_entry, dict) else {}
                    if (not base_ptms or len(base_ptms) == 0) and isinstance(cat_ptms, dict) and cat_ptms:
                        base_entry["PTMs"] = copy.deepcopy(cat_ptms)
                return base_entry

            start_x, start_y = 80, 120
            layout_mode = str(_get_input_value(input, _prefixed_id(prefix, "spawn_layout_mode")) or "grid").lower()
            grid_step_x = _to_float(_get_input_value(input, _prefixed_id(prefix, "spawn_grid_x")), 75) or 75
            grid_step_y = _to_float(_get_input_value(input, _prefixed_id(prefix, "spawn_grid_y")), 45) or 45
            grid_max_per_row = max(1, int(_to_float(_get_input_value(input, _prefixed_id(prefix, "spawn_grid_row")), 5) or 5))
            added = 0
            available_ptm_total = 0
            selected_ptm_total = 0
            # Layout helpers
            def _append_protbox(request: Dict[str, Any], idx: int, x: float, y: float) -> None:
                nonlocal added, available_ptm_total, selected_ptm_total
                pb_id = f"user_pb_{len(protboxes) + added + 1}"
                while pb_id in existing_ids:
                    added += 1
                    pb_id = f"user_pb_{len(protboxes) + added + 1}"
                accessions = list(request.get("accessions") or [])
                resolved_entries = [(uni, _resolve_protein_entry(uni)) for uni in accessions]
                requested_sites = set(request.get("sites") or [])
                def matching_ptms(entry):
                    ptms = entry.get("PTMs") if isinstance(entry, dict) else {}
                    if not isinstance(ptms, dict):
                        return {}
                    if not requested_sites:
                        return ptms
                    return {
                        key: ptm for key, ptm in ptms.items()
                        if isinstance(ptm, dict) and requested_sites.intersection(
                            set(ptm.get("site_positions") or parse_site_positions(ptm.get("label") or key))
                        )
                    }
                def rows_for_accession(uniprot):
                    match = protein_rows_by_uniprot.get(normalize_uniprot(uniprot))
                    dataset_uid = match[0] if match else uniprot
                    rows = ptm_rows_by_uniprot.get(normalize_uniprot(uniprot)) or ptm_rows_by_uniprot.get(normalize_uniprot(dataset_uid)) or []
                    if not rows:
                        ptm_headers = current_ctx.get("ptm_headers") or []
                        ptm_id_column = ptm_headers[0] if ptm_headers else None
                        wanted = normalize_uniprot(uniprot)
                        if ptm_id_column and wanted:
                            for raw_row in current_ctx.get("ptm_rows") or []:
                                row = dict(zip(ptm_headers, raw_row))
                                source_id = str(row.get(ptm_id_column) or "")
                                source_aliases = {
                                    normalize_uniprot(value)
                                    for value in re.split(r"[;,|\s]+", source_id)
                                    if normalize_uniprot(value)
                                }
                                if wanted in source_aliases:
                                    rows.append(row)
                    return match, list(rows)

                resolved_entries.sort(
                    key=lambda pair: (
                        not bool(rows_for_accession(pair[0])[0]),
                        not any(
                            requested_sites.intersection(parse_site_positions(row.get(current_ctx.get("ptm_headers", [None, None])[1], "")))
                            for row in rows_for_accession(pair[0])[1]
                        ),
                        accessions.index(pair[0]),
                    ) if requested_sites else (False, accessions.index(pair[0]))
                )
                uni, prot_entry = resolved_entries[0] if resolved_entries else ("", {})
                if not uni:
                    return
                selected_accession = uni
                merged_ptms: Dict[str, Any] = {}
                for _candidate, candidate_entry in resolved_entries:
                    candidate_ptms = candidate_entry.get("PTMs") if isinstance(candidate_entry, dict) else {}
                    if isinstance(candidate_ptms, dict):
                        for key, ptm in candidate_ptms.items():
                            merged_ptms.setdefault(key, copy.deepcopy(ptm))
                box_x = float(x)
                box_y = float(y)
                box_width = 46.0
                box_height = 17.0
                for candidate in accessions:
                    resolved_protein, source_rows = rows_for_accession(candidate)
                    dataset_uid = resolved_protein[0] if resolved_protein else candidate
                    if resolved_protein and normalize_uniprot(candidate) == normalize_uniprot(selected_accession):
                        protein_row = resolved_protein[1]
                        uni = dataset_uid
                        prot_entry = _make_protein_entry(dataset_uid, protein_row, current_ctx, current_settings, merged_ptms)
                    for ptm_idx, row_map in enumerate(source_rows):
                        site_col = current_ctx.get("ptm_headers", [None, None])[1]
                        site_label = _clean_site_label(str(row_map.get(site_col, "") or "")) if site_col else ""
                        ptm_key = str(row_map.get("T: PTM Observation ID") or f"{dataset_uid}_{site_label or (ptm_idx + 1)}")
                        merged_ptms.setdefault(
                            ptm_key,
                            _make_ptm_entry(
                                row_map,
                                ptm_key,
                                _ptm_display_position(len(merged_ptms), current_settings),
                                box_x,
                                box_y,
                                box_width,
                                box_height,
                                current_ctx,
                                current_settings,
                                display_label=site_label or None,
                            ),
                        )
                prot_entry = copy.deepcopy(prot_entry)
                prot_entry["PTMs"] = merged_ptms
                available_ptm_total += len(merged_ptms)
                gene = prot_entry.get("gene_symbol") or prot_entry.get("label") or uni
                prot_data[uni] = prot_entry
                selected_ptm_keys = list(matching_ptms({"PTMs": merged_ptms}).keys()) if requested_sites else []
                spawn_limit = max(0, int(current_settings.get("ptm_max_display", DEFAULT_SETTINGS["ptm_max_display"]) or 0))
                selected_ptm_total += len(selected_ptm_keys) if requested_sites else (
                    min(len(merged_ptms), spawn_limit) if spawn_limit else len(merged_ptms)
                )
                request["resolved_uniprot"] = uni
                protbox_entry = {
                        "protbox_id": pb_id,
                        "proteins": [uni],
                        "backup_label": gene,
                        "x": x,
                        "y": y,
                        "width": 46,
                        "height": 17,
                    }
                if requested_sites:
                    protbox_entry["explicit_ptm_selection"] = True
                    protbox_entry["requested_ptm_keys"] = selected_ptm_keys
                protboxes.append(protbox_entry)
                existing_ids.add(pb_id)
                added += 1

            if layout_mode == "concentric" and requests:
                center_request = requests[0]
                ring_requests = requests[1:]
                center_x, center_y = start_x, start_y
                pb_w, pb_h = 46, 17
                _append_protbox(center_request, 0, center_x - pb_w * 0.5, center_y - pb_h * 0.5)
                # Determine ring ids from tooltip if requested
                use_tooltip = bool(_get_input_value(input, _prefixed_id(prefix, "spawn_conc_use_tooltip")))
                tooltip_col = _get_input_value(input, _prefixed_id(prefix, "spawn_conc_tooltip_col")) or ""
                if use_tooltip and tooltip_col:
                    center_entry = prot_data.get(center_request.get("resolved_uniprot")) or _resolve_protein_entry(center_request["accessions"][0])
                    tooltip_val = ""
                    if isinstance(center_entry, dict):
                        tooltip_val = center_entry.get(tooltip_col) or center_entry.get("annotations", "")
                    extracted: List[str] = []
                    if tooltip_val:
                        for part in re.split(r"[,;\\s]+", str(tooltip_val)):
                            part = part.strip()
                            if part:
                                extracted.append(part)
                    if extracted:
                        ring_requests = [{"accessions": [value], "sites": None} for value in extracted]
                count = len(ring_requests)
                if count:
                    add_arrows = bool(_get_input_value(input, _prefixed_id(prefix, "spawn_conc_arrows")))
                    radius_mode = str(_get_input_value(input, _prefixed_id(prefix, "spawn_conc_radius_mode")) or "auto").lower()
                    if radius_mode == "fixed":
                        radius = _to_float(_get_input_value(input, _prefixed_id(prefix, "spawn_conc_radius_fixed")), 220) or 220.0
                    else:
                        space = _to_float(_get_input_value(input, _prefixed_id(prefix, "spawn_conc_space")), 70) or 70.0
                        radius = max(60.0, (count * space) / (2 * math.pi) * 2.0)
                    arrow_stop = _to_float(_get_input_value(input, _prefixed_id(prefix, "spawn_conc_arrow_stop")), 24.0) or 0.0
                    for i, request in enumerate(ring_requests):
                        angle = (2 * math.pi * i) / max(1, count)
                        cx = center_x + radius * math.cos(angle)
                        cy = center_y + radius * math.sin(angle)
                        x = cx - pb_w * 0.5
                        y = cy - pb_h * 0.5
                        _append_protbox(request, i + 1, x, y)
                        if add_arrows:
                            start_cx = x + pb_w * 0.5
                            start_cy = y + pb_h * 0.5
                            vx = center_x - start_cx
                            vy = center_y - start_cy
                            dist = math.hypot(vx, vy) or 1.0
                            stop_r = max(0.0, arrow_stop)
                            end_x = center_x - (vx / dist) * stop_r if stop_r else center_x
                            end_y = center_y - (vy / dist) * stop_r if stop_r else center_y
                            arrows.append(
                                {
                                    "x1": start_cx,
                                    "y1": start_cy,
                                    "x2": end_x,
                                    "y2": end_y,
                                    "line": "arrow",
                                    "type": "",
                                }
                            )
            else:
                for idx, request in enumerate(requests):
                    row = idx // grid_max_per_row
                    col = idx % grid_max_per_row
                    x = start_x + col * grid_step_x
                    y = start_y + row * grid_step_y
                    _append_protbox(request, idx, x, y)
            if not added:
                state["status"].set("No new protboxes added (possibly duplicates).")
                return
            payload["_persist_token"] = time.time()
            state["json"].set(payload)
            status = f"Added {added} protbox(es) with {available_ptm_total} PTM record(s) available."
            if any(request.get("sites") for request in requests):
                status += f" {selected_ptm_total} PTM record(s) matched the requested site(s)."
            if available_ptm_total == 0:
                status += " No uploaded PTMs matched these IDs; check that the PTM datasets are loaded and the Input species matches them."
            elif selected_ptm_total == 0:
                status += " No PTMs matched the requested site suffix."
            state["status"].set(status)

        @output(id=_prefixed_id(prefix, "pathway_preview"))
        @render.ui
        def pathway_preview():
            data = state["json"].get()
            fc_idx = (data or {}).get("_active_fc_index", 1)
            if not data:
                if cfg.get("start_blank"):
                    prompt = "Click Reset Canvas to start building a pathway." if cfg.get("key") == "figure" else "Click Create Blank Canvas to start building a pathway."
                    return ui.div({"class": "alert alert-warning"}, prompt)
                return ui.div({"class": "alert alert-warning"}, "No pathway data to display.")
            if data.get("_viewer_kind") == "cst_pdf":
                cst_payload = dict(data.get("_cst_payload") or {})
                cst_payload["_active_fc_index"] = fc_idx or 1
                cst_payload["_catalog_endpoint"] = protein_catalog_url
                cst_payload["mc_ptm_text_outside"] = bool((data.get("_applied_comparison_settings") or {}).get("mc_ptm_text_outside"))
                cst_payload["label_color_rules"] = normalize_label_color_rules(
                    (data.get("general_data", {}).get("settings", {}) or {}).get("label_color_rules"))
                appearance_overrides = (data.get("general_data", {}).get("settings", {}) or {}).get("appearance_overrides", {})
                cst_payload["_appearance_settings"] = _sanitize_appearance_settings(
                    appearance_overrides.get(prefix, {}) if isinstance(appearance_overrides, dict) else {}
                )
                return ui.TagList(
                    _download_citation_metadata(data, prefix),
                    ui.tags.script(
                        f"""
                        (function(){{
                            const overlay = document.getElementById('{_prefixed_id(prefix, "viewer_overlay_panel")}');
                            const editor = document.getElementById('{_prefixed_id(prefix, "viewer_create_panel")}');
                            if (overlay) {{
                                overlay.style.display = '';
                            }}
                            if (editor) editor.classList.add('is-hidden-for-cst');
                        }})();
                        """
                    ),
                    _cst_create_panel(prefix),
                    _cst_ortholog_notice(prefix, cst_payload),
                    create_cst_pathway_viewer(
                        cst_payload,
                        save_input_id=_prefixed_id(prefix, "cst_save_state"),
                        export_key=prefix,
                        persist_token=data.get("_persist_token"),
                    ),
                )
            hide_cst_script = ui.tags.script(
                f"""
                (function(){{
                    const overlay = document.getElementById('{_prefixed_id(prefix, "viewer_overlay_panel")}');
                    const editor = document.getElementById('{_prefixed_id(prefix, "viewer_create_panel")}');
                    if (overlay) {{
                        overlay.style.display = '';
                    }}
                    if (editor) editor.classList.remove('is-hidden-for-cst');
                }})();
                """
            )
            settings = data.get("general_data", {}).get("settings", {})
            show_bg = bool(settings.get("show_background_image", False))
            data_with_fc = dict(data)
            data_with_fc["_active_fc_index"] = fc_idx
            data_with_fc["_catalog_endpoint"] = protein_catalog_url
            return ui.TagList(
                hide_cst_script,
                _download_citation_metadata(data, prefix),
                create_pathway_svg(data_with_fc, show_kegg_bg=show_bg),
            )

        @output(id=_prefixed_id(prefix, "status_message"))
        @render.text
        def status_message() -> str:
            return state["status"].get()

        @reactive.effect
        @reactive.event(getattr(input, _prefixed_id(prefix, "cst_save_state")))
        def _handle_cst_save_state() -> None:
            payload = _get_input_value(input, _prefixed_id(prefix, "cst_save_state"))
            if not payload or not isinstance(payload, dict):
                return
            if not PERSISTENT_CST_SAVE_ENABLED:
                state["status"].set("CST disk persistence is disabled for this deployment.")
                return
            pathway_id = str(payload.get("pathway_id") or "").strip()
            pathway_name = str(payload.get("pathway_name") or "").strip()
            nodes = list(payload.get("nodes") or [])
            edges = list(payload.get("edges") or [])
            groups = list(payload.get("groups") or [])
            disable_pdf_reader = bool(payload.get("disable_pdf_reader"))
            if not pathway_id:
                return

            catalog_entry = _resolve_cst_catalog_entry(pathway_id)
            if not catalog_entry:
                state["status"].set("Unable to save CST pathway edits.")
                return
            file_path_raw = str(catalog_entry.get("file_path") or "").strip()
            if not file_path_raw:
                state["status"].set("Unable to save CST pathway edits.")
                return
            file_path = Path(file_path_raw)
            if not file_path.exists():
                state["status"].set("Unable to save CST pathway edits.")
                return
            resolved_pathway_name = str(pathway_name or catalog_entry.get("name") or file_path.stem).strip()

            session_state_path: Optional[Path] = None
            try:
                safe_pathway_id = re.sub(r"[^a-z0-9._-]+", "_", str(pathway_id or "").strip().lower())
                safe_pathway_id = safe_pathway_id.strip("._-") or "cst_pathway"
                session_state_path = safe_session_path(
                    session,
                    f"cst_overlay_state/{safe_pathway_id}.mapkinase.json",
                )
                save_cst_overlay_state(
                    file_path,
                    pathway_id=pathway_id,
                    pathway_name=resolved_pathway_name,
                    nodes=nodes,
                    edges=edges,
                    groups=groups,
                    disable_pdf_reader=disable_pdf_reader,
                    state_file_path=session_state_path,
                )
                _set_cst_session_state_path(pathway_id, session_state_path)
            except Exception as exc:
                print(f"Warning: failed to save CST pathway edits for {pathway_id}: {exc}")
                state["status"].set("Unable to save CST pathway edits.")
                return

            with reactive.isolate():
                prot_data = _pathway_proteins()
                metabolite_data = metabolite_dataset.get()
                ptm_data = ptm_dataset.get()
            settings_override = collect_viewer_settings(cfg)
            current_json = dict(state["json"].get() or {})
            settings_override.update(current_json.get("_applied_comparison_settings") or {})
            refreshed = load_cst_pathway_payload(
                pathway_id,
                Path(BASE_DIR),
                species_code=(current_json.get("_cst_payload") or {}).get("species_code", settings_override.get("species_code")),
                protein_dataset=prot_data,
                metabolite_dataset=metabolite_data,
                ptm_datasets=_current_ptm_datasets(),
                ptm_settings={
                    "ptm_max_display": settings_override.get("ptm_max_display", DEFAULT_SETTINGS["ptm_max_display"]),
                    "ptm_label_font": settings_override.get("ptm_label_font", DEFAULT_SETTINGS["ptm_label_font"]),
                    "ptm_label_color": settings_override.get("ptm_label_color", DEFAULT_SETTINGS["ptm_label_color"]),
                    "ptm_label_size": settings_override.get("ptm_label_size", DEFAULT_SETTINGS["ptm_label_size"]),
                    "ptm_circle_radius": settings_override.get("ptm_circle_radius", DEFAULT_SETTINGS["ptm_circle_radius"]),
                    "ptm_circle_spacing": settings_override.get("ptm_circle_spacing", DEFAULT_SETTINGS["ptm_circle_spacing"]),
                    "ptm_outline_width": settings_override.get("ptm_outline_width", DEFAULT_SETTINGS["ptm_outline_width"]),
                    "ptm_shape": (_get_input_value(input, "input_ptm_shape") or "circle"),
                    "input_layout": settings_override.get("input_layout", "basic"),
                    "significance_source": settings_override.get("significance_source", "p_q"),
                    "significance_threshold": settings_override.get("significance_threshold", 0.05),
                    "significance_fold_cutoff_enabled": settings_override.get("significance_fold_cutoff_enabled", False),
                    "significance_fold_cutoff": settings_override.get("significance_fold_cutoff", 1.0),
                },
                negative_color=settings_override.get("negative_color", DEFAULT_SETTINGS["negative_color"]),
                positive_color=settings_override.get("positive_color", DEFAULT_SETTINGS["positive_color"]),
                max_negative=settings_override.get("max_negative", DEFAULT_SETTINGS["max_negative"]),
                max_positive=settings_override.get("max_positive", DEFAULT_SETTINGS["max_positive"]),
                gradient_stops=settings_override.get("gradient_stops"),
                outline_gradient_stops=_outline_stops_from_settings(settings_override),
                prot_outline_width=settings_override.get("prot_outline_width", DEFAULT_SETTINGS["prot_outline_width"]),
                use_black_protein_outlines=bool(settings_override.get("use_black_protein_outlines", DEFAULT_SETTINGS.get("use_black_protein_outlines", False))),
                simple_kegg_mode=bool(settings_override.get("simple_kegg_mode", True)),
                temporal_mode=bool(settings_override.get("temporal_mode", DEFAULT_SETTINGS.get("temporal_mode", False))),
                overlay_state_path=session_state_path,
                selection_settings=settings_override,
            )
            if (
                refreshed
                and current_json.get("_viewer_kind") == "cst_pdf"
                and not bool(settings_override.get("simple_kegg_mode", True))
            ):
                current_json["_cst_payload"] = refreshed
                current_json["_persist_token"] = time.time()
                state["json"].set(current_json)
            state["status"].set(f"Saved CST pathway edits for {resolved_pathway_name}.")

        @output(id=_prefixed_id(prefix, "json_summary"))
        @render.text
        def json_summary() -> str:
            data = state["json"].get()
            if not data:
                return "Summary: not available"
            protbox_count = len(data.get("protbox_data", []))
            group_count = len(data.get("groups", []))
            arrow_count = len(data.get("arrows", []))
            return f"Protboxes: {protbox_count} | Groups: {group_count} | Arrows: {arrow_count}"

        @output(id=_prefixed_id(prefix, "download_json"))
        @render.download(filename=f"{prefix}_pathway.json")
        def download_json():
            data = state["json"].get()
            if not data:
                yield b""
                return
            yield json.dumps(data, indent=2).encode("utf-8")

        @output(id=_prefixed_id(prefix, "download_custom_pathway"))
        @render.download(filename=f"{prefix}_custom_pathway.json")
        def download_custom_pathway():
            try:
                data = state["json"].get()
                if not data:
                    yield json.dumps(
                        {"schema_version": CUSTOM_LAYOUT_SCHEMA_VERSION, "pathway_source": "custom"},
                        ensure_ascii=True,
                    ).encode("utf-8")
                    return
                export_payload = _build_custom_layout_export(data)
                yield json.dumps(export_payload, indent=2, ensure_ascii=True).encode("utf-8")
            except Exception as exc:
                print(f"download_custom_pathway error: {exc}")
                yield json.dumps(
                    {"error": "custom pathway export failed", "schema_version": CUSTOM_LAYOUT_SCHEMA_VERSION},
                    ensure_ascii=True,
                ).encode("utf-8")

        @reactive.Effect
        @reactive.event(getattr(input, _prefixed_id(prefix, "export_custom_pathway")))
        def _prepare_custom_export():
            try:
                state["export_pending"].set(True)
                _send_custom_message(
                    session,
                    "request_export_snapshot",
                    {
                        "prefix": prefix,
                    },
                )
            except Exception as exc:
                state["status"].set("Failed to export custom pathway.")
                print(f"_prepare_custom_export error: {exc}")
                state["export_pending"].set(False)
                _send_custom_message(
                    session,
                    "export_failed",
                    {
                        "button_id": _prefixed_id(prefix, "export_custom_pathway"),
                        "spinner_id": _prefixed_id(prefix, "export_custom_pathway_spinner"),
                    },
                )

        @reactive.Effect
        @reactive.event(getattr(input, _prefixed_id(prefix, "generate")))
        def _build_on_click():
            if prefix == "web":
                _set_load_feedback("")
            state["loading"].set(True)
            try:
                state["status"].set("Generating pathway...")
                build_json(apply_pending=True)
            except Exception as exc:
                print(f"Warning: pathway Run failed for {prefix}: {exc}")
                state["status"].set("Pathway generation failed. The previous completed pathway is retained.")
            finally:
                state["loading"].set(False)

        @reactive.Effect
        @reactive.event(getattr(input, _prefixed_id(prefix, "upload_custom_pathway")))
        def _import_custom_pathway():
            upload = _get_input_value(input, _prefixed_id(prefix, "upload_custom_pathway"))
            if not upload:
                return
            file_info = upload[0] if isinstance(upload, list) else None
            try:
                upload_validation = validate_session_upload(
                    file_info, session=session, expected_role="custom_pathway", session_id=_safe_session_id()
                )
            except Exception:
                state["status"].set("Invalid custom pathway import: file could not be validated.")
                return
            if not upload_validation.valid:
                _cleanup_upload_temp_file(upload_validation.datapath, "invalid custom pathway import validation")
                state["status"].set(upload_validation.user_message)
                return
            datapath = upload_validation.datapath
            try:
                with open(datapath, "r", encoding="utf-8") as fh:
                    raw_data = json.load(fh)
                # Custom pathway imports are parsed strictly as JSON data (no code execution).
                # The sanitized layout stays in reactive memory and is not written to public/static paths.
                layout = _sanitize_custom_layout(raw_data)
            except (OSError, json.JSONDecodeError, ValueError):
                state["status"].set("Invalid custom pathway import: file must be a valid pathway JSON object.")
                return
            finally:
                _cleanup_upload_temp_file(datapath, "custom pathway import parsed")
            state["custom_layout"].set(layout)
            # Apply immediately
            if prefix == "web":
                try:
                    session.send_input_message(_prefixed_id(prefix, "pathway_id"), {"value": "Custom"})
                except Exception:
                    pass
            build_json()
            with reactive.isolate():
                built_payload = state["json"].get()
            if isinstance(built_payload, dict) and built_payload.get("_custom_layout_applied"):
                match_stats = built_payload.get("_custom_layout_dataset_match_stats") or {}
                if isinstance(match_stats, dict) and "matched_boxes" in match_stats:
                    state["status"].set(
                        "Custom pathway imported and applied. "
                        f"Matched {int(match_stats.get('matched_boxes') or 0)} of "
                        f"{int(match_stats.get('boxes_with_ids') or 0)} protein box(es) to the current dataset."
                    )
                else:
                    state["status"].set("Custom pathway imported and applied.")

        if cfg.get("start_blank"):
            build_json()

    @output(id="download_sample_protein_dataset")
    @render.download(filename=os.path.basename(SAMPLE_PROTEIN_FILE))
    def download_sample_protein_dataset():
        try:
            with open(SAMPLE_PROTEIN_FILE, "rb") as sample_fh:
                yield sample_fh.read()
        except Exception as exc:
            print(f"download_sample_protein_dataset error: {exc}")
            yield b""

    @output(id="download_sample_ptm_dataset")
    @render.download(filename=os.path.basename(SAMPLE_PTM_FILE))
    def download_sample_ptm_dataset():
        try:
            with open(SAMPLE_PTM_FILE, "rb") as sample_fh:
                yield sample_fh.read()
        except Exception as exc:
            print(f"download_sample_ptm_dataset error: {exc}")
            yield b""

    @output(id="download_sample_metabolite_dataset")
    @render.download(filename=os.path.basename(SAMPLE_METABOLITE_FILE))
    def download_sample_metabolite_dataset():
        try:
            with open(SAMPLE_METABOLITE_FILE, "rb") as sample_fh:
                yield sample_fh.read()
        except Exception as exc:
            print(f"download_sample_metabolite_dataset error: {exc}")
            yield b""

    for cfg in BOOKMARK_CONFIGS:
        _register_bookmark(cfg)


app = App(
    app_ui,
    server,
    static_assets=STATIC_ASSET_DIRS,
    debug=(not IS_PRODUCTION_MODE and env_truthy("MAPKINASE_APP_DEBUG", False)),
)

# --- Health check wrapper ---
from starlette.applications import Starlette
from starlette.requests import Request
from starlette.responses import JSONResponse
from starlette.routing import Mount, Route

async def health(request: Request):
    return JSONResponse({"status": "ok"})

_shiny_app = app
from contextlib import asynccontextmanager
from MapKinase_WebApp import memory_release


@asynccontextmanager
async def _server_lifespan(_app):
    # Hands memory freed by finished work back to the system, so it doesn't count
    # toward the pod's memory limit.
    memory_release.start()
    yield


app = Starlette(
    routes=[
        Route("/health", health),
        Route("/health/", health),
        Mount("/", app=_shiny_app),
    ],
    lifespan=_server_lifespan,
)

def _run_uvicorn_app():
    if uvicorn is None:  # pragma: no cover - runtime guard
        raise RuntimeError("uvicorn is required to run the Shiny app server")
    uvicorn.run(app, host=HOST, port=PORT, log_level="info")


def _launch_desktop_window(url: str):
    if webview is None:  # pragma: no cover - runtime guard
        print(f"pywebview is not installed. Open the Shiny app manually at {url}")
        return
    # Prefer the Edge backend on Windows; fall back to auto-selection.
    try:
        webview.config.gui = "edgechromium"  # type: ignore[attr-defined]
    except Exception:
        pass
    webview.create_window("MapKinase Settings", url)
    webview.start()


if __name__ == "__main__":
    if GUI_POPUP:
        server_thread = threading.Thread(target=_run_uvicorn_app, daemon=True)
        server_thread.start()
        time.sleep(1.2)
        app_url = f"http://{HOST}:{PORT}"
        try:
            _launch_desktop_window(app_url)
        except KeyboardInterrupt:
            pass
        finally:
            if webview is None:
                try:
                    server_thread.join()
                except KeyboardInterrupt:
                    pass
    else:
        _run_uvicorn_app()
